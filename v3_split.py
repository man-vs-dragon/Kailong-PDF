"""Conditional first-shell inference on a finite Q interval and blinded recovery."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.special import betaincinv, log_ndtr, logsumexp, ndtr
from qwindows import weights

CENTERS = np.arange(181, 203, 1) / 100.
WIDTHS = np.arange(3, 18, 1) / 100.
GAPS = np.arange(0, 33, 2) / 100.
NAMES = ('single', 'split', 'continuous')
CALIBRATION = 512


def _contrast(record, q):
    if record['probe'] == 'neutron':
        # All amplitudes float. Only the sign survives normalization.
        return {'Mn': -np.ones_like(q), 'Mg': np.ones_like(q)}
    if record['probe'] not in ('xray', 'electron') or not record.get('cif'):
        raise ValueError('X 射线与电子第一壳计算需要包含 Mn 和 O 的 CIF。')
    from userfit import _crystal, EL
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / 'model.cif'
        path.write_text(record['cif'], encoding='utf-8')
        _, _, _, _, sites, factors = _crystal(path, record['probe'])
    if not {'Mn', 'O'}.issubset(factors):
        raise ValueError('该分峰模型只适用于含 Mn 和 O 的结构。')
    u = (q / (4*np.pi)) ** 2
    if record['probe'] == 'xray':
        ff = {el: EL.ScatFac(f, u) for el, f in factors.items()}
    else:
        ff = {el: np.exp(-np.outer(u, f['fb'])) @ f['fa'] for el, f in factors.items()}
    avg = sum(ff[e]*w for _, e, w in sites) / sum(w for _, _, w in sites)
    if np.min(np.abs(avg)) < 1e-5:
        raise ValueError('平均散射因子过小。')
    return {e: ff[e]*ff['O']/avg**2 for e in ('Mn', 'Mg') if e in ff}


def _model(record, r):
    lo, hi = record['qmin'], record['qmax']
    q = np.linspace(lo, hi, max(241, int((hi-lo)*10)+1))
    h = (2/np.pi)*(q[1]-q[0])*np.sin(np.outer(r, q))*weights(q, record['window'], hi)
    h[:, [0, -1]] *= .5
    contrast = _contrast(record, q)
    def wave(center):
        return np.sin(q[:, None]*np.atleast_1d(center))/np.atleast_1d(center)
    def pair(c, s, w=1.):
        shape = h @ (wave(c).ravel()*np.exp(-.5*(q*s)**2)*w)
        return shape/np.max(abs(shape))

    # Signed nuisance bases for the local baseline, alkali-O, O-O/TM-TM and Mg-O.
    b = [np.ones_like(r), (r-2.4)/.9, pair(2.34,.11), pair(2.5,.12),
         pair(2.76,.085), pair(2.93,.11), pair(3.17,.13)]
    if record.get('has_mg', True):
        if 'Mg' not in contrast:
            raise ValueError('启用 Mg–O 项需要 CIF 包含 Mg。')
        b.append(pair(2.075,.085,contrast['Mg']))
    # Constant amplitude scale, shared across *all* hypotheses.
    t = h * contrast['Mn']
    t /= np.max(np.abs(t @ (wave(1.91).ravel()*np.exp(-.5*(q*.075)**2))))
    width = np.exp(-.5*(q[:, None]*WIDTHS)**2)
    def convolve(v):
        return t @ (width[:, None, :]*v[:, :, None]).reshape(len(q), -1)
    x, w = np.polynomial.legendre.leggauss(12)
    single = convolve(wave(CENTERS))
    split, continuous = [], []
    for d in GAPS[1:]:
        split.append(convolve(.5*(wave(CENTERS-d/2)+wave(CENTERS+d/2))))
        # Uniform distribution with variance d²/4, broadened by the same Gaussian.
        continuous.append(convolve(sum(a/2*wave(CENTERS+z*np.sqrt(3)*d/2)
                                       for z, a in zip(x,w))))
    bank = np.column_stack([single, *split, *continuous])
    cov = h @ h.T
    cov = .9*cov / np.diag(cov).mean() + .1*np.eye(len(r))
    return bank, np.column_stack(b), cov


class _Evidence:
    """Integrate Gaussian nuisance coefficients and a positive half-normal signal."""
    def __init__(self, bank, background, noise):
        self.bank = bank
        self.size = len(CENTERS)*len(WIDTHS)
        self.b = background
        self.inv = np.linalg.inv(noise + background@background.T)
        self.project = bank.T @ self.inv
        self.var = 1 / (1 + np.sum(bank.T*self.project,axis=1))
        self.transform = self.project * np.sqrt(self.var[:,None])
        self.penalty = .5*np.log(self.var)
        self.blocks = (slice(None, self.size), slice(self.size, self.size*len(GAPS)),
                       slice(self.size*len(GAPS),None))

    def search(self, y):
        z = self.transform @ y
        logs = .5*z*z + log_ndtr(z) + self.penalty[:,None]
        evidence = np.vstack([logsumexp(logs[s],axis=0)-np.log(len(logs[s]))
                              for s in self.blocks])
        posterior = np.exp(evidence - logsumexp(evidence,axis=0))
        scores = logs[self.blocks[1]].reshape(len(GAPS)-1, self.size, -1)
        gap_score = logsumexp(scores, axis=1)
        return posterior, GAPS[1:][gap_score.argmax(axis=0)], logs

    def fit(self, y, logs, block):
        s = self.blocks[block]
        prior = logs[s].reshape(-1, self.size)
        band = int(np.argmax(logsumexp(prior,axis=1)))
        peak = int(prior[band].argmax())
        c, w = np.unravel_index(peak, (len(CENTERS), len(WIDTHS)))
        i = (s.start or 0)+band*self.size+peak
        amplitude = max(0., self.var[i]*(self.project[i]@y))
        background = self.b.T @ self.inv @ (y-amplitude*self.bank[:,i])
        signal = self.bank[:,i]*amplitude + self.b@background
        params = dict(center=float(CENTERS[c]), sigma=float(WIDTHS[w]),
                      gap=float(GAPS[band+1] if block else 0.))
        return params, signal, amplitude, background, peak

    def blind(self, y, rng, progress):
        # The classifier sees no gap values or ordering labels.
        order = rng.permutation(y.shape[1])
        score, gap = np.empty((2,len(order)))
        for start in range(0,len(order),96):
            i = order[start:start+96]
            prob, gap[i], _ = self.search(y[:, i])
            score[i] = prob[1]
            progress(12+int(86*(start+len(i))/len(order)), '盲测单峰、双峰和连续分布')
        return score, gap


def _wilson(success, n):
    z = 1.95996398454
    p = np.asarray(success)/n
    mean = p + z*z/(2*n)
    offset = z*np.sqrt((p*(1-p)+z*z/(4*n))/n)
    return np.clip(np.array([mean-offset,mean+offset])/(1+z*z/n),0,1)


def _simultaneous(recovered, false_calls, n):
    """One-sided binomial bounds for every decision on the predeclared grid."""
    k = np.asarray(recovered, dtype=int)
    j = np.asarray(false_calls, dtype=int)
    counts = np.r_[k,j]
    if n <= 0 or not counts.size or counts.min() < 0 or counts.max() > n:
        raise ValueError('无效的盲测计数。')
    alpha = .05 / counts.size
    lower = np.zeros_like(k, dtype=float)
    upper = np.ones_like(j, dtype=float)
    pos = k[k>0]
    neg = j[j<n]
    lower[k>0] = betaincinv(pos, n-pos+1, alpha)
    upper[j<n] = betaincinv(neg+1, n-neg, 1-alpha)
    return lower, upper


def _page(title, x, curves, summary, xl='r (Å)', yl='G(r) (a.u.)'):
    return dict(title=title, x=x.tolist(), curves={k:v.tolist() for k,v in curves.items()},
                xlabel=xl, ylabel=yl, summary=summary)


def prepare(record, progress):
    lo, hi = record['qmin'], record['qmax']
    if not 0 <= lo < hi or hi < 15 or hi-lo < 10:
        raise ValueError('分峰盲测要求 Qmax ≥ 15 且 Q 跨度 ≥ 10 Å⁻¹。')
    r0, obs, calc = (np.asarray(record[k],float) for k in ('r','obs','calc'))
    step = np.pi/hi
    if (len(r0)<10 or not (r0.shape == obs.shape == calc.shape) or
        not np.isfinite([r0,obs,calc]).all() or r0[0] > 1.500001 or r0[-1] < 3.249999
        or np.min(np.diff(r0))<=0 or np.max(np.diff(r0))>step*1.001):
        raise ValueError('请使用覆盖 1.50–3.25 Å 且步长不超过 π/Qmax 的有效精修曲线。')
    r = np.linspace(1.5,3.25,1+int(1.75/step))
    y = np.interp(r,r0,obs)
    scale = np.max(abs(y))
    if not scale>1.e-12:
        raise ValueError('第一壳信号过弱，无法估计相对噪声。')
    y /= scale
    warnings = []
    outside = np.arange(3.6,r0[-1],step)
    if len(outside)<16:
        warnings.append('外壳不足16点，噪声代理包含第一壳残差。')
        outside = np.arange(1.5,r0[-1],step)
    err = np.interp(outside,r0,obs-calc)/scale
    noise = max(.005, 1.4826*np.median(abs(err-np.median(err))))
    if noise<=.005:
        warnings.append('噪声采用第一壳最大振幅的 0.5% 下限。')
    progress(2,'构造第一壳有限 Q 模型')
    bank, b, cov = _model(record,r)
    engine = _Evidence(bank,b,noise**2*cov)
    return r,y,scale,noise,warnings,engine,cov

def analyze(record, n, seed, progress):
    """Test a given Mn-O assignment, conditional on the adopted noise and nuisance model."""
    if not isinstance(n,(int,np.integer)) or not 20 <= n <= 2000:
        raise ValueError('每档注入次数应为 20–2000 的整数。')
    r,y,scale,noise,warnings,engine,cov=prepare(record,progress)
    bank,b=engine.bank,engine.b
    probs, _, logs = engine.search(y[:,None])
    fits = [engine.fit(y,logs[:,0],i) for i in range(3)]
    one,two,uniform = [f[0] for f in fits]
    emitter = int(probs[1,0] > .5)
    _, _, amplitude, background, peak = fits[emitter]
    blocked = False
    if amplitude <= noise:
        warnings.append('参考振幅不超过噪声代理，注入回收不可靠。')
        blocked = True
    for idx,(label, p) in enumerate([('单峰',one),('双峰',two)]):
        if (p['center'] in CENTERS[[0,-1]] or p['sigma'] in WIDTHS[[0,-1]]
            or p['gap']==GAPS[-1]):
            warnings.append(label+'参数触及网格边界。')
            blocked |= idx == emitter
        if record.get('has_mg',True) and fits[idx][3][-1] < 0:
            warnings.append(label+'模型中 Mg–O 干扰项出现负系数，重叠贡献未能可靠分离。')
            blocked |= idx == emitter

    # Freeze nuisance terms and the conditional emitter before simulations.
    rng = np.random.default_rng(seed)
    null = np.repeat([0, len(GAPS)+7], CALIBRATION)  # single, smooth width d=0.16
    labels = np.r_[null, np.repeat(np.arange(len(GAPS)), n),
                   np.full(n,len(GAPS)+7)]
    sims = (b@background)[:,None] + amplitude*bank[:,labels*engine.size + peak]
    sims += noise*np.linalg.cholesky(cov) @ rng.normal(size=sims.T.shape).T
    progress(12,'随机化模拟谱顺序')
    score, gap = engine.blind(sims,rng,progress)
    cal = score[:len(null)].reshape(2,-1)
    cutoff = max(.5,float(np.max(np.quantile(cal,.99,axis=1))))
    called = (score[len(null):] > cutoff).reshape(-1,n)
    estimate = gap[len(null):].reshape(-1,n)
    recovery = called[:-1] & (abs(estimate[:-1] - GAPS[:,None]) <= .0400001)
    recovery[0] = called[0]
    power = recovery.mean(axis=1)
    fpr = called[[0,-1]].mean(axis=1)
    lower, upper = _wilson(recovery.sum(axis=1), n)
    fci = _wilson(called[[0,-1]].sum(axis=1),n)
    # Selection spans multiple gaps. Keep pointwise Wilson intervals for display only.
    floor, ceiling = _simultaneous(recovery[1:].sum(axis=1), called[[0,-1]].sum(axis=1), n)
    good = np.r_[False, np.flip(np.logical_and.accumulate(np.flip(floor>=.8)))]
    good[-1] = False
    if ceiling.max()>.05:
        warnings.append(f'两种空白的同步误报上界为 {ceiling[0]:.1%}、{ceiling[1]:.1%}，未同时通过 5% 标准。')
        if n<115:
            warnings.append('当前次数即使零误报也不足以通过，请增至每档至少 115 次。')
        blocked = True
    threshold = float(GAPS[good][0]) if good.any() and not blocked else None
    detected = bool(threshold is not None and two['gap']>=threshold and probs[1,0]>cutoff)
    metrics = dict(single_center=one['center'],single_sigma=one['sigma'],
                   split_center=two['center'],split_sigma=two['sigma'],split_gap=two['gap'],
                   continuous=uniform, weights=dict(zip(NAMES,probs[:,0].tolist())),
                   emitter=NAMES[emitter], calibration=CALIBRATION,
                   false_positive=float(fpr[0]), smooth_false_positive=float(fpr[1]),
                   false_positive_ci=fci.T.tolist(), cutoff=cutoff, n=int(n), seed=int(seed),
                   noise_sigma=float(noise*scale), threshold=threshold, detected=detected,
                   effective_points=len(r), gaps=GAPS.tolist(), power=power.tolist(),
                   power_ci=[lower.tolist(),upper.tolist()], call_rate=called[:-1].mean(axis=1).tolist(),
                   simultaneous=dict(method='Bonferroni-Clopper-Pearson',confidence=.95,
                       positive_gaps=GAPS[1:].tolist(),recovery_lower=floor.tolist(),
                       single_fpr_upper=float(ceiling[0]),smooth_fpr_upper=float(ceiling[1])),
                   warnings=warnings)
    verdict = '支持条件分裂' if detected else '未确认分裂'
    limit = f'{threshold:.2f} Å' if threshold is not None else '未确定'
    text = (f'{verdict}。单峰、双峰、连续分布的条件权重分别为 '
            f'{probs[0,0]:.1%}、{probs[1,0]:.1%}、{probs[2,0]:.1%}。'
            f'双峰候选间距 {two["gap"]:.2f} Å。' + ''.join(warnings))
    note = (f'每档 {n} 次。零点表示单峰误报 {fpr[0]:.1%}，平滑分布误报 {fpr[1]:.1%}。'
            f'非零点要求判为双峰且间距误差 ≤0.04 Å。条件检出阈值{limit}。'
            '阈值按 95% 同步界限判定，两个空白上界均须 ≤5%，连续回收下界须 ≥80%。'
            '图中 Wilson 区间仅描述各档。噪声由精修残差估计。')
    pages = [_page('Mn–O 候选模型', r, dict(Observed=y*scale,
               **{k.title():f[1]*scale for k,f in zip(NAMES,fits)}), text,
               yl='G*(r) (a.u.)' if record.get('relative') else 'G(r) (a.u.)'),
             _page('分裂注入与回收', GAPS,
                   dict(Recovery=100*power, Lower95=100*lower, Upper95=100*upper,
                        Called=100*called[:-1].mean(axis=1)), note,
                   'Injected separation (Å)', 'Rate (%)')]
    progress(100,'分峰检验完成')
    return dict(metrics=metrics,pages=pages)
