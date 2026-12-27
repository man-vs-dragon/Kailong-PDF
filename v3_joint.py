"""Shared-CIF refinement and robust diagnostics of comparable PDF residuals."""
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import uniform_filter1d
import userfit as U
import atg_solver as ATG


def _shell(model, species):
    """Unordered first-shell distances with both Debye orientations included."""
    key = (species, 'O')
    if key not in model.pairs:
        return []
    A, B = U.LAT.cell2AB(model.cell)
    span = np.ceil(2.35*np.linalg.norm(B, axis=1)+.5).astype(int)
    translations = np.indices(span*2+1).reshape(3, -1).T-span
    sites = model.expanded
    n = sum(o for _, _, o in sites)
    shells = {}
    for r, e, w in sites:
        if e != species:
            continue
        for t, f, v in sites:
            if f != 'O':
                continue
            d = np.linalg.norm((translations+((t-r+.5) % 1-.5))@A.T, axis=1)
            for radius in d[(d >= 1.55) & (d <= 2.35)]:
                index = round(float(radius), 9)
                shells[index] = shells.get(index, 0.)+2*w*v/n
    return sorted(shells.items())


def _signature(model, mode):
    return (tuple(model.cell[3 if mode=='series' else 0:].round(8)),
            sorted((e, round(w, 8), *np.mod(p.round(8), 1)) for p, e, w in model.expanded))


class _Profile:
    def __init__(self, record, path):
        self.record = d = record
        self.r, self.y, self.previous = (np.asarray(d[k], float) for k in ('r', 'obs', 'calc'))
        r = self.r
        if (r.ndim != 1 or len(r) < 25 or self.y.shape != r.shape or self.previous.shape != r.shape
                or not np.isfinite([r,self.y,self.previous]).all() or np.min(np.diff(r)) <= 0
                or np.linalg.norm(self.y) < 1.e-12):
            raise ValueError('联合精修需要单调、有限、等长的 r、观测和原拟合数据。')
        path.write_text(d['cif'], encoding='utf8')
        self.model = m = U.Powder(path, d['qmin'], d['qmax'],
                                  d['settings'].get('rmax', r[-1]), d['probe'])
        self.shells = {k: _shell(m, k) for k in ('Mn','Mg')}
        self.initial, self.fixed, _ = U._settings(dict(
            values=d['trace']['values'], fixed=d['trace'].get('fixed', [])))
        if 'scale' in self.fixed and not self.initial['scale']:
            raise ValueError('联合精修要求各谱的固定尺度大于零。')
        # Bound kernel memory. Final Rw uses every original data point.
        limit = min(2000, max(200, 4000000 // len(m.q)))
        self.sub = (np.unique(np.searchsorted(r,np.linspace(r[0],r[-1],limit)))
                    if len(r) > limit else np.arange(len(r)))
        self.H = m.kernel(r[self.sub], d['window'])
        spacing = np.gradient(r[self.sub])
        self.weights = np.minimum(spacing, 4*np.median(spacing))
        self.factor = np.sqrt(self.weights / (self.weights @ self.y[self.sub]**2))
        self.steps = {}

    def forward(self,params):
        s,sigma2,damp2,mn,mg=params
        m=self.model;q=m.q
        f,D,env,log=m.tangent(self.r[self.sub],params[:3],np.arange(3))
        jac=np.zeros((len(q),5));jac[:,:3]=D
        for col,(name,delta) in enumerate((('Mn',mn),('Mg',mg)),3):
            if not self.shells[name]:continue
            blur=m.pairs[name,'O']*np.exp(-.5*q*q*sigma2)
            for radius,weight in self.shells[name]:
                old=radius*s;new=old+delta
                a=np.sin(q*old)/old;b=np.sin(q*new)/new
                part=weight*blur*(b-a)
                db=(q*np.cos(q*new)-b)/new
                da=(q*np.cos(q*old)-a)/old
                f+=part
                jac[:,0]+=weight*blur*radius*(db-da)
                jac[:,1]-=.5*q*q*part
                jac[:,col]+=weight*blur*db
        return f,jac,env,np.pad(log,((0,0),(0,2)))

    def curve(self,p,block):
        block.value(np.asarray(p))
        self.scale=block.sc
        if self.scale<1.e-12:raise ValueError('联合精修计算尺度趋零，请核查探针、归一化与 CIF。')
        fq=self.forward(p)[0]
        chunks=np.array_split(self.r,int(np.ceil(len(self.r)/len(self.sub))))
        return self.scale*np.concatenate([self.model.kernel(u,self.record['window'])@fq for u in chunks])*np.exp(-.5*self.r**2*p[2])


def _solve(items, mode, local, seed=None):
    locked = [t.initial['s'] for t in items if 's' in t.fixed]
    if locked and np.ptp(locked)>1.e-10:
        raise ValueError('多个固定晶格比例不一致，无法共享。')
    free, init, lo, hi, scales = {}, {}, [], [], []
    def add(key, value, low, high, scale, fixed=False):
        init[key] = value
        if not fixed:
            free[key] = len(lo)
            lo.append(low)
            hi.append(high)
            scales.append(scale)
    add('s', locked[0] if locked else np.median([t.initial['s'] for t in items]),
        .94,1.06,.005,bool(locked))
    probes = {t.record['probe'] for t in items}
    for i,t in enumerate(items):
        for k in ('sigma','qdamp'):
            _,low,high,_ = U.PARAMETERS[k]
            add((k,i), t.initial[k]**2, low**2, high**2, .01 if k=='sigma' else .001,
                k in t.fixed)
        if mode == 'paired' and i:
            continue
        for name in ('Mn','Mg'):
            ok = t.shells[name] and (name==local or
                (local=='Mn' and mode=='paired' and {'xray','neutron'}<=probes))
            add((name,i),0.,-.1,.1,.025,not ok)
    def parameters(x):
        values = {**init, **{k:float(x[j]) for k,j in free.items()}}
        return [(values['s'],values['sigma',i],values['qdamp',i],
                 values['Mn',j],values['Mg',j]) for i in range(len(items))
                for j in [0 if mode=='paired' else i]]
    blocks=[];links=[]
    for i,t in enumerate(items):
        j=0 if mode=='paired' else i
        keys=['s',('sigma',i),('qdamp',i),('Mn',j),('Mg',j)]
        links.append([(k,free[key]) for k,key in enumerate(keys) if key in free])
        widths=np.array([scales[free[key]] if key in free else 0. for key in keys])
        block=ATG.Tangent(t.H,t.y[t.sub],t.weights,t.forward,widths,
                         t.initial['scale'] if 'scale' in t.fixed else None)
        block.factor=t.factor
        blocks.append(block)
    def residual(x):
        return np.concatenate([b.value(np.asarray(p)) for b,p in zip(blocks,parameters(x))])
    def jac(x,exact):
        parts=[]
        for b,p,mapping in zip(blocks,parameters(x),links):
            local_J=b.jac(np.asarray(p),exact)
            J=np.zeros((len(b.y),len(x)))
            for src,dst in mapping:J[:,dst]=local_J[:,src]
            parts.append(J)
        return np.vstack(parts)
    start = [init[k] for k in free]
    if seed:
        for i,p in enumerate(seed):
            for k,value in zip(('s',('sigma',i),('qdamp',i)),p):
                if k in free:
                    start[free[k]]=value
    success = True
    if free:
        for exact in (False,True):
            fit=least_squares(residual,start,jac=lambda x:jac(x,exact),bounds=(lo,hi),
                              x_scale=scales,max_nfev=120 if exact else 9,
                              ftol=1.e-9,xtol=1.e-9,gtol=1.e-9)
            start,success=fit.x,bool(fit.success)
    params=parameters(start)
    for t,b in zip(items,blocks):t.steps[local or 'base']=ATG.summarize(b.trace)
    curves=[t.curve(p,b) for t,p,b in zip(items,params,blocks)]
    return params,curves,success


def _mad(x):
    return 1.4826*np.median(abs(x-np.median(x)))


def _components(Y):
    """Median + alternating rank-one projection/soft threshold, remainder exact."""
    common = np.median(Y,axis=0)
    centered = Y-common
    threshold = max(3*_mad(centered), 1.e-10)
    sparse = np.zeros_like(centered)
    low = sparse.copy()
    for _ in range(80):
        if len(Y)>=3:
            u,s,v = np.linalg.svd(centered-sparse,full_matrices=False)
            low = (u[:,:1]*s[0])@v[:1]
        other = centered-low
        new = np.sign(other)*np.maximum(abs(other)-threshold,0.)
        change = np.linalg.norm(new-sparse)
        sparse = new
        if change <= 1.e-7*max(np.linalg.norm(centered),1.e-12):
            break
    return common,low,sparse,centered-low-sparse


def _hotspots(r, error, qmax):
    dr = max(float(np.median(np.diff(r))),np.ptp(r)/20000)
    grid = np.linspace(r[0],r[-1],int(round(np.ptp(r)/dr))+1)
    half = max(1,int(round(np.pi/(dr*qmax))))
    if len(grid)<2*half+3:
        return []
    energy = uniform_filter1d(np.interp(grid,r,error)**2,2*half+1)
    rms = np.sqrt(np.maximum(energy,0.))
    z = (rms-np.median(rms))/max(_mad(rms),1.e-10)
    results = []
    for j in np.argsort(-z):
        if z[j]<3 or len(results)>=3:
            break
        if j<half or j+half>=len(grid) or any(grid[j-half]<=a['end'] and
                 grid[j+half]>=a['start'] for a in results):
            continue
        results.append(dict(start=float(grid[j-half]),end=float(grid[j+half]),
                            center=float(grid[j]),score=float(z[j])))
    return results


def _page(title, x, curves, summary, ylabel='G(r)'):
    return dict(title=title,x=x.tolist(),xlabel='r (Å)',ylabel=ylabel,
                curves={k:v.tolist() for k,v in curves.items()},summary=summary)


def _diagnostics(items, errors):
    groups = {}
    for i,t in enumerate(items):
        d = t.record
        signature = (d['probe'],d['window'],round(d['qmin'],6),round(d['qmax'],6))
        groups.setdefault(signature,[]).append(i)
    tables,pages = [],[]
    for key,idx in groups.items():
        if len(idx)<2:
            continue
        start = max(items[i].r[0] for i in idx)
        end = min(items[i].r[-1] for i in idx)
        step = max(np.median(np.diff(items[i].r)) for i in idx)
        if end-start<10*step:
            continue
        r = np.linspace(start,end,min(10000,int((end-start)/step)+1))
        Y = np.array([np.interp(r,items[i].r,errors[i]) for i in idx])
        c,L,S,N = _components(Y)
        num = [i+1 for i in idx]
        def rms(a):
            return float(np.sqrt(np.mean(a*a)))
        common_hotspots = _hotspots(r,c,key[-1])
        tables.append(dict(probe=key[0],window=key[1],qmin=key[2],qmax=key[3],indices=num,
            common_rms=rms(c),low_rank_rms=rms(L),sparse_rms=rms(S),remainder_rms=rms(N),
            common_hotspots=common_hotspots))
        for j,i in enumerate(idx):
            title = f'残差分解 · {i+1}'
            note = (f'第 {i+1} 组与 {len(idx)-1} 条同探针同窗谱比较，按各自观测 RMS 归一化。'
                    '共同项可能来自模型偏差或仪器。稀疏项只提示异常，余项仍可能含有结构信号。')
            if len(idx)==2:
                note += '两谱仅比较中位数与偏离，低秩项置零。'
            pages.append(_page(title,r,{'Residual':Y[j],'Common':c,'Low rank':L[j],
                'Sparse':S[j],'Remainder':N[j]},note,'Residual / RMS'))
    return tables,pages


def analyze(records,mode,progress):
    if mode not in ('series','paired') or len(records)<2:
        raise ValueError('请为同系列或同样品多探针联合精修选择至少两组数据。')
    probes = {d['probe'] for d in records}
    if mode=='series' and len(probes)>1:
        raise ValueError('同系列要求使用同一探针。相同样品的多种探针请选多探针模式。')
    if mode=='paired' and len(probes)<2:
        raise ValueError('同样品多探针模式需要至少两种探针。')
    progress(0,'核对晶胞、占位和探针')
    items = []
    with TemporaryDirectory() as tmp:
        for i,d in enumerate(records):
            t = _Profile(d,Path(tmp)/f'cell{i}.cif')
            if items and _signature(t.model,mode)!=_signature(items[0].model,mode):
                raise ValueError('请核对 CIF。系列要求晶角、分数坐标及占位相同，多探针还要求晶轴长度相同。')
            items.append(t)
            progress(int(25*len(items)/len(records)),f'已建立第 {i+1} 组散射模型')
    cells=np.array([t.model.cell[:3] for t in items])
    if (np.ptp(cells,axis=0)>.02*np.min(cells,axis=0)).any():
        raise ValueError('系列中晶轴长度差异超过 2%，请检查是否属于同一骨架。')
    progress(30,'共享晶格精修对照模型')
    base,basecalc,ok = _solve(items,mode,None)
    control = mode=='series' and all(t.shells['Mg'] and t.shells['Mn'] for t in items)
    if control:
        progress(42,'检查仅允许 Mg–O 位移的竞争模型')
        alt,altcalc,alt_ok = _solve(items,mode,'Mg',base)
        ok = ok and alt_ok
    progress(55,'精修局部距离与各组峰形')
    params,curves,success = _solve(items,mode,'Mn',base)
    progress(85,'检查残差集中区和触边参数')
    info = dict(mode=mode,shared_s=float(params[0][0]),converged=success and ok,samples=[])
    pages,errors = [],[]
    for i,(t,p,calc,ref) in enumerate(zip(items,params,curves,basecalc)):
        s,variance,damping,mn,mg = p
        d=t.record
        y=t.y
        def rw(f):
            return float(100*np.linalg.norm(y-f)/np.linalg.norm(y))
        err = (y-calc)/np.sqrt(np.mean(y*y))
        errors.append(err)
        dual = mode=='paired' and {'xray','neutron'}<=probes
        bound=[]
        for k,x,a,b in [('s',s,.94,1.06),('sigma',np.sqrt(variance),.015,.38),
                        ('qdamp',np.sqrt(damping),0.,.18),('Mn-O',mn,-.1,.1),('Mg-O',mg,-.1,.1)]:
            if k not in t.fixed and min(x-a,b-x)<.0001*(b-a):
                bound.append(k)
        summary = dict(atg_solver=t.steps,title=d['title'],probe=d['probe'],relative=bool(d['relative']),
            rw_before=rw(t.previous),rw_base=rw(ref),rw=rw(calc),
            s=float(s),axes_A=(s*t.model.cell[:3]).tolist(),sigma=float(np.sqrt(variance)),qdamp=float(np.sqrt(damping)),
            scale=float(t.scale),mn_shift_A=mn if t.shells['Mn'] else None,
            mg_shift_A=mg if dual and t.shells['Mg'] else None,at_bounds=bound,
            rw_mg_control=rw(altcalc[i]) if control else None,
            mg_control_shift_A=alt[i][4] if control else None,
            mg_control_at_bound=bool(control and abs(alt[i][4])>=.09998),
            hotspots=_hotspots(t.r,err,d['qmax']))
        info['samples'].append(summary)
        note = (f"{d['title']}  共享晶格比例 {s:.6f}。Rw 独立 {summary['rw_before']:.2f}%、"
                f"共享对照 {summary['rw_base']:.2f}%、联合 {summary['rw']:.2f}%。")
        for key,label in [('mn_shift_A','Mn–O'),('mg_shift_A','Mg–O')]:
            if summary[key] is not None:
                note += f"{label} 条件位移 {summary[key]:+.4f} Å。"
        if control:
            note += f"仅 Mg–O 对照 Rw {summary['rw_mg_control']:.2f}%"
            note += '，位移触边。' if summary['mg_control_at_bound'] else '。'
        if bound:
            note += '触边 '+', '.join(bound)+'。'
        if not info['converged']:
            note += '有拟合未收敛。'
        if summary['hotspots']:
            note += '最强残差区中心 %.2f Å。'%summary['hotspots'][0]['center']
        note += '全段同点计算，局部位移不证明分峰。'
        fit_curves={'Observed':y,'Shared baseline':ref,'Joint':calc,'Residual':y-calc}
        if control:
            fit_curves['Mg control']=altcalc[i]
        pages.append(_page(f'联合精修 · {i+1}',t.r,fit_curves,note,
            'G*(r)' if d['relative'] else 'G(r)'))
    progress(93,'在可比的残差上提取共同、低秩和稀疏项')
    info['decomposition'],diagnostics = _diagnostics(items,errors)
    progress(100,'联合精修完成')
    return dict(metrics=info,pages=pages+diagnostics)
