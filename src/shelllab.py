"""Finite-Q first-shell identifiability. No extrapolated high-Q observations."""
from pathlib import Path
import csv, json
import numpy as np
from scipy.optimize import nnls,least_squares
from scipy.signal import find_peaks
from scipy.linalg import svd
from numpy.linalg import norm

GAPS=np.unique(np.round(np.r_[np.arange(0,.401,.02),.0067,.05,.15,.25,.35],5))
TEST_GAPS=np.array([0.,.0067,.05,.10,.16,.20,.24,.30,.36,.40])
GRID=np.linspace(1.68,2.28,121)
EPS=1e-24

def _save(folder,name,rows):
    with (folder/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

def _page(title,summary,x,curves,xlabel='r (Å)',ylabel='G(r) (a.u.)'):
    return dict(title=title,summary=summary,x=np.asarray(x).tolist(),
                curves={k:np.asarray(v).tolist() for k,v in curves.items()},xlabel=xlabel,ylabel=ylabel)

def _trap(r,q):
    h=2/np.pi*np.mean(np.diff(q))*np.sin(np.outer(r,q))
    h[:,[0,-1]]*=.5
    return h

def _raw(q,w,center,width,gap):
    """Equal populations. Retain 1/R in the reduced Debye pair contribution."""
    c,s,d=[np.atleast_1d(v) for v in (center,width,gap)]
    a,b=c-d/2,c+d/2
    return .5*w[:,None]*np.exp(-.5*np.outer(q*q,s*s))*(np.sin(np.outer(q,a))/a+np.sin(np.outer(q,b))/b)

def _atlas():
    rows=[]
    for gap in GAPS:
        c=np.arange(1.68,2.281,.01)
        c=c[(c>=1.68+gap/2-1e-8)&(c<=2.28-gap/2+1e-8)]
        c,s=np.meshgrid(c,np.arange(.04,.241,.01))
        rows.append(np.stack([c.ravel(),s.ravel(),np.full(c.size,gap)],axis=1))
    return np.vstack(rows)

PARAMS=_atlas()
NSINGLE=np.count_nonzero(PARAMS[:,2]==0)
def _edge(p):
    c,s,d=p
    return bool(s<.04001 or s>.23999 or c-d/2<=1.686 or c+d/2>=2.274 or d>=.3999)

class Operator:
    """Project the background out of both the signal and finite-Q model."""
    def L(self,x):
        return x-self.P@(self.P.T@x)

    @classmethod
    def gr(cls,r,y,qmin,qmax,degree,window='rectangle'):
        self=cls()
        self.r=r;self.G=y[:,None]
        self.dx=np.sqrt(np.gradient(r)/np.mean(np.diff(r)))[:,None]
        self.P=np.linalg.qr(self.dx*np.polynomial.legendre.legvander((r-2.)/.7,degree))[0]
        self.Y=self.L(self.dx*self.G)
        self.q=self.qs=np.linspace(qmin,qmax,max(161,int(qmax*8+1)))
        self.w=self.ws=np.ones_like(self.q)
        from qwindows import weights
        self.H=_trap(r,self.q)*weights(self.q,window,qmax)
        U,s,V=svd(self.L(self.dx*self.H),full_matrices=False,check_finite=False)
        ok=s>1.e-11*s[0]
        self.B=U[:,ok];self.M=(s[ok,None]*V[ok])
        self.build()
        return self

    def wave(self,c,s,d):
        return self.M@_raw(self.qs,self.ws,c,s,d)
    def build(self):
        self.atlas=np.hstack([self.wave(*batch.T) for batch in np.array_split(PARAMS,8)])
        self.length=norm(self.atlas,axis=0)
        self.atlas/=np.maximum(self.length,EPS)
        self.Z=self.B.T@self.Y
    def search(self,Z):
        # Independent amplitude per trace, signed for arbitrary user PDFs.
        res=[]
        for n in range(0,Z.shape[1],64):
            score=self.atlas.T@Z[:,n:n+64]
            np.abs(score,out=score)
            ii=np.arange(score.shape[1])
            u=score[:NSINGLE].argmax(axis=0)
            v=score[NSINGLE:].argmax(axis=0)+NSINGLE
            a,b=score[u,ii],score[v,ii]
            gain=100*(b**2-a**2)/np.maximum(b**2,EPS)
            gain[b<1.e-12]=0.
            res.append((u,v,gain))
        return [np.concatenate(g) for g in zip(*res)]
    def score(self,j,idx):
        a=self.Z[:,j]@self.atlas[:,idx]
        err=np.sqrt(max(0.,1.-(a/max(norm(self.Y[:,j]),EPS))**2))
        return float(a/self.length[idx]),float(err)
    def fit_curve(self,j,idx):
        a,_=self.score(j,idx)
        signal=a*_raw(self.q,self.w,*PARAMS[idx])
        signal=self.H@signal
        return (self.G[:,j:j+1]-self.L(self.dx*(self.G[:,j:j+1]-signal))/self.dx).ravel()
    def deconv(self,j,sigma,alpha):
        A=self.wave(GRID,sigma,0.)
        D=np.diff(np.eye(len(GRID)),n=2,axis=0)
        weight=alpha*np.median(norm(A,axis=0))*np.sqrt(len(GRID))
        sign=1 if self.score(j,self.search(self.Z[:,j:j+1])[0][0])[0]>=0 else -1
        # Nonnegative Tikhonov using a curvature penalty and a weak ridge for uniqueness.
        mat=np.vstack([A,weight*D,weight*.01*np.eye(len(GRID))])
        b=np.r_[sign*self.Z[:,j],np.zeros(mat.shape[0]-A.shape[0])]
        x=nnls(mat,b,maxiter=10*len(GRID))[0]
        peaks=find_peaks(x,prominence=.05*max(x),height=.1*max(x))[0] if x.max()>0 else []
        edge=x[0]+x[-1] if x.size else 0
        return x,GRID[peaks],int(edge>.1*x.max())

def _single(r,y):
    r,y=np.asarray(r,dtype=float),np.asarray(y,dtype=float)
    if r.ndim!=1 or y.shape!=r.shape or len(r)<16 or not np.isfinite(r+y).all() or not np.all(np.diff(r)>0):
        raise ValueError('请输入半径严格递增、无缺失值的一维 G(r)。')
    if r[0]>1.50+1e-7 or r[-1]<2.50-1e-7:
        raise ValueError('第一壳检验至少需要覆盖 1.50–2.50 Å，请使用完整的约化 G(r)。')
    mask=(r>=1.35-1e-7)&(r<=2.70+1e-7)
    r,y=r[mask],y[mask]
    if len(r)>1 and np.max(np.diff(r))>.12:
        raise ValueError('第一壳区间内有大于 0.12 Å 的采样空缺，不能据此进行分峰检验。')
    if len(r)<16 or np.ptp(y)<1e-14:
        raise ValueError('第一壳区间至少需要 16 个有效采样点且信号不能恒定。')
    if len(r)>600:
        t=np.linspace(r[0],r[-1],600); y=np.interp(t,r,y);r=t
    return r,y

def _ctrl_noise(op,j,idx):
    # Avoid assigning a clear, high-Q doublet itself to the noise process.
    other=int(op.search(op.Z)[1][j])
    if op.score(j,other)[1] < .8*op.score(j,idx)[1]:idx=other
    amp=op.score(j,idx)[0]
    err=op.G[:,0]-op.fit_curve(j,idx)
    if abs(amp)<1e-13:amp=max(norm(op.Y[:,0])/max(op.length[idx],EPS),EPS)
    return op.r,err/amp,np.pi/op.q[-1]

def _sim(op,j,idx,seed,count,name,progress):
    """Split null calibration and independent repeats, with empirical contrast amplitudes."""
    rng=np.random.default_rng(seed)
    u,noise,size=_ctrl_noise(op,j,idx)
    T=op.L(op.B).T*op.dx.T*noise[None,:]
    def synth(d,calib=False):
        c=rng.uniform(1.94,2.02,count)
        width=rng.uniform(.045,.235,count) if not d else np.full(count,.08)
        Z=op.wave(c,width,d)
        # Random origin and sign per block. This is a stress test, not a sampling distribution.
        for l in range(0,count,96):
            k=min(count-l,96)
            b=np.floor((u-u.min())[:,None]/size+rng.random(k)).astype(int)
            signs=rng.choice([-1.,1.],size=(b.max()+1,k))
            Z[:,l:l+k]+=T@signs[b,np.arange(k)]
        a,b,gain=op.search(Z)
        if calib:return max(float(np.quantile(gain,.95)),1e-9)
        cen,s,fit=PARAMS[b].T
        selected=gain>threshold
        if d:
            # Both component centers should be recovered, not just a lower RMS.
            tolerance=min(.025,.25*d)
            passed=selected&(np.abs(cen-c)+.5*abs(fit-d)<=tolerance+1e-10)
        else:passed=~selected
        n=int(np.sum(passed));f=float(n/count)
        z=1.96;den=1+z*z/count
        mid=(f+z*z/(2*count))/den
        rad=z*np.sqrt(f*(1-f)/count+z*z/(4*count*count))/den
        return dict(sample=name,gap_A=float(d),sigma_A=.08 if d else 'uniform_0.045_to_0.235',
                    trials=count,threshold_pct=threshold,declared_double=int(selected.sum()),
                    recovered=n,recovery_pct=100*f,mc_low_pct=max(0.,100*(mid-rad)),mc_high_pct=min(100.,100*(mid+rad)),
                    false_double_pct=float(100*selected.mean()) if not d else '',
                    median_selected_gap_A=float(np.median(fit[selected])) if selected.any() else '',
                    perturbation_norm=float(norm(noise)),block_length=size)
    threshold=synth(0.,True)
    results=[]
    for k,d in enumerate(TEST_GAPS):
        results.append(synth(d))
        progress((k+1)/len(TEST_GAPS))
    return results

def _alias(op):
    """How much of a perfect doublet survives free singlet width, center and scale?"""
    rows=[]
    for d in TEST_GAPS:
        truth=_raw(op.q,op.w,1.98,.08,d).ravel()
        def err(v):
            f=_raw(op.q,op.w,*v,0.).ravel()
            return (f*(f@truth/(f@f))-truth)/norm(truth)
        fit=least_squares(err,[1.98,np.hypot(.08,d/2)],bounds=([1.68,.04],[2.28,.24]),
                          ftol=1e-13,xtol=1e-13,gtol=1e-13)
        rows.append(dict(gap_A=float(d),component_sigma_A=.08,single_center_A=float(fit.x[0]),
                         single_sigma_A=float(fit.x[1]),isolated_Q_mismatch_pct=float(norm(fit.fun)*100)))
    return rows

def _continuous(op,names):
    """Independent continuous center and width check at fixed, prespecified separations."""
    rows=[]
    for j,name in enumerate(names):
        z=op.Z[:,j]
        def scale(f,t):
            return f@t/(f@f)
        for d in TEST_GAPS:
            ids=np.flatnonzero(PARAMS[:,2]==d)
            proj=op.atlas[:,ids].T@z
            p=PARAMS[ids[np.argmax(abs(proj))],:2]
            def obj(t):
                f=op.wave(t[0],t[1],d).ravel()
                return (f*scale(f,z)-z)/max(norm(z),EPS)
            bounds=([1.68+d/2,.04],[2.28-d/2,.24])
            guess=[np.clip(p,*bounds),[1.98,.08]]
            result=min([least_squares(obj,h,bounds=bounds,max_nfev=100,
                       ftol=1.e-11,xtol=1.e-11,gtol=1.e-11) for h in guess],key=lambda t:t.cost)
            c,s=result.x
            f=op.wave(c,s,d).ravel()
            train=np.sqrt(max(0.,1-(scale(f,z)*norm(f)/max(norm(op.Y[:,j]),EPS))**2))
            if d==0:train0=train
            bound=min(c-d/2-1.68,2.28-c-d/2,s-.04,.24-s)<1.e-5
            rows.append(dict(source=name,
                             gap_A=float(d),center_A=float(c),sigma_A=float(s),amplitude=float(scale(f,z)),
                             bound_hit=int(bound),converged=int(result.success),train_err=train,
                             train_improvement_pp=100*(train0-train)))
    return rows

def _metrics(op,names,label):
    first,second,gain=op.search(op.Z)
    rows=[]
    for j,name in enumerate(names):
        a,b=int(first[j]),int(second[j])
        c,s,d=PARAMS[b]
        amp1,v1=op.score(j,a)
        amp2,v2=op.score(j,b)
        rows.append(dict(condition=label,source=name,
                         single_center_A=PARAMS[a,0],single_sigma_A=PARAMS[a,1],single_amp=amp1,
                         double_center_A=c,double_sigma_A=s,double_gap_A=d,double_amp=amp2,
                         first_A=c-d/2,second_A=c+d/2,
                         gain_pct=float(gain[j]),bound_hit=int(_edge(PARAMS[b])),two_modes=int(d>2*s+1e-8),
                         train_single_err=v1,train_double_err=v2))
    return first,second,rows

def _decide(name,rows,controls):
    # Single-trace screening still requires independent replication.
    base=rows[0]
    gap=base['double_gap_A']
    cen=base['double_center_A']
    th=controls[0]['threshold_pct']
    def qualifies(r):
        return (r['gain_pct']>th and not r['bound_hit'] and r['two_modes'] and
                abs(r['double_gap_A']-gap)<=.03 and abs(r['double_center_A']-cen)<=.03)
    nearby=min(controls[1:],key=lambda a:abs(a['gap_A']-gap))
    reasons=[]
    if base['gain_pct']<=th:reasons.append('改进未超过单峰对照阈值')
    if base['bound_hit']:reasons.append('候选参数触界')
    if not base['two_modes']:reasons.append('组分重叠，未形成双极大值')
    stable=sum(map(qualifies,rows))
    if not qualifies(base) or stable<.8*len(rows):reasons.append('未通过稳定性检验')
    if nearby['recovery_pct']<80:reasons.append('相邻测试间距的回收率不足')
    if controls[0]['false_double_pct']>10:reasons.append('单峰误判率偏高')
    return dict(sample=name,passed=not bool(reasons),reason='、'.join(reasons),
                controls_gap_A=nearby['gap_A'],controls_recovery_pct=nearby['recovery_pct'],
                threshold_pct=th,threshold_exceeded=int(base['gain_pct']>th),
                stable_count=stable,conditions=len(rows),false_double_pct=controls[0]['false_double_pct'])

def run(r,y,qmin,qmax,seed,iterations,outdir,progress,window='rectangle'):
    """Screen one signed reduced G(r) trace for a first-shell doublet."""
    qmin,qmax=float(qmin),float(qmax)
    if not 0<=qmin<qmax<=60 or qmax-qmin<2.5:
        raise ValueError('请核对 Q 区间，需覆盖至少 2.5 Å⁻¹，且 Q 上限不超过 60 Å⁻¹。')
    if not 20<=int(iterations)<=2000:raise ValueError('单个间距的模拟次数应为 20 至 2000。')
    folder=Path(outdir);folder.mkdir(exist_ok=True,parents=True)
    progress(1,'准备第一壳信号和有限 Q 前向模型')
    r,y=_single(r,y)
    names=['Imported']
    cases=(1,0,2)
    allrows=[];pages=[];deconv=[];main=None
    for n,order in enumerate(cases):
        label=f'local_P{order}'
        progress(3+int(30*n/len(cases)),'单峰与双峰比较    '+label)
        op=Operator.gr(r,y,qmin,qmax,order,window)
        a,b,rows=_metrics(op,names,label)
        allrows.extend(rows)
        if not n:main=op;first=a;second=b
    op=main
    _save(folder,'shell_models',allrows)
    alias=_alias(op);_save(folder,'shell_alias',alias)
    progress(33,'连续优化峰心与峰宽，检验离散候选的敏感性')
    continuous=_continuous(op,names)
    _save(folder,'shell_continuous',continuous)
    progress(35,'求解非负曲率正则反卷积')
    profiles=[];distributions=[]
    for j,label in enumerate(names):
        variants={};t=allrows[j]
        for sigma in (.06,.08,.12):
            for reg in (.01,.1,1.):
                x,peaks,edge=op.deconv(j,sigma,reg)
                deconv.append(dict(source=label,sigma_A=sigma,alpha=reg,max_weight=x.max(),
                                   peaks=len(peaks),positions_A=' '.join(f'{p:.3f}' for p in peaks),edge_loading=edge))
                if sigma==.08:variants[f'alpha {reg:g}']=x/.005
                for d,v in zip(GRID,x):distributions.append(dict(source=label,sigma_A=sigma,alpha=reg,r_A=d,mass=v))
        fit1=op.fit_curve(j,first[j]);fit2=op.fit_curve(j,second[j])
        for radius,obs,s1,s2 in zip(op.r,op.G[:,j],fit1,fit2):
            profiles.append(dict(source=label,r_A=radius,observed=obs,singlet=s1,doublet=s2))
        det=f"双组分候选间距 {t['double_gap_A']:.4f} Å，解释能量增益 {t['gain_pct']:.5g}%。"
        det+='触及搜索边界。' if t['bound_hit'] else ''
        det+='\n双组分按等数目、等宽度建模，候选间距不代表实测分裂。'
        pages.append(_page(label+' 第一壳拟合',det,op.r,{'Observed':op.G[:,j],'Single':fit1,'Double':fit2}))
        pages.append(_page(label+' 正则反卷积','固定分量 σ = 0.08 Å。不同曲线对应三档曲率惩罚。边缘堆积和随惩罚移动的肩峰均不能作为分峰证据。',GRID,variants,ylabel='Mass density (a.u.)'))
    _save(folder,'shell_profiles',profiles)
    _save(folder,'shell_deconvolution',deconv)
    _save(folder,'shell_density',distributions)
    def push(frac):
        progress(int(38+58*frac),'单峰对照与分裂注入回收')
    tests=_sim(op,0,first[0],int(seed),int(iterations),names[0],push)
    _save(folder,'shell_controls',tests)
    decision=_decide(names[0],allrows,tests)
    result='出现可复核的双峰候选，需独立曝光复核' if decision['passed'] else '未通过分峰检验'
    summary=f"导入单谱    {result}\n"
    summary+=f"稳定通过 {decision['stable_count']}/{decision['conditions']}，单峰超阈率 {decision['false_double_pct']:.1f}%。\n"
    summary+=f"注入 0.16 / 0.20 Å，回收率 {tests[4]['recovery_pct']:.1f}% / {tests[5]['recovery_pct']:.1f}%。"
    if decision['reason']:summary+='\n'+decision['reason']+'。'
    pages.append(_page('注入回收',summary,TEST_GAPS[1:],{'Recovered (%)':[a['recovery_pct'] for a in tests[1:]],
             'Double selected (%)':[100*a['declared_double']/iterations for a in tests[1:]]},'Injected separation (Å)','Rate (%)'))
    meta=dict(qmin=qmin,qmax=qmax,q_first=float(op.q[0]),q_last=float(op.q[-1]),seed=int(seed),
              repetitions=int(iterations),background_orders=cases,decisions=[decision])
    (folder/'shell_decision.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    summary+='\n\n单谱仅检验 1.68–2.28 Å 区间的候选原子对，未指定元素。'
    summary+=f"π/Qmax ≈ {np.pi/op.q[-1]:.3f} Å。\n回收率仅适用于当前扰动模型。"
    lead=pages.pop(0)
    lead['title']='第一壳分峰检验'
    lead['summary']=summary
    lead['pages']=pages
    progress(100,'第一壳判别和注入对照计算完成')
    return lead
