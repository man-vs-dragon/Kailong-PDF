"""Experimental periodic displacement models for kailong.

The reciprocal-space forward model uses fixed-cell, coherent, average-site
scattering. Tangents and cotangents propagate through a small NumPy AD tape.
The generative branch uses an analytic VE prior and approximate data guidance.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv, json, math
from itertools import product
import numpy as np
from scipy.sparse.linalg import LinearOperator, cg
import userfit

TITLES={'fisher':'超胞位移精修','rmc':'逆蒙特卡洛超胞搜索','diffusion':'条件扩散候选结构'}
SIGMA_U=.055   # Å, prior SD per Cartesian component
SIGMA_Y=.105   # working relative RMS noise, not an instrumental uncertainty
MAX_SHIFT=.24  # Å, trust bound about average positions

def center(a):
    return a-a.mean(axis=0)

def square_norm(a):
    return float(np.sum(a*a))

class Tape:
    """Forward and reverse AD for a directed graph of differentiable primitives.

    Each primitive registers partial push/pull maps on its edges, at the current
    primal. Neither the full PDF Jacobian nor the Fisher matrix is materialized.
    """
    def __init__(self,x):
        self.ops=[()]
        self.v=[x]
    def apply(self,primal,*edges):
        self.ops.append(edges)
        self.v.append(primal)
        return len(self.v)-1
    def linear(self,i,f,adj):
        return self.apply(f(self.v[i]),(i,f,adj))
    def elementwise(self,i,f,df):
        a=self.v[i];b=f(a);d=df(a,b)
        def multiply(v):
            return v*d
        return self.apply(b,(i,multiply,multiply))
    def add(self,i,j):
        def ident(z):return z
        return self.apply(self.v[i]+self.v[j],(i,ident,ident),(j,ident,ident))
    def jvp(self,direction):
        u=[direction]
        for edges in self.ops[1:]:
            total=None
            for i,f,_ in edges:
                value=f(u[i])
                total=value if total is None else total+value
            u.append(total)
        return u[-1]
    def vjp(self,w):
        u=[None]*len(self.ops)
        u[-1]=w
        for j in range(len(u)-1,0,-1):
            if u[j] is None:continue
            for i,_,adj in self.ops[j]:
                value=adj(u[j])
                u[i]=value if u[i] is None else u[i]+value
            u[j]=None
        return u[0]

def sites_from_cif(txt,probe):
    with TemporaryDirectory(prefix='kailong_atoms_') as tmp:
        f=Path(tmp)/'model.cif'
        f.write_text(txt.lstrip('\ufeff').replace('\r\n','\n'),encoding='utf-8')
        crystal=userfit._crystal(f,probe=probe)
    cell,matrix,_,_,sites,ff=crystal
    xyz=[];occ=[]
    for pos,el,w in sites:
        for i,other in enumerate(xyz):
            if np.max(abs((pos-other+.5)%1-.5))<2.e-5:
                occ[i][el]=occ[i].get(el,0.)+w
                break
        else:
            xyz.append(pos);occ.append({el:w})
    return np.array(cell),np.array(matrix),np.array(xyz),occ,ff

def expand(crystal,qhigh):
    cell,M,xyz,occ,ff=crystal
    n=len(xyz)
    if n>128:raise ValueError('超胞研究模式支持原胞最多 128 个独立位置。')
    mult=np.ones(3,dtype=int)
    # Estimate the memory of a Friedel-reduced sphere before forming site phases.
    vol=np.linalg.det(M)
    def fits(rep):
        copies=int(np.prod(rep))
        nr=vol*copies*(qhigh+.15)**3/(12*np.pi**2)
        return nr*n*copies<=1_450_000 and n*copies<=48 and nr<=75000
    for _ in range(3):
        axis=np.argmin(np.where(mult<2,cell[:3]*mult,np.inf))
        trial=mult.copy();trial[axis]*=2
        if not fits(trial):break
        mult=trial
    copies=int(np.prod(mult))
    if copies*n<2:raise ValueError('位点太少，无法优化相对位移。请降低 Q 上限或提供更小晶胞。')
    M=M@np.diag(mult)
    cell=cell.copy();cell[:3]*=mult
    xyz=np.concatenate([(xyz+shift)/mult for shift in product(*(range(i) for i in mult))])
    # A common displacement for coincident mixed occupancies prevents self-pairs.
    return cell,M,xyz,occ*copies,ff,mult

def factors(q,ff,occ,probe):
    names=sorted(set().union(*occ))
    a=np.array([[site.get(key,0.) for site in occ] for key in names])
    tab=[]
    for el in names:
        if probe=='neutron':
            tab.append(np.full(len(q),ff[el]))
        elif probe=='electron':
            v=ff[el]
            tab.append(np.exp(-np.outer((q/(4*np.pi))**2,v['fb']))@v['fa'])
        else:tab.append(userfit.EL.ScatFac(ff[el],(q/(4*np.pi))**2))
    v=np.stack(tab,axis=1)@a
    N=a.sum()
    mean=v.sum(axis=1)/N
    if np.any(np.abs(mean)<1.e-6):raise ValueError('平均相干散射因子接近零，无法作标准 PDF 归一化。')
    return v/mean[:,None],N

def sphere(M,qlo,qhi,n):
    # h is a row vector, Q = 2*pi*h*inv(M), r_cart = M*r_frac.
    ext=np.ceil(qhi*np.linalg.norm(M,axis=0)/(2*np.pi)).astype(int)
    if math.prod((2*ext+1).tolist())>2_400_000:
        raise ValueError('当前晶胞及 Q 上限需要过大的反射表。请降低 Q 上限。')
    h=np.indices(ext*2+1,dtype=np.int32).reshape(3,-1).T-ext
    h=h[(h[:,0]>0)|((h[:,0]==0)&((h[:,1]>0)|((h[:,1]==0)&(h[:,2]>0))))]
    K=h@(2*np.pi*np.linalg.inv(M))
    q=np.linalg.norm(K,axis=1)
    mask=(q>qlo)&(q<qhi)
    K=K[mask];q=q[mask]
    if len(q)<3:raise ValueError('Q 范围内的衍射反射过少，无法精修超胞。')
    if len(q)*n>2_000_000 or len(q)>85000:
        raise ValueError('超胞反射总量过大，请使用较小的 CIF 晶胞或降低 Q 上限。')
    groups,idx=np.unique(np.round(q,8),return_inverse=True)
    return K,groups,idx.ravel()

def sine_matrix(r,q,order):
    H=(2./np.pi)*np.sin(np.outer(r,q))*(q[1]-q[0])
    H[:,[0,-1]]*=.5
    if order is not None:
        P=np.linalg.qr(q[:,None]*np.polynomial.chebyshev.chebvander(np.linspace(-1,1,len(q)),order))[0]
        H-=(H@P)@P.T
    return H

class Supercell:
    def __init__(self,r,y,crystal,qlo,qhi,probe,order=None,window='rectangle'):
        self.cell,M,frac,self.occ,ff,self.rep=expand(crystal,qhi)
        self.M=M;self.xyz=frac@M.T;self.n=n=len(frac)
        self.r=r;self.target=y
        spacing=np.gradient(r)
        self.n_eff=float(min(len(y),max(1.,(r[-1]-r[0])*(qhi-qlo)/np.pi)))
        self.white=np.sqrt(spacing)/np.linalg.norm(y*np.sqrt(spacing))
        self.yw=self.white*y
        self.precision=self.n_eff/SIGMA_Y**2
        self.isotropic(r,qlo,qhi,ff,probe,order,window)
        self.initial=self.model(np.zeros_like(self.xyz))
        if self.residual(self.initial)[1]<=0:
            raise ValueError('CIF 模拟谱与实验谱无法匹配正强度，请检查结构、Q 范围与 G(r) 类型。')
    def isotropic(self,r,qlo,qhi,ff,probe,order,window):
        n=self.n;M=self.M
        qwidth=.024 if order is None else .009
        self.K,g,self.idx=sphere(M,qlo-6*qwidth,qhi+6*qwidth,n)
        ng=self.ng=len(g)
        if ng*len(r)>8_000_000:raise ValueError('反射表与 r 网格的乘积过大。建议减少 r 采样或使用更小晶胞。')
        fq,N=factors(g,ff,self.occ,probe)
        self.W=fq[self.idx]
        # Model Gaussian instrument broadening on Q and use the same finite
        # window/projection as the observation. Each Friedel pair is counted twice.
        count=max(160,int(np.ceil((qhi-qlo)*max(4/qwidth,6*r[-1]/np.pi)))+1)
        if count*ng>35_000_000:raise ValueError('此晶胞所需的 Q 反射网格过大，请缩小 Q 范围。')
        q=np.linspace(qlo,qhi,count)
        from qwindows import weights
        H=sine_matrix(r,q,order)*weights(q,window,qhi)
        qff,_=factors(q,ff,self.occ,probe)
        self_term=q*np.sum(qff*qff,axis=1)/N
        basis=np.empty((len(r),ng))
        for start in range(0,ng,256):
            ids=slice(start,start+256)
            scale=4*np.pi**2/(np.linalg.det(M)*N*g[ids])
            profile=np.exp(-.5*((q[:,None]-g[None,ids])/qwidth)**2)
            basis[:,ids]=H@(profile*(scale/(np.sqrt(2*np.pi)*qwidth)))
        self.qwidth=qwidth
        base=self.power(self.scattering(np.zeros_like(self.xyz)))
        best=np.inf
        for sigma in (.055,.075,.085,.100,.125,.155,.19,.24):
            envelope=np.exp(-.5*(g*sigma)**2)
            bg=H@(self_term*np.exp(-.5*(q*sigma)**2))
            a=basis@(base*envelope)-bg
            err=square_norm(self.residual(a)[0])
            if err<best:
                best=err;self.response=basis*envelope;self.bg=bg;self.sigma=sigma
    def scattering(self,x):
        phases=self.K@(self.xyz+center(x)).T
        return np.sum(self.W*np.exp(1j*phases),axis=1)
    def power(self,F):
        return np.bincount(self.idx,weights=F.real**2+F.imag**2,minlength=self.ng)
    def model(self,x):
        return self.response@self.power(self.scattering(x))-self.bg
    def residual(self,raw):
        u=self.white*raw
        scale=max(0.,float(u@self.yw)/max(1.e-24,float(u@u)))
        return scale*u-self.yw,scale
    def evaluate(self,raw,x):
        err,sc=self.residual(raw)
        return .5*(self.precision*square_norm(err)+square_norm(x)/SIGMA_U**2),sc
    def tape(self,x):
        # Compose independent local pushforward and pullback rules.
        t=Tape(x)
        pos=t.linear(0,center,center)
        mat=t.apply(self.xyz+t.v[pos],(pos,lambda d:d,lambda d:d))
        phase=t.linear(mat,lambda m:self.K@m.T,lambda v:v.T@self.K)
        real=t.elementwise(phase,np.cos,lambda a,b:-np.sin(a))
        imag=t.elementwise(phase,np.sin,lambda a,b:np.cos(a))
        def partial(i):
            f=t.linear(i,lambda m:np.sum(self.W*m,axis=1),lambda v:self.W*v[:,None])
            return t.elementwise(f,np.square,lambda a,b:2*a)
        intensity=t.add(partial(real),partial(imag))
        grouped=t.linear(intensity,lambda v:np.bincount(self.idx,weights=v,minlength=self.ng),lambda v:v[self.idx])
        gr=t.linear(grouped,lambda a:self.response@a,lambda b:self.response.T@b)
        raw=t.v[gr]-self.bg
        u=self.white*raw
        scale=max(0.,float(u@self.yw)/max(1.e-24,float(u@u)))
        # Derivative of the profiled nonnegative scale, with the zero branch clamped.
        dv=(self.yw-2*scale*u)/max(1.e-24,float(u@u)) if scale>0 else np.zeros_like(u)
        whiten=t.apply(u,(gr,lambda d:self.white*d,lambda d:self.white*d))
        t.apply(scale*u-self.yw,(whiten,lambda d:scale*d+u*(dv@d),lambda d:scale*d+dv*(u@d)))
        return t
    def save_cif(self,x,path):
        out=['data_kailong_candidate','# Conditional displacement candidate; symmetry explicitly expanded.','_symmetry_space_group_name_H-M \'P 1\'']
        for name,v in zip(['length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma'],self.cell):
            out.append(f'_cell_{name} {v:.10f}')
        out.extend(['loop_','_atom_site_label','_atom_site_type_symbol','_atom_site_fract_x','_atom_site_fract_y','_atom_site_fract_z','_atom_site_occupancy'])
        xyz=((self.xyz+center(x))@np.linalg.inv(self.M).T)%1
        for i,(r,mix) in enumerate(zip(xyz,self.occ),1):
            for name,w in mix.items():
                out.append(f'{name}{i} {name} '+' '.join(f'{v:.10f}' for v in r)+f' {w:.8g}')
        path.write_text('\n'.join(out)+'\n',encoding='utf-8')

def bounded(x,limit=MAX_SHIFT):
    x=center(x)
    return x*min(1.,limit/max(1.e-15,np.max(np.linalg.norm(x,axis=1))))

def fisher(model,rng,iters,report):
    # A weak seed breaks symmetry at exactly stationary high-symmetry positions.
    x=bounded(.012*rng.normal(size=model.xyz.shape))
    zero=np.zeros_like(x)
    baseline,_=model.evaluate(model.initial,zero)
    best=(baseline,zero)
    damping=1.
    history=[]
    state='达到步数上限'
    n=x.size
    prior=1./SIGMA_U**2
    for it in range(iters):
        report(it/iters,f'自动微分与共轭梯度  {it+1}/{iters}')
        tape=model.tape(x)
        e=tape.v[-1]
        orig=.5*(model.precision*square_norm(e)+prior*square_norm(x))
        grad=model.precision*tape.vjp(e)+prior*x
        if orig<best[0]:best=(orig,x.copy())
        if np.linalg.norm(grad)<1.e-6:
            state='梯度达到阈值';break
        accepted=False
        for trial in range(5):
            def mult(z):
                v=tape.jvp(z.reshape(x.shape))
                return (prior*(1+damping))*z+model.precision*tape.vjp(v).ravel()
            op=LinearOperator((n,n),matvec=mult,dtype=float)
            delta,flag=cg(op,-grad.ravel(),rtol=.003,maxiter=min(20,n))
            if flag<0 or not np.isfinite(delta).all():raise ValueError('共轭梯度线性求解失败。')
            proposed=bounded(x+delta.reshape(x.shape))
            val,_=model.evaluate(model.model(proposed),proposed)
            if val<orig:
                accepted=True
                x=proposed
                if val<best[0]:best=(val,x.copy())
                damping=max(.003,damping*.55)
                break
            damping*=4.
        history.append((1,it+1,val if accepted else orig,int(accepted)))
        if not accepted:
            state='阻尼步未进一步改善目标';break
        if orig-val<1.e-7*(1+orig):
            state='目标变化达到阈值';break
    return [best[1]],history,dict(stop=state,iterations=len(history),accepted=sum(h[-1] for h in history))

def rmc(model,rng,iters,report):
    # One site per proposal. Only that site's Fourier amplitude changes.
    x=np.zeros_like(model.xyz)
    F=model.scattering(x)
    cost,_=model.evaluate(model.initial,x)
    best=cost,x.copy()
    hist=[];accepted=0
    for it in range(iters):
        frac=it/iters
        if it%max(1,iters//80)==0:report(frac,f'逆蒙特卡洛接受 {accepted} / {it}')
        i=rng.integers(model.n)
        shift=rng.normal(size=3)*(.034-.025*frac)
        trial=x.copy();trial[i]+=shift
        candidate=center(trial)
        if np.max(np.linalg.norm(candidate,axis=1))>MAX_SHIFT:
            hist.append((1,it+1,cost,0));continue
        old=model.K@(model.xyz[i]+x[i])
        add=model.K@shift
        newF=F+model.W[:,i]*np.exp(1j*old)*np.expm1(1j*add)
        raw=model.response@model.power(newF)-model.bg
        val,_=model.evaluate(raw,candidate)
        temp=1.5*(.04/1.5)**frac
        take=val<=cost or np.log(max(rng.uniform(),1.e-300))<(cost-val)/temp
        if take:
            accepted+=1
            x=trial;F=newF;cost=val
            if val<best[0]:best=(cost,candidate.copy())
        hist.append((1,it+1,cost,int(take)))
    return [best[1]],hist,dict(accepted=accepted,iterations=iters,temperature_start=1.5,temperature_end=.04)

def diffusion(model,rng,iters,report):
    """Conditional variance-exploding diffusion on the zero-centroid subspace.

    The reverse transition under the Gaussian displacement prior is exact.
    The likelihood score is approximated at E[x0|xt], with damping at high
    noise and a bounded guidance step. No posterior calibration is implied.
    """
    u2=SIGMA_U**2
    # sigma**2 is VE time. The last state is clean.
    times=np.linspace(6*SIGMA_U,0,iters+1)**2
    draws=[];hist=[];clipped=0
    for draw in range(3):
        noise=lambda:center(rng.normal(size=model.xyz.shape))
        xt=np.sqrt(u2+times[0])*noise()
        for it,(thi,tlo) in enumerate(zip(times,times[1:])):
            report((draw+it/iters)/3,f'条件扩散候选 {draw+1}/3    {it+1}/{iters}')
            coeff=u2/(u2+thi)
            predicted=coeff*xt
            tape=model.tape(predicted)
            e=tape.v[-1]
            # Denoised likelihood gradient times the conditional-mean derivative.
            grad=coeff*model.precision*tape.vjp(e)
            dt=thi-tlo
            guide=-dt*coeff*grad
            rms=np.sqrt(np.mean(guide**2))
            limit=.6*np.sqrt(dt)
            if rms>limit:guide*=limit/rms;clipped+=1
            a=(tlo+u2)/(thi+u2)
            xt=a*xt+np.sqrt(dt*a)*noise()+guide
            hist.append((draw+1,it+1,.5*(model.precision*square_norm(e)+square_norm(predicted)/u2),1))
        draws.append(bounded(xt))
    return draws,hist,dict(draws=len(draws),steps_per_draw=iters,guidance_clipped_steps=clipped,
                           prior='centered Gaussian',noise_schedule='linear sigma, 6 prior SD to zero')

def run(r,y,cif_text,qmin,qmax,probe,method,seed,iterations,outdir,progress,background_order=None,window='rectangle'):
    """Run one displacement experiment, returning JSON-safe curves and saved candidates."""
    r=np.asarray(r,dtype=float);y=np.asarray(y,dtype=float)
    if (r.ndim!=1 or y.shape!=r.shape or not 25<=r.size<=6000 or not np.all(np.isfinite(r+y))
        or r[0]<0 or r[-1]>80 or np.any(np.diff(r)<=0) or np.ptp(y)<1.e-12):
        raise ValueError('超胞模式需要 25–6000 个有序、不重复的有效 G(r) 点，距离范围须在 0–80 Å 内。')
    if probe not in ('xray','neutron','electron'):raise ValueError('超胞模式仅支持 X 射线、中子核散射和运动学电子散射。')
    if not 0<=qmin<qmax<=40:raise ValueError('请检查 Q 区间，允许范围为 0–40 Å⁻¹。')
    if method not in TITLES:raise ValueError('未知的超胞搜索方法。')
    seed=int(seed);iterations=int(iterations)
    if not 0<=seed<2**32:raise ValueError('随机种子应为 0 至 4294967295 的整数。')
    if not 3<=iterations<=5000:raise ValueError('超胞搜索步数应为 3 至 5000。')
    if background_order not in (None,3,4,5):raise ValueError('多项式背景仅支持 3–5 阶。')
    out=Path(outdir);out.mkdir(exist_ok=True,parents=True)
    rng=np.random.default_rng(seed)
    used=min(iterations,{'fisher':100,'rmc':5000,'diffusion':300}[method])
    if progress is None:progress=lambda p,msg:None
    progress(3,'读取 CIF，处理共位占据')
    crystal=sites_from_cif(cif_text,probe)
    progress(9,'计算周期超胞的散射权重与有限 Q 变换')
    model=Supercell(r,y,crystal,qmin,qmax,probe,background_order,window)
    last=[None]
    def report(frac,msg):
        p=int(14+frac*80)
        if p!=last[0]:
            progress(p,msg);last[0]=p
    solver={'fisher':fisher,'rmc':rmc,'diffusion':diffusion}[method]
    results,history,stats=solver(model,rng,used,report)
    progress(95,'比较候选曲线并写入位移数据')
    def score(x):
        raw=model.model(x)
        cost,scale=model.evaluate(raw,x)
        pred=raw*scale
        metrics=dict(objective=float(cost),scale=float(scale),rw_percent=float(100*np.linalg.norm(pred-y)/np.linalg.norm(y)),
                     rms_displacement_A=float(np.sqrt(square_norm(x)/model.n)),
                     max_displacement_A=float(np.linalg.norm(x,axis=1).max()))
        return metrics,pred
    initial,base=score(np.zeros_like(model.xyz))
    curves=[score(x) for x in results]
    best=int(np.argmin([p['objective'] for p,g in curves]))
    selected,pred=curves[best]
    records=[]
    for i,(x,(metrics,raw)) in enumerate(zip(results,curves)):
        file=f'candidate_{i+1}.cif'
        model.save_cif(x,out/file)
        records.append(dict(file=file,**metrics))
    np.savetxt(out/'displacements.csv',np.c_[np.arange(1,model.n+1),model.xyz,results[best]],delimiter=',',
               header='site,x_A,y_A,z_A,ux_A,uy_A,uz_A',comments='',fmt='%.11g')
    np.savetxt(out/'atom_curves.csv',np.column_stack([r,y,base]+[v for _,v in curves]),delimiter=',',
               header='r_A,observed,reference,'+','.join(f'candidate_{i+1}' for i in range(len(curves))),comments='',fmt='%.11g')
    with (out/'atom_trace.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f);w.writerow(['draw','step','working_objective','step_taken']);w.writerows(history)
    notes=['晶胞参数和平均占位固定。结果为受先验约束的位移候选，不可据此认定 Mn–O 分峰。']
    if method=='diffusion':notes.append('解析高斯先验与近似数据引导，未使用训练权重。三条路径不构成可信区间。')
    if method=='rmc':notes.append('采用模拟退火，保留最低目标状态，轨迹未按平衡分布采样。')
    if method=='fisher':notes.append('目标含位移正则项。数值停止条件不证明结构唯一。')
    if selected['rw_percent']>30:notes.append('残差较大，建议先检查相组成、晶胞和峰形。')
    if selected['rw_percent']>=initial['rw_percent']-1.e-5:notes.append('所选候选未改善参照结构的 Rw。')
    if selected['max_displacement_A']>=MAX_SHIFT-1.e-7:notes.append('位移已达到限制边界。')
    if np.array_equal(model.rep,np.ones(3)):notes.append('已达到规模限制，直接使用 CIF 晶胞。')
    if used<iterations:notes.append(f'本算法最多运行 {used} 步。')
    if probe=='electron':notes.append('仅适用于运动学电子散射近似，多重散射未建模。')
    if background_order is not None:notes.append('已按给定阶数从倒空间模型投影去除多项式背景。')
    meta=dict(method=method,probe=probe,seed=seed,requested_steps=iterations,max_steps=used,
              qmin=float(qmin),qmax=float(qmax),rmin=float(r[0]),rmax=float(r[-1]),background_order=background_order,
              sites=model.n,supercell=model.rep.tolist(),cell=model.cell.tolist(),friedel_pairs=len(model.K),
              q_sigma_invA=model.qwidth,pair_sigma_A=model.sigma,working_sigma_y=SIGMA_Y,prior_sd_A=SIGMA_U,
              max_shift_A=MAX_SHIFT,independent_intervals=model.n_eff,baseline=initial,candidates=records,
              selected=best+1,stats=stats,notes=notes)
    (out/'atom_summary.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    (out/'atom_input.cif').write_text(cif_text.lstrip('\ufeff').replace('\r\n','\n'),encoding='utf-8')
    expansion='×'.join(str(int(z)) for z in model.rep)
    lines=[f'{expansion} 超胞，共 {model.n} 个位置。随机种子 {seed}。',
           f"参照 Rw {initial['rw_percent']:.2f}%    候选 Rw {selected['rw_percent']:.2f}%",
           f"候选均方根位移 {selected['rms_displacement_A']:.4f} Å。"]
    if method=='diffusion':lines.append(f'每条路径 {used} 步。选取目标最小的候选 {best+1}。')
    elif method=='rmc':lines.append(f"接受 {stats['accepted']}/{used} 次移动。")
    else:lines.append(f"共迭代 {stats['iterations']} 步。{stats['stop']}。")
    progress(100,'候选结构计算完成')
    return dict(title=TITLES[method],summary='\n'.join(lines+notes),
                x=r.tolist(),curves={'Observed':y.tolist(),'Model':pred.tolist(),'Reference':base.tolist()},
                xlabel='r (Å)',ylabel='G(r) (a.u.)')
