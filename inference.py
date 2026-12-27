"""Numerical analyses of the finite observation window. No extrapolation in Q."""
import math, csv
import numpy as np
from scipy.special import stdtr
from scipy.ndimage import gaussian_filter1d
from scipy.linalg import cho_factor,cho_solve
from scipy.signal import fftconvolve

def page(title,summary,x,series,xlabel='r (Å)',ylabel='G(r) (a.u.)'):
    return dict(title=title,summary=summary,x=np.asarray(x).tolist(),
                curves={k:np.asarray(v).tolist() for k,v in series.items()},xlabel=xlabel,ylabel=ylabel)
def csvout(path,keys,values):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(keys);w.writerows(values)
def rms(v):return float(np.sqrt(np.mean(v*v)))
def rw(m,y):return 100*np.linalg.norm(m-y)/np.linalg.norm(y)

def bayes(d,s,folder,progress):
    """Four Markov chains with measurement noise and an optional free amplitude marginalized."""
    if 'manual' in d['trace']:
        import manual_bayes
        chains,accept,info=manual_bayes.sample(d,s,folder,progress)
        return _posterior(folder,info['free'],chains,accept,info['nodes'],info)
    r=d['r'];iterations=s['iterations'];rng=np.random.default_rng(s['seed'])
    nr=min(len(r),max(2,int(np.ptp(r)*d['qmax']/np.pi)+1))
    if nr<8:raise ValueError('拟合区间的独立采样不足，请扩大 r 区间。')
    keep=np.unique(np.round(np.linspace(0,len(r)-1,nr)).astype(int))
    tr=d['trace']
    import userfit as U
    path=folder/'input.cif';path.write_text(d['cif'],encoding='utf8')
    m=U.Powder(path,d['qmin'],d['qmax'],d['rmax'],d['probe']);H=m.kernel(r[keep],d.get('window','rectangle'))
    y=d['y'][keep][None,:]
    fitkeys=['s','sigma','qdamp'];ids=[i for i,k in enumerate(fitkeys) if k not in tr['fixed']]
    labels=[['Ratio','Width (Å)','Qdamp (1/Å)'][j] for j in ids]
    x0=np.array([tr['values'][k] for k in fitkeys]);lo=np.array([.94,.015,0]);hi=np.array([1.06,.38,.18])
    center=np.array([1,.11,.025]);sd=np.array([.03,.09,.05])
    def shape(x):return m.profile(r[keep],H,x)
    if not ids:raise ValueError('采样对象全部固定。请释放晶格或峰宽等对应参数并重新精修。')
    fixed_scale='scale' in tr['fixed']
    if fixed_scale and tr['values']['scale']<=0:raise ValueError('固定尺度为零时无法进行采样。')
    if not fixed_scale:y=y/np.linalg.norm(y,axis=1)[:,None]
    def unpack(z):
        x=x0.copy();x[ids]=z
        return x
    n=y.shape[1];dim=len(ids);p0=x0[ids]
    def logp(z):
        if any(z<lo[ids]) or any(z>hi[ids]):return -np.inf
        f=shape(unpack(z));t=float(f@f)
        if not t>0:return -np.inf
        a=-.5*np.sum(((z-center[ids])/sd[ids])**2)
        # IG(shape=1, rate=10^-4 ||y||^2). Integrate variance, then nonnegative scale.
        b=1.e-4*np.sum(y*y,axis=1)
        if fixed_scale:
            return a-(n/2+1)*np.log(b+.5*np.sum((y-tr['values']['scale']*f)**2,axis=1)).sum()
        u=y@f/t;res=y-u[:,None]*f
        h=b+.5*np.sum(res*res,axis=1);df=n+1
        a+=np.sum(-.5*np.log(t)-.5*df*np.log(h)+np.log(np.maximum(stdtr(df,u*np.sqrt(df*t/(2*h))),1.e-300)))
        return a
    # Local metric is used only in the proposal.
    zz=sd[ids];f0=shape(x0);f0/=np.linalg.norm(f0)
    def normed(z):
        v=shape(unpack(z));return v/np.linalg.norm(v)
    J=np.stack([(normed(p0+step*1.e-4)-f0)*1.e4 for step in np.diag(zz)],axis=1)
    eta=max(.015,rms(y/np.linalg.norm(y,axis=1)[:,None]-f0)*np.sqrt(n))
    pre=np.diag(zz)@np.linalg.cholesky(np.linalg.inv(np.eye(dim)+len(y)*n*J.T@J/eta**2))
    warm=iterations//2;chains=[];accept=[]
    for chain in range(4):
        z=np.clip(p0+pre@rng.normal(size=dim)*1.5,lo[ids],hi[ids]);lp=logp(z)
        logstep=np.log(1.6/np.sqrt(dim));draw=[];cnt=0
        for k in range(iterations+warm):
            if k%30==0:progress(int(98*(chain+k/(iterations+warm))/4),f'采样链 {chain+1} / 4    {k} 步')
            new=z+np.exp(logstep)*(pre@rng.normal(size=dim));prob=logp(new)
            hit=np.log(rng.random())<prob-lp
            if hit:z,lp=new,prob
            if k<warm:logstep+=1.8*(hit-.28)/np.sqrt(k+12)
            else:draw.append(z.copy());cnt+=hit
        chains.append(draw);accept.append(cnt/iterations)
    return _posterior(folder,labels,np.asarray(chains),accept,n)

def _posterior(folder,labels,chains,accept,n,local=None):
    """Report chain diagnostics consistently for both posterior models."""
    from chain_diagnostics import diagnostics, efficiency, sampling_flags
    iterations=chains.shape[1]
    names=labels
    if local:
        names=[key+(f' ({unit})' if unit else '') for key,unit in zip(labels,local['units'])]
    plain,location,folded,robust=diagnostics(chains)
    estimates=efficiency(chains)
    flags=sampling_flags(robust,estimates,accept)
    q=np.percentile(chains,[2.5,50,97.5],axis=(0,1))
    rows=[];pages=[]
    for j,label in enumerate(labels):
        values=[*q[:,j],plain[j],location[j],folded[j],robust[j],
                *(v[j] for v in estimates.values())]
        rows.append([label,*(v if np.isfinite(v) else '' for v in values),flags[j]])
        if local:
            rows[-1].extend([local['approximation'],local['units'][j],local['expansion'][j],
                             local['lower'][j],local['upper'][j]])
        title=names[j]+(' · 局部线性近似' if local else '')
        pages.append(page(title+'  采样轨迹','',np.arange(1,iterations+1),
                          {'Chain '+str(i+1):c[:,j] for i,c in enumerate(chains)},'Sample',names[j]))
        count,edges=np.histogram(chains[:,:,j],bins=36)
        hist=page(title+'  后验分布','',(edges[1:]+edges[:-1])/2,
                  {'Draws':count},names[j],'Draws per bin')
        hist['posterior_interval']=q[:,j].tolist()
        pages.append(hist)
    fields=['parameter','p025','median','p975','split_Rhat','rank_normalized_Rhat',
            'folded_Rhat','max_rank_folded_Rhat',*estimates,'diagnostic_status']
    if local:fields.extend(['approximation','unit','expansion','lower','upper'])
    csvout(folder/'posterior.csv',fields,rows)
    rate = 'move_fraction' if local else 'acceptance'
    csvout(folder/'chain_acceptance.csv',['chain',rate],enumerate(accept,1))
    csvout(folder/'draws.csv',['chain','index',*labels],([i+1,j+1,*z] for i,c in enumerate(chains) for j,z in enumerate(c)))
    def fmt(value,spec):
        return format(value,spec) if np.isfinite(value) else '不可估计'
    reason={'rhat':'链间差异','ess_bulk':'主体 ESS 不足','ess_tail':'尾部 ESS 不足',
            'mcse_mean':'均值 MCSE 不可估计','acceptance':'更新率低' if local else '接受率低'}
    reliable=all(flag=='ok' for flag in flags)
    msg=('采样诊断初步通过，仍需核对模型。' if reliable else
         '采样需复核。请检查轨迹与参数边界，必要时增加步数。区间仅供诊断。')
    if local:
        msg=('人工精修 · 局部线性近似\n仅在拟合点展开一次。条件区间不代表完整非线性后验。\n'+msg+
             f'\n训练区抽取 {n} 个近 Nyquist 节点，已排除 {local["excluded"]} 个留出点。'
             f'\n抽稀后雅可比秩 {local["rank"]}/{len(labels)}，归一化条件数 {local["condition"]:.3g}。')
        if local['bounds']:
            msg+='\n拟合点接近边界 '+', '.join(local['bounds'])
        if 'qdamp_squared' in local['design_coordinates']:
            msg+='\n阻尼按 Qdamp² 展开，以 Qdamp 为均匀先验并按原单位输出。'
        if local['condition']>1.e4:
            msg+='\n参数方向高度相关。请减少冗余变量并复核区间稳定性。'
        if local['loss']=='soft_l1':
            msg+='\n拟合使用稳健损失，采样改用等方差高斯误差模型。'
    msg+='\n条件后验中位数与 95% 等尾区间'
    for j,label in enumerate(names):
        lo,med,hi=q[:,j]
        bulk=fmt(estimates['ess_bulk'][j],'.1f')
        tail=fmt(estimates['ess_tail'][j],'.1f')
        error=fmt(estimates['mcse_mean'][j],'.3g')
        msg+=f'\n\n{label}   {med:.6g}\n[{lo:.6g}, {hi:.6g}]   R̂ {fmt(robust[j],".4f")}'
        msg+=f'\n主体 ESS {bulk}   尾部 ESS {tail}'
        msg+=f'\n均值 {estimates["posterior_mean"][j]:.6g}   MCSE {error}'
        if flags[j]!='ok':
            msg+='\n请复核 '+'、'.join(reason[key] for key in flags[j].split('|'))
    msg+='\n\n'+('' if local else f'每谱 {n} 个稀疏节点，')
    msg+=f'4 链各留 {iterations} 步。'
    msg+=('切片采样，每轮更新至少一项的比例' if local else '平均接受率')+f' {np.mean(accept):.1%}。'
    msg+='\nR̂ 应低于 1.01，四链合计主体和尾部 ESS 建议各 ≥ 400。尾部按 5% 和 95% 分位评估。'
    msg+='\nMCSE 只衡量后验均值的采样误差。后验图中绿色为条件可信区间，橙线为中位数。'
    if local:
        msg+='\n独立释放项使用有效边界内均匀先验，固定项和关联项不独立采样。'
        msg+='\n节点误差按独立高斯近似，噪声方差用逆伽马先验积分消去。'
        msg+='\n逐步采样未重算原子几何。偏离拟合点时请用非线性精修复核。'
    else:
        msg+='\n自由晶格比例、统一展宽及 Qdamp 采用有界高斯先验。'
    msg+='\n未传播标定、背景及模型选择的不确定度，区间不可用作分峰极限。'
    for p in pages:p['summary']=msg
    head=pages.pop(0);head['pages']=pages
    head['sampling_diagnostics']=dict(passed=reliable, flags=dict(zip(labels,flags)),
                                      retained=iterations*len(accept),ess_floor=100*len(accept))
    if local:head['manual_bayes']=local
    return head

def gp(d,s,folder,progress):
    """Condition a finite-frequency GP on residuals. Project away the scale tangent."""
    x=d['r'];y=d['y'];f=np.array(d['trace']['calc']);err=y-f
    if np.linalg.norm(f)<1.e-15:raise ValueError('计算曲线为零，无法约束尺度。')
    q=np.linspace(d['qmin'],d['qmax'],min(1300,max(224,int(d['qmax']*np.ptp(x)*1.7))))
    n=min(len(x),max(8,int(np.ptp(x)*d['qmax']/np.pi)+1))
    if n>700:raise ValueError('当前区间过长，请缩小 r 或 Q 范围。')
    keep=np.unique(np.linspace(0,len(x)-1,n).round().astype(int))
    def features(x):
        M=np.sin(np.outer(x,q))*np.exp(-.5*(.055*q)**2)/np.sqrt(len(q))
        return M
    X=features(x[keep]);u=f[keep];c=(u@X)/max(u@u,1.e-24);X-=np.outer(u,c)
    amp=max(rms(err),rms(y)*1.e-4)/max(rms(X)*np.sqrt(len(q)),1.e-10);X*=amp
    K=X@X.T;noise=s['noise']*max(rms(err),rms(y)*1.e-4)
    L=cho_factor(K+np.eye(len(K))*noise**2);w=cho_solve(L,err[keep])
    pred=[];sig=[]
    for j in range(0,len(x),500):
        progress(int(90*j/len(x)),'计算带限协方差及条件区间')
        group=slice(j,j+500);Z=amp*(features(x[group])-np.outer(f[group],c))
        A=Z@X.T;pred.extend(A@w)
        sig.extend(np.sqrt(np.maximum(0,np.sum(Z*Z,axis=1)-np.sum(A*cho_solve(L,A.T).T,axis=1))))
    h=f+np.array(pred);sigma=np.array(sig)
    msg=(f'使用 {len(X)} 个距离节点。\n原始 Rw   {rw(f,y):.2f}%\n加入残差项后   {rw(h,y):.2f}%\n\n'
         '在实测 Q 区间构建正弦基核，剔除整体尺度方向。残差的先验幅值由同一谱估计。区间为残差函数条件区间，未包含结构参数误差。\n\n此处拟合改善不能视作结构证据，修正不会写回晶胞。')
    return page('有限 Q 高斯过程',msg,x,{'Observed':y,'Structure':f,'GP mean':h,'Lower 95%':h-1.96*sigma,'Upper 95%':h+1.96*sigma})

def hermite(d,s,folder,progress):
    """Regularized Hermite resolution experiment. sigma denotes assumed rms width in Q."""
    from scipy.special import roots_hermitenorm
    sig=s['sigma'];order=s['iterations']
    def basis(z):
        scale=1.14*d['qmax']/np.sqrt(2*order)
        t=z/scale
        a=[np.exp(-.5*t*t)];a.append(np.sqrt(2.)*t*a[0])
        for j in range(2,order+1):a.append(t*np.sqrt(2/j)*a[-1]-np.sqrt((j-1)/j)*a[-2])
        return np.stack(a[1::2],axis=1)
    q=np.linspace(d['qmin'],d['qmax'],max(360,int(np.ptp(d['r'])*d['qmax']*1.5)))
    progress(10,'构建奇阶 Hermite 基')
    A=basis(q);nodes,weights=roots_hermitenorm(14)
    B=sum(v*basis(q+sig*z) for z,v in zip(nodes,weights))/np.sqrt(2*np.pi)
    def trans(x):
        m=np.sin(np.outer(x,q))*2/np.pi*(q[1]-q[0]);m[:,[0,-1]]*=.5;return m
    idx=np.unique(np.linspace(0,len(d['r'])-1,min(1600,len(d['r']))).astype(int))
    T=trans(d['r'][idx])@B;y=d['y'][idx]
    U,v,V=np.linalg.svd(T,full_matrices=False)
    lam=v[0]*.01
    coef=V.T@((v/(v*v+lam*lam))*(U.T@y))
    progress(72,'反演展宽并检查重卷积误差')
    t=np.column_stack((A@coef,B@coef))
    est,ref=np.vstack([trans(r)@t for r in np.array_split(d['r'],math.ceil(len(d['r'])/600))]).T
    msg=(f'假设高斯分辨率 σQ = {sig:g} Å⁻¹。\n使用 {A.shape[1]} 个奇阶 Hermite 基，截断正则系数为最大奇异值的 1%。\n'
         f'重卷积曲线 Rw = {rw(ref,d["y"]):.2f}%。\n\n'
         '该演算检验仪器展宽假设。基函数会平滑尖锐反射，重卷积残差大时不可采用校正曲线。未补充实测 Q 区间外的数据。')
    return page('Hermite 分辨率检验',msg,d['r'],{'Observed':d['y'],'Reconvolved':ref,'Deblurred model':est})

def wave(d,s,folder,progress):
    x=d['r'];y=d['y'];count=min(len(x),4096)
    u=np.linspace(x[0],x[-1],count);dr=u[1]-u[0];v=np.interp(u,x,y)
    low=max(2*dr,.30*np.pi/d['qmax']);high=min(np.ptp(x)/6,low*10)
    if high<=low:raise ValueError('距离区间太短，无法区分小波尺度。')
    widths=np.geomspace(low,high,32);z=[]
    for scale in widths:
        progress(3*len(z),'计算 Mexican hat 小波系数')
        t=np.arange(-int(5*scale/dr),int(5*scale/dr)+1)*dr/scale
        a=(1-t*t)*np.exp(-.5*t*t);a-=a.mean()
        n=len(a)//2
        z.append(fftconvolve(np.pad(v,n,mode='reflect'),a/np.linalg.norm(a),mode='same')[n:-n])
    z=np.asarray(z);np.savetxt(folder/'wavelet.csv',np.c_[u,z.T],delimiter=',',comments='',header='r,'+','.join(f'{t:.6g}' for t in widths))
    msg='32 个尺度，镜像延拓。横轴为原子间距，纵轴为小波尺度。红蓝表示系数的正负。靠近区间两端约 3 倍尺度内易受边界影响。\n\n小尺度纹理可能来自有限 Q 截断，系数极大值不能单独作为分峰依据。'
    ans=page('连续小波分析',msg,u,{f'{widths[i]:.2f} Å':z[i] for i in [0,10,20,31]},ylabel='Coefficient')
    ans['map']={'widths':widths.tolist(),'z':z.tolist()}
    return ans
