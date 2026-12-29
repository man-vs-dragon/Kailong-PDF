"""Local conditioning and leave-band-out contrast."""
from pathlib import Path
from tempfile import TemporaryDirectory
import math
import numpy as np
from numpy.linalg import norm
import qwindows

def page(title,x,xlabel,ylabel,summary,**curves):
    return dict(title=title,x=np.asarray(x).tolist(),xlabel=xlabel,ylabel=ylabel,
                curves={k:np.asarray(v).tolist() for k,v in curves.items()},summary=summary)

def jacobian(t,model):
    v=t['trace']['values']
    names=['s','sigma','qdamp','scale']
    p=np.array([v[k] for k in names],float)
    r=t['r']
    dr=math.pi/t['qmax']
    ix=np.unique(np.searchsorted(r,np.arange(r[0],r[-1],dr))).clip(0,len(r)-1)
    if len(ix)<5:raise ValueError('区间不足五个 Nyquist 采样点，请增大 r 或 Q 范围。')
    H=model.kernel(r[ix],t['window'])
    def forward(z):return z[3]*model.profile(r[ix],H,z[:3])
    free=[k for k in names if k not in t['trace']['fixed']]
    if not free:raise ValueError('四个参数均已固定，请先释放需要分析的参数并执行 F9。')
    # Compare explicit physical perturbations rather than normalizing a vanishing derivative.
    scales=np.array([.001,.01,.01,max(p[3],1.e-9)*.01])
    J=[]
    for k in free:
        i=names.index(k);h=np.eye(4)[i]*1.e-6
        J.append((forward(p+h)-forward(p-h))*(scales[i]/2.e-6))
    J=np.column_stack(J)
    sv=np.linalg.svd(J,compute_uv=False)
    if sv[0]<=1.e-14:raise ValueError('活动参数没有可测的线性响应。')
    u=sv/sv[0];rank=int(sum(u>=.01))
    a=J/np.maximum(norm(J,axis=0),1e-20)
    cos=a.T@a;pair='无';value=0.
    if len(free)>1:
        i,j=np.unravel_index(np.argmax(abs(np.triu(cos,1))),cos.shape)
        if i!=j:pair=free[i]+' / '+free[j];value=float(cos[i,j])
    weak=[free[i] for i,z in enumerate(norm(J,axis=0)) if z<.01*sv[0]]
    msg=(f'每 π/Qmax 取一个邻近点，实际取 {len(ix)} 点。{len(free)} 个活动参数中，'
         f'{rank} 个组合的线性响应达到最强方向的 1%。\n\n最相近的响应方向为 {pair}，余弦 {value:.3f}。'
         +('\n弱响应参数为 '+', '.join(weak) if weak else '')+
         '\n\n扰动采用晶格 0.1%、σ 0.01 Å、Qdamp 0.01 Å⁻¹、尺度 1%。结果取决于这些尺度，未按计数误差加权。')
    return dict(parameters=free,steps=[float(scales[names.index(k)]) for k in free],
                nyquist_A=dr,sampled=len(ix),singular=sv.tolist(),rank_1pct=rank,
                weak=weak,cosines=cos.tolist(),fisher=(J.T@J).tolist()),page(
                    '结构参数 · 局部可辨识性',np.arange(1,len(u)+1),'Direction','Relative sensitivity (%)',
                    msg,Response=100*u,Cutoff=np.ones_like(u))

def contrast(t,model,gap,width,center):
    """Equal-amplitude local Mn–O thought experiment, with a profiled nuisance space."""
    q=model.q
    amp=model.pairs[('Mn','O')]
    w=qwindows.weights(q,t['window'],q[-1])*np.exp(-.5*(width*q)**2)
    w[[0,-1]]/=math.sqrt(2)
    a=amp*w*np.sin(q*center)
    delta=a*(np.cos(q*gap/2)-1)
    columns=[a,q*amp*w*np.cos(q*center),q*q*a]
    if ('Mg','O') in model.pairs:
        g=model.pairs['Mg','O']*w
        columns.extend([g*np.sin(q*2.08),q*g*np.cos(q*2.08),q*q*g*np.sin(q*2.08)])
    X=np.column_stack(columns)
    X/=np.maximum(norm(X,axis=0),1.e-22)
    def residual(X,y):return y-X@np.linalg.lstsq(X,y,rcond=1.e-10)[0]
    z=residual(X,delta)
    power=float(z@z)
    if power<1.e-27:raise ValueError('假定分裂的线性对比度低于计算阈值。')
    edges=np.linspace(q[0],q[-1],13);loss=[]
    for i in range(12):
        keep=(q<edges[i])|(q>=edges[i+1] if i<11 else False)
        other=residual(X[keep],delta[keep])
        loss.append(float(np.clip(100*(1-other@other/power),0,100)))
    best=int(np.argmax(loss));band=edges[best:best+2]
    frac=float(100*norm(z)/max(norm(delta),1.e-30))
    msg=(f'假定 Mn–O 中心 {center:g} Å、组分 σ {width:g} Å、等权分裂 {gap:g} Å。'
         f'剔除幅度、位移和展宽的一阶响应后，保留差异范数的 {frac:.2f}%。'
         f'\n\n最敏感区间 {band[0]:.2f}–{band[1]:.2f} Å⁻¹。移除这段并重新投影，剩余信号能量减少 {loss[best]:.1f}%。'
         '\n\n这是同方差假设下的正演试验，未证明实测分裂。区间损失不可相加。')
    stats=dict(center=center,gap=gap,width=width,retained_norm_pct=frac,edges=edges.tolist(),
               loss_pct=loss,best_band=band.tolist(),nuisance_columns=len(columns))
    return stats,[page('Mn–O · 倒空间敏感区间',(edges[1:]+edges[:-1])/2,'Q (1/Å)','Loss of contrast energy (%)',
                       msg,Loss=loss),
                  page('Mn–O · 分裂与展宽的混淆',q,'Q (1/Å)','Weighted contrast (a.u.)',msg,
                       **{'Split minus single':delta,'After projection':z})]

def analyze(t,s,progress):
    from userfit import Powder
    info=t['trace'].get('manual')
    if info:
        singular=info['singular_values']
        if not singular:raise ValueError('当前模型未释放任何参数，请先勾选需要检查的变量。')
        summary=(f"自由项 {len(info['free'])}    导数秩 {info['rank']}\n"
                 '按训练区完整雅可比矩阵的列范数归一化。接近零的奇异值提示局部不可辨识。\n\n'
                 '独立变量\n'+' · '.join(info['free'])+'\n\n方向余弦绝对值大于 0.98\n'+
                 ('\n'.join(f"{p['left']} / {p['right']}   {p['cosine']:.4f}" for p in info['correlations']) or '无'))
        first=page('人工精修 · 参数辨识度',np.arange(1,len(singular)+1),'Index','Singular value',
                   summary,Sensitivity=singular)
        stats=dict(jacobian={k:info[k] for k in ('singular_values','rank','condition','free','correlations')})
        pages=[first]
        if len(info['phases'])>1:return dict(metrics=stats,pages=pages)
    progress(5,'复算晶体散射因子')
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/'input.cif';path.write_text(t['cif'],encoding='utf8')
        model=Powder(path,t['qmin'],t['qmax'],t['settings']['rmax'],t['probe'])
    progress(30,'计算参数响应与信息矩阵')
    if not info:
        j,p=jacobian(t,model)
        stats=dict(jacobian=j);pages=[p]
    if ('Mn','O') in model.pairs:
        progress(55,'逐段移除 Q 并重算分裂对比度')
        stats['contrast'],parts=contrast(t,model,s['gap'],s['width'],s['center'])
        pages=parts+pages
    return dict(metrics=stats,pages=pages)
