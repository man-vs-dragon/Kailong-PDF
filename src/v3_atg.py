"""Arithmetic tensor geometry on the shared Q index of a finite PDF transform."""
import math
import numpy as np
from numpy.linalg import norm
import qwindows
from v3_info import page

def fit_audit(runs):
    """Replay saved Jacobian budgets separately from the transform experiment."""
    import atg_solver
    history = [row for run in runs for row in run]
    if not history or any(not run for run in runs):
        raise ValueError('缺少精修导数轨迹。请按 F9 重新精修。')
    stats = atg_solver.summarize(history)
    stats['runs'] = len(runs)
    stats['all_finished_full'] = all(run[-1]['full'] and run[-1]['polish'] for run in runs)
    actual, lower, target = [], [], []
    for row in history:
        d = row['q_count']
        epsilon = ((d - row['rank']) / d) ** .5
        bound = atg(d, epsilon, 0, row['q_bits'])['rank_lower']
        if not math.isclose(bound,row['rank_lower'],abs_tol=1.e-8) or bound+1.e-8 < d*row['capacity']:
            raise ValueError('精修轨迹不满足记录的切分秩约束。请复核工程。')
        actual.append(100*row['rank']/d)
        lower.append(100*bound/d)
        target.append(100*row['capacity'])
    finish = '均以全量导数结束' if stats['all_finished_full'] else '存在未确认全量收敛的记录'
    msg = (f"F9 精修记录，共 {len(runs)} 轮，{finish}。各轮独立起点与重加权会重置预算。\n"
           f"共 {len(history)} 次导数计算，{stats['compressed']} 次省略部分项。"
           f"平均省略 {stats['omitted_fraction']:.2%} 的求和项。\n\n"
           "实线给出实际保留率与切分秩下界，虚线为目标。仅导数近似，残差始终在完整模型上计算。"
           "横轴按调用次序拼接各轮。此图来自已保存的精修，修改后续变换试验的设置不会改变它。")
    return stats, page('F9 · 导数秩约束复核', np.arange(1,len(history)+1),
                       'Jacobian evaluation','Fraction (%)',msg,
                       Retained=actual,Bound=lower,Target=target)

def atg(d,eps,b=0,q=8):
    """D_ABC(d), unit equilateral geometry. q is a bit exponent, not momentum.
    OpenAI Arithmetic Tensor Geometry, robust-cut-rank and geometric-modular-hypothesis.
    """
    if not (isinstance(d,int) and d>0 and isinstance(b,int) and isinstance(q,int)
            and 0<=eps<1 and b>=0 and q>=1):
        raise ValueError('请检查共享索引、误差与算术格点。')
    alpha=math.log2(1+3*eps)
    beta=b/(b+q)
    w=1.5*math.log2(d)
    factor=q-math.log2(1+eps/math.sqrt(1-eps**2))
    lower=max(0.,(1-eps**2)*d*factor/(q+b))
    cost=None
    if alpha+beta<1:
        cost=w-((alpha+beta)*3*math.log2(d)+1.5*math.log2(3))/(1-alpha-beta)
    return dict(d=d,epsilon=eps,b=b,q_bits=q,rank_lower=lower,geometric_cost=w,
                spectral_lower=cost,mask_min=math.ceil(d*(1-eps**2)-1e-10))

def kernel(t,model):
    """The original data or model determine the three contracted factors."""
    r=t['r'];v=t['trace']['values']
    if t.get('spectrum'):
        q,f=qwindows.reciprocal(t['spectrum'],t['qmin'],t['qmax']).T
        damping=np.ones_like(r)
        target=t['obs'];source='实验 F(Q)'
    elif 'manual' in t['settings']:
        import manual
        from manual_kernel import Model
        params=manual.Parameters(manual.adopt(t['settings']['manual'],t['trace']),t['probe'])
        fit=Model(params,r,t['settings'],t['probe'])
        q=fit.grid.q
        f,_,damping,_=fit.forward(params.x)
        target=t['calc'];source='人工精修合成 F(Q)'
    else:
        q=model.q
        f=model.fq([v[k] for k in ('s','sigma','qdamp')])*v['scale']
        damping=np.exp(-.5*(v['qdamp']*r)**2)
        target=t['calc'];source='模型 F(Q)'
    w=np.gradient(q);w[[0,-1]]*=.5
    c=2/np.pi*f*w*qwindows.weights(q,t['window'],q[-1])
    return q,c,damping,target,source

def certify(numerators,b,q_bits):
    """Exact integer accounting for Y=Z+G+E on a diagonal support."""
    scale=1<<b;unit=1<<(q_bits+b)
    offsets=[scale-int(z) for z in numerators]
    errors=[(x+unit//2)%unit-unit//2 for x in offsets]
    divisible=[(x-y)//scale for x,y in zip(offsets,errors)]
    eps=math.sqrt(sum(e*e for e in errors)/(len(errors)*scale**2))
    if eps>=1:raise ValueError('索引误差达到 1，不能应用秩下界。')
    out=atg(len(offsets),eps,b,q_bits)
    rank=sum(int(z)!=0 for z in numerators)
    if rank+1.e-9<out['rank_lower']:raise ArithmeticError('算术秩界核验失败')
    out.update(rank=rank,divisible_nonzero=sum(g!=0 for g in divisible),
               geometric_actual=1.5*math.log2(rank))
    return out

def compensate(A,mask,b,epsilon):
    """One greedy pass. Each step preserves support and never increases the residual."""
    base=1<<b
    z=mask.astype(np.int64)*base
    left=math.floor(len(mask)*epsilon**2*base**2+1.e-9)-int((~mask).sum())*base**2
    err=A@(1.-mask)
    if left<=0 or not b:return z
    power=np.einsum('ij,ij->j',A,A)
    score=np.abs(A.T@err)/np.sqrt(np.maximum(1.e-50,power))
    for j in np.argsort(-score):
        if not mask[j] or power[j]<=1.e-30:continue
        limit=min(math.isqrt(left),base//2)
        if limit==0:break
        k=max(-limit,min(limit,round(float(A[:,j]@err)*base/power[j])))
        if k:
            z[j]+=k;left-=k*k
            err-=A[:,j]*(k/base)
    return z

def analyze(t,s,folder,progress):
    from pathlib import Path
    from tempfile import TemporaryDirectory
    model=None
    if not t.get('spectrum') and 'manual' not in t['settings']:
        from userfit import Powder
        with TemporaryDirectory() as tmp:
            f=Path(tmp)/'sample.cif';f.write_text(t['cif'],encoding='utf8')
            model=Powder(f,t['qmin'],t['qmax'],t['settings']['rmax'],t['probe'])
    r=t['r'];eps=s['epsilon'];b=s['bits'];mod=s['congruence']
    q,c,damping,target,source=kernel(t,model)
    d=len(q);bound=atg(d,eps,b,mod)
    proposed=math.ceil(d*s['retain']/100-1.e-10)
    ruled=proposed+1.e-9<bound['rank_lower']
    k=max(proposed,bound['mask_min'])
    progress(12,'核算切分秩界与误差预算')
    if d*len(r)>24000000:raise ValueError('请缩小 r 或 Q 范围，使核矩阵不超过 2400 万项。')
    A=np.outer(r,q)
    np.sin(A,out=A);A*=c;A*=damping[:,None]
    importance=np.einsum('ij,ij->j',A,A)
    active=np.ones(d,dtype=bool)
    active[np.argsort(importance,kind='stable')[:d-k]]=False
    progress(35,'选择 Q 节点并优化二进制有理权重')
    z=compensate(A,active,b,eps)
    cert=certify(z,b,mod)
    if cert['epsilon']>eps+1.e-10 or cert['rank']!=k:raise ArithmeticError('权重超出预算')
    progress(85,'代回原变换，核对曲线与残差')
    gates=np.column_stack([np.ones(d),np.arange(d)<k,active,z/(1<<b)])
    y=A@gates
    base=norm(target)
    if base<1.e-16 or norm(t['obs'])<1.e-16:raise ValueError('曲线幅度不足以比较相对误差。')
    errors=100*norm(y-target[:,None],axis=0)/base
    if errors[0]>1.e-4:raise ValueError('当前数据与工程记录不符，请先执行 F9。')
    diff=y-t['calc'][:,None] if t.get('spectrum') else t['obs'][:,None]-y
    rw=100*norm(diff,axis=0)/norm(t['obs'])
    status='ATG 已排除目标秩' if ruled else '目标低于对角保留方案的下限' if k>proposed else '目标可由对角方案实现'
    names=['full','end','adaptive','dyadic']
    stats=dict(source=source,requested=proposed,actual=k,atg_excluded=ruled,budget=bound,
               certificate=cert,errors_pct=dict(zip(names,errors.tolist())),fixed_rw=dict(zip(names,rw.tolist())),
               changed=int(np.sum(active & (z!=1<<b))))
    np.savetxt(folder/'Q_weights.csv',np.column_stack([q,importance,active,z,gates[:,3]]),
               delimiter=',',header='Q,term_norm_squared,kept,numerator,weight',comments='',fmt='%.15g')
    msg=(f"{source}，{d} 个节点。{status}。请求 {proposed}，实际保留 {k}。\n\n"
         f"同样删去 {d-k} 点，从高 Q 端删减使曲线改变 {errors[1]:.4g}%，按贡献删减改变 {errors[2]:.4g}%，"
         f"再用 2⁻ᵇ 步长补偿后为 {errors[3]:.4g}%。\n\n"
         f"固定参数、以原观测范数为分母，残差比 {rw[0]:.4f}% → {rw[3]:.4f}%。未更改精修结果。")
    cap=bound['spectral_lower']
    spec='不满足适用条件' if cap is None else f'{cap:.3f}'+('（无正下界）' if cap<=0 else '')
    desc=(f"误差限 {eps:g}，ATG 秩下界 {bound['rank_lower']:.2f}，对角掩码至少保留 {bound['mask_min']}。"
          f"实算索引误差 {cert['epsilon']:.5f}，非零整除误差项 {cert['divisible_nonzero']}。\n\n"
          f"单位正三角形的几何代价 {bound['geometric_cost']:.3f}，补偿后 {cert['geometric_actual']:.3f}。谱泛函下界为{spec}。"
          "\n\n横轴为共享索引张量相对误差。切分秩是计算图性质，不能作为样品中独立键长的数量。")
    e=np.unique(np.r_[np.linspace(0,max(.4,eps),91),eps])
    pages=[page('ATG · 删点与权重补偿',r,'r (Å)','Change in G (a.u.)',msg,
                **{'High Q cut':y[:,1]-y[:,0],'Adaptive':y[:,2]-y[:,0],'Dyadic':y[:,3]-y[:,0]}),
           page('ATG · 秩界与目标',e,'Index error budget','Flattening rank',desc,
                **{'ATG bound':[atg(d,float(u),b,mod)['rank_lower'] for u in e],
                   'Diagonal minimum':np.ceil(d*(1-e*e)-1.e-10),'Target':np.full(len(e),proposed)}),
           page('ATG · 实际节点权重',q,'Q (1/Å)','Index weight',
                f"权重 0 表示删除，1 表示保留。另有 {stats['changed']} 点作定点补偿。完整权重见 Q_weights.csv。",
                Weight=gates[:,3])]
    if t.get('spectrum') and 'Mn' in t['cif'] and 'O' in t['cif']:
        from v3_split import prepare
        try:
            shell,_,scale,_,_,engine,_=prepare(t,lambda *a:None)
        except ValueError as exc:
            stats['shell_skipped']=str(exc)
        else:
            tests=np.column_stack([np.interp(shell,r,x)/scale for x in y.T])
            prob,_,_=engine.search(tests)
            stats['shell_weights']={key:prob[:,i].tolist() for i,key in enumerate(names)}
            pages.append(page('ATG · Mn–O 模型权重稳定性',np.arange(1,4),'Model index','Weight (%)',
                '1 单峰、2 双峰、3 连续分布。固定原始振幅归一化、噪声及有限 Q 模型，检查数值近似的影响。'
                f'双峰条件权重从 {prob[1,0]:.3%} 变为 {prob[1,3]:.3%}。正式判断仍以完整谱盲测为准。',
                Full=100*prob[:,0],Cut=100*prob[:,1],Dyadic=100*prob[:,3]))
    return dict(metrics=stats,pages=pages)
