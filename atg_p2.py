"""ATG refinement and matched full-Jacobian controls for the P2 neutron model."""
import csv
import numpy as np
import project as P
import layerlab as L
import atg_solver as A
import p2_kernel
import p2_registry
from v3_info import page

PATTERNS={'sqrt3':'√3 × √3','2x2':'2 × 2','random':'随机'}
VARIANTS=('base_exact','base_atg','local_exact','local_atg','extended_exact','extended_atg')

def fit(kernel,H,r,y,train,test,capacity,q_bits,penalty=None):
    """No test points enter the scale, initialization, trust region or Q schedule."""
    u=r[train];v=y[train];h=H[train]
    if len(v)<=len(kernel.names)+1:raise ValueError('训练区间的点数不足，请增加 r 采样范围。')
    idx=kernel.names.index('damp')
    low=kernel.lo.copy();high=kernel.hi.copy()
    low[idx]**=2;high[idx]**=2
    def physical(x):
        z=x.copy();z[idx]=np.sqrt(x[idx])
        return z
    def forward(x):
        f,df=kernel.evaluate(physical(x))
        log=np.zeros((len(u),len(x)));log[:,idx]=-.5*u*u
        return f,df,np.exp(-.5*u*u*x[idx]),log
    fits=[]
    for seed in kernel.seeds:
        x=seed.copy();x[idx]**=2
        fits.append(A.solve(h,v,np.ones_like(v),forward,x,low,high,(high-low)*.15,
                            capacity=capacity,q_bits=q_bits,limit=600,penalty=penalty))
    best=min(fits,key=lambda z:z.cost)
    x=physical(best.x)
    fq,_=kernel.evaluate(x)
    unscaled=(H@fq)*np.exp(-.5*best.x[idx]*r*r)
    scale=A.project(unscaled[train],v,np.ones_like(v),None)
    if scale<=1.e-14:raise ValueError('幅度为零，请核对观测信号与结构模型。')
    calc=unscaled*scale
    bounds=[k for k,t,a,b in zip(kernel.names,x,kernel.lo,kernel.hi) if min(t-a,b-t)<1.e-4]
    singular=np.linalg.svd(best.jac*(high-low),compute_uv=False)
    metrics=dict(train=L._rw(v,calc[train]),rw=L._rw(y[test],calc[test]),
        train_n=int(train.sum()),test_n=int(test.sum()),converged=bool(best.success),
        scale=float(scale),parameters=dict(zip(kernel.names,x.tolist())),bounds=bounds,
        sigma_ratio=float(singular[-1]/max(1.e-24,singular[0])),
        seed=next(i for i,z in enumerate(fits) if z is best),
        evaluations=sum(z.full_evaluations for z in fits),**A.summarize(best.atg_trace))
    return metrics,calc,best.atg_trace

def masks_for(r,y):
    masks=L._masks(r,y)
    # Fixed after development, before running the extra blocked check.
    masks['omit10']=((r<9.2)|(r>11.8),(r>=9.5)&(r<=11.5))
    if not np.linalg.norm(y[masks['omit10'][1]])>0:raise ValueError('9.5–11.5 Å 检验区缺少有效数据。')
    return masks

def analyze(t,opts,folder,progress):
    r,y=t['r'],t['obs']
    masks=masks_for(r,y)
    pattern=opts['pattern'];capacity=opts['capacity']/100
    window=t['window'];rmax=float(np.round(r[-1],8))
    progress(2,'建立周期原子对与共享 Q 索引')
    model,cell=L._powder(t['cif'],t['qmin'],t['qmax'],rmax)
    H=model.kernel(r,window)
    kernels={name:p2_kernel.build(model,cell,rmax,pattern,flag) for name,flag in [('base',False),('local',True)]}
    kernels['extended']=p2_registry.Registry(kernels['local'],p2_registry.correction(model,cell,rmax))
    results={};trace={};pages=[];overview=[];export=[r,y];head=['r','obs']
    for i,(subset,(train,test)) in enumerate(masks.items()):
        rows=results[subset]={};curves={};trace[subset]={}
        label=['全区间','约 5 Å 留出','中程预测','约 10 Å 留出'][i]
        for j,variant in enumerate(VARIANTS):
            reduced=variant.endswith('atg')
            ext=variant.split('_')[0]
            progress(5+int((6*i+j)*92/24),label+' · '+dict(base='基础',local='面内',extended='层间')[ext]+(' ATG' if reduced else ' 全量导数'))
            row,calc,steps=fit(kernels[ext],H,r,y,train,test,capacity if reduced else 1.,opts['congruence'])
            rows[variant]=row;curves[variant]=calc;trace[subset][variant]=steps
            head.append(subset+'_'+variant);export.append(calc)
            overview.append(dict(subset=subset,model=variant,**{k:v for k,v in row.items()
                if k not in ('parameters','bounds')},limits=' '.join(row['bounds']),**row['parameters']))
        a,b,l,m,c,e=[rows[k] for k in VARIANTS]
        text=(f"{label} · {PATTERNS[pattern]} 排列\n基础全导数 {a['rw']:.4f}%   ATG {b['rw']:.4f}%\n"
              f"面内全导数 {l['rw']:.4f}%   ATG {m['rw']:.4f}%\n"
              f"层间全导数 {c['rw']:.4f}%   ATG {e['rw']:.4f}%\n\n"
              f"相对基础全导数，扩展 ATG 的评价 Rw 变化 {e['rw']-a['rw']:+.4f} 个百分点。"
              f"同一扩展模型开关 ATG 的差值 {e['rw']-c['rw']:+.6g} 个百分点。"
              f"\n\n训练 {e['train_n']} 点，评价 {e['test_n']} 点。扩展 ATG 触边项为 "
              +(', '.join(e['bounds']) or '无')+'。')
        if i:
            text+='\n仅在训练区拟合与定标。此处为同一谱的区间检验。'
            if e['rw']>a['rw']:text+='扩展模型在该留出区误差增大。'
        else:text+='\n比较同窗全点。有效中心受模型影响，不作为 Mn–O 分峰证据。'
        if any(not z['converged'] for z in rows.values()):text+='\n存在未收敛模型，仅作试算。'
        if i==0:text+=' 层间混合参数是条件模型量，不能直接换算为层错率。'
        view=[slice(None),(r>=4.15)&(r<=5.85),r>=7.5,(r>=8.85)&(r<=12.15)][i]
        p=page(label+' · P2 精修对照',r[view],'r (Å)','G*(r) (a.u.)' if t['relative'] else 'G(r) (a.u.)',
               text,Observed=y[view],Base=curves['base_exact'][view],Local=curves['local_atg'][view],**{'ATG extended':curves['extended_atg'][view]})
        if i:p['region']=[float(r[test][0]),float(r[test][-1])]
        pages.append(p)
        if i==0:
            residual=page('完整区间残差',r,'r (Å)','Observed - calculated',
                '残差未经平移。所有试探步都用未删减的正演曲线评价，末段采用完整导数。\n\n扩展参数\n'+
                '\n'.join(f'{k} = {val:.7g}' for k,val in e['parameters'].items()),
                Base=y-curves['base_exact'],Extended=y-curves['extended_atg'])
            steps=trace['full']['extended_atg']
            rank=page('迭代中的切分秩',np.arange(1,len(steps)+1),'Jacobian evaluation','Rank',
                f"全段最优起点。共 {e['steps']} 次导数计算，其中 {e['compressed']} 次缩减索引。"
                f"最低保留 {e['rank_min']} / {e['q_count']}。索引秩不等于结构自由度。\n\n"
                '前期根据指定秩下界与导数贡献共同选择节点，逐步收紧，最后回到全量解析导数。完整轨迹见 atg_trace.json。',
                **{'ATG lower bound':[z['rank_lower'] for z in steps],'Kept':[z['rank'] for z in steps],
                   'Full':[z['q_count'] for z in steps]})
    changes=[results[k]['extended_atg']['rw']-results[k]['base_exact']['rw'] for k in ('omit5','predict_far','omit10')]
    summary='三项留出变化（百分点）\n'+'    '.join(f'{k} {x:+.2f}' for k,x in zip(('5 Å','中程','10 Å'),changes))
    if max(changes)>0:summary+='\n部分留出误差增大，不能据全段下降认定结构更准确。'
    pages[0]['summary']=summary+'\n\n'+pages[0]['summary']
    pages.extend([residual,rank])
    stats=dict(pattern=pattern,cell=cell,results=results)
    np.savetxt(folder/'profiles.csv',np.column_stack(export),header=','.join(head),fmt='%.16g',delimiter=',',comments='')
    with (folder/'parameters.csv').open('w',encoding='utf-8-sig',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(overview[-1]))
        writer.writeheader();writer.writerows(overview)
    (folder/'atg_trace.json').write_bytes(P.encode(trace))
    return dict(metrics=stats,pages=pages)
