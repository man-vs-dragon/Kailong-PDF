"""Bounded P2 cell refinement with actual ASE stencils and exact CIF re-evaluation."""
from itertools import product
from functools import lru_cache
import csv
import numpy as np
import ase_bridge
import atg_p2
import layerlab
import p2_kernel
import p2_registry
import project as P
from v3_info import page

AXES=('a','c','z')
LABELS={'full':'全区间','omit5':'约 5 Å 留出','predict_far':'中程预测','omit10':'约 10 Å 留出'}

def validate(options):
    if options['pattern'] not in atg_p2.PATTERNS:raise ValueError('请选择 P2 面内排列。')
    if not 0<=options['restraint']<=30:raise ValueError('回拉权重应为 0–30%。')
    spans=[options[k] for k in ('a_pct','c_pct','z_span')]
    if not all(0<=v<=limit for v,limit in zip(spans,(.5,.5,.003))) or not any(spans):
        raise ValueError('a、c 的微调半宽为 0–0.5%，氧 z 为 0–0.003。0 表示固定，至少放开一项。')

def geometry(cell,spans,x):
    return {k:float(cell[k]+v*d) for k,v,d in zip(AXES,x,spans)}

def structural_kernel(cif,limits,pattern):
    m,c=layerlab._powder(cif,*limits)
    local=p2_kernel.build(m,c,limits[-1],pattern,True)
    return m,c,p2_registry.Registry(local,p2_registry.correction(m,c,limits[-1]))

def stencil(spans):
    return list(product(*[(-1.,0.,1.) if s else (0.,) for s in spans]))

def lagrange(x):
    """Tensor products of cardinal quadratics at -1,0,+1, with derivatives."""
    vec=np.array([1.]);der=np.empty((0,1))
    for u in x:
        b=np.array([.5*u*(u-1),1-u*u,.5*u*(u+1)])
        db=np.array([u-.5,-2*u,u+.5])
        der=np.vstack([np.kron(der,b),np.kron(vec,db)])
        vec=np.kron(vec,b)
    return vec,der

class Response:
    """Interpolate Q-space predictions only to propose new geometries."""
    def __init__(self,models,cell,spans):
        self.spans=np.array(spans)
        self.active=np.flatnonzero(self.spans)
        self.models=models;self.cell=cell
        base=models[len(models)//2]
        n=len(self.active)
        self.names=base.names+['step_'+AXES[j] for j in self.active]
        self.lo=np.r_[base.lo,-np.ones(n)];self.hi=np.r_[base.hi,np.ones(n)]
        self.seeds=[np.r_[z,np.zeros(n)] for z in base.seeds]
        self.base_n=len(base.names)

    def coords(self,params):
        return geometry(self.cell,self.spans,[params.get('step_'+k,0.) for k in AXES])

    def evaluate(self,x):
        u=x[:self.base_n];w,dw=lagrange(x[self.base_n:])
        f=np.zeros_like(self.models[0].kernel.q)
        J=np.zeros((len(f),len(x)))
        for i,k in enumerate(self.models):
            if not w[i] and not np.any(dw[:,i]):continue
            y,D=k.evaluate(u)
            f+=w[i]*y
            J[:,:self.base_n]+=w[i]*D
            J[:,self.base_n:]+=y[:,None]*dw[:,i]
        return f,J

# A command-line multi-window sweep can reuse identical ASE cells. No y or fitted
# parameter enters this cache. Desktop jobs terminate the worker after each run.
@lru_cache(maxsize=1)
def build_grid(cif,limits,pattern,a_pct,c_pct,z_span,exe):
    model,cell,origin=structural_kernel(cif,limits,pattern)
    spans=(cell['a']*a_pct/100,cell['c']*c_pct/100,z_span)
    nodes=[geometry(cell,spans,x) for x in stencil(spans)]
    candidates=ase_bridge.p2_batch(cif,nodes,exe)
    models=[]
    for cand in candidates:
        _,c,k=structural_kernel(cand['cif'],limits,pattern)
        if not np.allclose([c[t] for t in AXES],[cand['spec'][t] for t in AXES],rtol=0,atol=1e-9):
            raise ValueError('ASE 展开后晶胞与氧坐标不一致。')
        models.append(k)
    center=models[len(models)//2]
    if not np.allclose(origin.evaluate(origin.seeds[0])[0],center.evaluate(center.seeds[0])[0],atol=1e-6,rtol=1e-6):
        raise ValueError('ASE 中心节点无法复现源 CIF 的散射曲线，请核对构型。')
    return model,origin,Response(models,cell,spans),nodes

def analyze(t,s,folder,progress):
    validate(s)
    r=t['r'];y=t['obs'];pattern=s['pattern']
    limits=t['qmin'],t['qmax'],round(float(r[-1]),8)
    masks=atg_p2.masks_for(r,y)
    exe=ase_bridge.detect()
    if not exe:raise ValueError('未找到 ASE 环境。请先从“数据 → ASE 晶体建模 → 设置环境”选择 Python 并生成预览。')
    progress(3,'ASE 展开混占位点并构建对称微调网格')
    model,base,grid,nodes=build_grid(t['cif'],limits,pattern,s['a_pct'],s['c_pct'],s['z_span'],exe)
    H=model.kernel(r,t['window'])
    def fit(k,masks):
        penalty=None
        if k is grid and s['restraint']:
            penalty=np.eye(len(grid.names))[grid.base_n:]*(s['restraint']/100)
        return atg_p2.fit(k,H,r,y,*masks,.80,8,penalty=penalty)
    stats={};trace={};series=[r,y];head=['r','obs'];proposed=[];before={};rows=[]
    for i,(key,split) in enumerate(masks.items()):
        progress(39+10*i,'结构与配对联合搜索 · '+LABELS[key])
        prior,curve,_=fit(base,split)
        trial,_,steps=fit(grid,split)
        stats[key]=dict(baseline=prior,search=trial)
        before[key]=curve;trace[key]=dict(search=steps)
        proposed.append(grid.coords(trial['parameters']))
    progress(80,'ASE 重建候选 CIF，回读并进行完整正演')
    candidates=ase_bridge.p2_batch(t['cif'],proposed,exe)
    (folder/'source.cif').write_text(t['cif'],encoding='utf8')
    (folder/'ASE_nodes.json').write_bytes(P.encode(nodes))
    pages=[]
    for i,((key,split),cand) in enumerate(zip(masks.items(),candidates,strict=True)):
        progress(81+4*i,'回算 '+LABELS[key]+' · 固定候选晶胞')
        row=stats[key]
        prior=row['baseline'];trial=row['search']
        path=folder/('ASE_P2.cif' if key=='full' else 'train_'+key+'.cif')
        path.write_text(cand['compact'],encoding='utf8')
        _,geom,exact=structural_kernel(path.read_text(encoding='utf8'),limits,pattern)
        tuned,calc,steps=fit(exact,split)
        trace[key]['replay']=steps
        hits=[k for k in AXES if abs(trial['parameters'].get('step_'+k,0.))>=.9999]
        row.update(cell=geom,replay=tuned,geometry_bounds=hits,
            delta=tuned['rw']-prior['rw'],replay_shift=tuned['train']-trial['train'],
            converged=all(v['converged'] for v in (trial,prior,tuned)))
        rows.append(dict(subset=key,**geom,train_n=tuned['train_n'],test_n=tuned['test_n'],
            Rw_input=prior['rw'],Rw_candidate=tuned['rw'],change_pp=row['delta'],
            train_input=prior['train'],train_proposal=trial['train'],train_replay=tuned['train'],
            converged=row['converged'],cell_limits=' '.join(hits),fit_limits=' '.join(tuned['bounds']),
            scale=tuned['scale'],**tuned['parameters']))
        series.extend([before[key],calc,y-calc]);head.extend([key+'_input',key+'_ase',key+'_residual'])
        mask=[slice(None),(r>=4.15)&(r<=5.85),r>=7.5,(r>=8.85)&(r<=12.15)][i]
        note=(f"{LABELS[key]} · 输入 {prior['rw']:.3f}% → 微调 {tuned['rw']:.3f}%（{row['delta']:+.3f} 个百分点）。"
              +('\n仅用训练区调整 CIF 并定标。' if i else '\n原始 CIF 未覆盖。')
              +f"\n\na = b = {geom['a']:.6f} Å\nc = {geom['c']:.6f} Å\nO 4f z = {geom['z']:.7f}\n"
              +f"结构触边 {', '.join(hits) or '无'}，配对触边 {', '.join(tuned['bounds']) or '无'}。")
        if not row['converged']:note+='\n有阶段未收敛，结果仅供排查。'
        if abs(row['replay_shift'])>.01:note+='\n插值与 CIF 回算偏差超过 0.01 个百分点，请收窄微调范围。'
        p=page('ASE · '+LABELS[key],r[mask],'r (Å)','G*(r) (a.u.)' if t['relative'] else 'G(r) (a.u.)',
               note,Observed=y[mask],Original=before[key][mask],**{'ASE candidate':calc[mask]})
        if i:p['region']=[float(r[split[1]][0]),float(r[split[1]][-1])]
        else:
            (folder/'ASE_P1.cif').write_text(cand['cif'],encoding='utf8')
            diff=page('ASE · 全段残差',r,'r (Å)','Observed - calculated',
                '两条曲线为实测减计算。使用相同的 √3、2 × 2 或随机排列假设、同窗与相同配对参数范围。'
                'CIF 描述平均晶体，局部修正与层间混合保存在 parameters.csv。用普通 F9 读取 CIF 不会复现专用模型。',
                Original=y-before[key],Candidate=y-calc)
        pages.append(p)
    pages.append(diff)
    worse=[LABELS[k] for k in list(stats)[1:] if stats[k]['delta']>0]
    title='、'.join(worse)+'误差增大。保留原结构作对照。' if worse else '三项留出均未变差。仍需独立数据验证。'
    pages[0]['summary']+='\n\n'+title+'\nASE 生成受约束结构，未做能量弛豫。'
    with (folder/'parameters.csv').open('w',encoding='utf-8-sig',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (folder/'atg_trace.json').write_bytes(P.encode(trace))
    np.savetxt(folder/'profiles.csv',np.column_stack(series),header=','.join(head),delimiter=',',fmt='%.16g',comments='')
    return dict(metrics=dict(ase_version=candidates[0]['version'],pattern=pattern,original=grid.cell,
        stencil=len(nodes),results=stats,model=candidates[0]),pages=pages)
