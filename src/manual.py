"""Parameter model shared by the wx editor, JSON interface and fit worker."""
from copy import deepcopy
import math
import re

import numpy as np


def _item(label,unit,x,lo,hi):
    return dict(label=label,unit=unit,value=x,min=lo,max=hi,free=True,lock='',tie=None)


def add_phase(cfg,cif_text,name,probe):
    from crystal_edit import Structure
    structure=Structure(cif_text,probe)
    pid='p'+str(1+max((int(z['id'][1:]) for z in cfg['phases']),default=0))
    specs=structure.specs(pid)
    specs[pid+'.sigma']=_item('配对 σ','Å',.08,0.,.50)
    specs[pid+'.scale']=_item('强度尺度','',1. if pid=='p1' else .1,0.,1.e8)
    cfg['phases'].append(dict(id=pid,name=name or pid,cif=cif_text))
    cfg['params'].update(specs)
    return pid


def remove_phase(cfg,pid):
    if pid=='p1' or pid not in [p['id'] for p in cfg['phases']]:
        raise ValueError('首相不可移除。请保留至少一个晶相。')
    prefix=pid+'.'
    for k,p in cfg['params'].items():
        if not k.startswith(prefix) and p['tie'] and p['tie']['source'].startswith(prefix):
            raise ValueError(f'{k} 依赖该相，请先取消关联。')
    cfg['params']={k:v for k,v in cfg['params'].items() if not k.startswith(prefix)}
    cfg['phases']=[p for p in cfg['phases'] if p['id']!=pid]


def make(g):
    """Initialize from the unmodified CIF and an available ordinary fit."""
    import project as P
    cfg=dict(schema=1,max_nfev=60,loss='linear',capacity=80.,exclude=[],phases=[],
             params={'qdamp':_item('Qdamp','Å⁻¹',.025,0.,.3)})
    add_phase(cfg,g['cif'],g.get('cif_name','CIF'),g.get('probe','xray'))
    tr=P.current(g)
    if tr and not P.modified(g):
        values=tr['data']['series'][0]
        if 'manual' not in values:
            v=values['values']
            for k,field in cfg['params'].items():
                if k in ('p1.a','p1.b','p1.c'):
                    field['value']*=v['s']
                    field['min']=min(field['min'],field['value']*.99)
                    field['max']=max(field['max'],field['value']*1.01)
                if k in ('qdamp','p1.sigma','p1.scale'):
                    field['value']=float(v[k.split('.')[-1]])
                    field['max']=max(field['max'],field['value']*2)
    return cfg


def adopt(cfg,trace):
    result=deepcopy(cfg)
    sources=trace.get('manual',{}).get('values',{})
    if set(sources)!=set(cfg['params']):
        raise ValueError('计算记录与当前模型的参数不同，请恢复对应历史或重新精修。')
    for k,p in result['params'].items():
        p['value']=sources[k]
    return result


def _number(x):
    return type(x) in (int,float) and math.isfinite(x)


def _plain(d,keys,context):
    if not isinstance(d,dict) or set(d)!=set(keys):
        raise ValueError(f'{context} 字段不完整或含未知项，应包含 '+', '.join(keys))


class Parameters:
    """Reduce an acyclic affine constraint graph to independent bounded coordinates."""
    def __init__(self,cfg,probe):
        from crystal_edit import Structure
        if not isinstance(cfg,dict):
            raise ValueError('需要手动精修参数对象。')
        _plain({k:v for k,v in cfg.items() if k!='exclude'},
               ('schema','params','phases','capacity','max_nfev','loss'),'模型')
        if type(cfg['schema'])!=int or cfg['schema']!=1 or not isinstance(cfg['params'],dict) or not isinstance(cfg['phases'],list) or not cfg['phases']:
            raise ValueError('配置版本应为 1，至少需要一个晶相和参数表。')
        if cfg['loss'] not in ('linear','soft_l1') or type(cfg['max_nfev'])!=int or not 5<=cfg['max_nfev']<=500:
            raise ValueError('损失应为 linear 或 soft_l1，计算上限为 5–500 的整数。')
        if not _number(cfg['capacity']) or not 50<=cfg['capacity']<=100:
            raise ValueError('ATG 秩保底应为 50–100%。')
        if not isinstance(cfg.get('exclude',[]),list):
            raise ValueError('留出范围应为区间列表。')
        for interval in cfg.get('exclude',[]):
            if not isinstance(interval,list) or len(interval)!=2 or not all(map(_number,interval)) or not 0<=interval[0]<interval[1]:
                raise ValueError('请按从小到大的正数填写每段留出范围。')
        self.crystals={}
        template={'qdamp':_item('Qdamp','Å⁻¹',.025,0.,.3)}
        for phase in cfg['phases']:
            _plain(phase,('id','name','cif'),'晶相')
            pid=phase['id']
            if not isinstance(pid,str) or not re.fullmatch(r'p[1-9]\d*',pid) or pid in self.crystals or (not self.crystals and pid!='p1'):
                raise ValueError('晶相编号从 p1 开始，必须唯一。')
            if not all(isinstance(phase[t],str) and phase[t].strip() for t in ('name','cif')):
                raise ValueError('请提供相名称与 CIF 文本。')
            crystal=self.crystals[pid]=Structure(phase['cif'],probe)
            template.update(crystal.specs(pid))
            template[pid+'.sigma']=_item('配对 σ','Å',.08,0.,.5)
            template[pid+'.scale']=_item('强度尺度','',1.,0.,1.e8)
        params=cfg['params']
        if set(params)!=set(template):
            raise ValueError('参数表与 CIF 不一致，检查 '+', '.join(sorted(set(template)^set(params))[:6]))
        self.names=list(params)
        self.index={k:i for i,k in enumerate(params)}
        self.free=[]
        for k,p in params.items():
            default=template[k]
            _plain(p,default.keys(),k)
            if p['lock']!=default['lock'] or p['unit']!=default['unit'] or not isinstance(p['label'],str):
                raise ValueError(f'{k} 的对称约束或单位与输入结构不一致。')
            if type(p['free'])!=bool or not all(_number(p[x]) for x in ('min','max','value')) or p['min']>=p['max']:
                raise ValueError(f'{k} 需要布尔开关、有限初值及递增的上下界。')
            if p['lock']:
                if p['tie']!=default['tie'] or p['free'] or (not p['tie'] and abs(p['value']-default['value'])>1.e-9):
                    raise ValueError(f"{k} 受{p['lock']}限制。")
            field=k.split('.')[-1]
            if field in ('occ','uiso','scale','sigma','qdamp') and p['min']<0 or field=='occ' and p['max']>1:
                raise ValueError(f'{k} 不能为负，占位率不能超过 1。')
            if field in ('a','b','c','alpha','beta','gamma') and (p['min']<=0 or (p['unit']=='°' and p['max']>=180)):
                raise ValueError(f'{k} 晶轴必须为正，晶角在 0 到 180° 之间。')
            if p['tie'] is not None:
                t=p['tie']
                _plain(t,('source','factor','offset'),k+' 关联')
                if (p['free'] or not isinstance(t['source'],str) or t['source'] not in params
                        or not _number(t['factor']) or not _number(t['offset'])):
                    raise ValueError(f'{k} 关联有误。关联项不能再独立释放。')
            elif p['free']:
                self.free.append(k)
        n=len(self.free)
        self.offset=np.zeros(len(params))
        self.matrix=np.zeros((len(params),n))
        self.x=np.array([params[k]['value'] for k in self.free],float)
        self.lo=np.array([params[k]['min'] for k in self.free],float)
        self.hi=np.array([params[k]['max'] for k in self.free],float)
        pending=set()
        seen=set()

        def resolve(k):
            i=self.index[k]
            if k in pending:raise ValueError(f'发现循环关联 {k}。')
            if k in seen:return i
            pending.add(k)
            p=params[k]
            if p['tie']:
                t=p['tie']
                j=resolve(t['source'])
                self.offset[i]=self.offset[j]*t['factor']+t['offset']
                self.matrix[i]=self.matrix[j]*t['factor']
            elif p['free']:self.matrix[i,self.free.index(k)]=1.
            else:self.offset[i]=p['value']
            pending.remove(k)
            seen.add(k)
            return i

        for k in params:resolve(k)
        if not np.all(np.isfinite(self.matrix)) or not np.all(np.isfinite(self.offset)):
            raise ValueError('关联表达式超出数值范围。')
        def restrict(k,a,row,low,high):
            ind=np.flatnonzero(row)
            if not low-1.e-10<=a+row@self.x<=high+1.e-10:
                raise ValueError(f'{k} 初始值或关联结果超出范围 {low:g} – {high:g}。')
            if len(ind)==1:
                j=ind[0]
                left,right=sorted(((low-a)/row[j],(high-a)/row[j]))
                self.lo[j]=max(self.lo[j],left)
                self.hi[j]=min(self.hi[j],right)
            elif len(ind) and a+np.maximum(row*self.lo,row*self.hi).sum()>high+1.e-9:
                raise ValueError(f'{k} 总占位可能超过 1，请设置互补关联或收紧上下界。')
        for k,p in params.items():
            i=self.index[k]
            restrict(k,self.offset[i],self.matrix[i],p['min'],p['max'])
        for pid,structure in self.crystals.items():
            for group in structure.mixed:
                indices=[self.index[pid+'.'+label+'.occ'] for label in group]
                restrict(pid+' '+' / '.join(group),self.offset[indices].sum(),self.matrix[indices].sum(axis=0),0.,1.)
        for i,k in enumerate(self.free):
            if not self.lo[i]<self.hi[i]:
                raise ValueError(f'{k} 无可变空间，请检查关联和共占总量或将其固定。')
        self.x=np.clip(self.x,self.lo,self.hi)
        self.start=self.values(self.x)
        for pid,crystal in self.crystals.items():
            crystal.check(pid,self.start)

    def values(self,x):
        return dict(zip(self.names,(self.offset+self.matrix@x).tolist()))


def validate(cfg,probe):
    return Parameters(cfg,probe).start


def training_mask(r,cfg):
    r=np.round(np.asarray(r,dtype=float),10)
    keep=np.ones(len(r),bool)
    for low,high in cfg.get('exclude',[]):
        take=(r>=low)&(r<=high)
        if not np.any(take):
            raise ValueError(f'留出区间 {low:g}–{high:g} Å 内没有数据。')
        keep[take]=False
    if keep.sum()<max(25,1+sum(p['free'] for p in cfg['params'].values())):
        raise ValueError('训练点不足，请减小留出范围或减少自由参数。')
    return keep


def _scales(p):
    scales=[]
    for k,x,lo,hi in zip(p.free,p.x,p.lo,p.hi):
        field=k.split('.')[-1]
        scale=dict(scale=max(abs(x),.01),qdamp=.025,uiso=.005,sigma=.05,occ=.1,
                   alpha=1.,beta=1.,gamma=1.,x=.01,y=.01,z=.01).get(field,.01*abs(x))
        scales.append(min(scale,hi-lo))
    return np.asarray(scales)


def optimize(model,y,keep,cfg,progress):
    """Exact full residuals with the shared ATG budget for initial Jacobians."""
    from scipy.optimize import least_squares
    import atg_solver
    p=model.params
    limit=cfg['max_nfev']
    cap=cfg['capacity']/100
    scales=_scales(p)
    # Width and damping enter as squares. Optimize their variances to keep
    # sensitivity at zero. Affine associations keep their original coordinates.
    squared=np.array([k.split('.')[-1] in ('sigma','qdamp') and
                      np.count_nonzero(p.matrix[:,i])==1 for i,k in enumerate(p.free)],bool)
    lo,hi,x=p.lo.copy(),p.hi.copy(),p.x.copy()
    for a in (lo,hi,x,scales):a[squared]**=2
    def physical(z):
        values=z.copy()
        values[squared]=np.sqrt(np.maximum(z[squared],0.))
        return values
    def forward(z):
        x=physical(z)
        x[squared]=np.maximum(x[squared],1.e-15)
        f,J,env,dlog=model.forward(x)
        chain=np.ones(len(x))
        chain[squared]=.5/x[squared]
        return f,J*chain,env[keep],dlog[keep]*chain
    target=y[keep]
    tangent=atg_solver.Tangent(model.grid.H[keep],target,np.ones(len(target)),forward,
                               scales,fixed=1.,capacity=cap,q_bits=8)
    def run(x,n,full):
        def jac(z):
            progress(min(90,10+int(80*tangent.calls/limit)),f'人工精修 · {tangent.calls} 次正演 · '+('完整导数' if full else 'ATG'))
            return tangent.jac(z,exact=full)
        return least_squares(tangent.value,x,bounds=(lo,hi),jac=jac,x_scale=scales,
                             max_nfev=n,loss=cfg['loss'],f_scale=.02/math.sqrt(len(target)),
                             ftol=1.e-9,xtol=1.e-9,gtol=1.e-10)
    if cap<1:
        first=run(x,min(8,limit//3),False)
        x=first.x
    res=run(x,max(1,limit-tangent.calls),True)
    res.x=physical(res.x)
    return res,tangent.trace,tangent.calls


def _rw(obs,calc):
    norm=np.linalg.norm(obs)
    return float(100*np.linalg.norm(obs-calc)/norm) if norm>1.e-14 else None


def _diagnose(model,x,keep):
    """Use exact data sensitivities, without a robust loss transformation."""
    free=model.params.free
    if not free:return 0,None,[],[]
    J=model.jacobian(x)[keep]
    norms=np.linalg.norm(J,axis=0)
    valid=norms>max(norms.max()*1.e-12,1.e-15)
    J[:,~valid]=0.
    J[:,valid]/=norms[valid]
    s=np.linalg.svd(J,compute_uv=False)
    rank=int(np.sum(s>1.e-7*s[0]))
    cond=float(s[0]/s[-1]) if rank==len(free) else None
    corr=J.T@J
    pairs=[]
    for i,j in zip(*np.where(np.triu(abs(corr),1)>.98)):
        pairs.append(dict(left=free[i],right=free[j],cosine=float(corr[i,j])))
    return rank,cond,pairs,s.tolist()


def fit(job,gr,root,progress):
    import csv
    import project as P
    import userfit as U
    import atg_solver
    from manual_kernel import Model
    s=job['settings']
    cfg=s['manual']
    probe=job.get('probe','xray')
    preview=job['preview']
    progress(2,'检查对称性、占位与参数关联')
    p=Parameters(cfg,probe)
    r,y=U._read_gr(gr,s['rmin'],s['rmax'])
    keep=training_mask(r,cfg)
    if np.linalg.norm(y[keep])<1.e-14:raise ValueError('训练区信号为零，不能拟合。')
    progress(7,'生成各相原子对和有限 Q 变换')
    model=Model(p,r,s,probe)
    x=p.x
    notes=[]
    trace=[]
    converged=None if preview else True
    calls=1
    if p.free and not preview:
        res,trace,calls=optimize(model,y,keep,cfg,progress)
        x=res.x
        converged=bool(res.success)
        if not converged:notes.append('未收敛。请检查起点、强相关项或增加计算上限后复算。')
    vals=p.values(x)
    progress(92,'检查完整导数和独立参数')
    profiles=model.curves(x)
    calc=profiles.sum(axis=0)
    rank,condition,pairs,sv=_diagnose(model,x,keep)
    bounds=[k for k,val,a,b in zip(p.free,x,p.lo,p.hi)
            if min(abs(val-a),abs(b-val))<1.e-6*max(1.,abs(val))
            or (a==0 and k.split('.')[-1] in ('qdamp','sigma') and val<1.e-4)]
    if rank<len(p.free):notes.append(f'雅可比秩为 {rank}/{len(p.free)}。请检查零阻尼、退化相和统一展宽与全部 Uiso 同时释放造成的简并。')
    if condition and condition>1.e4:notes.append('归一化导数矩阵条件数较大，参数估计不稳定。')
    if pairs:notes.append('灵敏度方向高度相关 '+', '.join(t['left']+' / '+t['right'] for t in pairs[:4]))
    if bounds:notes.append('接近边界 '+', '.join(bounds))
    if np.any(~keep):notes.append('留出段未参与参数优化。主图 Rw 使用全段，训练与留出误差分列。')
    if len(p.crystals)>1:notes.append('各相贡献线性叠加，相尺度不能直接解释为物相质量分数。')
    ph=[]
    for z,curve in zip(cfg['phases'],profiles):
        pid=z['id']
        text=p.crystals[pid].render(pid,vals)
        (root/f'refined_{pid}.cif').write_text(text,encoding='utf-8')
        (root/f'input_{pid}.cif').write_text(z['cif'],encoding='utf-8')
        ph.append(dict(id=pid,name=z['name'],scale=vals[pid+'.scale'],curve=curve.tolist()))
    rw=_rw(y,calc)
    details=dict(values=vals,free=p.free,converged=converged,bounds=bounds,rank=rank,
                 condition=condition,correlations=pairs,singular_values=sv,loss=cfg['loss'],
                 rw_train=_rw(y[keep],calc[keep]),rw_holdout=_rw(y[~keep],calc[~keep]),
                 training_points=int(keep.sum()),holdout_points=int((~keep).sum()),
                 evaluations=calls,atg=atg_solver.summarize(trace),phases=ph)
    record=dict(probe=probe,r=r.tolist(),obs=y.tolist(),calc=calc.tolist(),diff=(y-calc).tolist(),
                rw=rw,manual=details,params=vals,notes=notes,preview=preview,
                fixed=[k for k in p.names if k not in p.free],values=vals,
                ranges=dict(qmin=s['qmin'],qmax=s['qmax'],rmin=s['rmin'],rmax=s['rmax'],
                            window=s.get('window','rectangle')))
    if trace:record['atg_solver']=details['atg']
    (root/'atg_steps.json').write_bytes(P.encode([trace] if trace else []))
    (root/'manual_config.json').write_bytes(P.encode(adopt(cfg,record)))
    (root/'manual_diagnostics.json').write_bytes(P.encode(dict(details,rw_percent=rw,notes=notes,
        phases=[dict(id=v['id'],name=v['name'],scale=v['scale']) for v in ph])))
    np.savetxt(root/'manual_profile.csv',np.column_stack([r,y,calc,y-calc,keep,*profiles]),
               delimiter=',',fmt='%.16g',comments='',header='r,obs,calc,diff,train,'+','.join(p.crystals))
    with (root/'manual_parameters.csv').open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(['key','unit','initial','value','mode','lower','upper','source','factor','offset','at_bound','lock'])
        for k,row in cfg['params'].items():
            tie=row['tie'] or {}
            a,b=row['min'],row['max']
            if row['free']:
                j=p.free.index(k)
                a,b=p.lo[j],p.hi[j]
            w.writerow([k,row['unit'],p.start[k],vals[k],'linked' if tie else 'free' if row['free'] else 'fixed',
                        a,b,tie.get('source'),tie.get('factor'),tie.get('offset'),k in bounds,row['lock']])
    return record
