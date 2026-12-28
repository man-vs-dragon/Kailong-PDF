"""Joint PDF and Bragg objective on one shared symmetry-aware parameter set."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import numpy as np
import bragg_input
import manual
import project as P
import qwindows
import pairs40


def defaults():
    def field(label,unit,value,lo,hi):
        return dict(label=label,unit=unit,value=value,min=lo,max=hi,free=False)
    return {
        'qbroad':field('PDF 相对展宽','',0.,0.,.025),
        'delta1':field('相关运动 δ₁','Å',0.,0.,4.),
        'delta2':field('相关运动 δ₂','Å²',0.,0.,8.),
        'size_ab':field('横向相干直径','Å',0.,0.,5000.),
        'size_c':field('轴向相干直径','Å',0.,0.,5000.),
        'strain_ab':field('横向微应变','',0.,0.,.02),
        'strain_c':field('轴向微应变','',0.,0.,.02),
        'fault':field('层间失配概率','',0.,0.,.5),
        'layer_step':field('晶胞层数','',2.,1.,32.),
        'bragg_res':field('Bragg 相对分辨宽度','',.00235,.0005,.008),
        'bragg_eta':field('洛伦兹比例','',.2,0.,1.),
        'p2_local':field('P2 近邻模型','',0.,0.,1.),
        'mn_o':field('Mn–O 中心','Å',1.92,1.82,2.02),
        'mg_o':field('Mg–O 中心','Å',2.05,1.94,2.20),
        'mo_sigma':field('第一壳标准差','Å',.075,.025,.2),
    }


def make(g, fresh=False):
    if not fresh and g.get('joint_config'):return deepcopy(g['joint_config'])
    model=deepcopy(g['settings'].get('manual'))
    if model:
        if P.current(g) and not P.modified(g):
            model=manual.adopt(model,P.current(g)['data']['series'][0])
    else:model=manual.make(g)
    source=bragg_input.from_group(g)
    low,high=bragg_input.limits(source)
    cfg=dict(schema=1,manual=model,micro=defaults(),bragg=source,weight=.5 if source else 0.,
             dmin=low,dmax=high,background=4,exclude_d=[],elastic_gpa=0.,pairs=[],axis=[0,0,1],order=[])
    if source:
        for name in ('bragg_res','bragg_eta'):cfg['micro'][name]['free']=True
    return cfg


def _data(g,cfg):
    import userfit
    P.validate(g['settings'],'single')
    source=cfg['bragg']
    info=g.get('spectrum',{}).get('info',{})
    if isinstance(source,dict) and info.get('run') and source.get('run') and info['run']!=source['run']:
        raise ValueError('Bragg 与 PDF 的 GPPD 测次编号不同，请核对样品。')
    s=g['settings']
    with TemporaryDirectory() as td:
        path=Path(td)/'obs.gr'
        path.write_text(qwindows.observation(g),encoding='utf8')
        r,y=userfit._read_gr(path,s['rmin'],s['rmax'])
    keep=manual.training_mask(r,cfg['manual'])
    if np.linalg.norm(y[keep])<1.e-14:raise ValueError('PDF 训练区没有可用信号。')
    if source is None:
        if cfg['weight'] or cfg['exclude_d']:raise ValueError('请先加载 Bragg 谱，或将其权重置零并清空 d 留出区间。')
        return (r,y,keep),None
    d,obs,sd=bragg_input.arrays(source)
    if source['profile']=='tof' and g['probe']!='neutron':
        raise ValueError('固定角 TOF 强度要求中子探针。')
    sel=(d>=cfg['dmin'])&(d<=cfg['dmax'])
    if np.sum(sel)<25:raise ValueError('Bragg 区间至少需要 25 个实测点。')
    d=d[sel];obs=obs[sel];sd=sd[sel] if sd is not None else None
    train=manual.training_mask(d,dict(exclude=cfg['exclude_d'],params={}))
    if np.linalg.norm(obs[train])<1.e-14:raise ValueError('Bragg 训练区没有可用信号。')
    return (r,y,keep),(d,obs,sd,train)


def _prepare(g,cfg):
    from manual import _number as num
    if not isinstance(cfg,dict):raise ValueError('联合精修需要 JSON 对象。')
    expected={'schema','manual','micro','bragg','weight','dmin','dmax','background','exclude_d'}
    if not expected<=set(cfg)<=expected|{'elastic_gpa','axis','pairs','order'} or type(cfg['schema'])!=int or cfg['schema']!=1:
        raise ValueError('联合配置字段或版本有误，请从当前数据重新生成。')
    e=cfg.get('elastic_gpa',0.)
    if (not all(num(z) for z in (e,cfg['weight'],cfg['dmin'],cfg['dmax'])) or not 0<=e<=1000
            or not 0<=cfg['weight']<1 or not 0<cfg['dmin']<cfg['dmax']
            or type(cfg['background'])!=int or not 0<=cfg['background']<=10):
        raise ValueError('检查 Bragg 权重 [0, 1)、正 d 区间、背景阶数 0–10 和模量 0–1000 GPa。')
    if not isinstance(cfg['exclude_d'],list) or any(not isinstance(t,list) or len(t)!=2 or
            not all(map(num,t)) or not 0<t[0]<t[1] for t in cfg['exclude_d']):
        raise ValueError('请按递增的正数填写 d 留出区间。')
    m=cfg['micro']
    fields=defaults()
    if not isinstance(m,dict) or set(m)!=set(fields):raise ValueError('微结构参数不完整或含未知字段。')
    p=manual.Parameters(cfg['manual'],g['probe'])
    free=p.free.copy()
    active=set()
    values=p.start.copy()
    notes=[]
    for key,z in m.items():
        if (not isinstance(z,dict) or set(z)!=set(fields[key]) or type(z['free'])!=bool or
                not all(num(z[f]) for f in ('value','min','max')) or z['unit']!=fields[key]['unit']
                or not isinstance(z['label'],str) or not 0<=z['min']<z['max'] or not z['min']<=z['value']<=z['max']):
            raise ValueError(f'{key} 的初值、单位或边界有误，请确认下限 ≤ 初值 ≤ 上限。')
        cap={'fault':.5,'bragg_eta':1.,'strain_ab':.1,'strain_c':.1,'qbroad':.1,'bragg_res':.1}.get(key)
        if cap is not None and z['max']>cap:raise ValueError(f'{key} 上限不能大于 {cap:g}。')
        if key=='layer_step' and (z['free'] or z['value']<1 or not float(z['value']).is_integer()):
            raise ValueError('晶胞层数应为固定的正整数。')
        if key=='p2_local' and (z['free'] or z['value'] not in (0,1)):
            raise ValueError('P2 近邻开关仅可固定为 0 或 1。')
        if key in ('mn_o','mg_o','mo_sigma') and z['min']<=0:
            raise ValueError('P2 第一壳中心和标准差的下限需大于零。')
        if key.startswith('size_') and (z['free'] or z['value']) and (z['value']<=0 or (z['free'] and z['min']<=0)):
            raise ValueError(f'{key} 为直径，释放时初值和下限均须为正。零值仅用于关闭该项。')
        if key=='bragg_res' and (z['value']<=0 or z['free'] and z['min']<=0):
            raise ValueError('Bragg 仪器宽度及释放时的下限须为正。')
        if key.startswith('bragg_') and z['free'] and not cfg['weight']:
            raise ValueError('Bragg 权重为零时请固定仪器宽度和洛伦兹比例。')
        if z['free']:free.append(key)
        if z['free'] or z['value']:active.add(key)
        values[key]=z['value']
    if {'delta1','delta2'}<=active:raise ValueError('δ₁ 与 δ₂ 强相关，请仅选一项，另一项固定为 0。')
    if values['p2_local']:
        if len(p.crystals)!=1 or g['probe']!='neutron' or any(
                k.endswith('.occ') and p.matrix[i].any() for k,i in p.index.items()):
            raise ValueError('P2 近邻模式需要单相中子谱和固定组成。')
        from types import SimpleNamespace
        from layerlab import _structure
        crystal=p.crystals['p1']
        def coords(label):
            return np.asarray([values['p1.'+label+'.'+u] for u in 'xyz'])
        sites=[((M@coords(lbl)+t)%1.,el,values['p1.'+lbl+'.occ']) for lbl,el,M,t in crystal.expanded]
        cell=[values['p1.'+k] for k in ('a','b','c','alpha','beta','gamma')]
        _structure(SimpleNamespace(cell=cell,sym=crystal.sym,expanded=sites))
        if len(crystal.sites)!=5 or not 2.5<cell[0]<3.3 or not 9.<cell[2]<13.:
            raise ValueError('请使用含 5 个独立位点的 P2 六方常规单胞。')
        notes.append('P2 条件模型排除同层最近 Na 配对。两个有效中心属于 Mn–O 和 Mg–O，不能据此确认 Mn–O 分裂。')
    elif set(free).intersection(('mn_o','mg_o','mo_sigma')):
        raise ValueError('释放 Mn–O、Mg–O 或第一壳宽度前，请先开启 P2 近邻模型。')
    if {'strain_c','strain_ab'}<=set(free) and 'qbroad' in free and ('bragg_res' in free or not cfg['weight']):
        raise ValueError('仪器展宽和双向微应变存在简并。请固定 PDF 或 Bragg 仪器展宽，优先采用标样值。')
    if {'strain_c','strain_ab','bragg_res'}<=set(free):
        notes.append('Bragg 单域不能分离仪器宽度与双向应变，须依赖 PDF 约束。')
    if {'size_c','fault'}<=set(free):notes.append('层间失配与沿 c 的有限尺寸都影响衰减，请分别固定后对照。')
    if active.intersection({'size_c','size_ab','strain_c','strain_ab','fault'}):
        notes.append('尺寸与应变按所选晶向与其垂直平面区分，所有相共用。层间失配只近似描述 PDF 跨层衰减。')
    pairs40.direction(cfg)
    shells=pairs40.validate(g,cfg,p)
    pairs40.check_order(g,cfg,p)
    local,_=pairs40.parameter_table(cfg)
    for key,spec in local.items():
        values[key]=spec['value']
        if spec['free']:free.append(key)
    if shells:
        notes.append('局部距离与宽度仅修改 PDF。导出的平均 CIF 和配位角保留晶体学几何。')
        if any(len(s)>1 for s in shells):notes.append('一条规则覆盖多个几何壳层，它们将共用一个中心。')
    if cfg.get('order'):notes.append('短程有序 α 是选定混占子晶格的统计配对模型，仅约束 PDF。')
    if qwindows.scope(g)=='相对 G*':notes.append('相对 G*，不可据此单独确定组成或绝对位移。')
    if cfg['bragg'] and g.get('spectrum',{}).get('kind')=='gppd':
        notes.append('关联测次的 Bragg 与 PDF 共享原始信息，联合权重属于模型选择，留出仅检验域内预测。')
    pdf,br=_data(g,cfg)
    if br and br[2] is None:notes.append('Bragg 未提供标准差，采用等点权重。')
    if br and cfg['weight'] and not any(k not in ('qdamp','delta1','delta2','qbroad','fault','bragg_res','bragg_eta',
                                                    'mn_o','mg_o','mo_sigma')
                                          and k not in local and not k.endswith(('.scale','.sigma')) for k in free):
        notes.append('当前没有由两个域同时约束的自由参数。')
    report=dict(free=free,values=values,n_pdf=int(pdf[2].sum()),n_bragg=int(br[3].sum()) if br else 0,notes=notes,
                shells=shells,axis=cfg.get('axis',[0,0,1]))
    return p,pdf,br,report


def validate(g,cfg):
    return _prepare(g,cfg)[-1]

def _diagnose(J,keys):
    if not keys:return 0,None,[],[]
    norms=np.linalg.norm(J,axis=0)
    use=norms>max(1.e-14,norms.max()*1.e-12)
    Z=np.divide(J,norms,out=np.zeros_like(J),where=use)
    s=np.linalg.svd(Z,compute_uv=False)
    rank=int((s>s[0]*1.e-7).sum())
    C=Z.T@Z
    pairs=[(keys[i],keys[j],float(C[i,j])) for i,j in zip(*np.where(np.triu(abs(C),1)>.98))]
    return rank,float(s[0]/s[-1]) if rank==len(keys) else None,pairs,s.tolist()


class Problem:
    """Joint least squares with profiled Bragg nuisance terms and a shared crystal."""
    def __init__(self,g,cfg):
        from bragg35 import Bragg
        from micro35 import Model
        import atg_solver
        p,self.pdf,self.br,self.report=_prepare(g,cfg)
        self.params=p
        self.cfg=cfg
        self.keys=self.report['free']
        self.weight=w=cfg['weight']
        self.n=len(p.free)
        self.extra=self.keys[self.n:]
        r,y,keep=self.pdf
        local,self.aliases=pairs40.parameter_table(cfg)
        self.specs={**cfg['micro'],**local}
        self.model=Model(p,r,g['settings'],g['probe'],self.specs,cfg)
        if self.br:
            d,o,sd,train=self.br
            self.instrument=Bragg(p,g['probe'],d,o,sd,dict(profile=cfg['bragg']['profile'],
                                 background=cfg['background'],train=train,axis=pairs40.direction(cfg)))
        def add(a,field):
            return np.r_[a,[self.specs[k][field] for k in self.extra]]
        self.lower=add(p.lo,'min')
        self.upper=add(p.hi,'max')
        self.start=add(p.x,'value')
        ref=dict(qbroad=.003,strain_ab=.002,strain_c=.002,delta1=1.,delta2=2.,size_ab=150.,
                 mn_o=.04,mg_o=.04,mo_sigma=.03,
                 size_c=150.,bragg_res=.002,bragg_eta=.15,fault=.04)
        scale=np.r_[manual._scales(p),[ref.get(k,.15 if k.endswith('.alpha') else .04) for k in self.extra]]
        self.square=np.array([(i<self.n and k.split('.')[-1] in ('qdamp','sigma') and
                       np.count_nonzero(p.matrix[:,i])==1) or k in ('strain_ab','strain_c','qbroad')
                       for i,k in enumerate(self.keys)],bool)
        self.x0,self.lo,self.hi,self.scale=[a.copy() for a in (self.start,self.lower,self.upper,scale)]
        for t in (self.x0,self.lo,self.hi,self.scale):t[self.square]**=2
        self.scale=np.minimum(self.scale,self.hi-self.lo)
        self.tan=atg_solver.Tangent(self.model.grid.H[keep],y[keep],np.ones(keep.sum()),self.forward,
                                    self.scale,fixed=1.,capacity=cfg['manual']['capacity']/100,q_bits=8)
        self.last=None

    def physical(self,z):
        x=z.copy()
        x[self.square]=np.sqrt(np.maximum(z[self.square],0.))
        return x

    def values(self,z):
        x=self.physical(z)
        m={k:s['value'] for k,s in self.specs.items()}
        m.update(zip(self.extra,x[self.n:].tolist()))
        for key,owner in self.aliases.items():m[key]=m[owner]
        return self.params.values(x[:self.n]),m

    def forward(self,z):
        x=self.physical(z)
        x[self.square]=np.maximum(x[self.square],1.e-14)
        fq,J,env,log=self.model.forward(x)
        chain=np.ones(len(x))
        chain[self.square]=.5/x[self.square]
        keep=self.pdf[2]
        return fq,J*chain,env[keep],log[keep]*chain

    def diffraction(self,z,details=False):
        return self.instrument.evaluate(*self.values(z),details=details)

    def residual(self,z):
        pdf=self.tan.value(z)
        if not self.weight:return pdf
        if self.last is None or not np.array_equal(z,self.last):
            self.bres=self.diffraction(z)['residual'][self.br[3]]
            self.last=z.copy()
        return np.r_[np.sqrt(1.-self.weight)*pdf,np.sqrt(self.weight)*self.bres]

    def _bj(self,z):
        # Difference only the cheap profiled Bragg block. Respect effective
        # bounds and use variance coordinates for strain at a zero start.
        self.residual(z)
        J=np.zeros((len(self.bres),len(z)))
        for i,k in enumerate(self.keys):
            if k in self.aliases:continue
            if k in ('delta1','delta2','qbroad','fault','mn_o','mg_o','mo_sigma'):continue
            if i<self.n:
                affected=np.flatnonzero(self.params.matrix[:,i])
                if all(self.params.names[j].split('.')[-1] in ('sigma','qdamp','scale') for j in affected):
                    continue
            h=max(self.scale[i]*2.e-5,abs(z[i])*1.e-7,1.e-13)
            a=max(self.lo[i],z[i]-h)
            b=min(self.hi[i],z[i]+h)
            def at(value):
                if value==z[i]:return self.bres
                x=z.copy()
                x[i]=value
                return self.diffraction(x)['residual'][self.br[3]]
            J[:,i]=(at(b)-at(a))/(b-a)
        return J

    def jac(self,z,exact=True):
        pdf=self.tan.jac(z,exact=exact)
        if not self.weight:return pdf
        return np.vstack((np.sqrt(1.-self.weight)*pdf,np.sqrt(self.weight)*self._bj(z)))

    def optimize(self,progress,preview):
        from scipy.optimize import least_squares
        settings=self.cfg['manual']
        cap=settings['capacity']
        limit=settings['max_nfev']
        def step(z,n,exact):
            def jac(x):
                calls=self.tan.calls
                msg='完整导数' if exact else 'ATG 预算'
                progress(min(91,8+int(83*calls/limit)),f'{msg}  ·  第 {calls} 次计算')
                return self.jac(x,exact)
            return least_squares(self.residual,z,jac=jac,x_scale=self.scale,bounds=(self.lo,self.hi),
                                 loss=settings['loss'],f_scale=.02/np.sqrt(self.pdf[2].sum()),
                                 max_nfev=n,ftol=1.e-8,xtol=1.e-9,gtol=1.e-9)
        z=self.x0
        if not self.keys or preview:
            return z,None if preview else True
        if cap<100:
            z=step(z,min(8,limit//3),False).x
        fit=step(z,max(1,limit-self.tan.calls),True)
        return fit.x,bool(fit.success)


def _score(obs,calc,mask,sd=None):
    weight=1 if sd is None else 1/sd[mask]
    return manual._rw(obs[mask]*weight,calc[mask]*weight)


def _table(path,headers,rows):
    with path.open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(headers)
        w.writerows(rows)


def run(g,cfg,folder,progress,preview=False):
    import atg_solver
    root=Path(folder)
    root.mkdir(parents=True,exist_ok=True)
    progress(1,'检查区间、测次与共享结构')
    fit=Problem(g,cfg)
    progress(6,'构建周期原子对与 Bragg 反射')
    init=fit.residual(fit.x0)
    start_loss=float(np.linalg.norm(init)*100)
    z,ok=fit.optimize(progress,preview)
    progress(92,'检查两域残差与完整导数')
    residual=fit.residual(z)
    keys=fit.keys
    J=fit.jac(z)
    rank,cond,pairs,sv=_diagnose(J,keys)
    vals,m=fit.values(z)
    final={**vals,**m}
    x=fit.physical(z)
    bounds=[k for k,v,lo,hi,sq in zip(keys,x,fit.lower,fit.upper,fit.square)
            if min(v-lo,hi-v)<1.e-6*max(1.,abs(v)) or sq and lo==0 and v<1.e-5]
    notes=fit.report['notes']
    if ok is False:notes.append('未达到收敛条件，请检查初值、强相关和计算上限。')
    if bounds:notes.append('接近边界 '+', '.join(bounds))
    if rank<len(keys):notes.append('联合导数秩亏，建议固定冗余项或用外部约束。')
    if pairs:notes.append('导数强相关 '+', '.join(a+' / '+b for a,b,c in pairs[:5]))
    if cond and cond>1.e4:notes.append('归一化导数条件数较大，建议检查约束与初值。')
    if m['fault']:notes.append('失配概率按跨层失相干近似，不能直接作为特定堆垛序列的层错率。')
    if m['bragg_res'] and fit.br:notes.append('Bragg 按对称伪 Voigt 近似，仪器展宽与微应变需用标样解耦。')
    E=cfg.get('elastic_gpa',0.)
    stress={k:1000*E*m['strain_'+k] for k in ('ab','c')} if E else None
    if stress:notes.append('E × RMS 微应变仅给出假定单轴弹性响应下的等效量级，不能判断应力符号。')
    phases=list(fit.params.crystals)
    r,y,keep=fit.pdf
    profiles=fit.model.curves(x)
    calc=profiles.sum(axis=0)
    pdf=dict(r=r.tolist(),obs=y.tolist(),calc=calc.tolist(),diff=(y-calc).tolist(),train=keep.tolist(),
             phases={k:v.tolist() for k,v in zip(phases,profiles)})
    np.savetxt(root/'pdf_profile.csv',np.column_stack([r,y,calc,y-calc,keep,*profiles]),delimiter=',',
               fmt='%.16g',header='r,obs,calc,diff,train,'+','.join(phases),comments='')
    br=None
    bragg_scores=[None]*3
    if fit.br:
        d,o,sd,t=fit.br
        b=fit.diffraction(z,True)
        pred=b['calc']
        bragg_scores=[_score(o,pred,mask,sd) for mask in (np.ones_like(t),t,~t)]
        br=dict(d=d.tolist(),obs=o.tolist(),calc=pred.tolist(),diff=(o-pred).tolist(),
                bkg=b['bkg'].tolist(),train=t.tolist(),sd=sd.tolist() if sd is not None else None,
                coefficients=b['background_coefficients'],scales=b['scales'],reflections=b['reflections'],
                phases={k:row.tolist() for k,row in b['components'].items()})
        if any(s==0 for s in b['scales'].values()):notes.append('存在 Bragg 尺度为零的相，请检查峰位、区间和物相。')
        if not b['reflections']:notes.append('当前 d 范围内没有模型反射，Bragg 分支仅含背景。')
        sdcol=sd if sd is not None else np.ones(len(d))
        np.savetxt(root/'bragg_profile.csv',np.column_stack([d,o,pred,o-pred,sdcol,t,b['bkg'],*b['components'].values()]),
                   delimiter=',',fmt='%.16g',comments='',header='d,obs,calc,diff,sd,train,background,'+','.join(phases))
        names='phase h k l d multiplicity f2 intensity fwhm'.split()
        _table(root/'reflections.csv',names,([a[k] for k in names] for a in b['reflections']))
    for pid,crystal in fit.params.crystals.items():
        (root/f'refined_{pid}.cif').write_text(crystal.render(pid,vals),encoding='utf8')
    catalog={**cfg['manual']['params'],**fit.specs}
    tab=[]
    for k,s in catalog.items():
        mode='free' if k in keys else 'linked' if s.get('tie') else 'fixed'
        a,b=(fit.lower[keys.index(k)],fit.upper[keys.index(k)]) if k in keys else (s['min'],s['max'])
        tab.append([k,s['unit'],fit.report['values'][k],final[k],mode,a,b,k in bounds])
    _table(root/'parameters.csv',['key','unit','initial','value','mode','lower','upper','at_bound'],tab)
    summary=dict(fit.report,values=final,preview=bool(preview),converged=ok,rank=rank,condition=cond,
                 bounds=bounds,correlations=pairs,singular_values=sv,pdf_rw=manual._rw(y,calc),
                 pdf_train=_score(y,calc,keep),pdf_holdout=_score(y,calc,~keep),
                 bragg_rwp=bragg_scores[0],bragg_train=bragg_scores[1],bragg_holdout=bragg_scores[2],
                 weight=cfg['weight'],joint_initial=start_loss,joint_score=float(np.linalg.norm(residual)*100),
                 stress_scale_mpa=stress,atg=atg_solver.summarize(fit.tan.trace),
                 evaluations=fit.tan.calls,scope=qwindows.scope(g),loss=cfg['manual']['loss'],
                 ranges={k:g['settings'].get(k,'rectangle') for k in ('qmin','qmax','window','rmin','rmax')},
                 probe=g['probe'],version=P.VERSION)
    if br:summary.update(bragg_scales=br['scales'],weighted=sd is not None)
    if cfg.get('pairs') or cfg.get('order'):
        # Show the marginal contribution of the local model at fixed shared
        # parameters. This is a difference curve, not a separately refitted Rw.
        from micro35 import Model
        baseline=Model(fit.params,r,g['settings'],g['probe'],cfg['micro'],
                       dict(micro=cfg['micro'],axis=fit.report['axis']))
        average=baseline.curves(x[:fit.n+len(baseline.fields)]).sum(axis=0)
        pdf['average']=average.tolist()
        pdf['local_change']=(calc-average).tolist()
        np.savetxt(root/'local_effect.csv',np.column_stack((r,y,average,calc,calc-average,keep)),delimiter=',',
                   fmt='%.16g',header='r,obs,average_same_parameters,local_calc,local_change,train',comments='')
        summary['angles']=angles=pairs40.angles(fit.params,cfg,final)
        if angles:_table(root/'angles.csv',list(angles[0]),(rec.values() for rec in angles))
        records=[]
        for i,(rule,match) in enumerate(zip(cfg.get('pairs',[]),fit.report['shells']),1):
            exclude=rule.get('exclude',False)
            for site in match:
                records.append(dict(rule=i,**site,excluded=exclude,
                     center=None if exclude else final[f'pair{i}.center'],
                     width=None if exclude else final[f'pair{i}.width'],
                     center_link=rule['center']['link'],width_link=rule['width']['link']))
        summary['local_pairs']=records
        if records:_table(root/'local_pairs.csv',list(records[0]),(rec.values() for rec in records))
        order=[dict(phase=rule['phase'],sites=' '.join(rule['sites']),lo=rule['lo'],hi=rule['hi'],
                    alpha=final[f'order{i}.alpha']) for i,rule in enumerate(cfg.get('order',[]),1)]
        summary['order']=order
        if order:_table(root/'short_range_order.csv',list(order[0]),(rec.values() for rec in order))
    for name,obj in [('atg_steps',fit.tan.trace),('config',cfg),('diagnostics',summary)]:
        (root/(name+'.json')).write_bytes(P.encode(obj))
    progress(100,'计算完成')
    return dict(summary=summary,pdf=pdf,bragg=br)


def adopt(cfg,result):
    out=deepcopy(cfg)
    values=result['summary']['values']
    for k,v in {**out['manual']['params'],**out['micro']}.items():
        v['value']=values[k]
    pairs40.assign(out,values)
    return out


def append(g,cfg,result,folder):
    step=dict(data=result,settings=deepcopy(cfg),when=P.stamp(),files=P.pack(Path(folder)))
    g.setdefault('joint_runs',[]).append(step)
    g['joint_config']=adopt(cfg,result)
    return step
