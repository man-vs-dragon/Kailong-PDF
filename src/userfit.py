"""Single-phase powder G(r) refinement with a tabulated periodic Debye kernel."""
from pathlib import Path
from fractions import Fraction
import json, math, os, re, sys
from itertools import product, combinations_with_replacement

app=Path(sys.executable).resolve().parent
for sub in ('GSAS-II','GSAS-II/GSASII'):
    if (app/sub).exists():sys.path.insert(0,str(app/sub))
if os.name=='nt' and (app/'Library/bin').exists():
    _dll=os.add_dll_directory(str(app/'Library/bin'))
import numpy as np
from scipy.fft import dst,next_fast_len
from scipy.interpolate import CubicSpline
import atg_solver
from scipy.special import expit
import CifFile
import cif40
# Load the element module first so GSASIIobj can construct its default P1 group.
from GSASII import GSASIIElem as EL, GSASIIlattice as LAT, GSASIIspc as SP

def _num(x):
    s=re.sub(r'\([0-9]+\)','',str(x).strip())
    return float(Fraction(s)) if '/' in s else float(s)

def _ops(t):
    xyz=t.lower().replace(' ','').split(',')
    if len(xyz)!=3:raise ValueError('仅支持三维晶体 CIF 对称操作')
    mat=np.zeros((3,3));trans=np.zeros(3)
    for i,expr in enumerate(xyz):
        parts=re.findall(r'[+-]?[^+-]+',expr)
        if not parts or ''.join(parts)!=expr:raise ValueError('无法读取 CIF 对称操作')
        for part in parts:
            sym=part.lstrip('+-')
            if sym in ('x','y','z'):mat[i,'xyz'.index(sym)]+=(-1 if part[0]=='-' else 1)
            else:trans[i]+=float(Fraction(part))
    if abs(np.linalg.det(mat))!=1:raise ValueError('无效的 CIF 对称矩阵')
    return mat,trans

def _list(x):
    return [x] if isinstance(x,str) else list(x)

def _factor(e,probe):
    if probe=='neutron':
        table=EL.atmdata.AtmBlens.get(e+'_',{})
        if 'SL' not in table or 'BW-LS' in table or table['SL'][1]!=0:
            raise ValueError(f'{e} 缺少适用的实数相干散射长度或需考虑共振与吸收，无法用当前中子近似。')
        return float(table['SL'][0])*10
    elif probe=='electron':
        ff=EL.atmdata.ElecFF.get('H' if e in ('D','T') else e)
        if not ff:raise ValueError(f'缺少电子散射因子 {e}')
        return ff
    elif probe=='xray':
        ff=[u for u in EL.GetFormFactorCoeff(e) if u['Symbol'].upper()==e.upper()]
        if not ff:raise ValueError(f'无中性原子 X 射线散射因子 {e}')
        return ff[0]
    else:raise ValueError('无法确定探针类型')

def _crystal(path,probe='xray'):
    return _expand_block(cif40.parse(cif40.decode(path)),probe)

def _expand_block(b,probe,source_rows=None):
    """Expand an asymmetric table, optionally retaining its row for each image."""
    cell=[_num(b['_cell_'+k]) for k in ('length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma')]
    if not (np.all(np.isfinite(cell)) and min(cell)>0 and max(cell[3:])<180):
        raise ValueError('CIF 晶胞参数无效')
    A,B=LAT.cell2AB(cell)
    if not np.linalg.det(A)>0:raise ValueError('CIF 晶胞体积无效')
    sym=b.get('_space_group_name_h-m_alt') or b.get('_symmetry_space_group_name_h-m')
    ops=b.get('_space_group_symop_operation_xyz') or b.get('_symmetry_equiv_pos_as_xyz')
    if ops:
        ops=[_ops(t) for t in _list(ops)]
        sym=sym or 'CIF symops'
    elif sym:
        sym=SP.StandardizeSpcName(sym) or sym
        err,sg=SP.SpcGroup(sym)
        if err:raise ValueError('GSAS-II 无法解析空间群，请在 CIF 中提供对称操作')
    else:raise ValueError('CIF 缺少空间群或对称操作')
    positions=list(zip(*[_list(b['_atom_site_fract_'+i]) for i in 'xyz']))
    elements=_list(b.get('_atom_site_type_symbol') or b['_atom_site_label'])
    occ=_list(b.get('_atom_site_occupancy',[1]*len(positions)))
    mult=_list(b.get('_atom_site_symmetry_multiplicity',[None]*len(positions)))
    if not len(occ)==len(elements)==len(positions)==len(mult):raise ValueError('CIF 原子表列长不一致')
    sites=[]; ffs={}
    for i,(pos,e,w,m) in enumerate(zip(positions,elements,occ,mult)):
        w=_num(w)
        if not 0<=w<=1:raise ValueError('CIF 占位率超出 [0,1]')
        if w==0:continue
        e=re.match(r'[A-Za-z]{1,2}',e.strip()).group().title()
        if probe is not None and e not in ffs:
            ffs[e]=_factor(e,probe)
        p=np.array(list(map(_num,pos)))
        if not np.isfinite(p).all():raise ValueError('CIF 原子坐标无效')
        pts=[M@p+t for M,t in ops] if ops else [x[0] for x in SP.GenAtom(p,sg)]
        unique=[]
        for pt in pts:
            if not any(np.max(abs((pt-v+.5)%1-.5))<2.e-5 for v in unique):unique.append(pt%1)
        if m is not None and m not in ('.','?') and _num(m)!=len(unique):
            raise ValueError(f'{e} 的对称展开与 CIF 多重性不一致')
        for pt in unique:
            sites.append((pt,e,w))
            if source_rows is not None:source_rows.append(i)
    if not sites:raise ValueError('CIF 未找到有效原子')
    cif40.check_occupancies(sites)
    return np.array(cell),A,B,str(sym),sites,ffs

def _read_gr(path,rmin,rmax):
    raw=Path(path).read_bytes()
    if b'\x00' in raw: raise ValueError('需要文本 G(r)，不支持二进制文件')
    lines=raw.decode('utf-8-sig',errors='replace').splitlines()
    # PDFgetX files may contain numeric calibration entries ahead of the data block.
    groups=[];rows=[]
    for s in lines+['end']:
        s=s.strip()
        if not s or s.startswith(('#',';','!','%')):continue
        cols=re.split('[,;\\s]+',s.replace('D','E').replace('d','e'))
        try:x,y=map(float,cols[:2])
        except ValueError:
            if rows:groups.append(rows);rows=[]
            continue
        if np.isfinite(x+y) and rmin<=x<=rmax:rows.append((x,y))
    if not groups or len(max(groups,key=len))<25:raise ValueError('拟合区间内至少需要 25 个有效 r、G(r) 数据点')
    data=np.array(max(groups,key=len))
    r,idx,counts=np.unique(data[:,0],return_inverse=True,return_counts=True)
    y=np.bincount(idx,weights=data[:,1])/counts
    if len(r)<25 or np.ptp(y)<1e-12:raise ValueError('r 采样不足或 G(r) 没有变化')
    return r,y

class Powder:
    """Cache the unblurred F(Q). Isotropic dilation s gives F_s(Q)=F_1(sQ)/s."""
    def __init__(self,path,qlo,qhi,rmax,probe='xray'):
        self.cell,A,B,self.sym,sites,ffs=_crystal(path,probe)
        self.expanded=sites
        vol=np.linalg.det(A)
        n=sum(x[2] for x in sites)
        self.nsites=len(sites)
        # Taper only periodic pairs well outside the requested interval.
        r0=rmax/.94+7.;rc=r0+12.
        extent=np.ceil(rc*np.linalg.norm(B,axis=1)+.5).astype(int)
        candidates=math.prod(2*i+1 for i in extent)
        if candidates>2000000 or candidates*len(sites)*(len(sites)+1)>1.6e8:
            raise ValueError('超出当前常规晶胞计算规模，缩小 r 上限或使用等价小晶胞')
        translations=np.indices(2*extent+1).reshape(3,-1).T-extent
        dr=.004
        nbin=int(np.ceil(rc/dr))+4
        dgrid=np.arange(nbin)*dr
        taper=np.cos(.5*np.pi*np.clip((dgrid-r0)/(rc-r0),0,1))**2
        # Nonuniform shell deposition on a fine radial mesh using cubic cardinal interpolation.
        bands={};weights={e:sum(o for _,f,o in sites if f==e) for e in ffs}
        for i,(point,e,occ) in enumerate(sites):
            for j in range(i,len(sites)):
                other,f,o=sites[j]
                offset=(point-other+.5)%1-.5
                d=(translations+offset)@A.T
                d=np.sqrt(np.einsum('ij,ij->i',d,d))
                d=d[(d>1.e-5)&(d<rc)]
                if np.any(d<.2):raise ValueError('CIF 出现小于 0.2 Å 的近重合位点，请检查结构')
                key=tuple(sorted([e,f]))
                if key not in bands:bands[key]=np.zeros(nbin)
                idx=(d/dr).astype(int)
                frac=d/dr-idx
                w=occ*o*(1 if i==j else 2)/(n*d)
                for shift,v in enumerate(( -frac*(frac-1)*(frac-2)/6,(frac+1)*(frac-1)*(frac-2)/2,
                                     -(frac+1)*frac*(frac-2)/2,(frac+1)*frac*(frac-1)/6)):
                    bands[key]+=np.bincount(idx+shift-1,weights=v*w,minlength=nbin)
        # sine transform of the cell pair sum minus the homogeneous-density baseline
        L=next_fast_len(int(np.ceil(np.pi*rc/(.26*dr))))
        tend=int(np.ceil(qhi*1.06*L*dr/np.pi))+6
        tf=np.arange(tend)*np.pi/(L*dr)
        def sine(y):
            return np.r_[0.,.5*dst((y*taper)[1:],type=1,n=L-1)[:tend-1]]
        self.splines={k:CubicSpline(tf,sine(y)) for k,y in bands.items()}
        self.baseline=CubicSpline(tf,sine(-4*np.pi*(n/vol)*dgrid*dr))
        m=max(300,int(np.ceil((qhi-qlo)*(rmax+1.06*rc)*4/np.pi)))
        self.q=q=np.linspace(qlo,qhi,m+1)
        self.dq=(qhi-qlo)/m
        if probe=='neutron':
            ff={e:np.full_like(q,v) for e,v in ffs.items()}
        elif probe=='electron':
            ff={e:np.exp(-np.outer((q/(4*np.pi))**2,v['fb']))@v['fa'] for e,v in ffs.items()}
        else:ff={e:EL.ScatFac(v,(q/(4*np.pi))**2) for e,v in ffs.items()}
        mean=sum(ff[e]*w for e,w in weights.items())/n
        if np.min(abs(mean))<1e-5:raise ValueError('平均散射振幅接近零，此归一化方式不可用。')
        self.pairs={k:ff[k[0]]*ff[k[1]]/mean**2 for k in bands}
    def kernel(self,r,window='rectangle'):
        from qwindows import weights
        H=2/np.pi*self.dq*np.sin(np.outer(r,self.q))
        H[:,[0,-1]]*=.5
        H*=weights(self.q,window,self.q[-1])
        return H
    def fq(self,x):
        s,sigma,qdamp=x
        q=self.q;u=s*q
        val=self.baseline(u)
        for k,p in self.splines.items():val+=self.pairs[k]*p(u)
        return val*np.exp(-.5*(q*sigma)**2)/s
    def profile(self,r,H,x):
        return np.exp(-.5*(r*x[2])**2)*(H@self.fq(x))
    def tangent(self,r,p,free):
        """F and derivatives in (dilation, variance, damping variance)."""
        s,variance,damp2=p
        q=self.q;u=s*q
        val=self.baseline(u);slope=self.baseline(u,1)
        for k,spline in self.splines.items():
            val+=self.pairs[k]*spline(u)
            slope+=self.pairs[k]*spline(u,1)
        blur=np.exp(-.5*q*q*variance)/s
        f=val*blur
        df=np.column_stack([q*slope*blur-f/s,-.5*q*q*f,np.zeros_like(q)])
        log=np.zeros((len(r),3));log[:,2]=-.5*r*r
        return f,df[:,free],np.exp(-.5*r*r*damp2),log[:,free]

PARAMETERS = {
    's': ('晶格比例', .94, 1.06, 1.0),
    'sigma': ('配对宽度 σ', .015, .38, .11),
    'qdamp': ('Qdamp', 0., .18, .025),
    'scale': ('尺度', 0., math.inf, 1.),
}

def _settings(controls):
    """Normalize the editable physical values before building the scattering kernel."""
    if controls is None:
        controls = {}
    if not isinstance(controls,dict) or set(controls)-{'values','fixed'}:
        raise ValueError('单相精修设置应仅包含 values 和 fixed')
    values, fixed = controls.get('values',{}), controls.get('fixed',[])
    if not isinstance(values,dict) or not isinstance(fixed,(list,tuple,set)):
        raise ValueError('参数值应为字典，固定参数应为列表')
    if not all(isinstance(k,str) and k in PARAMETERS for k in [*values,*fixed]):
        raise ValueError('单相参数仅支持 s、sigma、qdamp 和 scale')
    clean = {}
    for key,(label,lo,hi,default) in PARAMETERS.items():
        if key in fixed and key not in values:
            raise ValueError(f'固定参数 {label} 需要明确的数值')
        raw = values.get(key,default)
        try:
            val = float(raw)
        except (ValueError,TypeError,OverflowError):
            raise ValueError(f'{label} 需要有效数值') from None
        if isinstance(raw,bool) or not math.isfinite(val) or not lo <= val <= hi:
            interval = f'{lo:g}–{hi:g}' if math.isfinite(hi) else '非负有限值'
            raise ValueError(f'{label} 超出允许范围（{interval}）')
        clean[key] = val
    return clean, [k for k in PARAMETERS if k in fixed], 's' in values

def fit(cif_path,gr_path,outdir,qmin,qmax,rmin,rmax,controls=None,preview=False,progress=None,probe='xray',window='rectangle'):
    """Refine or preview G(r). Values are physical s, sigma, qdamp and scale.

    controls['fixed'] names the values held constant. A free scale is solved by
    nonnegative projection even for preview. Rw always uses the full input grid.
    """
    values,fixed,seed_s = _settings(controls)
    def report(percent, label):
        if progress is not None:
            progress(percent,label)
    report(0,'检查单相 G(r) 与拟合区间')
    qmin,qmax,rmin,rmax=map(float,(qmin,qmax,rmin,rmax))
    if not (0<=qmin<qmax<=40 and 0<rmin<rmax<=80):raise ValueError('要求 0≤Qmin<Qmax≤40 且 0<rmin<rmax≤80')
    r,y=_read_gr(gr_path,rmin,rmax)
    report(8,'解析 CIF 并计算周期原子对')
    model=Powder(cif_path,qmin,qmax,rmax,probe)
    report(30,'构建有限 Q 正弦变换矩阵')
    notes=['单相 X 射线约化 G(r)。按中性原子散射因子计算，使用均匀密度基线。',
           '晶胞三轴等比变化，晶角、坐标和占位固定。所有原子对共享有效高斯宽度，未单独精修原子位移。',
           '全谱半高宽是统一配对核的参数，不能解释为特定化学键的实验峰宽。']
    nonlinear=('s','sigma','qdamp')
    free=np.array([i for i,k in enumerate(nonlinear) if k not in fixed],dtype=int)
    fixed_scale='scale' in fixed
    optimize=not preview and free.size>0 and not (fixed_scale and values['scale']==0)
    if probe=='neutron':notes[0]='中子核散射 G(r)。按 GSAS-II 天然元素相干散射长度计算，D 单列。仅适用于已完成吸收、非相干等校正的核散射数据。'
    if probe=='electron':notes[0]='电子 G(r) 的运动学近似。使用 GSAS-II 电子散射因子，不含动力学多重散射。'
    if fixed:notes.insert(0,'固定参数为'+'、'.join(PARAMETERS[k][0] for k in fixed)+'。')
    if preview:
        notes.insert(0,'仅计算预览，未执行非线性精修。'+('尺度采用固定值。' if fixed_scale else '仅解析匹配非负尺度。'))
    elif not optimize:
        notes.insert(0,'全部参数固定，仅按给定值计算。' if len(fixed)==4 else
                     '固定尺度为零，无法辨识结构参数，保留初值。' if fixed_scale else
                     '结构与峰形已固定，仅解析匹配非负尺度。')
    if np.max(np.diff(r))>np.pi/qmax:notes.append('存在超过 π/Qmax 的采样间隔，建议检查缺测区间。')
    keep=np.arange(len(r))
    if len(r)>2000:
        keep=np.unique(np.clip(np.searchsorted(r,np.linspace(r[0],r[-1],2000)),0,len(r)-1))
        notes.append('采样较密，求解节点至多 2000 个，最终残差在全部输入点计算。')
    u,v=r[keep],y[keep]
    from qwindows import LABELS
    H=model.kernel(u,window)
    notes.append(f'理论曲线使用{LABELS[window]}。π/Qmax = {np.pi/qmax:.4f} Å 是名义尺度，不能直接作为可分峰间距。')
    # Signed real-space PDF is not Poisson data. Quadrature protects uneven sampling.
    dx=np.gradient(u);dx=np.minimum(dx,4*np.median(dx));dx/=np.mean(dx)
    norm=max(np.linalg.norm(v),1.e-15)
    def internal(x):return np.array([x[0],x[1]**2,x[2]**2])
    low=internal([PARAMETERS[k][1] for k in nonlinear])
    top=internal([PARAMETERS[k][2] for k in nonlinear])
    initial=internal([values[k] for k in nonlinear])
    def unpack(x):
        p=initial.copy()
        p[free]=x
        return p
    def physical(p):return (p[0],np.sqrt(p[1]),np.sqrt(p[2]))
    def evaluate(p,w):
        f=model.profile(u,H,physical(p))
        wf=w*f
        sc=values['scale'] if fixed_scale else max(0.,float(wf@v)/max(float(wf@f),1.e-24))
        return sc,sc*f-v
    audit=[]
    def solve(x,w):
        fit=atg_solver.solve(H,v,w,lambda t:model.tangent(u,unpack(t),free),
            x[free],low[free],top[free],np.array([.01,.01,.001])[free],
            values['scale'] if fixed_scale else None,limit=100)
        audit.append(fit.atg_trace)
        return fit
    p=initial.copy()
    w=dx
    if optimize:
        # The user's seed gets the first local solve. Additional basins protect against
        # local minima without moving a fixed cell or replacing supplied profile seeds.
        seeds=[initial] if seed_s else []
        if 's' not in fixed:
            report(36,'扫描晶格缩放因子')
            candidates=[]
            grid=np.linspace(low[0],top[0],max(25,int(np.ceil(.12*u[-1]*min(qmax,19)*2/np.pi))+1))
            for t in grid:
                guess=initial.copy()
                guess[0]=t
                _,e=evaluate(guess,dx)
                candidates.append((np.linalg.norm(e*np.sqrt(dx)),guess))
            for _,guess in sorted(candidates,key=lambda k:k[0]):
                if not any(abs(guess[0]-seed[0])<.012 for seed in seeds):seeds.append(guess)
                if len(seeds)==3:break
        report(50,'ATG 约束导数与全 Q 残差校验')
        first=min((solve(x,dx) for x in seeds),key=lambda a:a.cost)
        p=unpack(first.x)
        plain=p.copy()
        # Two-component contamination model with a 4:1 standard deviation ratio.
        eps=.03
        for iteration in range(7):
            report(60+iteration*4,f'稳健精修第 {iteration+1} 轮')
            _,e=evaluate(p,w)
            mad=max(np.median(abs(e-np.median(e)))*1.4826,1.e-7*norm/np.sqrt(len(v)))
            prob=expit(np.log(eps/(1-eps)/4)+.5*(1-1/16)*(e/mad)**2)
            eps=float(np.clip(prob.mean(),.001,.2))
            w=dx*(1-prob+prob/16)
            res=solve(p,w)
            change=max(abs(res.x-p[free])/(top-low)[free])
            p=unpack(res.x)
            if change<1.e-7 and iteration>1:break
        if not res.success:notes.append('局部求解达到迭代上限，结果仅作试算。')
    report(88,'计算完整曲线与残差')
    sc,_=evaluate(p,w)
    if sc<=1e-14:
        if optimize and not fixed_scale:
            raise ValueError('正尺度为零，请检查输入是否为与 CIF 匹配的约化 G(r)')
        notes.append('计算尺度接近零，当前曲线不支持结构判断。')
    def full(x):
        a=physical(x);f=model.fq(a)
        return np.concatenate([(model.kernel(t,window)@f)*np.exp(-.5*(a[2]*t)**2)
             for t in np.array_split(r,max(1,int(np.ceil(len(r)/1200))))])
    calc=sc*full(p)
    diff=y-calc
    rw=float(100*np.linalg.norm(diff)/np.linalg.norm(y))
    ref=float(100*np.linalg.norm(y-evaluate(plain,dx)[0]*full(plain))/np.linalg.norm(y)) if optimize else rw
    s,sigma,qdamp=physical(p)
    cond=float(np.linalg.cond(res.jac*(top-low)[free])) if optimize else 1.
    limits=[PARAMETERS[nonlinear[i]][0] for i in free
            if optimize and min(p[i]-low[i],top[i]-p[i])<1.e-5*(top[i]-low[i])]
    if limits:notes.append('参数触及边界：'+'、'.join(limits)+'。不能按自由参数精度解释。')
    if not np.isfinite(cond) or cond>500:notes.append('参数之间高度相关，请缩小模型自由度或采用独立标定。')
    if qmax<10:notes.append('Q 上限偏低，第一壳宽度及微小位移尤其依赖模型。')
    if rw>30:notes.append('整体残差较大，应检查物相、背景、Q 窗口或各向异性，暂不支持定量结构结论。')
    if rw>ref+.1:notes.append('稳健估计使普通 Rw 上升，请结合残差及异常点位置判断。')
    params={'空间群':model.sym,'Q 窗':LABELS[window],'π/Qmax (Å)':np.pi/qmax,'晶格比例':float(s),'a (Å)':float(model.cell[0]*s),
            'b (Å)':float(model.cell[1]*s),'c (Å)':float(model.cell[2]*s),
            'σ (Å)':float(sigma),'FWHM (Å)':float(sigma*np.sqrt(8*np.log(2))),
            'Qdamp (Å⁻¹)':float(qdamp),'尺度':float(sc),'普通最小二乘 Rw (%)':ref if optimize else '未执行',
            '强降权点数':int(sum(w<.5*dx)),'触边参数':'、'.join(limits) or '无'}
    result=dict(probe=probe,r=r.tolist(),obs=y.tolist(),calc=calc.tolist(),diff=diff.tolist(),rw=rw,params=params,notes=notes,
                values=dict(s=float(s),sigma=float(sigma),qdamp=float(qdamp),scale=float(sc)),
                fixed=fixed,preview=bool(preview),
                ranges={'qmin':qmin,'qmax':qmax,'rmin':rmin,'rmax':rmax,'window':window})
    report(95,'保存单相计算结果')
    outdir=Path(outdir)
    outdir.mkdir(parents=True,exist_ok=True)
    if audit:
        meta=atg_solver.summarize([step for run in audit for step in run])
        result['atg_solver']=meta
        params['ATG 最低保留秩']=str(meta['rank_min'])+' / '+str(meta['q_count'])
        notes.append(f"ATG 约束导数共 {meta['steps']} 步，其中 {meta['compressed']} 步使用缩减索引。完整 Q 残差接受步长，末段用全量导数收敛。")
        (outdir/'atg_steps.json').write_text(json.dumps(audit,allow_nan=False),encoding='utf8')
    # Segment on physical distances, without refitting or masking any observations.
    import csv
    segments=[]
    total=float(diff@diff)
    for ix in np.split(np.arange(len(r)),np.searchsorted(r,[2.36,4.,8.])):
        if not len(ix):continue
        yy,dd=y[ix],diff[ix]
        sig=float(yy@yy);err=float(dd@dd)
        segments.append(dict(r_start=float(r[ix[0]]),r_end=float(r[ix[-1]]),n=len(ix),
            Rw_pct=100*math.sqrt(err/sig) if sig else None,
            SSE_pct=100*err/total if total else None))
    result['segments']=segments
    with (outdir/'residual_segments.csv').open('w',encoding='utf-8-sig',newline='') as fp:
        wr=csv.DictWriter(fp,fieldnames=list(segments[0]));wr.writeheader();wr.writerows(segments)
    if total and len(segments)>1:
        big=max(segments,key=lambda s:s['SSE_pct'])
        notes.append(f"残差平方和占比最大区间 {big['r_start']:g}–{big['r_end']:g} Å，占 {big['SSE_pct']:.1f}%。区间长度不同，详见分段表。")
    txt=json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2)
    (outdir/'userfit.json').write_text(txt,encoding='utf-8')
    np.savetxt(outdir/'userfit.csv',np.c_[r,y,calc,diff],delimiter=',',comments='',header='r,obs,calc,diff',fmt='%.12g')
    np.savetxt(outdir/'userfit_weights.csv',np.c_[u,dx,w/dx],delimiter=',',comments='',header='r,spacing_weight,robust_weight',fmt='%.12g')
    # Explicit expansion avoids carrying stale derived lengths or density from the input CIF.
    lines=['data_kailong','# Geometric dilation of the supplied crystal. Atomic coordinates and occupancies fixed.',"_symmetry_space_group_name_H-M 'P 1'",'_space_group_IT_number 1']
    for name,val in zip(['length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma'],list(model.cell[:3]*s)+list(model.cell[3:])):
        lines.append('_cell_'+name+' %.10f'%val)
    lines.extend(['loop_','_atom_site_label','_atom_site_type_symbol','_atom_site_fract_x','_atom_site_fract_y','_atom_site_fract_z','_atom_site_occupancy'])
    for i,(xyz,elem,o) in enumerate(model.expanded,1):
        lines.append(f'{elem}{i} {elem} '+' '.join(f'{p:.10f}' for p in xyz)+f' {o:.10f}')
    (outdir/'refined_P1.cif').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    report(100,'单相计算完成' if not optimize else '单相精修完成')
    return result
