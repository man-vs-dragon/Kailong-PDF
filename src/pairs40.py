"""Periodic site-pair catalog, shared local parameters and shell validation.

Index pairs refer to asymmetric sites. Multiplicity counts undirected pairs per
cell. Site coordination is conditional on the central site being occupied.
"""
from itertools import combinations_with_replacement
import math
import re
import numpy as np

from manual import Parameters, _number
from manual_kernel import metric


def direction(cfg):
    axis=cfg.get('axis',[0,0,1])
    if not isinstance(axis,list) or len(axis)!=3 or not all(map(_number,axis)):
        raise ValueError('请用三个有限数指定直接晶格方向 [u v w]。')
    scale=max(map(abs,axis))
    if scale==0:raise ValueError('晶向不能是零向量。')
    out=np.array(axis,dtype=float)/scale
    m=cfg['micro']
    if np.any(out[:2]) and (m['fault']['free'] or m['fault']['value'] or m['p2_local']['value']):
        raise ValueError('层间失配和 P2 专项仅支持沿 c 轴，请将方向设为 [0 0 1]。')
    return out


def _lattice(p,pid,rmax,values):
    cell=np.array([values[pid+'.'+x] for x in ('a','b','c','alpha','beta','gamma')])
    G=metric(cell,np.zeros((6,0)))[0]
    size=np.ceil(rmax*np.sqrt(np.diag(np.linalg.inv(G)))+.5).astype(int)
    if math.prod(int(2*n+1) for n in size)>2000000:
        raise ValueError('晶胞或查找范围过大，请减小搜索半径。')
    tr=np.indices(2*size+1).reshape(3,-1).T-size
    return G,tr


def _vectors(c,values,pid,a,b,G,tr):
    def xyz(k):return np.array([values[f'{pid}.{k}.{u}'] for u in 'xyz'])
    M,t=map(np.array,zip(*c.sites[b]['ops']))
    origin=xyz(a)
    fractional=(M@xyz(b)+t-origin+.5)%1.-.5
    vectors=(fractional[:,None,:]+tr).reshape(-1,3)
    d=np.sqrt(np.maximum(0.,np.sum((vectors@G)*vectors,axis=1)))
    return vectors,d


def _catalog(p,cfg,rmin,rmax,subset=None):
    if not all(map(_number,(rmin,rmax))) or not .2<=rmin<rmax<=50:
        raise ValueError('请设置 0.2–50 Å 内的有效搜索区间。')
    out=[]
    values=p.start
    for pid,c in p.crystals.items():
        if subset is not None and not any(s[0]==pid for s in subset):continue
        G,tr=_lattice(p,pid,rmax+.4,values)
        if len(c.sites)>350 and subset is None:
            raise ValueError('该结构含大量独立位点。请选取较小的平均晶胞，或使用原子盒精修。')
        for a,b in combinations_with_replacement(c.sites,2):
            if subset is not None and (pid,*sorted((a,b))) not in subset:continue
            _,dd=_vectors(c,values,pid,a,b,G,tr)
            d,n=np.unique(np.round(dd[(dd>=.19999999)&(dd<=rmax+.4)],7),return_counts=True)
            m1,m2=[len(c.sites[s]['ops']) for s in (a,b)]
            oa,ob=[values[pid+'.'+s+'.occ'] for s in (a,b)]
            sig=values[pid+'.sigma']**2+sum(values[pid+'.'+s+'.uiso'] for s in (a,b))
            m=cfg['micro']
            for i in np.flatnonzero((d>=rmin)&(d<=rmax)):
                R=float(d[i])
                left=R-min(.135,.5*(R-d[i-1]) if i else .135)
                right=R+min(.135,.5*(d[i+1]-R) if i+1<len(d) else .135)
                width=math.sqrt(sig*math.exp(-m['delta1']['value']/R-m['delta2']['value']/R**2))
                count=int(n[i])*m1
                out.append(dict(phase=pid,a=a,b=b,ea=c.sites[a]['element'],eb=c.sites[b]['element'],
                                d=R,mult=int(count//2 if a==b else count),coord_a=count*ob/m1,
                                coord_b=count*oa/m2,lo=max(.2,float(left)),hi=min(50.00001,float(right)),
                                sigma=width))
    return sorted(out,key=lambda t:(t['d'],t['phase'],t['a'],t['b']))


def catalog(g,cfg,rmin=.5,rmax=5.):
    return _catalog(Parameters(cfg['manual'],g['probe']),cfg,rmin,rmax)


def rule(row):
    d=row['d']
    sig=max(.005,row.get('sigma',.08))
    return {**{k:row[k] for k in ('phase','a','b','lo','hi')},
            'center':dict(value=d,min=max(.1,d-.15),max=d+.15,free=True,link=''),
            'width':dict(value=sig,min=.003,max=max(.32,1.5*sig),free=True,link='')}


def fieldname(i,field):
    return f'pair{i+1}.{field}'


def validate(g,cfg,p=None):
    rules=cfg.get('pairs',[])
    if not isinstance(rules,list):raise ValueError('原子对规则应为列表。')
    if not rules:return []
    if cfg['micro']['p2_local']['value']:
        raise ValueError('请关闭 P2 近邻专项后再设置通用局部原子对，避免重复修改。')
    if p is None:p=Parameters(cfg['manual'],g['probe'])
    subset=set()
    links={}
    required={'phase','a','b','lo','hi','center','width'}
    for i,s in enumerate(rules):
        tag=f'原子对 {i+1}'
        if (not isinstance(s,dict) or not required<=set(s)<=required|{'exclude'} or
                type(s.get('exclude',False))!=bool or not all(isinstance(s[k],str) for k in ('phase','a','b'))):
            raise ValueError(tag+' 的字段或类型有误。')
        pid,a,b=s['phase'],s['a'],s['b']
        if pid not in p.crystals or not {a,b}<=set(p.crystals[pid].sites):
            raise ValueError(f'{tag} 找不到 {pid} 中的 {a} 或 {b}，请重新选择位点。')
        if not all(_number(s[k]) for k in ('lo','hi')) or not .2<=s['lo']<s['hi']<=50.00001:
            raise ValueError(tag+' 的壳层范围无效，要求 0.2–50 Å。')
        subset.add((pid,*sorted((a,b))))
        for k in ('center','width'):
            spec=s[k]
            if (not isinstance(spec,dict) or set(spec)!={'value','min','max','free','link'} or
                    not all(_number(spec[j]) for j in ('value','min','max')) or type(spec['free'])!=bool or
                    not isinstance(spec['link'],str) or not re.fullmatch('[a-zA-Z0-9_-]{0,32}',spec['link']) or
                    not 0<spec['min']<spec['max'] or not spec['min']<=spec['value']<=spec['max']):
                raise ValueError(f'{tag} 的 {k} 初值、正数边界或关联名无效。')
            if s.get('exclude') and (spec['free'] or spec['link']):
                raise ValueError(tag+' 排除配对时须取消释放和关联。')
            if spec['link'] and links.setdefault((k,spec['link']),spec)!=spec:
                raise ValueError(f"{tag} 关联组 {spec['link']} 中的 {k} 初值、范围和释放状态必须一致。")
    limit=max(s['hi'] for s in rules)
    table=_catalog(p,cfg,.2,min(50.,limit),subset)
    used=set()
    matched=[]
    for i,s in enumerate(rules):
        rows=[]
        for j,r in enumerate(table):
            if (r['phase']==s['phase'] and {r['a'],r['b']}=={s['a'],s['b']} and s['lo']<=r['d']<s['hi']):
                if j in used:raise ValueError(f"规则 {i+1} 重复选中 {r['a']}–{r['b']} 的 {r['d']:g} Å 壳层。")
                rows.append(r)
                used.add(j)
        if not rows:raise ValueError(f"规则 {i+1} 没有匹配 {s['phase']} 的 {s['a']}–{s['b']} 配对，请检查起始结构与距离范围。")
        if any(r['d']>=g['settings']['rmax']/.94+7. for r in rows):
            raise ValueError('选取的壳层超出计算核有效范围，请增大主窗口的 r 上限。')
        matched.append(rows)
    return matched


def parameter_table(cfg):
    """Independent variables and aliases for the GUI, solver and persisted config."""
    table={}
    aliases={}
    groups={}
    for k,label in [('center','局部中心'),('width','基础 σ')]:
        for i,row in enumerate(cfg.get('pairs',[])):
            key=fieldname(i,k)
            spec=row[k]
            link=spec['link']
            owner=groups.setdefault((k,link),key) if link else key
            aliases[key]=owner
            table[key]=dict(spec,label=f"{row['a']}–{row['b']} {label}",unit='Å',
                            free=(spec['free'] and key==owner),tie=(owner if owner!=key else None))
    for i,row in enumerate(cfg.get('order',[])):
        key=f'order{i+1}.alpha'
        aliases[key]=key
        table[key]=dict(row['alpha'],label='短程有序 α',unit='')
    return table,aliases


def assign(cfg,values):
    for i,row in enumerate(cfg.get('pairs',[])):
        for k in ('center','width'):row[k]['value']=values[fieldname(i,k)]
    for i,row in enumerate(cfg.get('order',[])):row['alpha']['value']=values[f'order{i+1}.alpha']


def order_options(g,cfg,p=None):
    """Same-sublattice first-shell SRO. Fixed mixed fractions sum to one."""
    if p is None:p=Parameters(cfg['manual'],g['probe'])
    rows=[]
    for pid,c in p.crystals.items():
        for sites in c.mixed:
            occ=[p.start[pid+'.'+u+'.occ'] for u in sites]
            if min(occ)<=0 or abs(sum(occ)-1.)>1.e-7:continue
            group={f'{pid}.{s}.occ' for s in sites}
            if any(p.matrix[p.index[k]].any() for k in group):continue
            candidates=_catalog(p,cfg,.2,15.,{(pid,sites[0],sites[0])})
            if not candidates:continue
            row=candidates[0]
            amin=-min(f/(1-f) for f in occ)
            rule=dict(phase=pid,sites=list(sites),lo=row['lo'],hi=row['hi'],
                      alpha=dict(value=0.,free=True,min=amin,max=1.))
            rows.append(dict(rule=rule,d=row['d'],fractions=occ))
    return rows


def check_order(g,cfg,p):
    rules=cfg.get('order',[])
    if not isinstance(rules,list):raise ValueError('短程有序项应为列表。')
    if not rules:return
    options=order_options(g,cfg,p)
    seen=[]
    for r in rules:
        if not isinstance(r,dict) or set(r)!={'phase','sites','lo','hi','alpha'} or not isinstance(r['sites'],list) or not all(isinstance(k,str) for k in r['sites']):
            raise ValueError('短程有序的相、位点或参数格式有误。')
        key=r['phase'],sorted(r['sites'])
        ref=next((u['rule'] for u in options if (u['rule']['phase'],sorted(u['rule']['sites']))==key),None)
        if ref is None:
            raise ValueError('短程有序需要同位混占、各占位固定且合计为 1。')
        t=r['alpha']
        if (not isinstance(t,dict) or set(t)!={'free','value','min','max'} or type(t['free'])!=bool or
                not all(_number(t[k]) for k in ('value','min','max')) or
                not ref['alpha']['min']-1.e-10<=t['min']<t['max']<=1. or not t['min']<=t['value']<=t['max']):
            raise ValueError('有序参数边界使配对概率超出物理范围。')
        if not all(_number(r[k]) for k in ('lo','hi')) or not .2<=r['lo']<r['hi']<=50.00001:
            raise ValueError('有序项壳层范围无效。')
        a=r['sites'][0]
        rows=_catalog(p,cfg,.2,min(50.,r['hi']),{(r['phase'],a,a)})
        if not any(r['lo']<=v['d']<r['hi'] and v['d']<g['settings']['rmax']/.94+7. for v in rows):
            raise ValueError('指定区间没有可计算的同一子晶格配对。')
        for other in seen+cfg.get('pairs',[]):
            if other['phase']!=r['phase'] or other['hi']<=r['lo'] or other['lo']>=r['hi']:continue
            if 'sites' in other:
                if set(other['sites'])==set(r['sites']):raise ValueError('同一子晶格有序区间重复。')
            elif other.get('exclude') and {other['a'],other['b']}<=set(r['sites']):
                raise ValueError('同一子晶格不能同时排除配对和拟合有序度。')
        seen.append(r)


def angles(p,cfg,values):
    """Angles at each selected central site from the refined average structure."""
    shells={}
    for i,r in enumerate(cfg.get('pairs',[])):
        if r.get('exclude'):continue
        pid=r['phase']
        c=p.crystals[pid]
        G,tr=_lattice(p,pid,r['hi'],p.start)
        final,_=_lattice(p,pid,r['hi'],values)
        for a,b in dict.fromkeys(((r['a'],r['b']),(r['b'],r['a']))):
            x,d=_vectors(c,p.start,pid,a,b,G,tr)
            keep=(np.round(d,7)>=r['lo'])&(np.round(d,7)<r['hi'])
            delta=lambda u:np.array([values[f'{pid}.{u}.{j}']-p.start[f'{pid}.{u}.{j}'] for j in 'xyz'])
            matrices=np.array([v[0] for v in c.sites[b]['ops']])
            diff=matrices@delta(b)-delta(a)
            vec=x[keep]+diff[np.flatnonzero(keep)//len(tr)]
            cart=vec@np.linalg.cholesky(final)
            unit=cart/np.linalg.norm(cart,axis=1)[:,None]
            shells.setdefault((pid,a),[]).append((i+1,b,unit))
    records=[]
    for (pid,a),entries in shells.items():
        for (i,b,x),(j,c,y) in combinations_with_replacement(entries,2):
            if len(x)*len(y)>1000000:continue
            cosine=x@y.T
            if i==j:cosine=cosine[np.triu_indices(len(x),1)]
            # Coincident mixed labels do not form a physical three-atom angle.
            theta=np.degrees(np.arccos(np.clip(cosine[cosine<1-1.e-10],-1.,1.)))
            for angle,count in zip(*np.unique(np.round(theta,5),return_counts=True)):
                records.append(dict(phase=pid,rule_a=i,rule_b=j,outer_a=b,vertex=a,outer_b=c,
                                    degrees=float(angle),multiplicity=int(count)))
    return records
