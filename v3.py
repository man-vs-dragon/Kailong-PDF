"""Analysis requests anchored to the selected F9 record."""
import hashlib, json, re
import project as P
import qwindows
import v3_tensor

METHODS=('split3','joint3','info3','atg','p2core','asefit')

def available(groups):
    return [i for i,g in enumerate(groups) if g['kind']=='single' and P.current(g)
            and 'manual' not in g['settings'] and not P.modified(g) and P.current(g)['mode']!='仅计算']

def signature(g):
    return hashlib.sha256(P.encode([g['title'],g.get('probe','xray'),g['settings'],
        g['cif'],g.get('spectrum',g['gr']),g.get('relative'),P.current(g)['data']['series'][0],v3_tensor.digest(g)])).hexdigest()

def attach(job,g,groups,indices):
    key=job['options']['method']
    if g['kind']!='single' or not P.current(g) or P.current(g)['mode']=='仅计算':
        raise ValueError('请导入单相谱与 CIF，按 F9 完成精修。')
    if key=='split3' and not all(re.search(r'\b'+e+r'(?:\d|\b)',job['cif'],re.I) for e in ('Mn','O')):
        raise ValueError('Mn–O 盲测需要含锰和氧的结构模型。')
    if key=='atg' and job['trace'].get('atg_solver'):
        job['fit_runs']=json.loads(P.get_artifact(P.current(g),'atg_steps.json'))
    if key!='joint3':return
    good=available(groups)
    indices=good if indices is None else sorted(set(indices))
    if len(indices)<2 or any(i not in good for i in indices) or not any(groups[i] is g for i in indices):
        raise ValueError('联合精修至少选择两组已完成 F9 的单相谱，须包含当前组。')
    subset=[groups[i] for i in indices]
    if job['options']['mode']=='series' and all(
        all(z['settings'][k]==g['settings'][k] for k in ('qmin','qmax','rmin','rmax')) for z in subset):
        job['windows']=[v3_tensor.history(z) for z in subset]
    hashes=[signature(z) for z in subset]
    seen=set()
    for z in subset:
        h=hashlib.sha256(P.encode([z.get('probe','xray'),z.get('spectrum',{}).get('xy',z['gr'])])).digest()
        if h in seen:raise ValueError('有重复的原始谱，不能将不同处理窗口当作独立样品。')
        seen.add(h)
    job.update(members=[dict(title=z['title'],settings=z['settings'],cif=z['cif'],probe=z.get('probe','xray'),
                       relative=qwindows.scope(z)=='相对 G*',trace=P.current(z)['data']['series'][0]) for z in subset],
               member_hashes=hashes,source_hash=hashlib.sha256(P.encode(hashes)).hexdigest())

def record(d):
    import numpy as np
    tr=d['trace'];s=d['settings']
    t={k:d[k] for k in ('title','settings','trace','cif','probe','relative','spectrum') if k in d}
    t.update(qmin=s['qmin'],qmax=s['qmax'],window=s.get('window','rectangle'),
             has_mg=bool(re.search(r'\bMg(?:\d|\b)',d['cif'],re.I)))
    for k in ('r','obs','calc'):t[k]=np.asarray(tr[k],float)
    return t

def run(job,folder,progress):
    opts=job['options'];key=opts['method']
    if key=='joint3':
        import v3_joint
        out=v3_joint.analyze([record(d) for d in job['members']],opts['mode'],progress)
        result=v3_tensor.analyze(job['windows']) if job.get('windows') else None
        if result:
            out['metrics']['tensor'],part=result
            out['pages'].append(part)
    elif key=='asefit':
        import ase_micro
        out=ase_micro.analyze(record(job),opts,folder,progress)
    elif key=='p2core':
        import atg_p2
        out=atg_p2.analyze(record(job),opts,folder,progress)
    elif key=='atg':
        import v3_atg
        out=v3_atg.analyze(record(job),opts,folder,progress)
        if job.get('fit_runs'):
            stats, chart = v3_atg.fit_audit(job['fit_runs'])
            out['metrics']['fit_audit'] = stats
            out['pages'].insert(0, chart)
    elif key=='split3':
        import v3_split
        out=v3_split.analyze(record(job),opts['iterations'],opts['seed'],progress)
    else:
        import v3_info
        out=v3_info.analyze(record(job),opts,progress)
    pages=out['pages'];metrics=out['metrics']
    (folder/'metrics.json').write_bytes(P.encode(metrics))
    (folder/'判读.txt').write_text('\n\n'.join(p['title']+'\n'+p['summary'] for p in pages),encoding='utf-8-sig')
    progress(99,'保存曲线与指标')
    return dict(pages[0],pages=pages[1:],metrics=metrics)
