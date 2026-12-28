"""kailong project format and calculation worker. No GUI imports."""
from pathlib import Path
from copy import deepcopy
from datetime import datetime
from tempfile import TemporaryDirectory,NamedTemporaryFile
import base64,io,json,os,sys,tempfile,traceback,zipfile
_DLL_HANDLES=[]
def _find_root():
    here=Path(__file__).resolve().parent
    if (here.parent/'example'/'synthetic_Ni.cif').is_file():
        return here.parent
    if (here/'_kailong_assets'/'example'/'synthetic_Ni.cif').is_file():
        return here/'_kailong_assets'
    return here.parent
ROOT=_find_root()
VERSION='4.0.0rc1'
PROBES={'xray':'X 射线','neutron':'中子','electron':'电子'}
def cache_dir():
    cands=[ROOT/'.cache'] if ROOT.name!='_kailong_assets' else []
    if sys.platform=='win32':
        cands.append((Path(os.environ.get('LOCALAPPDATA') or Path.home()/'AppData'/'Local'))/'kailong-pdf'/'cache')
    else:
        cands.append((Path(os.environ.get('XDG_CACHE_HOME') or Path.home()/'.cache'))/'kailong-pdf')
    cands.append(Path(tempfile.gettempdir())/'kailong')
    for path in cands:
        try:
            path.mkdir(parents=True,exist_ok=True)
            return path
        except OSError:
            pass
    return Path(tempfile.gettempdir())
def add_gsas_paths():
    override=os.environ.get('KAILONG_GSAS','').strip().strip('"')
    exe=Path(sys.executable).resolve()
    bases=[Path(override)] if override else []
    bases.extend([exe.parent,Path(sys.prefix).resolve()])
    if len(exe.parents)>=2:bases.append(exe.parents[1])
    seen=set()
    for base in bases:
        try:res=base.resolve()
        except OSError:continue
        if res in seen or not res.is_dir():continue
        seen.add(res)
        for cand in (res,res/'GSAS-II',res/'GSAS-II'/'GSASII'):
            if (cand/'GSASII').is_dir() or (cand.name=='GSASII' and (cand/'GSASIIElem.py').is_file()):
                if str(cand) not in sys.path:sys.path.insert(0,str(cand))
        if os.name=='nt' and (res/'Library'/'bin').is_dir() and hasattr(os,'add_dll_directory'):
            dll=str(res/'Library'/'bin')
            if dll not in _DLL_HANDLES:_DLL_HANDLES.extend((os.add_dll_directory(dll),dll))
def subprocess_env():
    env=os.environ.copy()
    here=str(Path(__file__).resolve().parent)
    parts=[p for p in env.get('PYTHONPATH','').split(os.pathsep) if p]
    if here not in parts:
        env['PYTHONPATH']=os.pathsep.join([here,*parts]) if parts else here
    return env
def read_json(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def encode(data):
    return json.dumps(data,ensure_ascii=False,allow_nan=False,separators=(',',':')).encode('utf-8')
def stamp():
    return datetime.now().strftime('%Y-%m-%d %H:%M:%S')
def single_settings(qmin=.75,qmax=20.,rmin=1.5,rmax=16.):
    return dict(qmin=qmin,qmax=qmax,rmin=rmin,rmax=rmax,controls={'values':{},'fixed':[]})
def new(title='未命名工程'):
    return dict(application='kailong',version=VERSION,title=title,groups=[],active=0)
def single(gr,cif,settings,title=None,probe='xray',block=None):
    if probe not in PROBES:raise ValueError('未知探针')
    gr,cif=Path(gr),Path(cif)
    if not gr.is_file() or not cif.is_file():raise ValueError('请选择存在的 G(r) 数据文件和对应的 CIF 文件。')
    if gr.resolve()==cif.resolve():raise ValueError('G(r) 和 CIF 不能选择同一文件。')
    import cif40
    return dict(title=title or gr.stem,kind='single',probe=probe,settings=settings,runs=[],selected=-1,trace=0,
                gr_name=gr.name,cif_name=cif.name,gr=gr.read_text(encoding='utf-8-sig'),cif=cif40.read(cif,block=block))
def ase_group(g,model):
    """Create an independent single-phase experiment, preserving only data and ranges."""
    if not g or g['kind']!='single':raise ValueError('请先选择一条单相谱。')
    import userfit
    probe=g.get('probe','xray')
    settings=single_settings(*(g['settings'][k] for k in ('qmin','qmax','rmin','rmax')))
    if 'window' in g['settings']:settings['window']=g['settings']['window']
    validate(settings,'single')
    with TemporaryDirectory() as tmp:
        cif=Path(tmp)/'ASE_model.cif'
        cif.write_text(model['cif'],encoding='utf-8')
        userfit._crystal(cif,probe=probe)
    out=dict(kind='single',probe=probe,settings=settings,runs=[],selected=-1,trace=0,
             gr=g['gr'],gr_name=g['gr_name'],cif=model['cif'],cif_name=cif.name,
             title=Path(g['gr_name']).stem+' · ASE '+model['formula'],
             ase_spec=deepcopy(model['spec']),ase_version=model['version'])
    for k in ('source_info','spectrum','relative','bragg'):
        if k in g:out[k]=deepcopy(g[k])
    return out
def example():
    return single(ROOT/'example'/'synthetic_Ni.gr',ROOT/'example'/'synthetic_Ni.cif',single_settings(),'Ni · 合成示例')
def p2_example():
    return single(ROOT/'example'/'synthetic_P2.gr',ROOT/'example'/'synthetic_P2.cif',
                  dict(single_settings(1.,21.,1.5,15.), window='lorch'),'P2 中子 · 合成示例','neutron')
def joint_example():
    """FCC Ni pair and independent analytic hkl line series, with common a."""
    from examples_synthetic import ni_bragg
    group=example()
    group['title']='Ni · Bragg + PDF 合成示例'
    group['cif']=group['cif'].replace('3.510','3.548')
    group['cif_name']='Ni_start.cif'
    group['bragg']=dict(name='Ni · 已校正 d 谱',profile='d',origin='synthetic',data=ni_bragg().tolist())
    return group
def mix_example():
    import manual
    root=ROOT/'example'
    g=single(root/'synthetic_mix.gr',root/'synthetic_Ni.cif',single_settings(),'Ni + Fe · 双相合成示例')
    cfg=manual.make(g)
    cfg['phases'][0]['name']='Ni · FCC'
    manual.add_phase(cfg,(root/'synthetic_Fe.cif').read_text(encoding='utf8'),'Fe · BCC','xray')
    cfg['params']['p1.scale']['value']=.7
    cfg['params']['p2.scale']['value']=.3
    g['settings']['manual']=cfg
    return g
def current(g):
    if g and g['runs']:return g['runs'][g['selected']]
def modified(g):
    return bool(current(g) and g['settings']!=current(g)['settings'])
def select(g,index):
    step=g['runs'][index]
    g['selected']=index;g['settings']=deepcopy(step['settings'])
    if g['trace']>=len(step['data']['series']):g['trace']=0
def append(g,step):
    g['runs'].append(step);select(g,len(g['runs'])-1)
def save(document,path):
    path=Path(path)
    with NamedTemporaryFile(dir=path.parent,suffix='.tmp',delete=False) as f:tmp=Path(f.name)
    try:
        with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED,compresslevel=4) as ar:
            ar.writestr('project.json',encode(document))
        os.replace(tmp,path)
    finally:tmp.unlink(missing_ok=True)
def load(path):
    with zipfile.ZipFile(path) as ar:doc=json.loads(ar.read('project.json'))
    if doc.get('application')!='kailong' or doc.get('version') not in ('1.0','2.0','2.1','3.0','3.1','3.2','3.3.0rc1','3.4.0rc1','3.5.0rc1',VERSION):raise ValueError('不支持此工程版本。')
    if doc['version']!=VERSION:doc['_legacy']=True
    doc['version']=VERSION
    groups=doc['groups']
    if not isinstance(groups,list) or (groups and not 0<=doc['active']<len(groups)):raise ValueError('工程中所选数据集无效。')
    for g in groups:
        if g.get('kind')!='single':
            raise ValueError('此工程需要原版专用双曝光数据。请使用原版导出单条 G(r) 和 CIF 后再导入。')
        if not g.get('gr') or not g.get('cif'):raise ValueError('工程缺少单相结构或实验数据。')
        if g['runs']:
            curves=current(g)['data']['series']
            if not 0<=g['trace']<len(curves):raise ValueError('工程的曲线索引有误。')
    return doc
def request(g,preview):
    return dict(**{k:g[k] for k in ['title','kind','settings','gr','cif','probe','spectrum','source_info','relative'] if k in g},preview=preview)
def validate(s,kind):
    if kind=='single':
        from qwindows import LABELS
        if s.get('window','rectangle') not in LABELS:raise ValueError('请选择有效的 Q 窗函数。')
        if not (0<=s['qmin']<s['qmax']<=40 and 0<s['rmin']<s['rmax']<=80):
            raise ValueError('请检查区间。要求 0 ≤ Q 下限 < 上限 ≤ 40，0 < r 下限 < 上限 ≤ 80。')
    else:raise ValueError('请使用单相数据集。多条谱可在高级分析中联合精修。')
def pack(root):
    raw=io.BytesIO()
    with zipfile.ZipFile(raw,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(root.iterdir()):
            if p.is_file() and p.name!='result.json':z.write(p,p.name)
    return base64.b64encode(raw.getvalue()).decode('ascii')
def unpack(step,folder):
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=False)
    with zipfile.ZipFile(io.BytesIO(base64.b64decode(step['files']))) as z:
        for name in z.namelist():
            if Path(name).name!=name:raise ValueError('工程中的附件名无效。')
            (folder/name).write_bytes(z.read(name))
    (folder/'result.json').write_bytes(encode(step['data']))
    (folder/'settings.json').write_bytes(encode(step['settings']))
def get_artifact(step,name):
    with zipfile.ZipFile(io.BytesIO(base64.b64decode(step['files']))) as z:return z.read(name).decode('utf-8-sig')
def calculate(job,root,progress):
    s=job['settings'];kind=job['kind'];preview=job['preview']
    validate(s,kind);root.mkdir(exist_ok=True)
    import userfit
    gr=root/'input.gr';cif=root/'input.cif'
    import qwindows
    source={k:v for k,v in job.get('spectrum',{}).items() if k!='xy'}
    (root/'source.json').write_bytes(encode(dict(scope=qwindows.scope(job),probe=job.get('probe','xray'),
                source=source,import_info=job.get('source_info'),settings=s)))
    gr.write_text(qwindows.observation(job,root),encoding='utf-8');cif.write_text(job['cif'],encoding='utf-8')
    if 'manual' in s:
        import manual
        v=manual.fit(job,gr,root,progress)
        v['name']=job['title']
        if qwindows.scope(job)=='相对 G*':
            v['notes'].insert(0,'相对 G*，仅供同批条件比较。占位与尺度须有独立证据。')
        mode='人工精修' if v['manual']['free'] else '固定计算'
        if not preview and not v['manual']['converged']:mode='人工精修 · 未收敛'
        return dict(when=stamp(),mode='仅计算' if preview else mode,settings=deepcopy(s),
                    data=dict(series=[v],notes=[]),files=pack(root))
    try:
        v=userfit.fit(cif,gr,root,preview=preview,progress=progress,probe=job.get('probe','xray'),**s)
    except (KeyError,IndexError) as exc:raise ValueError('CIF 缺少晶胞或原子坐标字段。请检查单相结构。') from exc
    v['name']=job['title'];mode='单相精修'
    if len(v['fixed'])==4 or ('scale' in v['fixed'] and v['values']['scale']==0):mode='固定计算'
    payload=dict(series=[v],notes=['单相模型固定分数坐标、占位与轴比，统一展宽不能直接解释为 Mn–O 键宽。'])
    if qwindows.scope(job)=='相对 G*':
        msg='相对 G*，缺少完整绝对校正。仅作同批条件模型比较。'
        v['notes'].insert(0,msg);payload['notes'].insert(0,msg)
    return dict(when=stamp(),mode='仅计算' if preview else mode,settings=deepcopy(s),data=payload,files=pack(root))
def worker(folder):
    folder=Path(folder)
    def progress(n,label):
        p=folder/'next';p.write_bytes(encode([n,label]))
        try:os.replace(p,folder/'progress')
        except PermissionError:pass
    try:
        progress(1,'初始化计算环境')
        job=read_json(folder/'job.json')
        if 'box_config' in job:
            import box40
            cfg=job.pop('box_config')
            result=box40.run(job,cfg,folder/'out',progress)
            step=dict(box=True,settings=cfg,data=result,files=pack(folder/'out'),when=stamp())
        elif 'joint_config' in job:
            import joint35
            cfg=job.pop('joint_config')
            result=joint35.run(job,cfg,folder/'out',progress,job['preview'])
            step=dict(joint=True,settings=cfg,data=result,files=pack(folder/'out'),when=stamp())
        else:
            step=calculate(job,folder/'out',progress)
        (folder/'done.json').write_bytes(encode(step))
        return 0
    except Exception as e:
        traceback.print_exc()
        (folder/'error.txt').write_text(str(e) or '计算未收敛，请检查输入或调整参数。',encoding='utf8')
        return 1
if __name__=='__main__':
    sys.exit(worker(sys.argv[1]))
