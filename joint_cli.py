"""Refine a PDF with optional Bragg data and a shared crystallographic model."""
from contextlib import redirect_stdout
from copy import deepcopy
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zipfile import BadZipFile

import manual_cli as M
import project as P


CONTROLS=('weight','dmin','dmax','background','exclude_d','elastic_gpa')
LOCAL=('axis','pairs','order')
BRAGG_PARAMS=('bragg_res','bragg_eta')
P2_PARAMS=('mn_o','mg_o','mo_sigma')


def parse(argv):
    parser=M.Parser(prog='kailong.cmd joint',description=__doc__,
                    epilog='Machine-readable responses. See docs/joint-api.md for examples.')
    commands=parser.add_subparsers(dest='command',required=True)
    commands.add_parser('schema',help='Print the self-contained configuration JSON Schema')
    info=commands.add_parser('inspect',help='List project groups and joint run counts')
    info.add_argument('--project',type=Path,required=True)
    for name,description in (
        ('init','Create a joint configuration and a project from PDF data'),
        ('catalog','List selectable site pairs and mixed sublattices'),
        ('validate','Check the edited model and data without refining'),
        ('run','Evaluate both domains, optionally refine and save a new project')):
        cmd=commands.add_parser(name,help=description,description=description,allow_abbrev=False)
        if name=='init':
            src=cmd.add_mutually_exclusive_group(required=True)
            src.add_argument('--demo',choices=('ni','p2','mix','joint'))
            src.add_argument('--project',type=Path)
            src.add_argument('--gr',type=Path,help='Two-column r and reduced G(r), UTF-8')
            pdf=cmd.add_argument_group('PDF text input with --gr')
            pdf.add_argument('--cif',type=Path)
            pdf.add_argument('--block',help='Structural CIF data block')
            pdf.add_argument('--probe',choices=tuple(P.PROBES))
            for key in ('qmin','qmax','rmin','rmax'):
                pdf.add_argument('--'+key,type=M.finite)
            pdf.add_argument('--window',choices=('rectangle','lorch','cosine'))
            pdf.add_argument('--relative',action='store_true',help='Label supplied data as relative G*')
        else:
            cmd.add_argument('--config',type=Path,required=True,help='Joint configuration from init or a prior run')
            cmd.add_argument('--project',type=Path,help='Default is project.klproj next to the configuration')
        cmd.add_argument('--group',type=int,help='1-based group number, default active group')
        data=cmd.add_argument_group('Bragg input')
        file=data.add_mutually_exclusive_group()
        file.add_argument('--bragg',type=Path,help='GPPD Bank 2, or a table of x, I and optional uncertainty')
        file.add_argument('--group-bragg',action='store_true',help='Restore the paired data carried by this group')
        file.add_argument('--detach-bragg',action='store_true',help='Clear Bragg data and select PDF-only refinement')
        data.add_argument('--axis',choices=('d','q','tof'),help='Table axis in angstrom, inverse angstrom or microseconds')
        data.add_argument('--profile',choices=('d','tof'))
        cal=data.add_mutually_exclusive_group()
        cal.add_argument('--prm',type=Path,help='GPPD Bank 2 instrument parameter file')
        cal.add_argument('--calibration',type=M.finite,nargs=3,metavar=('DIFC','DIFA','ZERO'))
        data.add_argument('--weight',type=M.finite,help='Bragg weight in [0,1). Zero fits PDF only.')
        data.add_argument('--dmin',type=M.finite)
        data.add_argument('--dmax',type=M.finite)
        data.add_argument('--background',type=int,help='Background order (0 to 10)')
        for suffix,unit in (('','PDF r'),('-d','Bragg d')):
            hold=cmd.add_mutually_exclusive_group()
            hold.add_argument('--exclude'+suffix,type=M.finite,nargs=2,metavar=('LO','HI'),action='append',
                              help=f'Replace held-out {unit} intervals in angstrom. Repeat for more intervals.')
            hold.add_argument('--include-all'+suffix,action='store_true',help=f'Clear {unit} holdouts')
        edit=cmd.add_argument_group('Shared model and microstructure')
        edit.add_argument('--direction',type=M.finite,nargs=3,metavar=('U','V','W'))
        edit.add_argument('--pair',action='append',default=[],metavar='PHASE:SITE:SITE:N',
                          help='Append the Nth distance shell for a pair of asymmetric sites. Repeat as needed.')
        edit.add_argument('--clear-pairs',action='store_true')
        edit.add_argument('--radius',type=M.finite,default=6.,help='Maximum catalog distance in angstrom')
        edit.add_argument('--manual-config',type=Path,help='Replace the inner model with a manual config.json')
        edit.add_argument('--add-phase',type=Path,action='append',default=[],metavar='CIF')
        edit.add_argument('--remove-phase',action='append',default=[],metavar='ID')
        edit.add_argument('--patch',type=Path,help='JSON edits to manual, micro or fit controls')
        edit.add_argument('--set',dest='changes',action='append',default=[],metavar='KEY=VALUE',
                          help='Set a parameter. For the supported neutron P2 model, set p2_local=1 '
                               'before releasing mn_o, mg_o or mo_sigma.')
        free=edit.add_mutually_exclusive_group()
        free.add_argument('--only',nargs='+',metavar='KEY',help='Release exactly the specified independent keys')
        free.add_argument('--freeze-all',action='store_true')
        edit.add_argument('--elastic-gpa',type=M.finite,help='Optional modulus in GPa for a stress scale estimate')
        edit.add_argument('--loss',choices=('linear','soft_l1'))
        edit.add_argument('--max-nfev',type=int)
        edit.add_argument('--capacity',type=M.finite,help='PDF ATG rank budget in percent, 50 to 100')
        if name=='run':
            cmd.add_argument('--preview',action='store_true',help='Evaluate the supplied parameter values')
        if name not in ('validate','catalog'):
            cmd.add_argument('--out',type=Path,required=True,help='New output directory')
    return parser.parse_args(argv)


def _schema():
    """Resolve the local manual schema once for clients with no filesystem access."""
    docs=P.ROOT/'docs'
    schema=M.read(docs/'joint.schema.json')
    inner=M.read(docs/'manual.schema.json')
    inner.pop('$schema')
    schema['$defs'].update(inner.pop('$defs'))
    schema['properties']['manual']=inner
    return schema


def _document(opts):
    if opts.command=='init' and not opts.gr:
        if opts.relative or any(getattr(opts,k) is not None for k in
                                ('qmin','qmax','rmin','rmax','window','probe','cif','block')):
            raise M.ArgumentError('PDF 输入参数仅用于 --gr，工程和示例沿用已有数据范围。')
        if opts.demo=='joint':
            if opts.group is not None:
                raise M.ArgumentError('--group 仅适用于工程。')
            g=P.joint_example()
            return dict(P.new(g['title']),groups=[g])
    return M._document(opts)


def _bragg(g,cfg,opts):
    import bragg_input
    if not opts.bragg:
        if opts.profile or opts.axis or opts.prm or opts.calibration:
            raise M.ArgumentError('坐标轴、峰形和标定参数仅用于 --bragg。')
        if opts.detach_bragg:
            cfg.update(bragg=None,weight=0.,exclude_d=[])
        if not opts.group_bragg:
            return
        obs=bragg_input.from_group(g)
        if not obs:
            raise ValueError('当前数据组没有可用的配套衍射谱。')
    else:
        cal=opts.calibration
        if opts.prm:
            import gppd
            cal=gppd.calibration(opts.prm)
        if cal is None:
            cal=g.get('spectrum',{}).get('calibration')
        obs=bragg_input.read(opts.bragg,axis=opts.axis or 'd',calibration=cal,profile=opts.profile)
    lo,hi=bragg_input.limits(obs)
    if cfg['bragg'] is None:
        cfg['weight']=.5
        for key in BRAGG_PARAMS:
            cfg['micro'][key]['free']=True
    cfg.update(bragg=obs,dmin=lo,dmax=hi,exclude_d=[])


def _micro(cfg,key,change):
    if key not in cfg['micro']:
        raise ValueError(f'未知微结构参数 {key}。')
    if not isinstance(change,dict) or not change or change.keys()-{'min','max','value','free'}:
        raise ValueError(f'{key} 仅可修改 min、max、value、free。')
    if key=='layer_step' and change.get('free'):
        raise ValueError('layer_step 表示每个晶胞的层数，请设定固定值。')
    if key=='p2_local' and change.get('free'):
        raise ValueError('p2_local 为固定开关，用 --set p2_local=1 启用或设为 0 关闭。')
    cfg['micro'][key].update(change)


def apply_patch(cfg,patch):
    unknown=patch.keys()-set(CONTROLS+LOCAL)-{'manual','micro'}
    if unknown:
        raise ValueError('未知联合精修字段 '+', '.join(sorted(unknown)))
    if not all(isinstance(patch.get(k,{}),dict) for k in ('manual','micro')):
        raise ValueError('manual 与 micro 补丁应为 JSON 对象。')
    M.apply_patch(cfg['manual'],patch.get('manual',{}))
    for key,change in patch.get('micro',{}).items():
        _micro(cfg,key,change)
    cfg.update({k:patch[k] for k in CONTROLS+LOCAL if k in patch})


def _local_controls(g,cfg,opts):
    import pairs40 as A
    if opts.direction is not None:cfg['axis']=opts.direction
    if opts.clear_pairs:cfg['pairs']=[]
    if not all(isinstance(cfg.get(key,[]),list) for key in ('pairs','order')):
        raise ValueError('pairs 和 order 必须为 JSON 数组。')
    if opts.pair:
        rows=A.catalog(g,cfg,.2,opts.radius)
        for value in opts.pair:
            fields=value.split(':')
            if len(fields)!=4 or not fields[3].isdecimal():
                raise M.ArgumentError('--pair 格式示例 p1:Ni1:Ni1:1。')
            pid,a,b,n=fields
            match=[r for r in rows if r['phase']==pid and {r['a'],r['b']}=={a,b}]
            if not 1<=int(n)<=len(match):
                raise ValueError(f'{value} 找不到相应配位壳。请先用 joint catalog 核对位点名或增大 --radius。')
            cfg.setdefault('pairs',[]).append(A.rule(match[int(n)-1]))
    out={}
    groups={}
    for i,r in enumerate(cfg.get('pairs',[]) or [],1):
        if not isinstance(r,dict):raise ValueError('配位壳设置需要 JSON 对象。')
        for k in ('center','width'):
            spec=r.get(k)
            if not isinstance(spec,dict):raise ValueError('请完整指定原子对的中心和宽度。')
            key=f'pair{i}.{k}'
            link=spec.get('link')
            if not isinstance(link,str):raise ValueError('请输入有效的关联名或空字符串。')
            out[key]=groups.setdefault((k,link or key),[])
            out[key].append(spec)
    for i,r in enumerate(cfg.get('order',[]) or [],1):
        if not isinstance(r,dict) or not isinstance(r.get('alpha'),dict):raise ValueError('请完整指定有序参数。')
        out[f'order{i}.alpha']=[r['alpha']]
    return out


def _edit(g,cfg,opts):
    import manual
    model=cfg['manual']
    for pid in opts.remove_phase:
        manual.remove_phase(model,pid)
    for path in opts.add_phase:
        import cif40
        manual.add_phase(model,cif40.read(path),path.stem,g.get('probe','xray'))
    had_local=cfg['micro']['p2_local']['value']
    patch=M.read(opts.patch) if opts.patch else {}
    apply_patch(cfg,patch)
    local=_local_controls(g,cfg,opts)
    # As in the editor, switching to PDF alone also freezes inherited
    # Bragg-only controls. Explicit releases still go through validation.
    if opts.weight==0 or (opts.weight is None and (patch.get('weight')==0 or opts.detach_bragg)):
        for key in BRAGG_PARAMS:
            if 'free' not in patch.get('micro',{}).get(key,{}):
                cfg['micro'][key]['free']=False
    for text in opts.changes:
        key,sep,value=text.partition('=')
        if not key or not sep:
            raise M.ArgumentError('--set 需要 KEY=VALUE。')
        try:
            change={'value':M.finite(value)}
        except ValueError as exc:
            raise M.ArgumentError(f'--set {key} 需要有限数值。') from exc
        if key in cfg['micro']:
            _micro(cfg,key,change)
        elif key in local:
            for item in local[key]:item.update(change)
        else:
            M.apply_patch(model,{'params':{key:change}})
    if had_local and cfg['micro']['p2_local']['value']==0:
        for key in P2_PARAMS:
            if 'free' not in patch.get('micro',{}).get(key,{}):
                cfg['micro'][key]['free']=False
    if opts.only or opts.freeze_all:
        for values in local.values():
            for item in values:item['free']=False
        for spec in (*model['params'].values(),*cfg['micro'].values()):
            spec['free']=False
        for key in opts.only or []:
            if key in cfg['micro']:
                _micro(cfg,key,{'free':True})
            elif key in local:
                for item in local[key]:item['free']=True
            else:
                M.apply_patch(model,{'params':{key:{'free':True}}})
    if not cfg['micro']['p2_local']['value'] and any(cfg['micro'][k]['free'] for k in P2_PARAMS):
        raise ValueError('释放 mn_o、mg_o 或 mo_sigma 前，须在指定的单相中子 P2 模型中设置 --set p2_local=1。')
    for block,keys in ((model,('max_nfev','loss','exclude','capacity')),(cfg,CONTROLS)):
        for key in keys:
            if getattr(opts,key) is not None:
                block[key]=getattr(opts,key)
    if opts.include_all:
        model['exclude']=[]
    if opts.include_all_d:
        cfg['exclude_d']=[]


def _describe(cfg):
    obs=cfg['bragg']
    return dict(weight=cfg['weight'],dmin=cfg['dmin'],dmax=cfg['dmax'],
                pair_count=len(cfg.get('pairs',[])),order_count=len(cfg.get('order',[])),axis=cfg.get('axis',[0,0,1]),
                bragg=dict(name=obs['name'],profile=obs['profile'],rows=len(obs['data']),
                           axis=obs.get('axis'),origin=obs.get('origin')) if obs else None,
                background=cfg['background'],elastic_gpa=cfg.get('elastic_gpa',0.),
                exclude=cfg['manual'].get('exclude',[]),exclude_d=cfg['exclude_d'],
                loss=cfg['manual']['loss'],max_nfev=cfg['manual']['max_nfev'],capacity=cfg['manual']['capacity'],
                phases=[dict(id=z['id'],name=z['name']) for z in cfg['manual']['phases']])


def _group(g,i):
    info=M._group_info(g,i)
    info.update(joint_runs=len(g.get('joint_runs',[])),joint_config='joint_config' in g)
    if g.get('joint_config'):
        info.update(_describe(g['joint_config']))
    return info


def _prepare(opts):
    import joint35
    cfg=None if opts.command=='init' else M.read(opts.config)
    doc=_document(opts)
    g=doc['groups'][doc['active']]
    if cfg is None:
        cfg=deepcopy(joint35.make(g))
    if opts.manual_config:
        cfg['manual']=M.read(opts.manual_config)
    _bragg(g,cfg,opts)
    _edit(g,cfg,opts)
    report=joint35.validate(g,cfg)
    for key,spec in cfg['manual']['params'].items():
        spec['value']=report['values'][key]
    return doc,g,cfg,report


def execute(opts):
    result=dict(ok=True,version=P.VERSION,command=opts.command)
    if opts.command=='schema':
        return dict(result,schema=_schema())
    if opts.command=='inspect':
        doc=P.load(opts.project)
        return dict(result,active=doc['active']+1 if doc['groups'] else None,
                    groups=[_group(g,i) for i,g in enumerate(doc['groups'],1)])
    if opts.command not in ('validate','catalog'):
        dest=opts.out.resolve()
        if dest.exists():
            raise FileExistsError(f'输出目录已存在，请另选新目录。{dest}')
    doc,g,cfg,report=_prepare(opts)
    result.update(_group(g,doc['active']+1))
    result.update(_describe(cfg))
    result.update(report)
    if opts.command=='catalog':
        import pairs40
        result['catalog']=pairs40.catalog(g,cfg,.2,opts.radius)
        result['order_options']=pairs40.order_options(g,cfg)
        return result
    if opts.command=='validate':
        return result
    import joint35
    dest.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=dest.parent,prefix='.kailong-') as tmp:
        output=Path(tmp)/'bundle'
        output.mkdir()
        if opts.command=='run':
            folder=output/'fit'
            data=joint35.run(g,cfg,folder,lambda *_:None,preview=opts.preview)
            joint35.append(g,cfg,data,folder)
            result.update(data['summary'])
        else:
            g['joint_config']=cfg
        result.update(joint_runs=len(g.get('joint_runs',[])),joint_config=True)
        P.save(doc,output/'project.klproj')
        M._write(output/'config.json',g['joint_config'])
        M._write(output/'summary.json',result)
        output.rename(dest)
    return result


def main(argv):
    try:
        opts=parse(argv)
        with redirect_stdout(sys.stderr):
            result=execute(opts)
        print(P.encode(result).decode('utf-8'))
        return 0
    except Exception as exc:
        if isinstance(exc,M.ArgumentError):
            code='arguments'
        elif isinstance(exc,ImportError):
            code='dependency'
        elif isinstance(exc,(OSError,BadZipFile)):
            code='file'
        elif isinstance(exc,(ValueError,KeyError,IndexError,TypeError,AttributeError)):
            code='invalid_input'
        else:
            code='calculation'
        print(P.encode(dict(ok=False,code=code,error=str(exc) or type(exc).__name__)).decode('utf-8'))
        return 2 if code=='arguments' else 1


if __name__=='__main__':
    sys.exit(main(sys.argv[1:]))
