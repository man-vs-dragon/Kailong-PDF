"""Control the manual refinement workbench with portable JSON configurations."""
import argparse
from contextlib import redirect_stdout
from copy import deepcopy
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zipfile import BadZipFile

import project as P


class ArgumentError(ValueError):
    pass


class Parser(argparse.ArgumentParser):
    def error(self, message):
        raise ArgumentError(message)


def finite(text):
    value=float(text)
    if not math.isfinite(value):
        raise ArgumentError('数值必须有限。')
    return value


def parse(argv):
    parser=Parser(prog='kailong.cmd manual',description=__doc__,
                  epilog='Commands emit one UTF-8 JSON object. See docs/manual-api.md for examples.')
    commands=parser.add_subparsers(dest='command',required=True)
    commands.add_parser('schema',help='Print the complete configuration JSON Schema')
    info=commands.add_parser('inspect',help='List datasets, their 1-based numbers and current runs')
    info.add_argument('--project',type=Path,required=True)
    for name,description in (
        ('init','Create config.json and an embedded project from a dataset'),
        ('validate','Evaluate constraints and check inputs without fitting'),
        ('run','Compute a preview or refine, then save the full project and results')):
        cmd=commands.add_parser(name,help=description,description=description,allow_abbrev=False)
        if name=='init':
            src=cmd.add_mutually_exclusive_group(required=True)
            src.add_argument('--demo',choices=('ni','p2','mix'))
            src.add_argument('--gr',type=Path,help='UTF-8 two-column r, G(r) text file')
            src.add_argument('--project',type=Path)
            cmd.add_argument('--cif',type=Path)
            cmd.add_argument('--block',help='Structural CIF data block')
            cmd.add_argument('--probe',choices=tuple(P.PROBES))
            cmd.add_argument('--relative',action='store_true',help='Label a supplied curve as relative G*')
        else:
            cmd.add_argument('--config',type=Path,required=True,help='Full JSON recipe from init or the desktop')
            cmd.add_argument('--project',type=Path,help='Default is project.klproj beside the config')
        cmd.add_argument('--group',type=int,help='1-based project dataset number, default active group')
        for key in ('qmin','qmax','rmin','rmax'):
            cmd.add_argument('--'+key,type=finite)
        cmd.add_argument('--window',choices=('rectangle','lorch','cosine'))
        cmd.add_argument('--add-phase',type=Path,action='append',default=[],metavar='CIF')
        cmd.add_argument('--remove-phase',action='append',default=[],metavar='ID')
        cmd.add_argument('--patch',type=Path,help='Partial JSON edits after phase changes')
        cmd.add_argument('--set',dest='changes',action='append',default=[],metavar='KEY=VALUE')
        free=cmd.add_mutually_exclusive_group()
        free.add_argument('--only',nargs='+',metavar='KEY',help='Refine exactly these independent parameters')
        free.add_argument('--freeze-all',action='store_true',help='Evaluate with all parameters fixed')
        hold=cmd.add_mutually_exclusive_group()
        hold.add_argument('--exclude',type=finite,nargs=2,metavar=('LO','HI'),action='append',
                          help='Replace held-out r intervals in angstrom, repeat for additional intervals')
        hold.add_argument('--include-all',action='store_true',help='Clear held-out intervals')
        cmd.add_argument('--capacity',type=finite,help='ATG rank budget in percent, 100 for full Jacobians')
        cmd.add_argument('--loss',choices=('linear','soft_l1'))
        cmd.add_argument('--max-nfev',type=int)
        if name=='run':
            cmd.add_argument('--preview',action='store_true',help='Use current values without optimization')
        if name!='validate':
            cmd.add_argument('--out',required=True,type=Path,help='New output directory')
    return parser.parse_args(argv)


def _unique(pairs):
    result={}
    for key,value in pairs:
        if key in result:
            raise ValueError(f'JSON 字段重复，无法确定取值。{key}')
        result[key]=value
    return result


def read(path):
    payload=json.loads(path.read_text(encoding='utf-8-sig'),object_pairs_hook=_unique)
    if not isinstance(payload,dict):
        raise ValueError(f'{path.name} 的顶层必须是 JSON 对象。')
    P.encode(payload)  # Also rejects NaN and infinity before a patch can overwrite them.
    return payload


def _param(cfg,key):
    if key not in cfg['params']:
        raise ValueError(f'未知参数 {key}。请从 config.json 中选取完整标识。')
    spec=cfg['params'][key]
    if spec['lock']:
        raise ValueError(f"{key} 受晶体学约束。{spec['lock']}")
    return spec


def apply_patch(cfg,patch):
    """Merge editable fields only. The solver validates all resulting ties and bounds."""
    unknown=patch.keys()-{'params','capacity','loss','max_nfev','exclude'}
    if unknown:
        raise ValueError('未知配置字段 '+', '.join(sorted(unknown)))
    updates=patch.get('params',{})
    if not isinstance(updates,dict):
        raise ValueError('params 必须是以参数标识为键的 JSON 对象。')
    for key,edit in updates.items():
        spec=_param(cfg,key)
        if not isinstance(edit,dict) or not edit or edit.keys()-{'min','max','value','free','tie'}:
            raise ValueError(f'{key} 仅可修改 min、max、value、free、tie。')
        spec.update(edit)
        if spec['tie'] is not None:
            if 'value' in edit or edit.get('free'):
                raise ValueError(f'{key} 是关联参数。请修改来源或先通过 tie=null 解除关联。')
            spec['free']=False
    cfg.update({k:v for k,v in patch.items() if k!='params'})


def edit(cfg,opts,probe):
    import manual
    for pid in opts.remove_phase:
        manual.remove_phase(cfg,pid)
    for path in opts.add_phase:
        import cif40
        manual.add_phase(cfg,cif40.read(path),path.stem,probe)
    if opts.patch:
        apply_patch(cfg,read(opts.patch))
    for text in opts.changes:
        key,sep,value=text.partition('=')
        if not sep:
            raise ArgumentError('--set 需要 KEY=VALUE。')
        apply_patch(cfg,{'params':{key:{'value':finite(value)}}})
    if opts.only or opts.freeze_all:
        for node in cfg['params'].values():
            node['free']=False
        for key in opts.only or []:
            spec=_param(cfg,key)
            if spec['tie'] is not None:
                raise ValueError(f'{key} 已关联，请选择来源参数或显式解除关联。')
            spec['free']=True
    for key in ('capacity','loss','max_nfev','exclude'):
        value=getattr(opts,key)
        if value is not None:
            cfg[key]=value
    if opts.include_all:
        cfg['exclude']=[]
    evaluated=manual.validate(cfg,probe)
    for key,value in evaluated.items():
        cfg['params'][key]['value']=value
    return evaluated


def _ranges(g):
    settings=g['settings']
    return dict(window=settings.get('window','rectangle'),
                **{k:settings[k] for k in ('qmin','qmax','rmin','rmax')})


def _group_info(g,i):
    import qwindows
    current=P.current(g)
    return dict(group=i,sample=g['title'],probe=g.get('probe','xray'),scope=qwindows.scope(g),
                ranges=_ranges(g),manual='manual' in g['settings'],runs=len(g['runs']),
                selected=g['selected']+1 if current else None,modified=P.modified(g),
                mode=current['mode'] if current else None)


def _document(opts):
    from kailong_cli import dataset
    if opts.command=='init' and not opts.gr:
        if opts.cif or opts.probe or opts.relative:
            raise ArgumentError('--cif、--probe 与 --relative 只用于 --gr。')
    if opts.command=='init' and not opts.project:
        if opts.group is not None:
            raise ArgumentError('--group 仅适用于工程。')
        if opts.demo:
            g={'ni':P.example,'p2':P.p2_example,'mix':P.mix_example}[opts.demo]()
        else:
            g=dataset(opts)
        return dict(P.new(g['title']),groups=[g])
    path=opts.project or opts.config.with_name('project.klproj')
    doc=P.load(path)
    doc.pop('_legacy',None)
    if opts.group is not None:
        doc['active']=opts.group-1
    if not 0<=doc['active']<len(doc['groups']):
        raise ValueError('请输入工程中有效的数据组编号，从 1 开始。')
    return doc


def prepare(opts):
    import manual
    cfg=None if opts.command=='init' else read(opts.config)
    doc=_document(opts)
    g=doc['groups'][doc['active']]
    s=g['settings']
    if opts.command=='init':
        cfg=deepcopy(s['manual']) if 'manual' in s else manual.make(g)
        step=P.current(g)
        if 'manual' in s and step and not P.modified(g):
            tr=step['data']['series'][0]
            if 'manual' in tr:
                cfg=manual.adopt(cfg,tr)
    for key in ('qmin','qmax','rmin','rmax','window'):
        value=getattr(opts,key)
        if value is not None:
            s[key]=value
    P.validate(s,g['kind'])
    evaluated=edit(cfg,opts,g.get('probe','xray'))
    s['manual']=cfg
    free=[key for key,spec in cfg['params'].items() if spec['free']]
    summary=dict(_group_info(g,doc['active']+1),values=evaluated,free=free,
                 phases=[dict(id=p['id'],name=p['name']) for p in cfg['phases']],
                 exclude=cfg.get('exclude',[]),loss=cfg['loss'],capacity=cfg['capacity'],
                 max_nfev=cfg['max_nfev'])
    return doc,g,cfg,summary


def _write(path,data):
    path.write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,indent=2)+'\n',encoding='utf-8')


def execute(opts):
    summary=dict(ok=True,version=P.VERSION,command=opts.command)
    if opts.command=='schema':
        return dict(summary,schema=read(P.ROOT/'docs'/'manual.schema.json'))
    if opts.command=='inspect':
        doc=P.load(opts.project)
        return dict(summary,active=doc['active']+1 if doc['groups'] else None,
                    groups=[_group_info(g,i) for i,g in enumerate(doc['groups'],1)])
    if opts.command!='validate':
        dest=opts.out.resolve()
        if dest.exists():
            raise FileExistsError(f'输出目录已存在，请另选新目录。{dest}')
    doc,g,cfg,details=prepare(opts)
    summary.update(details)
    import manual
    if opts.command=='validate':
        import qwindows
        import userfit
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/'input.gr'
            path.write_text(qwindows.observation(g),encoding='utf-8')
            r,y=userfit._read_gr(path,g['settings']['rmin'],g['settings']['rmax'])
            keep=manual.training_mask(r,cfg)
            if math.sqrt(float(y[keep] @ y[keep]))<1.e-14:
                raise ValueError('训练区信号为零，不能拟合。')
            summary.update(points=len(r),training_points=int(keep.sum()),holdout_points=int((~keep).sum()))
        return summary
    dest.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=dest.parent,prefix='.kailong-') as tmp:
        root=Path(tmp)
        result=root/'bundle'
        result.mkdir()
        if opts.command=='run':
            step=P.calculate(P.request(g,opts.preview),root/'work',lambda *_:None)
            P.append(g,step)
            P.unpack(step,result/'fit')
            trace=step['data']['series'][0]
            info=trace['manual']
            summary.update(_group_info(g,doc['active']+1))
            summary.update({k:v for k,v in info.items() if k not in ('phases','curves')})
            summary.update(rw_percent=trace['rw'],preview=opts.preview,notes=trace.get('notes',[]),
                           phases=[{k:v for k,v in phase.items() if k!='curve'} for phase in info['phases']])
            cfg=manual.adopt(cfg,trace)
        P.save(doc,result/'project.klproj')
        _write(result/'config.json',cfg)
        _write(result/'summary.json',summary)
        result.rename(dest)
    return summary


def main(argv):
    try:
        opts=parse(argv)
        with redirect_stdout(sys.stderr):
            summary=execute(opts)
        print(P.encode(summary).decode('utf-8'))
        return 0
    except Exception as exc:
        if isinstance(exc,ArgumentError):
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
