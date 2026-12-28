"""Headless entry to the same project operations as Kailong PDF for Windows."""
import argparse
import importlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory

import project as P


def doctor():
    """Print runtime information only. No network requests or environment changes."""
    import ase_bridge
    P.add_gsas_paths()
    os.environ.setdefault('MPLCONFIGDIR', str(P.cache_dir()))
    print(f"Kailong PDF {P.VERSION}   Python {platform.python_version()}   {platform.system()} {platform.machine()}")
    ok = True
    for name, required in [('numpy',True),('scipy',True),('wx',False),('matplotlib',False),
                           ('CifFile',True),('userfit',True),('PIL',False),('h5py',False)]:
        label = 'GSAS-II + Kailong solver' if name=='userfit' else name
        try:
            mod = importlib.import_module(name)
            if name=='numpy':
                assert (mod.eye(2)@mod.ones(2)).sum()==2
            if name=='userfit':
                mod._crystal(P.ROOT/'example'/'synthetic_Ni.cif')
            print(f"[OK] {label} {getattr(mod,'__version__','')}")
        except Exception as exc:
            print(f"[{'FAILED' if required else 'optional'}] {label} {exc}")
            ok &= not required
    try:
        exe = ase_bridge.detect()
        info = subprocess.run([exe,'-I','-B','-c','import ase;print(ase.__version__)'],
                              capture_output=True,text=True,timeout=15,check=True) if exe else None
        print('[OK] ASE '+info.stdout.strip() if info else '[optional] ASE not configured')
    except (OSError,subprocess.SubprocessError):
        print('[optional] Check KAILONG_ASE')
    return 0 if ok else 1


def dataset(opts):
    fields = ('cif','probe','qmin','qmax','rmin','rmax','window')
    if opts.demo:
        if any(getattr(opts,k) is not None for k in fields) or opts.relative:
            raise ValueError('示例使用预设条件。自定义参数时请改用 --gr 和 --cif。')
        return P.example() if opts.demo=='ni' else P.p2_example()
    missing = ['--'+k for k in fields if getattr(opts,k) is None]
    if missing:
        raise ValueError('请提供完整的 G(r) 精修条件  '+' '.join(missing))
    s = dict(P.single_settings(opts.qmin,opts.qmax,opts.rmin,opts.rmax), window=opts.window)
    P.validate(s,'single')
    group = P.single(opts.gr,opts.cif,s,probe=opts.probe,block=getattr(opts,'block',None))
    import scatterio
    source=scatterio.load(opts.gr)
    if (source.image is not None or source.frames!=1 or source.axis not in ('r','unknown')
            or source.signal in ('sq','fq','rdf') or source.xy.shape[1]!=2):
        raise ValueError('--gr 仅接收 r 与已约化 G(r) 两列文本。请用桌面导入选择其他数据。')
    group['relative'] = opts.relative or 'relative=1' in group['gr'][:2048]
    return group


def fit(opts):
    """Stage a new result beside the requested directory. Publish on success only."""
    dest = opts.out.resolve()
    if dest.exists():
        raise ValueError('输出目录已存在，请另选新目录。')
    g = dataset(opts)
    import lab
    import qwindows
    dest.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=dest.parent,prefix='.kailong-') as temp:
        root = Path(temp)
        result = root/'bundle'
        result.mkdir()
        def quiet(*args):
            pass
        step = P.calculate(P.request(g,False),root/'work',quiet)
        P.append(g,step)
        P.unpack(step,result/'fit')
        tr = step['data']['series'][0]
        summary = dict(version=P.VERSION, sample=g['title'], probe=g['probe'],
                       scope=qwindows.scope(g), ranges=tr['ranges'], rw_percent=tr['rw'],
                       values=tr['values'], parameters=tr['params'], notes=tr['notes'],
                       analysis=opts.analysis)
        if opts.analysis:
            method=opts.analysis
            job=lab.request(g,lab.options(method))
            out=result/method
            data=lab.compute(job,out,quiet)
            g['studies']={f"{g['selected']}_0_{method}":dict(data=data,files=P.pack(out))}
        doc=P.new(g['title'])
        doc['groups'].append(g)
        P.save(doc,result/'project.klproj')
        (result/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,
                                          allow_nan=False,indent=2)+'\n',encoding='utf-8')
        result.rename(dest)
    return summary


def parse(argv):
    parser=argparse.ArgumentParser(prog='kailong.cmd',description=__doc__,
                                   epilog='Use kailong.cmd manual --help for site and phase refinement, or '
                                          'kailong.cmd joint --help for local pairs and Bragg, '
                                          'or kailong.cmd box --help for atom boxes.')
    parser.add_argument('--version',action='version',version=f'Kailong PDF {P.VERSION}')
    parser.add_argument('--doctor',action='store_true',help='Check dependencies and read a synthetic CIF')
    commands=parser.add_subparsers(dest='command')
    f=commands.add_parser('fit',help='Run a synthetic control or refine a two-column r, G(r) text file')
    input_group=f.add_mutually_exclusive_group(required=True)
    input_group.add_argument('--demo',choices=('ni','p2'))
    input_group.add_argument('--gr',type=Path,help='UTF-8 reduced G(r), r in angstrom')
    f.add_argument('--cif',type=Path)
    f.add_argument('--block',help='Structural CIF data block')
    f.add_argument('--probe',choices=tuple(P.PROBES))
    for name in ('qmin','qmax','rmin','rmax'):
        f.add_argument('--'+name,type=float)
    f.add_argument('--window',choices=('rectangle','lorch','cosine'))
    f.add_argument('--relative',action='store_true',help='Label relative G* data')
    f.add_argument('--analysis',choices=('bayes','atg','p2core','split3','info3'))
    f.add_argument('--out',type=Path,required=True,help='New result directory')
    opts=parser.parse_args(argv)
    if bool(opts.command)==opts.doctor:
        parser.error('Choose --doctor or fit')
    return opts


def main(argv=None):
    argv=list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0]=='gui':
        import kailong
        return kailong.main(argv[1:]) or 0
    if argv and argv[0]=='box':
        import box40_cli
        return box40_cli.main(argv[1:])
    if argv and argv[0]=='joint':
        import joint_cli
        return joint_cli.main(argv[1:])
    if argv and argv[0]=='manual':
        import manual_cli
        return manual_cli.main(argv[1:])
    opts=parse(argv)
    if opts.doctor:
        return doctor()
    try:
        summary=fit(opts)
    except (OSError,ValueError,RuntimeError,ImportError) as exc:
        print(str(exc),file=sys.stderr)
        return 1
    print(json.dumps(summary,ensure_ascii=False,indent=2))
    return 0


def console_main(argv=None):
    for key in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
        os.environ[key]='1'
    return main(sys.argv[1:] if argv is None else argv)


if __name__=='__main__':
    sys.exit(console_main())
