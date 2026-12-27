"""Fit explicit periodic coordinates against one reduced G(r) dataset."""
from contextlib import redirect_stdout
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from zipfile import BadZipFile

import box40 as B
import manual_cli as M
import project as P
import qwindows


def parse(argv):
    parser = M.Parser(prog='kailong.cmd box', description=__doc__, allow_abbrev=False,
                      epilog='Outputs a UTF-8 JSON summary. See docs/box40.md.')
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--demo', action='store_true', help='Synthetic noncrystalline Ar control')
    source.add_argument('--project', type=Path)
    source.add_argument('--gr', type=Path, help='Two-column r and G(r) text')
    parser.add_argument('--group', type=int, help='1-based group index, default active group')
    parser.add_argument('--resume', type=int, help='Start from the best geometry of a 1-based box run')
    parser.add_argument('--config', type=Path, help='Full box_settings.json, flags take precedence')
    parser.add_argument('--model', type=Path, help='CIF or single-frame XYZ')
    parser.add_argument('--block', help='Structure block in a multi-block CIF')
    parser.add_argument('--cell', nargs='+', type=M.finite, help='a b c [alpha beta gamma] for plain XYZ')
    parser.add_argument('--probe', choices=tuple(P.PROBES))
    parser.add_argument('--relative', action='store_true')
    for name in ('q', 'r', 'holdout'):
        parser.add_argument('--'+name, nargs=2, type=M.finite, metavar=('LO', 'HI'))
    parser.add_argument('--window', choices=tuple(qwindows.LABELS))
    parser.add_argument('--repeat', nargs=3, type=int)
    parser.add_argument('--pair-min', nargs=2, action='append', metavar=('Si-O', 'MIN_A'))
    parser.add_argument('--frozen', nargs='+', help='Element symbols')
    for key in ('sigma', 'qdamp', 'lattice-scale', 'padding', 'step', 'limit', 'temperature', 'dmin'):
        parser.add_argument('--'+key, type=M.finite)
    parser.add_argument('--steps', type=int, help='Total trial count, zero for calculation only')
    parser.add_argument('--seed', type=int)
    parser.add_argument('--out', type=Path, required=True, help='New output directory')
    return parser.parse_args(argv)


def _prepare(opts, root):
    if not opts.project and (opts.group is not None or opts.resume is not None):
        raise M.ArgumentError('--group 和 --resume 仅适用于 --project。')
    if opts.gr is None and (opts.probe or opts.relative):
        raise M.ArgumentError('已有工程和示例使用原始探针与数据标记。')
    if opts.resume is not None and (opts.model or opts.config):
        raise M.ArgumentError('--resume 使用所选轮次的模型和设置，请勿同时指定 --model 或 --config。')
    model = None
    if opts.model:
        if opts.model.suffix.lower() in ('.xyz', '.extxyz'):
            model = dict(kind='xyz', name=opts.model.name, text=opts.model.read_text(encoding='utf-8-sig'))
        else:
            import cif40
            model = dict(kind='cif', name=opts.model.name, text=cif40.read(opts.model, block=opts.block))
    if opts.block and (not model or model['kind'] != 'cif'):
        raise M.ArgumentError('--block 需要 CIF 文件。')
    doc = P.new('大胞精修')
    if opts.project:
        doc = P.load(opts.project)
        if opts.group is not None:
            doc['active'] = opts.group-1
        if not 0 <= doc['active'] < len(doc['groups']):
            raise ValueError('工程数据集编号超出范围。')
        g = doc['groups'][doc['active']]
    elif opts.demo:
        g, truth = B.example_pair()
        (root/'synthetic_Ar_reference.cif').write_text(truth, encoding='utf8')
        doc['groups'].append(g)
    else:
        import kailong_cli
        if not (model and opts.q and opts.r and opts.probe and opts.window):
            raise M.ArgumentError('--gr 需要 --model、--q、--r、--probe 和 --window。')
        if model['kind'] == 'xyz':
            B._write_model(root/'source_P1', *B._xyz(model['text'], opts.cell or []))
            cif = root/'source_P1.cif'
        else:
            cif = root/'source.cif'
            cif.write_text(model['text'], encoding='utf8')
        source = SimpleNamespace(gr=opts.gr, demo=None, probe=opts.probe, relative=opts.relative,
                                 qmin=opts.q[0], qmax=opts.q[1], rmin=opts.r[0], rmax=opts.r[1],
                                 window=opts.window, cif=cif)
        g = kailong_cli.dataset(source)
        if model['kind'] == 'cif':
            g['cif_name'] = opts.model.name
            model = None
        doc['groups'].append(g)
    cfg = M.read(opts.config) if opts.config else B.make(g)
    if opts.resume is not None:
        runs = g.get('box_runs', [])
        if not 1 <= opts.resume <= len(runs):
            raise ValueError('大胞精修记录编号超出范围。')
        cfg = B.resume(runs[opts.resume-1])
    if model:
        cfg['model'] = model
    if opts.q:
        cfg['qmin'], cfg['qmax'] = opts.q
    if opts.r:
        cfg['rmin'], cfg['rmax'] = opts.r
    for k in ('cell', 'window', 'holdout', 'repeat', 'frozen', 'sigma', 'qdamp', 'lattice_scale',
              'padding', 'step', 'limit', 'temperature', 'dmin', 'steps', 'seed'):
        value = getattr(opts, k)
        if value is not None:
            cfg[k] = value
    if opts.pair_min:
        cfg['pair_min'] = {k: M.finite(v) for k, v in opts.pair_min}
        if len(cfg['pair_min']) != len(opts.pair_min):
            raise M.ArgumentError('存在重复的 --pair-min 元素对。')
    return doc, g, cfg


def execute(opts):
    dest = opts.out.resolve()
    if dest.exists():
        raise FileExistsError(f'请指定尚不存在的新输出目录。{dest}')
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent, prefix='.kailong-box-') as tmp:
        root = Path(tmp) / 'bundle'
        root.mkdir()
        doc, g, cfg = _prepare(opts, root)
        data = B.run(g, cfg, root/'fit')
        history = g.setdefault('box_runs', [])
        history.append(dict(data=data, settings=cfg, files=P.pack(root/'fit'), when=P.stamp()))
        P.save(doc, root/'project.klproj')
        result = dict(ok=True, version=P.VERSION, group=doc['active']+1, box_runs=len(history), **data['summary'])
        M._write(root/'summary.json', result)
        root.rename(dest)
    return result


def main(argv):
    try:
        opts = parse(argv)
        with redirect_stdout(sys.stderr):
            result = execute(opts)
        print(P.encode(result).decode('utf8'))
        return 0
    except Exception as exc:
        if isinstance(exc, M.ArgumentError):
            code = 'arguments'
        elif isinstance(exc, ImportError):
            code = 'dependency'
        elif isinstance(exc, (OSError, BadZipFile)):
            code = 'file'
        elif isinstance(exc, (ValueError, KeyError, IndexError, TypeError, AttributeError)):
            code = 'invalid_input'
        else:
            code = 'calculation'
        print(P.encode(dict(ok=False, code=code, error=str(exc) or type(exc).__name__)).decode('utf8'))
        return 2 if code == 'arguments' else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
