"""Reproducible, probe-independent ASE supercells and defects for Kailong."""
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess

import ase_bridge
import cif40

detect = ase_bridge.detect


def _basis(text, block):
    import userfit as U
    b = cif40.parse(text, block)
    source = []
    cell, _, _, group, sites, _ = U._expand_block(b, None, source)
    n = len(U._list(b['_atom_site_fract_x']))

    def column(key):
        values = U._list(b.get('_atom_site_' + key, [None] * n))
        if len(values) != n:
            raise ValueError('CIF 各原子列长度必须一致。')
        return values

    labels, u, beta = map(column, ('label', 'u_iso_or_equiv', 'b_iso_or_equiv'))
    rows = []
    for i, (xyz, element, occ) in zip(source, sites):
        label = labels[i] if labels[i] not in cif40.MISSING else f'{element}{i+1}'
        uiso = (U._num(u[i]) if u[i] not in cif40.MISSING else
                U._num(beta[i]) / (8*math.pi**2) if beta[i] not in cif40.MISSING else None)
        if uiso is not None and (uiso < 0 or not math.isfinite(uiso)):
            raise ValueError(f'{label} 的 Uiso 必须是非负有限值。')
        rows.append([label, element, *xyz.tolist(), occ, uiso])
    return dict(cell=cell.tolist(), group=group, rows=rows)


def build(spec, python=None):
    """Build from one CIF text or input path. See docs/ase40.md for operation fields."""
    if not isinstance(spec, dict):
        raise ValueError('请提供结构建模参数。')
    extra = set(spec) - {'path', 'cif', 'block', 'box', 'repeat', 'operations', 'seed', 'source_name',
                         'source_sha256'}
    if extra:
        raise ValueError('未知建模参数 ' + ', '.join(sorted(extra)))
    if ('path' in spec) == ('cif' in spec):
        raise ValueError('请指定一个结构文件或一份 CIF 文本。')
    spec = dict(spec)
    exe = str(python or detect()).strip().strip('"')
    if not Path(exe).is_file():
        raise ValueError('请选择安装了 ASE 的 Python，或设置 KAILONG_ASE。')
    if 'path' in spec:
        path = Path(spec['path']).expanduser().resolve()
        if not path.is_file():
            raise ValueError('未找到输入结构文件。')
        spec['path'] = str(path)
        spec['source_name'] = path.name
        if path.suffix.lower() in ('.cif', '.mcif', '.mmcif'):
            spec['cif'] = cif40.decode(path)
            del spec['path']
    name = Path(spec.setdefault('source_name', 'current.cif')).stem
    request = dict(repeat=spec.setdefault('repeat', [1, 1, 1]), seed=spec.setdefault('seed', 0),
                   operations=spec.setdefault('operations', []))
    if 'cif' in spec:
        if 'box' in spec:
            raise ValueError('CIF 已定义晶胞，不能再指定 XYZ 盒长。')
        if not isinstance(spec['cif'], str):
            raise ValueError('需要有效的 CIF 文本。')
        digest = sha256(spec['cif'].encode('utf-8')).hexdigest()
        request['basis'] = _basis(spec['cif'], spec.get('block'))
    else:
        if 'block' in spec:
            raise ValueError('仅 CIF 可指定结构块。')
        digest = sha256(path.read_bytes()).hexdigest()
        request.update(path=str(path), box=spec.get('box'))
    if spec.setdefault('source_sha256', digest) != digest:
        raise ValueError('输入结构与建模记录的来源不符，请核对原文件。')
    request['source_sha256'] = digest
    worker = Path(__file__).with_name('ase40_worker.py')
    env = os.environ.copy()
    for key in ('PYTHONHOME', 'PYTHONPATH', 'VIRTUAL_ENV'):
        env.pop(key, None)
    env['PATH'] = str(Path(exe).resolve().parent) + os.pathsep + env.get('PATH', '')
    try:
        proc = subprocess.run([exe, '-I', '-B', '-X', 'utf8', str(worker)],
                              input=json.dumps(request, ensure_ascii=False, allow_nan=False),
                              capture_output=True, encoding='utf-8', env=env,
                              creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0), timeout=180)
    except subprocess.TimeoutExpired as exc:
        raise ValueError('ASE 构建超时，请核对模型大小。') from exc
    except (TypeError, ValueError, OSError) as exc:
        raise ValueError(f'无法启动 ASE 或传入建模参数。{exc}') from exc
    if proc.returncode:
        detail = proc.stderr.strip().splitlines()[-1:] or [f'退出码 {proc.returncode}']
        raise ValueError('ASE 建模失败，' + detail[0])
    try:
        model = json.loads(proc.stdout)
    except json.JSONDecodeError as exc:
        raise ValueError('ASE 解释器未返回有效的结构。') from exc
    if 'error' in model:
        raise ValueError(model['error'])
    model['spec'] = spec
    model['name'] = name + '_ASE.cif'
    return model
