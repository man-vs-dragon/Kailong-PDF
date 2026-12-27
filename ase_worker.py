"""ASE process used by ase_bridge. One JSON request and response on stdin/stdout."""
from collections import defaultdict
from fractions import Fraction
from io import StringIO
import json
import math
from pathlib import Path
import sys
import warnings

import ase
from ase import Atoms
from ase.io import iread
from ase.io.cif import CIFBlock, parse_cif
from ase.spacegroup import Spacegroup
import numpy as np
from scipy.spatial import cKDTree


TOL = 2e-5  # Same fractional-coordinate tolerance as userfit._crystal.
P2_DEFAULTS = dict(a=2.92, c=11.34, z=0.093, na=0.30, mg=0.25, mn=0.75)


def _number(x):
    if isinstance(x, bool):
        raise ValueError('布尔值不能用作建模参数。')
    v = float(Fraction(x)) if isinstance(x, str) and '/' in x else float(x)
    if not math.isfinite(v):
        raise ValueError('晶胞、坐标和占位必须是有限数值。')
    return v


def _check_cell(atoms):
    if not atoms.pbc.all() or atoms.cell.rank != 3:
        raise ValueError('需要三维周期晶体，请检查晶胞参数和三个方向的周期边界。')
    cell = atoms.cell.cellpar()
    if (not np.isfinite(cell).all() or min(cell) <= 0 or max(cell[3:]) >= 180
            or not 0 < atoms.cell.volume < math.inf):
        raise ValueError('晶胞长度、角度或体积无效。')
    if not len(atoms) or not np.isfinite(atoms.positions).all() or 0 in atoms.numbers:
        raise ValueError('请检查原子元素和坐标。')


def _expand(basis, group, occ, mult):
    """Expand each row with ASE, including co-located minority species.

    ASE's default duplicate-site handling can collapse rows before the
    occupancy sum or CIF multiplicity is checked. Keep one weight per row
    on the Atoms object, which also carries it through Atoms.repeat().
    """
    _check_cell(basis)
    symbols, positions, weights = [], [], []
    rows = zip(basis.get_chemical_symbols(), basis.get_scaled_positions(), occ, mult, strict=True)
    for symbol, point, weight, m in rows:
        weight = _number(weight)
        if not 0 <= weight <= 1:
            raise ValueError(f'{symbol} 占位率必须在 0 到 1 之间。')
        if weight == 0:
            continue
        orbit, _ = group.equivalent_sites([point], symprec=TOL)
        if m not in ('.', '?', None) and _number(m) != len(orbit):
            raise ValueError(f'{symbol} 的晶体学多重性与 ASE 对称展开不一致。')
        symbols.extend([symbol] * len(orbit))
        positions.extend(orbit)
        weights.extend([weight] * len(orbit))
    if not symbols:
        raise ValueError('晶胞中没有非零占位原子。')
    model = Atoms(symbols=symbols, scaled_positions=positions, cell=basis.cell, pbc=True)
    model.new_array('occupancy', np.asarray(weights))
    return model


def _p2(spec, notes):
    params = {k: _number(spec.get(k, default)) for k, default in P2_DEFAULTS.items()}
    spec.update(params)
    a, c, z = params['a'], params['c'], params['z']
    na, mg, mn = params['na'], params['mg'], params['mn']
    if min(a, c) <= 0 or not 0 < z < 0.25:
        raise ValueError('P2 模型要求 a、c 为正数，氧 4f 坐标满足 0 < z < 0.25。')
    if not 0 <= na <= 0.67:
        raise ValueError('Na 2b 占位应在 0 至 0.67 之间，2d 占位为 0.67 减去 2b 占位。')
    if not (0 <= mg <= 0.25 and 0.75 <= mn <= 1 and mg + mn <= 1):
        raise ValueError('要求 0 ≤ Mg ≤ 0.25、0.75 ≤ Mn ≤ 1 且 Mg + Mn ≤ 1。')
    if mg + mn < 1:
        notes.append(f'2a 位点空位率为 {1 - mg - mn:.8g}，已保留输入占位。')
    basis = Atoms(
        ['Na', 'Na', 'Mg', 'Mn', 'O'], cell=[a, a, c, 90, 90, 120], pbc=True,
        scaled_positions=[(0, 0, 0.25), (1/3, 2/3, 0.75),
                          (0, 0, 0), (0, 0, 0), (1/3, 2/3, z)],
    )
    return _expand(basis, Spacegroup(194), [na, 0.67 - na, mg, mn, 1], [2, 2, 2, 2, 4])


def _read_cif(text):
    blocks = [b for b in parse_cif(StringIO(text.lstrip('\ufeff'))) if b.has_structure()]
    if len(blocks) != 1:
        raise ValueError('CIF 需要恰好一个晶体结构。')
    tags = dict(blocks[0])
    # ASE leaves fractional literals such as 1/3 as strings.
    for axis in 'xyz':
        key = '_atom_site_fract_' + axis
        if key in tags:
            tags[key] = [_number(x) for x in tags[key]]
    # Check the raw lengths and angles before ASE converts them to vectors:
    # a negative length or e.g. a 240-degree angle can otherwise look valid.
    raw_cell = blocks[0].get_cellpar()
    if raw_cell is None:
        raise ValueError('CIF 缺少三维周期晶胞参数。')
    cell = [_number(x) for x in raw_cell]
    if min(cell) <= 0 or max(cell[3:]) >= 180:
        raise ValueError('CIF 晶胞长度必须为正，晶角必须在 0° 和 180° 之间。')
    tags.update(zip(CIFBlock.cell_tags, cell))
    block = CIFBlock(blocks[0].name, tags)
    basis = block.get_unsymmetrized_structure()
    if basis.has('masses'):
        raise ValueError('检测到氘，当前元素散射模型无法保留其同位素信息。')
    basis.pbc = True
    if not any(k in tags for k in (
            '_space_group_name_h-m_alt', '_symmetry_space_group_name_h-m',
            '_space_group.it_number', '_space_group_it_number', '_symmetry_int_tables_number',
            '_space_group_symop_operation_xyz', '_space_group_symop.operation_xyz',
            '_symmetry_equiv_pos_as_xyz')):
        warnings.warn('CIF 缺少空间群和对称操作，ASE 将原子表视为完整的 P1 晶胞。')
    group = block.get_spacegroup(subtrans_included=True)
    occ = block.get('_atom_site_occupancy', [1] * len(basis))
    mult = block.get('_atom_site_symmetry_multiplicity', [None] * len(basis))
    return _expand(basis, group, occ, mult)


def _read_file(spec):
    if 'cif' in spec:
        text = spec.pop('cif')
        if not isinstance(text, str) or not text.strip():
            raise ValueError('请提供工程内的 CIF 文本。')
        spec['path'] = 'current.cif'
        return _read_cif(text)
    path = Path(spec.get('path', '')).expanduser().resolve()
    if not path.is_file():
        raise ValueError('未找到结构文件，请检查路径。')
    spec['path'] = str(path)
    if path.suffix.lower() == '.cif':
        data = path.read_bytes()
        try:
            text = data.decode('utf-8')
        except UnicodeDecodeError:
            text = data.decode('latin-1')
        return _read_cif(text)
    fmt = 'vasp' if path.suffix.lower() in ('.vasp', '.poscar', '.contcar') else None
    frames = iread(path, format=fmt, do_not_split_by_at_sign=True)
    atoms = next(frames, None)
    if atoms is None or next(frames, None) is not None:
        raise ValueError('请选择仅包含一个结构的周期文件。')
    _check_cell(atoms)
    if 'occupancy' in atoms.info:
        raise ValueError('该文件含额外混占信息，请以 CIF 导入以保留部分占位。')
    occ = atoms.arrays.get('occupancy', np.ones(len(atoms)))
    return _expand(atoms, Spacegroup(1), occ, [1] * len(atoms))


def _sites(atoms):
    xyz = atoms.get_scaled_positions()
    xyz[np.minimum(xyz, 1 - xyz) < 1e-12] = 0
    # Group across cell boundaries as well as at identical literal coordinates.
    pairs = cKDTree(xyz, boxsize=1).query_pairs(TOL, p=np.inf)
    ids = list(range(len(atoms)))
    for i, j in sorted(pairs):
        if ids[i] == i and ids[j] == j:
            ids[j] = i
        elif ids[i] != ids[j]:
            raise ValueError('存在无法唯一归组的近重合位点，请检查坐标。')
    groups = defaultdict(lambda: defaultdict(float))
    for i, symbol, w in zip(ids, atoms.get_chemical_symbols(), atoms.arrays['occupancy']):
        groups[i][symbol] += float(w)
    for i, parts in groups.items():
        if math.fsum(parts.values()) > 1 + 1e-10:
            raise ValueError(f'位点 {xyz[i]} 的总占位超过 1，请检查混占和重复原子。')
        yield xyz[i], parts


def _p2_source(text):
    """Match complete ASE-expanded orbits, including minority species and vacancies."""
    atoms = _read_cif(text)
    a, b, c, alpha, beta, gamma = atoms.cell.cellpar()
    if not np.allclose([a, alpha, beta, gamma], [b, 90, 90, 120], atol=TOL, rtol=0):
        raise ValueError('P2 微调要求 a=b，晶角为 90°、90°、120°。')
    sites = list(_sites(atoms))
    z = min((p[2] for p, parts in sites if 'O' in parts), default=0.)
    na = next((parts.get('Na', 0.) for p, parts in sites
               if np.max(abs((p - [0., 0., .25] + .5) % 1 - .5)) < TOL), 0.)
    ref = _p2(dict(a=a, c=c, z=z, na=na), [])
    expected = list(_sites(ref))
    message = 'P2 微调要求完整的 Na0.67Mg0.25Mn0.75O2 单胞，请核对等价坐标和各位点占位。'
    if len(expected) != len(sites):
        raise ValueError(message)
    for point, parts in expected:
        matches = [q for p, q in sites if np.max(abs((point-p+.5) % 1-.5)) < TOL]
        if len(matches) != 1 or matches[0].keys() != parts.keys() or any(
                abs(matches[0][e]-w) > 1.e-10 for e, w in parts.items()):
            raise ValueError(message)
    return na


def _compact_p2(spec):
    a, c, z, na = (spec[k] for k in ('a', 'c', 'z', 'na'))
    return f"""data_kailong_P2
# ASE {ase.__version__}, symmetry-constrained PDF candidate
_chemical_formula_sum 'Na0.67 Mg0.25 Mn0.75 O2'
_cell_formula_units_Z 2
_symmetry_space_group_name_H-M 'P 63/m m c'
_space_group_IT_number 194
_cell_length_a {a:.14g}
_cell_length_b {a:.14g}
_cell_length_c {c:.14g}
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 120
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_symmetry_multiplicity
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na1 Na 2 0 0 0.25 {na:.14g}
Na2 Na 2 0.33333333333333 0.66666666666667 0.75 {0.67-na:.14g}
Mg1 Mg 2 0 0 0 0.25
Mn1 Mn 2 0 0 0 0.75
O1 O 4 0.33333333333333 0.66666666666667 {z:.14g} 1
"""


def _p2_batch(spec):
    na = _p2_source(spec['cif'])
    models = []
    for i, change in enumerate(spec['changes'], 1):
        try:
            data = _build(dict(mode='p2', na=na, **change))
            data['compact'] = _compact_p2(data['spec'])
            models.append(data)
        except ValueError as exc:
            raise ValueError(f'第 {i} 个晶胞无效，{exc}') from exc
    return dict(models=models, warnings=[])


def _build(spec):
    mode = spec.get('mode')
    if mode not in ('p2', 'file'):
        raise ValueError('请选择 P2 建模或导入结构文件。')
    allowed = set(P2_DEFAULTS) if mode == 'p2' else {'path', 'cif'}
    extra = set(spec) - allowed - {'mode', 'repeat'}
    if extra:
        raise ValueError('未知建模参数 ' + ', '.join(sorted(extra)))
    repeat = spec.setdefault('repeat', [1, 1, 1])
    if (not isinstance(repeat, list) or len(repeat) != 3
            or any(type(n) is not int or n < 1 for n in repeat)):
        raise ValueError('扩胞倍数必须为三个正整数。')
    notes = []
    model = _p2(spec, notes) if mode == 'p2' else _read_file(spec)
    copies = math.prod(repeat)
    if copies * len(model) > 4096:
        raise ValueError('展开后超过 4096 条原子记录，请减小扩胞倍数或使用等价小晶胞。')
    atoms = model.repeat(repeat)
    _check_cell(atoms)
    cell = [float(f'{x:.14g}') for x in atoms.cell.cellpar()]
    rows, totals = [], defaultdict(list)
    sites = 0
    for sites, (xyz, parts) in enumerate(_sites(atoms), 1):
        coord = ' '.join(f'{x:.14g}' for x in xyz)
        for el, weight in parts.items():
            totals[el].append(weight)
            rows.append(f'{el}{sites} {el} 1 {coord} {weight:.14g}')
    counts = {el: math.fsum(values) for el, values in totals.items()}
    z = 2 * copies if mode == 'p2' else 1
    terms = [el + ('' if n / z == 1 else f'{n / z:.12g}') for el, n in counts.items()]
    lines = ['data_kailong_ASE', f'# ASE {ase.__version__}',
             '# Kailong ASE spec ' + json.dumps(spec, ensure_ascii=True)]
    if mode == 'p2':
        lines.append('# P2 average P63/mmc (194): Na 2b + 2d, Mg/Mn 2a, O 4f.')
    lines += [f"_chemical_formula_sum '{' '.join(terms)}'", f'_cell_formula_units_Z {z}',
              "_symmetry_space_group_name_H-M 'P 1'", '_space_group_IT_number 1']
    labels = ('length_a', 'length_b', 'length_c', 'angle_alpha', 'angle_beta', 'angle_gamma')
    lines += [f'_cell_{key} {value:.14g}' for key, value in zip(labels, cell)]
    lines += ['loop_', '_space_group_symop_operation_xyz', "'x,y,z'",
              'loop_', '_atom_site_label', '_atom_site_type_symbol',
              '_atom_site_symmetry_multiplicity', '_atom_site_fract_x',
              '_atom_site_fract_y', '_atom_site_fract_z', '_atom_site_occupancy']
    return dict(cif='\n'.join(lines + rows) + '\n', spec=spec, formula=''.join(terms),
                formula_basis='每式量' if mode == 'p2' else '导出晶胞',
                counts=counts, version=ase.__version__, sites=sites, cell=cell,
                warnings=notes)


if __name__ == '__main__':
    try:
        with warnings.catch_warnings(record=True) as caught:
            request = json.load(sys.stdin)
            result = _p2_batch(request) if request.get('mode') == 'p2_batch' else _build(request)
            result['warnings'].extend(dict.fromkeys(str(w.message) for w in caught))
        print(json.dumps(result, ensure_ascii=False, allow_nan=False))
    except Exception as exc:
        detail = str(exc) or type(exc).__name__
        print(json.dumps({'error': f'ASE 无法构建此结构，{detail}'}, ensure_ascii=False))
