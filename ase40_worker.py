"""Isolated ASE process. IDs are assigned after repeat and never reused."""
from collections import defaultdict
from fractions import Fraction
from io import StringIO
import json
import math
from pathlib import Path
import re
import sys
import warnings

import ase
from ase import Atoms
from ase.data import atomic_numbers
from ase.io import iread
import numpy as np
from scipy.spatial import cKDTree

MAX_ROWS = 200000
FIELDS = {
    'vacancy': {'ids'},
    'substitute': {'ids', 'symbol'},
    'displace': {'ids', 'shift'},
    'interstitial': {'frac', 'symbol'},
    'plane': {'normal', 'at', 'shift'},
    'random_vacancy': {'element', 'count'},
    'random_substitute': {'element', 'count', 'symbol'},
    'random_displace': {'element', 'count', 'sigma'},
    'realize': set(),
}


def _num(x):
    if isinstance(x, bool):
        raise ValueError('请填写有效数字。')
    value = float(Fraction(x)) if isinstance(x, str) else float(x)
    if not math.isfinite(value):
        raise ValueError('参数必须为有限数值。')
    return value


def _vec(x):
    if not isinstance(x, list) or len(x) != 3:
        raise ValueError('请给出三个向量分量。')
    return np.array([_num(v) for v in x])


def _element(symbol):
    if symbol not in ('D', 'T') and not atomic_numbers.get(symbol):
        raise ValueError(f'无法识别元素 {symbol}。')
    return symbol


def _ase_element(symbol):
    # H is solely a geometry carrier. The isotope column drives all output and edits.
    return 'H' if symbol in ('D', 'T') else _element(symbol)


def _read(spec):
    if 'basis' in spec:
        basis = spec['basis']
        rows = basis['rows']
        labels = [r[0] for r in rows]
        elements = [r[1] for r in rows]
        occ = [r[5] for r in rows]
        uiso = [np.nan if r[6] is None else r[6] for r in rows]
        atoms = Atoms([_ase_element(s) for s in elements], scaled_positions=[r[2:5] for r in rows],
                      cell=basis['cell'], pbc=True)
    else:
        path = Path(spec['path'])
        xyz = path.suffix.lower() in ('.xyz', '.extxyz')
        fmt = 'vasp' if path.suffix.lower() in ('.poscar', '.contcar', '.vasp') else None
        if xyz:
            lines = path.read_text(encoding='utf-8-sig').splitlines()
            n = int(lines[0].strip())
            if len(lines) < n + 2 or any(line.strip() for line in lines[n+2:]):
                raise ValueError('XYZ 需含一个完整构型。')
            isotope = {}
            for i in range(n):
                fields = lines[2+i].split()
                if fields and fields[0] in ('D', 'T'):
                    isotope[i] = fields[0]
                    lines[2+i] = re.sub(r'^(\s*)[DT](?=\s)', r'\1H', lines[2+i])
            frames = iread(StringIO('\n'.join(lines)+'\n'), format='extxyz')
        else:
            isotope = {}
            frames = iread(path, format=fmt, do_not_split_by_at_sign=True)
        atoms = next(frames, None)
        if atoms is None or next(frames, None) is not None:
            raise ValueError('请选择仅包含一个构型的结构文件。')
        if spec['box'] is not None:
            if not xyz or atoms.cell.rank:
                raise ValueError('仅无晶胞的 XYZ 可额外指定周期盒长。')
            box = _vec(spec['box'])
            if min(box) <= 0:
                raise ValueError('三个周期盒长都应为正数。')
            atoms.set_cell(box)
            atoms.pbc = True
        if not atoms.pbc.all() or atoms.cell.rank != 3:
            raise ValueError('请提供三维周期结构。普通 XYZ 需指定三个正的周期盒长（Å）。')
        if 'occupancy' in atoms.info:
            raise ValueError('额外的混占信息需要通过 CIF 导入。')
        elements = [isotope.get(i, s) for i, s in enumerate(atoms.get_chemical_symbols())]
        labels = [f'{s}{i}' for i, s in enumerate(elements, 1)]
        occ = atoms.arrays.get('occupancy', np.ones(len(atoms)))
        uiso = np.full(len(atoms), np.nan)
        # Work in the standard CIF Cartesian orientation for all displacements.
        atoms = Atoms(atoms.numbers, scaled_positions=atoms.get_scaled_positions(),
                      cell=atoms.cell.cellpar(), pbc=True)
    if not len(atoms) or not np.isfinite(atoms.positions).all() or not atoms.cell.volume > 0:
        raise ValueError('原子坐标或晶胞体积无效。')
    if not np.isfinite(occ).all() or min(occ) <= 0 or max(occ) > 1:
        raise ValueError('需要大于 0 且不超过 1 的有限占位率。')
    atoms.new_array('element', np.array([_element(e) for e in elements], dtype='U2'))
    atoms.new_array('weight', np.asarray(occ, dtype=float))
    atoms.new_array('uiso', np.asarray(uiso, dtype=float))
    atoms.new_array('origin', np.arange(len(atoms)))
    return atoms, labels


def _frac(atoms):
    x = atoms.get_scaled_positions() % 1
    x[np.minimum(x, 1-x) < 1.e-12] = 0.
    return x


def _groups(atoms):
    x = _frac(atoms)
    pairs = cKDTree(x, boxsize=1.).query_pairs(2.e-5, p=np.inf, output_type='ndarray')
    roots = np.arange(len(atoms))
    for i, j in pairs:
        i, j = roots[i], roots[j]
        if i != j:
            roots[max(i, j)] = min(i, j)
    groups = defaultdict(list)
    for i, j in enumerate(roots):
        while j != roots[j]:
            j = roots[j]
        groups[j].append(i)
    for ids in groups.values():
        if len(ids) > 1:
            if np.max(np.abs((x[ids] - x[ids[0]] + .5) % 1 - .5)) > 2.e-5:
                raise ValueError('位点近重合且无法唯一归组，请核对坐标。')
            if math.fsum(atoms.arrays['weight'][ids]) > 1.000001:
                raise ValueError('同一位点总占位超过 1，请检查坐标和缺陷操作。')
    return list(groups.values())


def _edit(atoms, op, rng, new_id, vacancies):
    kind = op['kind']
    if kind not in FIELDS or set(op) - {'kind'} != FIELDS[kind]:
        raise ValueError(f'操作 {kind} 或参数字段无效。')
    a = atoms.arrays
    if kind == 'interstitial':
        if len(atoms) >= MAX_ROWS:
            raise ValueError('超过最大模型行数。')
        symbol = _element(op['symbol'])
        atoms.append(_ase_element(symbol))
        atoms.positions[-1] = _vec(op['frac']) @ atoms.cell.array
        a['element'][-1] = symbol
        a['weight'][-1] = 1.
        a['uiso'][-1] = np.nan
        a['origin'][-1] = -1
        a['id'][-1] = new_id
        return [new_id]
    if kind == 'realize':
        remove = []
        for group in _groups(atoms):
            cumulative = np.cumsum(a['weight'][group])
            keep = int(np.searchsorted(cumulative, rng.random(), side='right'))
            remove.extend(idx for j, idx in enumerate(group) if j != keep)
        ids = a['id'][remove].tolist()
        a['weight'][:] = 1.
        if remove:
            del atoms[remove]
        return ids
    if kind == 'plane':
        normal = _vec(op['normal'])
        at = _num(op['at'])
        if not np.array_equal(normal, np.rint(normal)) or not np.any(normal) or not 0 < at < 1:
            raise ValueError('晶面指数应为非零整数向量，切分位置应在 0 和 1 之间。')
        phase = np.round(_frac(atoms) @ normal, 12) % 1
        idx = np.flatnonzero(phase >= at)
        if not 0 < len(idx) < len(atoms):
            raise ValueError('切面须将模型分为两部分，请核对法向和切分位置。')
    elif kind.startswith('random_'):
        element = _element(op['element'])
        available = np.flatnonzero((a['element'] == element) & (a['weight'] == 1))
        count = op['count']
        if type(count) is not int or not 1 <= count <= len(available):
            raise ValueError(f'{element} 可选满占行 {len(available)}，请核对随机操作数量。')
        idx = np.sort(rng.choice(available, size=count, replace=False))
        kind = kind[len('random_'):]
    else:
        ids = op['ids']
        if (not isinstance(ids, list) or not ids or not all(type(i) is int for i in ids)
                or len(set(ids)) != len(ids)):
            raise ValueError('请提供不重复的原子行号。')
        idx = np.flatnonzero(np.isin(a['id'], ids))
        if len(idx) != len(ids):
            raise ValueError('原子行号不存在或已移除。')
    ids = a['id'][idx].tolist()
    if kind == 'vacancy':
        vacancies.extend(_frac(atoms)[idx].tolist())
        del atoms[idx]
    elif kind == 'substitute':
        element = _element(op['symbol'])
        if np.any(a['element'][idx] == element):
            raise ValueError('替代元素与原元素相同。')
        a['element'][idx] = element
        atoms.numbers[idx] = atomic_numbers[_ase_element(element)]
    elif 'sigma' in op:
        sigma = _num(op['sigma'])
        if sigma <= 0:
            raise ValueError('随机位移标准差应大于零。')
        atoms.positions[idx] += rng.normal(scale=sigma, size=(len(idx), 3))
    else:
        shift = _vec(op['shift'])
        if not np.any(shift):
            raise ValueError('位移向量不能为零。')
        atoms.positions[idx] += shift
    return ids


def _build(spec):
    rep = spec['repeat']
    if not isinstance(rep, list) or len(rep) != 3 or any(type(i) is not int or i < 1 for i in rep):
        raise ValueError('扩胞倍数应为三个正整数。')
    if type(spec['seed']) is not int or spec['seed'] < 0:
        raise ValueError('随机种子应为非负整数。')
    if not isinstance(spec['operations'], list):
        raise ValueError('请按顺序提供缺陷操作列表。')
    rng = np.random.default_rng(spec['seed'])
    basis, labels = _read(spec)
    if len(basis) * math.prod(rep) > MAX_ROWS:
        raise ValueError(f'扩胞后超过 {MAX_ROWS} 行，请减小倍数。')
    _groups(basis)
    atoms = basis.repeat(rep)
    atoms.new_array('id', np.arange(1, len(atoms)+1))
    new_id = len(atoms)+1
    history, vacancies = [], []
    for n, op in enumerate(spec['operations'], 1):
        try:
            ids = _edit(atoms, op, rng, new_id, vacancies)
            if op['kind'] == 'interstitial':
                new_id += 1
            if len(atoms) == 0:
                raise ValueError('操作后没有剩余原子。')
            history.append(dict(kind=op['kind'], ids=ids))
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f'第 {n} 项操作失败。{exc}') from exc
    groups = _groups(atoms)
    cell = atoms.cell.cellpar().tolist()
    a = atoms.arrays
    rows, lines, totals = [], [], defaultdict(list)
    for num, elem, xyz, w, u, orig in zip(
            a['id'], a['element'], _frac(atoms), a['weight'], a['uiso'], a['origin']):
        label = labels[orig] if orig >= 0 else elem
        label = re.sub(r'[^a-zA-Z0-9_+-]', '_', label).strip('_') or elem
        label = f'{elem}{num}' if orig < 0 else f'{label}_{num}'
        coords = ' '.join(f'{x:.15g}' for x in xyz)
        utext = '.' if np.isnan(u) else f'{u:.15g}'
        lines.append(f'{label} {elem} 1 {coords} {w:.15g} {utext} {num}')
        rows.append([int(num), label, elem, *xyz.tolist(), w, None if np.isnan(u) else u])
        totals[elem].append(w)
    counts = {e: math.fsum(v) for e, v in totals.items()}
    terms = [e + ('' if n == 1 else f'{n:.12g}') for e, n in counts.items()]
    out = ['data_Kailong_ASE40', f'# ASE {ase.__version__}  seed {spec["seed"]}',
           '# Source SHA256 ' + spec['source_sha256'],
           '# Repeat ' + ' '.join(map(str, rep)),
           f"_chemical_formula_sum '{' '.join(terms)}'", '_cell_formula_units_Z 1',
           "_space_group_name_H-M_alt 'P 1'", '_space_group_IT_number 1']
    fields = ('length_a', 'length_b', 'length_c', 'angle_alpha', 'angle_beta', 'angle_gamma')
    out += [f'_cell_{k} {v:.15g}' for k, v in zip(fields, cell)]
    out += ['loop_', '_space_group_symop_operation_xyz', "'x,y,z'", 'loop_',
            '_atom_site_label', '_atom_site_type_symbol', '_atom_site_symmetry_multiplicity',
            '_atom_site_fract_x', '_atom_site_fract_y', '_atom_site_fract_z',
            '_atom_site_occupancy', '_atom_site_U_iso_or_equiv', '_atom_site_kailong_id']
    notes = []
    if np.any(a['weight'] < 1):
        notes.append('已保留部分占位，数量按占位加权。')
    if any(op['kind'] == 'realize' for op in history):
        notes.append('占位抽样按各位点独立进行，实际组成见生成结果。')
    mixed = [a['id'][group].tolist() for group in groups if len(group) > 1]
    return dict(cif='\n'.join(out + lines) + '\n', version=ase.__version__, formula=''.join(terms),
                counts=counts, formula_basis='导出晶胞', sites=len(groups), cell=cell, rows=rows,
                history=history, removed=vacancies, mixed=mixed, warnings=notes)


if __name__ == '__main__':
    try:
        with warnings.catch_warnings(record=True) as caught:
            result = _build(json.load(sys.stdin))
            result['warnings'].extend(dict.fromkeys(str(w.message) for w in caught))
        print(json.dumps(result, ensure_ascii=False, allow_nan=False))
    except Exception as exc:
        print(json.dumps({'error': 'ASE 无法构建结构。' + (str(exc) or type(exc).__name__)},
                         ensure_ascii=False))
