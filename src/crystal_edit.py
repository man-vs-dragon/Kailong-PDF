"""Independent CIF sites for manual PDF refinement, including symmetry constraints."""
from fractions import Fraction
import re

import numpy as np

import userfit as U
import cif40


CELL = ('a', 'b', 'c', 'alpha', 'beta', 'gamma')
PAIR = ((1, 2), (0, 2), (0, 1))
MISSING = ('?', '.', None, '')
LOCK = '空间群约束'


def _key(label, element, used):
    # Periods separate phase/site/parameter in the public recipe.
    base = re.sub(r'[^a-zA-Z0-9_+-]+', '_', label).strip('_') or element
    if not base[0].isalpha():
        base = element + '_' + base
    name = base
    i = 1
    while name.casefold() in used:
        i += 1
        name = f'{base}_{i}'
    used.add(name.casefold())
    return name


def _spec(label, unit, value, lo, hi, free=False, lock='', tie=None):
    return dict(label=label, unit=unit, value=float(value), min=float(lo), max=float(hi),
                free=bool(free and not lock and not tie), lock=lock, tie=tie)


def _tie(source, factor=1., offset=0.):
    return dict(source=source, factor=float(factor), offset=float(offset))


def _null(rows):
    # Each column is an allowed linear variation of the constrained vector.
    _, singular, vh = np.linalg.svd(rows, full_matrices=False)
    return vh[singular < 1.e-8].T


def _ratio(row, reference):
    if np.linalg.norm(reference) < 1.e-10:
        return None
    a = row @ reference / (reference @ reference)
    if np.linalg.norm(row - a * reference) < 1.e-9:
        return float(Fraction(float(a)).limit_denominator(192))
    return None


def _check_cell(cell):
    if min(cell) <= 0 or max(cell[3:]) >= 180 or not np.all(np.isfinite(cell)):
        raise ValueError('晶胞长度或角度无效。')
    u, v, w = np.cos(np.deg2rad(cell[3:]))
    if 1 + 2*u*v*w - u*u - v*v - w*w <= 1.e-12:
        raise ValueError('晶胞体积无效。')


def _geometry(cell, ops):
    """Infer length and angle relations from the invariant metric, including explicit CIF ops."""
    basis = np.zeros((6, 3, 3))
    for k, (i, j) in enumerate(((0, 0), (1, 1), (2, 2)) + PAIR):
        basis[k, i, j] = basis[k, j, i] = 1
    rotations = np.unique([M for M, _ in ops], axis=0)
    rows = np.vstack([(M.T @ basis @ M - basis).reshape(6, 9).T for M in rotations])
    # Parameterization of G = [a²,b²,c²,bc cosα,ac cosβ,ab cosγ].
    modes = _null(rows)
    constraints = {}
    for i in range(3):
        for j in range(i):
            factor = _ratio(modes[i], modes[j])
            if factor is not None and factor > 0:
                constraints[i] = (j, np.sqrt(factor))
                break
    for k, (i, j) in enumerate(PAIR, 3):
        if np.linalg.norm(modes[k]) < 1.e-9:
            constraints[k] = (None, 90.)
            continue
        a, b = _ratio(modes[k], modes[i]), _ratio(modes[j], modes[i])
        if a is not None and b is not None and b > 0:
            constraints[k] = (None, round(float(np.degrees(np.arccos(a / np.sqrt(b)))), 12))
            continue
        for prev, (r, s) in enumerate(PAIR[:k-3], 3):
            same_lengths = ((np.allclose(modes[i], modes[r]) and np.allclose(modes[j], modes[s])) or
                            (np.allclose(modes[i], modes[s]) and np.allclose(modes[j], modes[r])))
            if np.allclose(modes[k], modes[prev]) and same_lengths:
                constraints[k] = (prev, 1.)
                break
    if len(constraints) + modes.shape[1] != 6:
        raise ValueError('该晶胞设置需要非标准度量约束。请使用常规晶胞或已展开的 P1 结构。')
    for i, (j, factor) in constraints.items():
        ideal = factor if j is None else cell[j] * factor
        if not np.isclose(cell[i], ideal, rtol=1.e-5, atol=1.e-5):
            raise ValueError(f'晶胞参数 {CELL[i]} 与所列对称操作不符。')
        cell[i] = float(ideal)
    _check_cell(cell)
    return constraints


def _same(a, b, tol=2.e-5):
    return np.max(np.abs((a - b + .5) % 1 - .5)) < tol


def _site(x, ops):
    """Project rounded CIF coordinates onto the affine stabilizer and retain one op per orbit."""
    ident = np.eye(3)
    rows, offsets = [], []
    for M, t in ops:
        d = M @ x + t - x
        if np.max(abs(d - np.rint(d))) < 2.e-4:
            rows.append(M - ident)
            offsets.append(np.rint(d) - t)
    A, b = np.vstack(rows), np.concatenate(offsets)
    x = x + np.linalg.lstsq(A, b - A @ x, rcond=None)[0]
    if np.max(abs(A @ x - b)) > 1.e-7:
        raise ValueError('特殊位点的对称条件不一致，请核对 CIF 坐标。')
    x[np.abs(x) < 1.e-12] = 0.
    modes = _null(A)
    constraints = {}
    for i, row in enumerate(modes):
        if np.linalg.norm(row) < 1.e-9:
            constraints[i] = None
            continue
        for j in range(i):
            factor = _ratio(row, modes[j])
            if factor is not None:
                offset = x[i] - factor*x[j]
                # Stabilize exact links across platforms when a recipe is reloaded.
                rational = float(Fraction(float(offset)).limit_denominator(192))
                constraints[i] = (j, factor, rational if abs(offset-rational)<1.e-10 else float(offset))
                break
    if len(constraints) + modes.shape[1] != 3:
        raise ValueError('该位点依赖多个独立坐标。请转换为常规晶胞或已展开的 P1 结构。')
    orbit, chosen = [], []
    for M, t in ops:
        q = M @ x + t
        if not any(_same(q, v) for v in orbit):
            orbit.append(q % 1)
            chosen.append((M, t - np.floor(q + 1.e-10)))
    return x, constraints, orbit, chosen


def _symmetry(block):
    sym = block.get('_space_group_name_h-m_alt') or block.get('_symmetry_space_group_name_h-m')
    explicit = block.get('_space_group_symop_operation_xyz') or block.get('_symmetry_equiv_pos_as_xyz')
    if explicit:
        text = [str(s).strip() for s in U._list(explicit)]
        ops = [U._ops(s) for s in text]
        if not any(np.array_equal(M, np.eye(3)) and _same(t, np.zeros(3)) for M, t in ops):
            raise ValueError('CIF 对称操作缺少恒等变换 x,y,z。')
        return str(sym or 'CIF symops'), ops, text
    if sym not in MISSING:
        name = U.SP.StandardizeSpcName(sym) or sym
        err, group = U.SP.SpcGroup(name)
        if not err:
            return str(name), U.SP.AllOps(group)[2], None
    raise ValueError('无法识别空间群，请在 CIF 中填写有效的空间群或完整的对称操作。')


class Structure:
    """Asymmetric site records and their affine expansion into one conventional cell."""

    def __init__(self, cif_text, probe):
        try:
            self._parse(cif40.parse(cif_text), probe)
        except ValueError:
            raise
        except Exception as exc:
            raise ValueError(f'读取 CIF 失败，请检查晶胞、空间群和位点列。{exc}') from exc

    def _parse(self, block, probe):
        self.sym, ops, self._explicit = _symmetry(block)
        self.cell = [U._num(block['_cell_' + ('length_' if i < 3 else 'angle_') + k])
                     for i, k in enumerate(CELL)]
        self._cell_constraints = _geometry(self.cell, ops)
        n = len(U._list(block['_atom_site_fract_x']))

        def column(tag):
            a = U._list(block.get('_atom_site_' + tag, [None]*n))
            if len(a) != n:
                raise ValueError('CIF 各原子列长度必须一致。')
            return a

        labels = column('label')
        symbols = column('type_symbol')
        occ, mult = column('occupancy'), column('symmetry_multiplicity')
        u, b = column('u_iso_or_equiv'), column('b_iso_or_equiv')
        positions = zip(*(column('fract_' + k) for k in 'xyz'))
        self.sites, self.ffs, self.expanded = {}, {}, []
        used, groups = set(), []
        for i, coords in enumerate(positions):
            raw = labels[i] if labels[i] not in MISSING else ''
            e = symbols[i] if symbols[i] not in MISSING else raw
            match = re.match(r'[A-Za-z]{1,2}', e.strip())
            if not match:
                raise ValueError('CIF 缺少有效的元素符号。')
            element = match.group().title()
            label = _key(raw, element, used)
            if element not in self.ffs:
                self.ffs[element] = U._factor(element, probe)
            xyz = np.array([U._num(v) for v in coords])
            if occ[i] in ('?', '.', ''):
                raise ValueError(f'{label} 的占位率未指定，请填写明确的数值。')
            occupancy = 1. if occ[i] is None else U._num(occ[i])
            uiso = U._num(u[i]) if u[i] not in MISSING else (
                U._num(b[i]) / (8*np.pi**2) if b[i] not in MISSING else 0.)
            if not np.all(np.isfinite(xyz)) or not 0 <= occupancy <= 1:
                raise ValueError(f'{label} 坐标或占位率无效。')
            if not np.isfinite(uiso) or uiso < 0:
                raise ValueError(f'{label} 的等效 Uiso 应为非负有限值。')
            x, constraints, orbit, chosen = _site(xyz, ops)
            if mult[i] not in MISSING and U._num(mult[i]) != len(orbit):
                raise ValueError(f'{label} 的展开多重性为 {len(orbit)}，与 CIF 不一致。')
            for members, points in groups:
                if any(_same(x, pt) for pt in points):
                    # Mixed occupants use exactly the same asymmetric representative.
                    first = self.sites[members[0]]
                    x, constraints, chosen = first['xyz'], first['constraints'], first['ops']
                    members.append(label)
                    break
            else:
                groups.append(([label], orbit))
            self.sites[label] = dict(element=element, xyz=x, occ=occupancy, uiso=uiso,
                                     constraints=constraints, ops=chosen)
            self.expanded.extend((label, element, M, t) for M, t in chosen)
        self.mixed = [members for members, _ in groups if len(members) > 1]
        for group in self.mixed:
            if sum(self.sites[k]['occ'] for k in group) > 1.000001:
                raise ValueError('同一位点的总占位超过 1。请检查 ' + ' / '.join(group))
        if not any(site['occ'] > 0 for site in self.sites.values()):
            raise ValueError('至少需要一个非零占位的原子。')

    def specs(self, pid):
        out = {}
        for i, k in enumerate(CELL):
            value = self.cell[i]
            lo, hi = ((value*.97, value*1.03) if i < 3 else
                      (max(.0001, value-3), min(179.9999, value+3)))
            tie, lock = None, ''
            if i in self._cell_constraints:
                j, factor = self._cell_constraints[i]
                lock = LOCK
                if j is not None:
                    tie = _tie(f'{pid}.{CELL[j]}', factor)
            out[f'{pid}.{k}'] = _spec(k, 'Å' if i < 3 else '°', value, lo, hi, i < 3, lock, tie)
        for label, site in self.sites.items():
            prefix = f'{pid}.{label}.'
            for i, key in enumerate('xyz'):
                value = site['xyz'][i]
                tie, lock = None, ''
                if i in site['constraints']:
                    lock = '特殊位点'
                    link = site['constraints'][i]
                    if link:
                        j, factor, offset = link
                        tie = _tie(prefix + 'xyz'[j], factor, offset)
                out[prefix + key] = _spec(f'{label} · {key}', '', value, value-.04, value+.04, False, lock, tie)
            out[prefix+'occ'] = _spec(f'{label} · 占位', '', site['occ'], 0., 1.)
            out[prefix+'uiso'] = _spec(f'{label} · Uiso', 'Å²', site['uiso'], 0., max(.1, 2*site['uiso']))
        for group in self.mixed:
            for label in group[1:]:
                for key in 'xyz':
                    item = out[f'{pid}.{label}.{key}']
                    item.update(lock='共占同一晶位', tie=_tie(f'{pid}.{group[0]}.{key}'))
            if len(group) == 2:
                a, b = group
                total = self.sites[a]['occ'] + self.sites[b]['occ']
                out[f'{pid}.{b}.occ']['tie'] = _tie(f'{pid}.{a}.occ', -1., total)
        return out

    def check(self, pid, values):
        """Check a resolved parameter set without changing the source CIF."""
        for key, spec in self.specs(pid).items():
            if not np.isfinite(values[key]):
                raise ValueError(f'{key} 需要有限值。')
            if spec['lock']:
                link = spec['tie']
                expected = (values[link['source']] * link['factor'] + link['offset']
                            if link else spec['value'])
                if abs(values[key] - expected) > 1.e-8:
                    raise ValueError(f'{key} 未满足{spec["lock"]}。')
        _check_cell([values[pid+'.'+k] for k in CELL])
        shared = set()
        for group in self.mixed:
            if sum(values[f'{pid}.{k}.occ'] for k in group) > 1.000001:
                raise ValueError('同一位点的总占位超过 1。请检查 ' + ' / '.join(group))
            shared.update(group[1:])
        if not any(values[f'{pid}.{k}.occ'] > 0 for k in self.sites):
            raise ValueError('至少需要一个非零占位的原子。')
        points = []
        for label, site in self.sites.items():
            prefix = f'{pid}.{label}.'
            if not 0 <= values[prefix+'occ'] <= 1 or values[prefix+'uiso'] < 0:
                raise ValueError(f'{label} 占位率应为 0–1，Uiso 应为非负值。')
            if label in shared:
                continue
            xyz = np.array([values[prefix + k] for k in 'xyz'])
            orbit = [M @ xyz + t for M, t in site['ops']]
            if any(_same(pt, other, 2.e-4) for i, pt in enumerate(orbit) for other in orbit[:i]):
                raise ValueError(f'{label} 移至更高对称位点，多重性改变。请重新导入匹配的 CIF。')
            if any(_same(orbit[0], other) for other in points):
                raise ValueError(f'{label} 与另一独立晶位重合。请核对原子坐标。')
            points.extend(orbit)

    def render(self, pid, values):
        """Write one asymmetric CIF with Uiso in Å², preserving the symmetry setting."""
        self.check(pid, values)
        lines = [f'data_Kailong_{pid}']
        if self.sym != 'CIF symops':
            lines.append(f"_symmetry_space_group_name_H-M '{self.sym}'")
        for i, k in enumerate(CELL):
            tag = ('length_' if i < 3 else 'angle_') + k
            lines.append(f'_cell_{tag} {values[pid+"."+k]:.15g}')
        if self._explicit:
            lines.extend(['loop_', '_space_group_symop_operation_xyz'])
            lines.extend(f"'{op}'" for op in self._explicit)
        lines.append('loop_')
        lines.extend('_atom_site_' + field for field in ('label', 'type_symbol', 'symmetry_multiplicity',
                     'fract_x', 'fract_y', 'fract_z', 'occupancy', 'U_iso_or_equiv'))
        for label, site in self.sites.items():
            prefix = f'{pid}.{label}.'
            row = ' '.join(f'{values[prefix+k]:.15g}' for k in ('x', 'y', 'z', 'occ', 'uiso'))
            lines.append(f"{label} {site['element']} {len(site['ops'])} {row}")
        return '\n'.join(lines)+'\n'
