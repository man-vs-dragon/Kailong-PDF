"""Periodic, explicit-atom RMC refinement for reduced powder PDFs.

The neighbour search is periodic in fractional coordinates. Each proposal updates
only the moving atom's pair histogram. No radial smearing of the measured data.
"""
from collections import Counter
from copy import deepcopy
from itertools import combinations_with_replacement
from pathlib import Path
import csv
import math
import re

import numpy as np
from scipy.fft import dst, next_fast_len
from scipy.spatial import cKDTree

import project as P
import qwindows


def make(g):
    """A self-contained recipe. An optional model embeds a CIF or XYZ as text."""
    s = g['settings']
    values = s.get('controls', {}).get('values', {})
    return dict(qmin=s['qmin'], qmax=s['qmax'], rmin=s['rmin'], rmax=s['rmax'],
                window=s.get('window', 'rectangle'), sigma=values.get('sigma', .07),
                qdamp=values.get('qdamp', .02), lattice_scale=values.get('s', 1.),
                padding=3., steps=2500, seed=202612,
                step=.14, limit=.65, temperature=.003, dmin=1., pair_min=dict(g.get('box_pair_min', {})),
                frozen=[], holdout=[], repeat=[1, 1, 1], cell=[], model=None)


def resume(step):
    """A previous best already includes the old dilation and repetitions."""
    cfg = deepcopy(step['settings'])
    cfg.update(repeat=[1, 1, 1], lattice_scale=1., cell=[],
               model=dict(kind='cif', name='最佳结构 · refined_P1.cif',
                          text=P.get_artifact(step, 'refined_P1.cif')))
    return cfg


def _integer(value, lo, hi, label):
    if isinstance(value, bool) or int(value) != value or not lo <= value <= hi:
        raise ValueError(f'{label}应为 {lo} 至 {hi} 之间的整数。')


def validate(g, cfg):
    if g.get('kind') != 'single' or not g.get('gr'):
        raise ValueError('请选择一条约化 G(r) 谱。')
    fields = set(make(g))
    if fields != set(cfg):
        raise ValueError('大胞设置缺项或多出字段 ' + ', '.join(sorted(fields ^ set(cfg))))
    P.validate(cfg, 'single')
    _integer(cfg['steps'], 0, 10000000, '试移次数')
    _integer(cfg['seed'], 0, 2**32 - 1, '随机种子')
    if len(cfg['repeat']) != 3:
        raise ValueError('最少扩胞倍数须填写三个正整数。')
    for n in cfg['repeat']:
        _integer(n, 1, 1000, '扩胞倍数')
    for field, low, high, label in [('step', .0001, 5, '试移半径'), ('limit', 0, 100, '总位移上限'),
                                    ('temperature', 0, 100, '初始退火温度'), ('padding', 1, 30, '外延距离'),
                                    ('sigma', 0, 1, '配对宽度'), ('qdamp', 0, 1, 'Qdamp'),
                                    ('lattice_scale', .1, 10, '晶格比例'), ('dmin', .2, 20, '默认最短距离')]:
        if isinstance(cfg[field], bool) or not low <= cfg[field] <= high:
            raise ValueError(f'{label}须在 {low:g} 至 {high:g} 之间。')
    if cfg['holdout']:
        if len(cfg['holdout']) != 2 or not cfg['rmin'] <= cfg['holdout'][0] < cfg['holdout'][1] <= cfg['rmax']:
            raise ValueError('留出区间的两个端点须在拟合范围内，且下限小于上限。')
    if not isinstance(cfg['pair_min'], dict):
        raise ValueError('最短距离请使用元素对和数值填写，如 Si-O 1.45。')
    used = set()
    for key, dist in cfg['pair_min'].items():
        if not re.fullmatch(r'[A-Z][a-z]?-[A-Z][a-z]?', key) or not .2 <= dist <= 20:
            raise ValueError('最短距离应为 0.2 至 20 Å，元素对请按 Si-O 格式填写。')
        pair = tuple(sorted(key.split('-')))
        if pair in used:
            raise ValueError(f'重复设置元素对 {key}。')
        used.add(pair)
    if max([cfg['dmin'], *cfg['pair_min'].values()]) >= cfg['rmax'] + cfg['padding']:
        raise ValueError('最短距离必须小于 r 上限与外延距离之和。')
    if not isinstance(cfg['frozen'], list):
        raise ValueError('固定元素应为列表。')
    if cfg['model'] is not None:
        if cfg['model'].get('kind') not in ('cif', 'xyz') or not cfg['model'].get('text'):
            raise ValueError('请选择带晶胞的 CIF 或 XYZ 坐标文件。')
    elif not g.get('cif'):
        raise ValueError('需要一份含原子坐标的周期结构。')


def _cell(matrix):
    lengths = np.linalg.norm(matrix, axis=1)
    unit = matrix / lengths[:, None]
    cosines = np.sum(unit[[1, 2, 0]] * unit[[2, 0, 1]], axis=1)
    return np.r_[lengths, np.degrees(np.arccos(np.clip(cosines, -1, 1)))]


def _xyz(body, cell):
    """Parse one fully periodic frame. Plain XYZ needs explicit cell metrics."""
    import userfit as U
    rows = body.lstrip('\ufeff').splitlines()
    n = int(rows[0])
    if n < 1 or len(rows) < n+2 or any(row.strip() for row in rows[n+2:]):
        raise ValueError('XYZ 只接受一帧，请核对首行原子数。')
    header = rows[1]
    tag = re.search(r'\bLattice\s*=\s*["\']([^"\']+)["\']', header, re.I)
    pbc = re.search(r'\bpbc\s*=\s*(?:["\']([^"\']+)["\']|(\S+))', header, re.I)
    if pbc and any(v.lower() not in ('t', 'true', '1') for v in (pbc[1] or pbc[2]).split()):
        raise ValueError('大胞计算要求三个方向均为周期边界。')
    if tag:
        basis = np.array(tag[1].split(), float).reshape(3, 3)
    elif len(cell) in (3, 6):
        metrics = list(cell) + ([90.]*3 if len(cell) == 3 else [])
        if not (min(metrics) > 0 and max(metrics[3:]) < 180):
            raise ValueError('XYZ 晶胞长度和角度无效。')
        basis = U.LAT.cell2AB(metrics)[0].T
    else:
        raise ValueError('普通 XYZ 无晶胞。请填写 a b c，斜晶胞再写 α β γ。')
    if not np.isfinite(basis).all() or np.linalg.det(basis) < 1.e-8:
        raise ValueError('XYZ 晶胞需为右手坐标系，且具有正体积。')
    symbol, pos, occ = 0, 1, None
    props = re.search(r'\bProperties\s*=\s*["\']?([^"\'\s]+)', header, re.I)
    if props:
        parts = props[1].split(':')
        cols, offset = {}, 0
        for k in range(0, len(parts), 3):
            width = int(parts[k+2])
            cols[(parts[k], width)] = offset
            offset += width
        if ('species', 1) not in cols or ('pos', 3) not in cols:
            raise ValueError('扩展 XYZ 需要 species 和 pos 两列属性。')
        symbol, pos = cols['species', 1], cols['pos', 3]
        occ = next((column for (name, width), column in cols.items() if name.lower() in ('occupancy', 'occ')), None)
    data = [line.split() for line in rows[2:n+2]]
    if occ is not None and any(not math.isclose(float(line[occ]), 1., abs_tol=1.e-8) for line in data):
        raise ValueError('XYZ 声明了部分占位，请先生成明确的原子和空位构型。')
    labels = [line[symbol].title() for line in data]
    xyz = np.array([line[pos:pos+3] for line in data], float)
    if xyz.shape != (n, 3) or not np.isfinite(xyz).all():
        raise ValueError('XYZ 坐标无效，请使用 Å 单位的笛卡尔坐标。')
    return basis, labels, (xyz @ np.linalg.inv(basis)) % 1.


def _write_model(path, basis, elements, frac):
    values = _cell(basis)
    with path.with_suffix('.cif').open('w', encoding='utf8') as fp:
        fp.write('data_kailong_box\n')
        for name, value in zip(('length_a', 'length_b', 'length_c', 'angle_alpha', 'angle_beta', 'angle_gamma'), values):
            fp.write(f'_cell_{name} {value:.14g}\n')
        fp.write("_symmetry_space_group_name_H-M 'P 1'\nloop_\n_space_group_symop_operation_xyz\n'x,y,z'\n")
        fp.write('loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n'
                 '_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n')
        for i, (e, (x, y, z)) in enumerate(zip(elements, frac % 1.), 1):
            fp.write(f'{e}{i} {e} {x:.14g} {y:.14g} {z:.14g} 1\n')
    xyz = path.name.removesuffix('_P1') + '.xyz'
    with path.with_name(xyz).open('w', encoding='utf8') as fp:
        lattice = ' '.join(f'{x:.14g}' for x in basis.ravel())
        fp.write(f'{len(elements)}\nLattice="{lattice}" Properties=species:S:1:pos:R:3 pbc="T T T"\n')
        for e, (x, y, z) in zip(elements, (frac % 1.) @ basis):
            fp.write(f'{e} {x:.14g} {y:.14g} {z:.14g}\n')


def _input(g, cfg, folder=None):
    import cif40
    import userfit as U
    model = cfg['model'] or dict(kind='cif', text=g['cif'])
    if folder is not None:
        (folder / ('input.' + model['kind'])).write_text(model['text'], encoding='utf8')
    if model['kind'] == 'xyz':
        try:
            return _xyz(model['text'], cfg['cell'])
        except (IndexError, TypeError) as exc:
            raise ValueError('XYZ 列数或属性定义不完整。') from exc
    _, A, _, _, sites, _ = U._expand_block(cif40.parse(model['text']), g['probe'])
    for _, e, occ in sites:
        if not math.isclose(occ, 1., abs_tol=1.e-8):
            raise ValueError(f'{e} 的占位率为 {occ:.6g}。大胞需要逐个确定原子，请先显式安排混占、空位并导出满占位 P1 模型。')
    return A.T, [s[1] for s in sites], np.array([s[0] for s in sites])


def _repeat(basis, labels, frac, cfg):
    """For d < rc every relevant image is in (-1/2,1/2)^3 even for a skew cell."""
    basis = basis * cfg['lattice_scale']
    rc = cfg['rmax'] + cfg['padding']
    inv_height = np.linalg.norm(np.linalg.inv(basis), axis=0)
    count = np.maximum(np.ceil(2 * rc * inv_height - 1.e-12), cfg['repeat'])
    n = math.prod(map(int, count)) * len(labels)
    if n > 200000:
        raise ValueError(f'按 r 上限与外延距离需 {n:,} 个原子，超过 20 万。请缩短拟合范围或核对晶胞。')
    count = count.astype(int)
    shifts = np.indices(count).reshape(3, -1).T
    points = ((frac[None, :, :] + shifts[:, None, :]) / count).reshape(-1, 3)
    return count.tolist(), basis * count[:, None], np.tile(labels, len(shifts)), points % 1.


def inspect(g, cfg):
    """Report expanded size and model composition without running a search."""
    validate(g, cfg)
    basis, labels, frac = _input(g, cfg)
    repeat, cell, elements, _ = _repeat(basis, labels, frac, cfg)
    return dict(repeat=repeat, n_atoms=len(elements), density=float(len(elements)/np.linalg.det(cell)),
                counts=dict(Counter(elements.tolist())), cell=_cell(cell).tolist())


def _factors(elements, probe, q):
    import userfit as U
    values = []
    for e in elements:
        f = U._factor(e, probe)
        if probe == 'neutron':
            values.append(np.full(len(q), f))
        elif probe == 'electron':
            values.append(np.exp(-np.outer((q / (4 * np.pi))**2, f['fb'])) @ f['fa'])
        else:
            values.append(U.EL.ScatFac(f, (q / (4 * np.pi))**2))
    return np.array(values)


class _Kernel:
    """Sine transforms of species-resolved radial sums on the finite Q interval."""
    def __init__(self, symbols, counts, volume, probe, cfg):
        self.n = int(sum(counts))
        self.rc = cfg['rmax'] + cfg['padding']
        self.dr = min(.025, .30 / cfg['qmax'])
        d = np.arange(int(np.ceil(self.rc / self.dr)) + 3) * self.dr
        self.size = len(d)
        self.taper = np.sin(.5 * np.pi * np.clip((self.rc - d) / cfg['padding'], 0, 1))**2
        self.L = next_fast_len(int(np.ceil(3 * (self.rc + cfg['rmax']) / self.dr)))
        dq = np.pi / (self.L * self.dr)
        lo, hi = cfg['qmin'], cfg['qmax']
        self.start = int(np.floor(lo / dq)) + 1
        self.stop = int(np.ceil(hi / dq))
        self.q = q = np.r_[lo, np.arange(self.start, self.stop) * dq, hi]
        self.edges = np.sin(np.outer(d, [lo, hi]))
        self.baseline = self.sine(-4 * np.pi * self.n / volume * d * self.dr)
        self.qdamp = cfg['qdamp']
        trap = np.diff(q)
        self.window = ((np.r_[0., trap] + np.r_[trap, 0.]) / np.pi *
                       qwindows.weights(q, cfg['window'], hi) * np.exp(-.5 * (q * cfg['sigma'])**2))
        ff = _factors(symbols, probe, q)
        mean = counts @ ff / self.n
        if np.min(abs(mean)) < 1.e-5 or np.any(np.signbit(mean) != np.signbit(mean[0])):
            raise ValueError('平均散射振幅接近零，不能按该组成和探针归一化。')
        pairs = list(combinations_with_replacement(range(len(symbols)), 2))
        self.pair = np.empty((len(symbols), len(symbols)), int)
        for k, (a, b) in enumerate(pairs):
            self.pair[a, b] = self.pair[b, a] = k
        self.weights = np.array([ff[a] * ff[b] / mean**2 for a, b in pairs])
        self.constant = probe == 'neutron' or len(symbols) == 1
        self.rows = 1 if self.constant else len(pairs)

    def sine(self, hist):
        """Use a type-I DST internally and exact sine sums at both Q boundaries."""
        h = hist * self.taper
        inner = .5 * dst(h[..., 1:], type=1, n=self.L-1)[..., self.start-1:self.stop-1]
        endpoints = h @ self.edges
        return np.concatenate((endpoints[..., :1], inner, endpoints[..., 1:]), axis=-1)

    def histogram(self, d, pair, mult):
        # Cubic Lagrange deposition, with d >= 0.2 Å and Qmax * dr <= 0.30.
        pos = d / self.dr
        idx = pos.astype(int)
        u = pos - idx
        w = mult / d
        if self.constant:
            w = w * self.weights[pair, 0]
        else:
            idx += pair * self.size
        coeff = (-u*(u-1)*(u-2)/6, (u+1)*(u-1)*(u-2)/2,
                 -(u+1)*u*(u-2)/2, (u+1)*u*(u-1)/6)
        h = sum(np.bincount(idx+k-1, w*v, minlength=self.rows*self.size) for k, v in enumerate(coeff))
        return h.reshape(self.rows, self.size)

    def fq(self, h):
        if self.constant:
            return self.sine(h[0])
        active = np.any(h, axis=1)
        if not np.any(active):
            return np.zeros_like(self.q)
        return np.sum(self.sine(h[active]) * self.weights[active], axis=0)

    def transform(self, r):
        return (np.sin(np.outer(r, self.q)) * self.window *
                np.exp(-.5 * (r[:, None] * self.qdamp)**2))

    def profile(self, r, fq):
        return np.concatenate([self.transform(r[i:i+2048]) @ fq for i in range(0, len(r), 2048)])


class _Box:
    """One-neighbour-list update; no global pair table or explicit image replicas."""
    def __init__(self, basis, elements, frac, probe, cfg):
        self.cfg = cfg
        self.basis = basis
        self.inv = np.linalg.inv(basis)
        self.start = frac
        self.frac = frac.copy()
        self.shift = np.zeros_like(frac)
        self.elements = elements
        self.names, self.types, counts = np.unique(elements, return_inverse=True, return_counts=True)
        types = dict(zip(self.names, range(len(self.names))))
        unknown = (set(cfg['frozen']) | {e for k in cfg['pair_min'] for e in k.split('-')}) - set(types)
        if unknown:
            raise ValueError('模型没有元素 ' + '、'.join(sorted(unknown)))
        self.mobile = np.flatnonzero(~np.isin(elements, cfg['frozen']))
        if not len(self.mobile) and cfg['steps']:
            raise ValueError('全部元素已固定。如只计算初始曲线，请设试移次数为 0。')
        self.minima = np.full((len(types), len(types)), cfg['dmin'], float)
        for pair, value in cfg['pair_min'].items():
            a, b = (types[e] for e in pair.split('-'))
            self.minima[a, b] = self.minima[b, a] = value
        self.kernel = _Kernel(self.names, counts, np.linalg.det(basis), probe, cfg)
        self.ids = np.arange(len(elements))
        self.skin = cfg['limit'] or 1.
        self.height = 1 / np.linalg.norm(self.inv, axis=0)
        # Scale each fractional component by its face height. The spectral norm
        # bounds the (possibly skew) metric, so the tree can only over-select.
        self.bound = np.linalg.norm(self.inv * self.height, 2)
        radius = self.bound * (self.kernel.rc + cfg['step'] + self.skin)
        self.tree = None
        if 4*np.pi*radius**3/3 < .30 * np.prod(self.height):
            self._index()

    def _index(self):
        self.reference = self.shift.copy()
        self.tree = cKDTree((self.frac * self.height) % self.height, boxsize=self.height)

    def _near(self, i, extra=0.):
        if self.tree is None:
            return self.ids
        radius = self.bound * (self.kernel.rc + self.skin + extra)
        ids = self.tree.query_ball_point(self.frac[i] * self.height, radius)
        return np.asarray(ids, int)

    def _distances(self, point, ids):
        df = self.frac[ids] - point
        df -= np.rint(df)
        v = df @ self.basis
        d2 = np.einsum('ij,ij->i', v, v)
        subset = d2 < self.kernel.rc**2
        return np.sqrt(d2[subset]), ids[subset]

    def rebuild(self, nsource=None):
        """Recompute all shells. Identical starting cells share the same neighbours."""
        k = self.kernel
        if self.tree is not None:
            self._index()
        minima = np.full_like(self.minima, np.inf)
        unique = not nsource or nsource == k.n
        n = k.n if unique else nsource
        hist = np.zeros((k.rows, k.size))
        acc_d, acc_ids, length = [], [], 0
        for i in range(n):
            ids = self._near(i)
            if unique:
                ids = ids[i+1:] if ids is self.ids else ids[ids > i]
            else:
                ids = ids[ids != i]
            d, js = self._distances(self.frac[i], ids)
            a, b = self.types[i], self.types[js]
            if np.any(d < self.minima[a, b]):
                idx = np.argmin(d - self.minima[a, b])
                j = js[idx]
                raise ValueError(f'{self.elements[i]}{i+1} 与 {self.elements[j]}{j+1} 周期距离仅 {d[idx]:.5g} Å，'
                                 f'低于 {self.minima[a,b[idx]]:g} Å 下限。请检查初模或调整对应元素对的下限。')
            np.minimum.at(minima[a], b, d)
            acc_d.append(d)
            acc_ids.append(k.pair[a, b])
            length += len(d)
            if length >= 65536 or i == n-1:
                hist += k.histogram(np.concatenate(acc_d), np.concatenate(acc_ids), (2. if unique else 1.) / n)
                acc_d, acc_ids, length = [], [], 0
        return k.baseline + k.fq(hist), np.minimum(minima, minima.T)

    def trial(self, i, delta):
        k = self.kernel
        shift = self.shift[i] + delta
        if self.cfg['limit'] and shift @ shift > self.cfg['limit']**2:
            return 'limit', None
        xyz = (self.start[i] + shift @ self.inv) % 1.
        ids = self._near(i, np.linalg.norm(delta))
        ids = ids[ids != i]
        new, js = self._distances(xyz, ids)
        a = self.types[i]
        if np.any(new < self.minima[a, self.types[js]]):
            return 'distance', None
        old, os = self._distances(self.frac[i], ids)
        d = np.concatenate((new, old))
        if not len(d):
            return 'empty', None
        pair = k.pair[a, self.types[np.concatenate((js, os))]]
        mult = np.full(len(d), 2. / k.n)
        mult[len(new):] *= -1
        return (shift, xyz), k.fq(k.histogram(d, pair, mult))

    def accept(self, i, update):
        self.shift[i], self.frac[i] = update
        if self.tree is not None and np.linalg.norm(self.shift[i] - self.reference[i]) > self.skin:
            self._index()


def _score(y, model):
    den = np.linalg.norm(y)
    return float(100 * np.linalg.norm(y-model) / den) if den > 0 else None


def _fit(box, nsource, r, y, progress):
    cfg, k = box.cfg, box.kernel
    fit = np.ones(len(r), bool)
    if cfg['holdout']:
        a, b = cfg['holdout']
        fit = (r < a) | (r > b)
        if fit.all():
            raise ValueError('留出区间没有观测点。')
    if fit.sum() < 25 or np.ptp(y[fit]) < 1.e-12:
        raise ValueError('拟合区间需要至少 25 个不同的 r 和有变化的 G(r)。')
    keep = np.flatnonzero(fit)
    if len(keep) > 2000:
        keep = keep[np.linspace(0, len(keep)-1, 2000).round().astype(int)]
    obs = y[keep]
    transform = k.transform(r[keep])
    norm = np.linalg.norm(obs)

    def match(calc):
        scale = max(0., float(obs @ calc) / max(1.e-30, float(calc @ calc)))
        return float(100 * np.linalg.norm(obs-scale*calc) / norm), scale

    start_f, mins0 = box.rebuild(nsource)
    current_f = start_f.copy()
    current = transform @ start_f
    err, scale = match(current)
    initial_scale = scale
    best = (err, scale, 0, box.shift.copy(), current_f.copy())
    blocked = Counter()
    rng = np.random.default_rng(int(cfg['seed']))
    nsteps = int(cfg['steps'])
    accepted = 0
    trace = [[0, err, err, 0, scale]]
    every = max(1, math.ceil(nsteps / 2000))
    report = max(1, math.ceil(nsteps / 80))
    progress(12, f'周期原子对已就绪，共 {k.n:,} 个原子')
    for step in range(1, nsteps + 1):
        cool = 1 - (step-1) / max(nsteps-1, 1)
        i = box.mobile[rng.integers(len(box.mobile))]
        direction = rng.standard_normal(3)
        length = cfg['step'] * (.25 + .75 * cool) * rng.random()**(1/3)
        update, diff = box.trial(i, direction * (length / np.linalg.norm(direction)))
        if diff is None:
            blocked[update] += 1
        else:
            candidate = current + transform @ diff
            trial, trial_scale = match(candidate)
            temp = cfg['temperature'] * cool**2
            if trial < err or (temp > 0 and rng.random() < math.exp((err-trial)/temp)):
                box.accept(i, update)
                accepted += 1
                current, err, scale = candidate, trial, trial_scale
                current_f += diff
                if err < best[0]:
                    best = (err, scale, step, box.shift.copy(), current_f.copy())
        if step % every == 0 or step == nsteps:
            trace.append([step, err, best[0], accepted, scale])
        if step % report == 0:
            progress(12 + int(76*step/nsteps), f'试移 {step:,} / {nsteps:,}    最佳拟合 Rw {best[0]:.3f}%')
    progress(90, '按最佳坐标复算周期原子对并核对增量')
    _, scale, best_step, box.shift, best_f = best
    box.frac = (box.start + box.shift @ box.inv) % 1.
    final_f, mins = box.rebuild() if best_step else (start_f, mins0)
    check = float(np.linalg.norm(final_f - best_f) / max(np.linalg.norm(final_f), 1.e-10))
    if check > 1.e-7:
        raise ArithmeticError('逐步更新与完整周期复算不一致，请检查晶胞和坐标。')
    before = initial_scale * k.profile(r, start_f)
    after = scale * k.profile(r, final_f)
    pairs = []
    for i, j in combinations_with_replacement(range(len(box.names)), 2):
        def minimum(value):
            return float(value) if np.isfinite(value) else None
        pairs.append([f'{box.names[i]}-{box.names[j]}', float(box.minima[i, j]), minimum(mins0[i, j]), minimum(mins[i, j])])
    stats = dict(initial_rw=_score(y, before), pdf_rw=_score(y, after), initial_train=_score(y[fit], before[fit]),
                 pdf_train=_score(y[fit], after[fit]), initial_holdout=_score(y[~fit], before[~fit]),
                 pdf_holdout=_score(y[~fit], after[~fit]), objective_rw=best[0], scale=scale, initial_scale=initial_scale,
                 steps=nsteps, accepted=accepted, best_step=best_step, rejected_distance=blocked['distance'],
                 rejected_limit=blocked['limit'], skipped_empty=blocked['empty'], n_objective=len(keep),
                 n_fit=int(fit.sum()), n_holdout=int((~fit).sum()), pairs=pairs, rebuild_error=check)
    return stats, trace, before, after, fit, final_f


def run(g, cfg, folder, progress=None):
    """Refine coordinates in a fixed periodic box and save reproducible artifacts."""
    import userfit as U
    progress = progress or (lambda *args: None)
    progress(2, '检查大胞参数、探针与约化谱')
    validate(g, cfg)
    root = Path(folder)
    root.mkdir(parents=True, exist_ok=True)
    probe = g['probe']
    job = dict(g, settings=dict(g['settings'], **{k: cfg[k] for k in ('qmin', 'qmax', 'rmin', 'rmax', 'window')}))
    gr = root / 'input.gr'
    gr.write_text(qwindows.observation(job, root), encoding='utf8')
    r, y = U._read_gr(gr, cfg['rmin'], cfg['rmax'])
    basis, labels, frac = _input(g, cfg, root)
    repeat, cell, elements, points = _repeat(basis, labels, frac, cfg)
    progress(6, f'构建周期邻域，共 {len(elements):,} 个原子')
    box = _Box(cell, elements, points, probe, cfg)
    s, trace, before, after, fit, fq = _fit(box, len(labels), r, y, progress)
    progress(95, '写入初始与最佳坐标、位移、拟合谱和搜索轨迹')
    delta = np.linalg.norm(box.shift, axis=1)
    s.update(n_atoms=len(points), n_source=len(labels), repeat=repeat, cell=_cell(cell).tolist(),
             basis=cell.tolist(), density=float(len(points)/np.linalg.det(cell)), rc=box.kernel.rc,
             counts=dict(Counter(elements.tolist())), n_mobile=len(box.mobile), n_moved=int(np.count_nonzero(delta)),
             rms_move=float(np.sqrt(np.mean(delta**2))), max_move=float(delta.max()), seed=int(cfg['seed']),
             probe=probe, scope=qwindows.scope(g), window=cfg['window'], ranges=[cfg[k] for k in ('qmin','qmax','rmin','rmax')])
    notes = ['固定晶胞、组成和原子数。随机试移只给出满足当前约束的一个候选构型，不能唯一确定缺陷、真实动力学或热力学状态。',
             '尺度按拟合点非负投影求解。统一配对宽度、Qdamp 和 Q 窗固定。最佳构型按拟合点选取，未使用留出数据。']
    if math.prod(repeat) > 1:
        notes.append('初始结构经周期复制。小盒中原有的重复相关性会影响结果，需用更大的独立模型复核。')
    if s['scope'] == '相对 G*':
        notes.append('输入为相对 G*，限同批条件比较。')
    if probe == 'electron':
        notes.append('电子散射采用运动学近似。')
    if not s['steps']:
        notes.append('试移次数为零，仅计算初始构型与非负尺度。')
    elif not s['best_step']:
        notes.append('未找到更低的拟合误差，保留初模。请核查步长、距离下限和谱的归一化。')
    if not s['scale']:
        notes.append('尺度触及零边界。请核对探针、数据符号、组成及初始模型。')
    if s['n_fit'] > s['n_objective']:
        notes.append('搜索和尺度求解使用 2000 个拟合点，最终分区残差在原采样网格计算。')
    if s['pdf_holdout'] is not None and s['pdf_holdout'] > s['initial_holdout']:
        notes.append('留出区间误差上升，拟合改善未在该区间复现。')
    if np.max(np.diff(r)) > np.pi / cfg['qmax']:
        notes.append('相邻 r 的间距超过 π/Qmax，请核对缺测和采样。')
    s['notes'] = notes
    _write_model(root/'starting_P1', cell, elements, points)
    _write_model(root/'refined_P1', cell, elements, box.frac)
    with (root/'displacements.csv').open('w', encoding='utf8', newline='') as fp:
        rows = csv.writer(fp)
        rows.writerow(('id', 'element', 'x_frac', 'y_frac', 'z_frac', 'dx_A', 'dy_A', 'dz_A', 'norm_A'))
        for i, (e, pt, v, length) in enumerate(zip(elements, box.frac, box.shift, delta), 1):
            rows.writerow([i, e, *pt, *v, length])
    with (root/'distances.csv').open('w', encoding='utf8', newline='') as fp:
        rows = csv.writer(fp)
        rows.writerow(('pair', 'minimum_A', 'initial_nearest_A', 'final_nearest_A'))
        rows.writerows(s['pairs'])
    pdf = np.column_stack((r, y, before, after, y-after, fit.astype(int)))
    for name, header, data in [('box_pdf', 'r_A,Gobs,Ginitial,Gcalc,Gobs_minus_Gcalc,fit', pdf),
                               ('box_trace', 'step,current_Rw_pct,best_Rw_pct,accepted,scale', trace),
                               ('box_fq', 'Q_invA,F_unscaled_unbroadened', np.c_[box.kernel.q,fq])]:
        np.savetxt(root/(name+'.csv'), data, delimiter=',', header=header, comments='', fmt='%.15g')
    (root/'box_summary.json').write_bytes(P.encode(s))
    (root/'box_settings.json').write_bytes(P.encode(cfg))
    progress(100, '大胞计算完成')
    return dict(summary=s, trace=trace, pdf=pdf.tolist())


def example_pair():
    """Return an artificial disordered Ar group plus the unperturbed P1 text.

    The data generator directly sums continuous distances. It does not use the
    incremental histogram, optimiser or its coordinate interpolation.
    """
    from tempfile import TemporaryDirectory
    rng = np.random.default_rng(4038)
    n, length = 216, 20.
    pts = np.empty((n, 3))
    for i in range(n):
        for _ in range(10000):
            p = rng.random(3)
            d = p - pts[:i]
            if np.all(np.sum((d-np.rint(d))**2, axis=1) >= (2.70/length)**2):
                pts[i] = p
                break
        else:
            raise RuntimeError('合成硬球初始模型未生成。')
    start = (pts + rng.normal(0, .18 / length, pts.shape)) % 1.
    r = np.linspace(1.5, 7., 276)
    q = np.linspace(.6, 20., 601)
    i, j = np.triu_indices(n, 1)
    df = pts[i] - pts[j]
    d = np.linalg.norm(df - np.rint(df), axis=1) * length
    d = d[d < 10.]
    def sine_sum(x, w):
        a = w * np.sin(.5 * np.pi * np.clip((10.-x)/3., 0, 1))**2
        return sum(a[k:k+1024] @ np.sin(np.outer(x[k:k+1024], q)) for k in range(0, len(x), 1024))
    u = np.arange(1, 5001) * .002
    fq = sine_sum(d, 2/(n*d)) - sine_sum(u, 4*np.pi*(n/length**3)*u*.002)
    fq *= np.exp(-.5 * (.07*q)**2) * np.sinc(q/20.)
    fq[[0, -1]] *= .5
    y = np.exp(-.5*(.02*r)**2) * (2/np.pi * (q[1]-q[0])) * (np.sin(np.outer(r, q)) @ fq)
    y += rng.normal(0., np.std(y) * .006, len(r))
    with TemporaryDirectory() as tmp:
        def cif(coords):
            path = Path(tmp) / 'model'
            _write_model(path, np.eye(3)*length, ['Ar']*n, coords)
            return path.with_suffix('.cif').read_text(encoding='utf8')
        model, truth = cif(start), cif(pts)
    settings = dict(P.single_settings(.6, 20., 1.5, 7.), window='lorch')
    group = dict(title='非晶硬球 · Ar 合成示例', kind='single', probe='neutron', settings=settings,
                 runs=[], selected=-1, trace=0, gr_name='synthetic_Ar.gr', cif_name='synthetic_Ar_start.cif',
                 gr=qwindows.text(np.c_[r, y]), cif=model, box_pair_min={'Ar-Ar': 2.0})
    return group, truth


def example():
    return example_pair()[0]



def random_model(counts, density, *, unit='mass', seed=202612, dmin=1., pair_min=None):
    """Pack an illustrative cubic periodic starting frame, respecting hard cores.

    Density is either g/cm³ (mass) or atoms/Å³ (number). No chemical network,
    charge balance or equilibrated liquid is inferred from the composition.
    """
    from itertools import product
    import userfit as U
    if not counts or any(not isinstance(v, int) or isinstance(v, bool) or v < 1 for v in counts.values()):
        raise ValueError('请为每种元素填写正整数原子数。')
    n = sum(counts.values())
    if n > 200000:
        raise ValueError('原子总数超过 20 万，请减小起始盒。')
    _integer(seed, 0, 2**32-1, '随机种子')
    if not np.isfinite(density) or density <= 0 or unit not in ('mass', 'number'):
        raise ValueError('密度须为正值，单位为 g/cm³ 或原子/Å³。')
    mass = 0.
    for e, count in counts.items():
        data = U.EL.atmdata.AtmBlens.get(e + '_', {})
        if 'Mass' not in data:
            raise ValueError('未找到元素质量，请核对符号 ' + e)
        mass += count * data['Mass']
    # N_A × 10^-24 cm³/Å³
    length = ((mass / .602214076 if unit == 'mass' else n) / density)**(1/3)
    symbols = sorted(counts)
    limits = np.full((len(symbols), len(symbols)), dmin, float)
    rules = pair_min or {}
    for name, v in rules.items():
        if not re.fullmatch(r'[A-Z][a-z]?-[A-Z][a-z]?', name):
            raise ValueError('请按 Si-O 格式填写元素对。')
        a, b = name.split('-')
        if a not in counts or b not in counts:
            raise ValueError('随机盒中没有元素对 '+name)
        i, j = symbols.index(a), symbols.index(b)
        limits[i, j] = limits[j, i] = v
    if not (limits.min() >= .2 and limits.max() <= 20 and np.all(np.diag(limits) < length)):
        raise ValueError('请核实最短距离，盒长须大于同种原子的排斥距离。')
    rng = np.random.default_rng(seed)
    types = np.repeat(np.arange(len(symbols)), [counts[e] for e in symbols])
    rng.shuffle(types)
    # Insert the most constrained species first. Adjacent bins cover the
    # largest exclusion distance, including neighbours across any box face.
    order = np.argsort(-np.mean(limits[types], axis=1), kind='stable')
    types = types[order]
    div = max(1, int(length / limits.max()))
    offsets = list(product(range(-1, 2) if div > 2 else range(div), repeat=3))
    bins = {}
    xyz = np.empty((n, 3))
    for i, t in enumerate(types):
        for _ in range(3000):
            x = rng.random(3) * length
            a, b, c = (x * div / length).astype(int).tolist()
            ids = [j for da, db, dc in offsets
                   for j in bins.get(((a+da) % div, (b+db) % div, (c+dc) % div), ())]
            if ids:
                v = xyz[ids] - x
                v -= length * np.rint(v / length)
                if np.any(np.einsum('ij,ij->i', v, v) < limits[t, types[ids]]**2):
                    continue
            xyz[i] = x
            bins.setdefault((a, b, c), []).append(i)
            break
        else:
            raise ValueError(f'当前密度和距离约束下只能放入 {i}/{n} 个原子。请调整初模或采用已平衡的周期构型。')
    h = f'{length:.14g}'
    rows = [str(n), f'Lattice="{h} 0 0 0 {h} 0 0 0 {h}" Properties=species:S:1:pos:R:3 pbc="T T T"']
    rows.extend(f'{symbols[t]} {x:.14g} {y:.14g} {z:.14g}' for t, (x, y, z) in zip(types, xyz))
    recipe = dict(counts=counts, density=density, unit=unit, seed=seed, dmin=dmin, pair_min=rules)
    return dict(kind='xyz', name=f'随机初模 · {n:,} 个原子', text='\n'.join(rows)+'\n', generator=recipe)
