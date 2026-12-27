"""Conditional P2 neutron PDF fits with fixed in-plane Mg/Mn pair statistics."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import userfit
import numpy as np
from CifFile.StarFile import StarError
from scipy.optimize import least_squares


PATTERNS = ('random', 'sqrt3', '2x2')
LABELS = ('sig_oo', 'sig_to_tt', 'sig_na', 'R1', 'R2', 'local_width', 'damp')
SEEDS = ((.15, .12, .25, 1.92, 2.05, .075, .032),
         (.13, .15, .30, 1.88, 2.13, .05, .06))
LOWER = (.05, .05, .06, 1.82, 1.94, .025, 0.)
UPPER = (.30, .30, .40, 2.02, 2.20, .20, .15)
MG = .25
MN = .75


def _structure(model):
    """Validate the complete expanded cell, including both mixed 2a sites."""
    a, b, c, alpha, beta, gamma = model.cell
    symmetry = ''.join(model.sym.lower().split()).replace('_', '')
    if symmetry not in ('p63/mmc', 'p1') or not np.allclose(
            [a, alpha, beta, gamma], [b, 90, 90, 120], rtol=0, atol=2e-5):
        raise ValueError('面内配对要求六方 P2 单胞（P63/mmc 或其完整展开的 P1），请勿使用扩胞。')
    sites = model.expanded
    totals = {e: sum(w for _, el, w in sites if el == e) for e in {el for _, el, _ in sites}}
    expected = {'Mg': 2 * MG, 'Mn': 2 * MN, 'Na': 1.34, 'O': 4.}
    if totals.keys() != expected.keys() or any(abs(totals[e] - w) > 1e-6 for e, w in expected.items()):
        raise ValueError('仅支持标称 Na0.67Mg0.25Mn0.75O2 的 P2 单胞，检查组成、占位和扩胞倍数。')

    def occupancy(element, point):
        return sum(w for xyz, el, w in sites
                   if el == element and np.max(abs((xyz - point + .5) % 1 - .5)) < 2e-5)

    for height in (0., .5):
        point = (0., 0., height)
        if abs(occupancy('Mg', point) - MG) > 1e-6 or abs(occupancy('Mn', point) - MN) > 1e-6:
            raise ValueError('P2 两个 2a 位均需 Mg 0.25、Mn 0.75 共占，检查坐标和占位。')
    u, v = 1/3, 2/3
    nb = occupancy('Na', (0, 0, .25))
    nd = occupancy('Na', (u, v, .75))
    if (abs(nb + nd - .67) > 1e-6 or abs(occupancy('Na', (0, 0, .75)) - nb) > 1e-6
            or abs(occupancy('Na', (v, u, .25)) - nd) > 1e-6):
        raise ValueError('Na 需位于 P2 的 2b 和 2d 位，每层占位和为 0.67，两层分配相同。')
    z = min(xyz[2] for xyz, el, _ in sites if el == 'O')
    oxygen = ((u, v, z), (u, v, .5-z), (v, u, .5+z), (v, u, 1-z))
    if not 0 < z < .25 or any(abs(occupancy('O', pt) - 1) > 1e-6 for pt in oxygen):
        raise ValueError('O 需满占 P2 的 4f 位，检查 (1/3, 2/3, z) 及等价坐标，要求 0 < z < 0.25。')
    return dict(a=float(a), c=float(c), z=float(z), na_2b=float(nb), na_2d=float(nd))


def _powder(cif_text, qlo, qhi, rmax):
    if not isinstance(cif_text, str) or not cif_text.strip():
        raise ValueError('面内配对需要 P2 单胞 CIF 文本。')
    with TemporaryDirectory(prefix='kailong_layer_') as tmp:
        path = Path(tmp) / 'model.cif'
        path.write_text(cif_text.lstrip('\ufeff').replace('\r\n', '\n'), encoding='utf-8')
        try:
            model = userfit.Powder(path, qlo, qhi, rmax, 'neutron')
        except (StarError, ValueError, KeyError, TypeError, IndexError, AttributeError) as exc:
            raise ValueError(f'无法建立 P2 中子模型，请检查 CIF。{exc}') from exc
    return model, _structure(model)


def _shells(a, rmax):
    """Hexagonal plane shells with the same outer taper as userfit.Powder."""
    r0 = rmax / .94 + 7.
    rc = r0 + 12.
    limit = int(np.ceil(2 * rc / (np.sqrt(3) * a))) + 1
    i, j = np.indices((2 * limit + 1,) * 2).reshape(2, -1) - limit
    h = i*i + j*j - i*j
    h, count = np.unique(h[(h > 0) & (h*a*a < rc*rc)], return_counts=True)
    d = a * np.sqrt(h)
    taper = np.cos(.5 * np.pi * np.clip((d - r0) / 12, 0, 1)) ** 2
    return h, d, count, taper


def _covariance(h, pattern):
    # sqrt3: Mg probability .75 on one of three sublattices.
    # 2x2: Mg probability 1 on one of four sublattices.
    period = {'sqrt3': 3, '2x2': 4}[pattern]
    return MG**2 * np.where(h % period == 0, period - 1., -1.)


def _profiles(model, cell, r, rmax, window):
    """Replace the first metal–oxygen shell and vary only in-plane T–T pairs."""
    q, weights = model.q, model.pairs
    kernel = model.kernel(r, window)
    n = sum(w for _, _, w in model.expanded)
    site = {'Mn': 'T', 'Mg': 'T', 'Na': 'N', 'O': 'O'}
    fractions = {e: sum(w for _, el, w in model.expanded if e == el) / n for e in site}
    baseline = model.baseline(q)
    bands = {}
    for (x, y), spline in model.splines.items():
        key = ''.join(sorted((site[x], site[y])))
        pair_fraction = fractions[x] * fractions[y] * (1 if x == y else 2)
        fq = weights[x, y] * (spline(q) + pair_fraction * baseline)
        bands[key] = bands.get(key, 0.) + fq
    a, c, z = cell['a'], cell['c'], cell['z']
    # Two T sites × six O neighbours × two pair directions.
    tm = np.sqrt(a*a/3 + (z*c)**2)
    mno = MN * weights['Mn', 'O'][0]
    mgo = MG * weights['Mg', 'O'][0]
    bands['OT'] -= 24 / n * (mno + mgo) * np.sin(q * tm) / tm
    # Exclude simultaneous occupation of neighbouring 2b and 2d sites.
    nn = a / np.sqrt(3)
    k = 12 / n * cell['na_2b'] * cell['na_2d'] * weights['Na', 'Na'][0]
    bands['NN'] -= k * np.sin(q * nn) / nn
    base = np.array([bands[key] for key in ('OO', 'OT', 'TT', 'NO', 'NT', 'NN')])
    h, d, count, taper = _shells(a, rmax)
    contrast = weights['Mg', 'Mg'][0] + weights['Mn', 'Mn'][0] - 2 * weights['Mg', 'Mn'][0]
    sine = np.sin(d[:, None] * q)
    for pattern in PATTERNS:
        pair_bands = base.copy()
        if pattern != 'random':
            # Two independent layers. Between-layer correlations remain zero.
            correction = 2 / n * _covariance(h, pattern) * contrast * count * taper / d
            pair_bands[2] += correction @ sine

        def profile(x, data=pair_bands):
            oo, ot, na, r1, r2, width, damp = x
            widths = np.array([oo, ot, ot, na, na, na])
            fq = (np.exp(-.5 * (widths[:, None] * q)**2) * data).sum(axis=0)
            local = mno * np.sin(q * r1) / r1 + mgo * np.sin(q * r2) / r2
            fq += 24 / n * local * np.exp(-.5 * (q * width)**2)
            return np.exp(-.5 * (damp * r)**2) * (kernel @ fq)

        yield pattern, profile


def _fit(profile, y, train):
    target = y[train]

    def apply(x):
        f = profile(x)
        g = f[train]
        norm2 = g @ g
        scale = max(0., (target @ g) / norm2) if norm2 > 0 else 0.
        return scale * f, scale

    def residual(x):
        return apply(x)[0][train] - target

    fits = (least_squares(residual, seed, bounds=(LOWER, UPPER), ftol=2e-8, max_nfev=300)
            for seed in SEEDS)
    best = min(fits, key=lambda fit: fit.cost)
    calc, scale = apply(best.x)
    hits = [label for label, v, lo, hi in zip(LABELS, best.x, LOWER, UPPER)
            if min(v - lo, hi - v) < .0001]
    if scale == 0:
        hits.append('amplitude')
    params = dict(mode='signed', converged=bool(best.success), bound=' '.join(hits) or '-',
                  amplitude=float(scale), **dict(zip(LABELS, best.x.tolist())))
    return params, calc


def _masks(r, y):
    # Keep inclusion of decimal endpoints independent of floating-point grid drift.
    x = np.round(r, 8)
    if x[0] > 1.5 or x[-1] < 15:
        raise ValueError('面内配对与留出检验需要 r 至少覆盖 1.50–15.00 Å，请调整区间。')
    all_points = np.ones(len(x), dtype=bool)
    masks = dict(full=(all_points, all_points),
                 omit5=((x < 4.4) | (x > 5.5), (x >= 4.55) & (x <= 5.35)),
                 predict_far=(x < 8., x >= 8.5))
    for label, (train, test) in masks.items():
        if train.sum() <= len(LABELS) + 1 or not test.any():
            raise ValueError(f'{label} 的训练或评价点不足，请检查 4.55–5.35 Å 和 8.50 Å 以上区间。')
        if np.ptp(y[train]) == 0 or not np.linalg.norm(y[test]) > 0:
            raise ValueError(f'{label} 的训练信号无变化或评价信号全为零，无法计算 Rw。')
    return masks


def _rw(obs, calc):
    return float(100 * np.linalg.norm(calc - obs) / np.linalg.norm(obs))


def run(r, y, cif_text, qlo, qhi, window, folder, progress=None):
    """Fit one window. Input G(r) must already use the requested Q window."""
    if progress is None:
        progress = lambda percent, message: None
    progress(1, '检查中子 G(r) 和留出区间')
    r, y = np.asarray(r, dtype=float), np.asarray(y, dtype=float)
    qlo, qhi = float(qlo), float(qhi)
    if (r.ndim != 1 or r.shape != y.shape or not len(r) or not np.isfinite(r).all()
            or not np.isfinite(y).all() or np.any(np.diff(r) <= 0)):
        raise ValueError('r 和 G(r) 需为等长、有限的一维数组，r 必须严格递增。')
    if not (0 <= qlo < qhi <= 40 and 0 <= r[0] < r[-1] <= 80):
        raise ValueError('要求 0≤Qmin<Qmax≤40 且 0≤rmin<rmax≤80。')
    masks = _masks(r, y)
    rmax = float(np.round(r[-1], 8))
    progress(5, '核对 P2 位点与占位，计算周期中子配对')
    model, cell = _powder(cif_text, qlo, qhi, rmax)
    rows, curves = [], {}
    table = dict(r=r, obs=y)
    for pattern, profile in _profiles(model, cell, r, rmax, window):
        for subset, (train, test) in masks.items():
            progress(10 + 9 * len(rows), f'面内配对 {pattern} · {subset}，两组初值独立优化')
            params, calc = _fit(profile, y, train)
            rows.append(dict(Qmin=qlo, Qmax=qhi, window=window, pattern=pattern, subset=subset,
                             n_train=int(train.sum()), n_eval=int(test.sum()),
                             Rw_train=_rw(y[train], calc[train]), Rw_eval=_rw(y[test], calc[test]),
                             **params, **cell))
            key = pattern + '_' + subset
            table[key] = calc
            curves[key] = calc.tolist()
            if subset == 'full':
                table[pattern + '_diff'] = y - calc
    progress(95, '保存配对参数、预测曲线和全段残差')
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / 'layer_parameters.csv').open('w', encoding='utf-8', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    np.savetxt(folder / 'layer_curves.csv', np.column_stack(list(table.values())),
               delimiter=',', header=','.join(table), comments='', fmt='%.16g')
    notes = [
        '固定 Na₀.₆₇Mg₀.₂₅Mn₀.₇₅O₂ 单胞和占位，排除同层最近邻 Na 2b–2d 同时占据。'
        f"氧 z={cell['z']:.7g}，Na 2b/2d 占位为 {cell['na_2b']:.6g}/{cell['na_2d']:.6g}。",
        '三种排列只改变层内 Mg/Mn 配对，层间独立。每种拟合 8 个参数，R1 为 Mn–O、R2 为 Mg–O 的有效中心，不能据此判定 Mn–O 分裂。',
        'omit5 排除 4.40–5.50 Å 后评价 4.55–5.35 Å。predict_far 只用 r < 8 Å 训练，评价 r ≥ 8.50 Å。各项 Rw 均以 % 计。',
        '按同窗留出误差比较固定排列。同谱留出不构成独立实验，无法据此确定有序度、相关长度或空位浓度。',
    ]
    if np.max(np.diff(r)) > np.pi / qhi:
        notes.append('存在超过 π/Qmax 的采样间隔，请检查缺测区间。')
    if any(not row['converged'] for row in rows):
        notes.append('部分计算未收敛，详见 converged 列。')
    if any(row['bound'] != '-' for row in rows):
        notes.append('部分参数触边，详见 bound 列。')
    progress(100, '三种面内排列与留出检验完成')
    return dict(rows=rows, curves=curves, notes=notes)
