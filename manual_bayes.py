"""Conditional inference for the tangent model of a completed manual refinement.

For residual e at the fitted point x0, use e - J @ (x - x0). Unlinked Qdamp
uses a squared model coordinate to retain sensitivity near zero. With a
uniform prior in physical units and noise variance IG(1, b), integrating the
variance gives density proportional to (2*b + RSS)**(-(n+2)/2) inside the box.
A scaled SVD separates the perpendicular residual for conditional slice updates.
This surrogate never evaluates a nonlinear PDF for each Monte Carlo draw.
"""
import csv

import numpy as np

import manual
from manual_kernel import Model


def _nodes(r, train, qmax):
    """Use observed rows nearest a uniform grid, without bridging a held-out row."""
    count = min(len(r), int(np.ptp(r) * qmax / np.pi) + 1)
    grid = np.linspace(r[0], r[-1], count)
    right = np.clip(np.searchsorted(r, grid), 1, len(r) - 1)
    left = right - 1
    ids = np.unique(np.where(grid - r[left] <= r[right] - grid, left, right))
    return ids[train[ids]]


def _student(jac, residual, beta):
    """Whiten after scaling the columns. Match manual._diagnose rank thresholds."""
    n, dim = jac.shape
    norms = np.linalg.norm(jac, axis=0)
    use = norms > max(norms.max() * 1.e-12, 1.e-15)
    scaled = np.divide(jac, norms, out=np.zeros_like(jac), where=use)
    u, singular, vt = np.linalg.svd(scaled, full_matrices=False)
    rank = int(np.sum(singular > 1.e-7 * singular[0]))
    if rank != dim:
        raise ValueError(f'抽稀后雅可比秩亏（{rank}/{dim}）。请减少自由参数或扩大训练区间后重新精修。')
    projection = u.T @ residual
    normal = residual - u @ projection
    df = n + 2 - dim
    scale = np.sqrt((2 * beta + normal @ normal) / df)
    shift = (vt.T @ (projection / singular)) / norms
    transform = (vt.T * (scale / singular)) / norms[:, None]
    inverse = (singular / scale)[:, None] * vt * norms
    return shift, transform, inverse, df, float(singular[0] / singular[-1])


def _chains(x0, low, high, center, transform, inverse, df, options, progress, squared=None):
    """Slice within Gibbs for a bounded Student kernel, four chains in parallel.

    x contains the local model coordinates. If damping enters through its
    square, uniform slices are drawn in physical damping, preserving its
    uniform prior and the proper measure at the zero boundary.
    """
    rng = np.random.default_rng(options['seed'])
    dim = len(x0)
    steps = options['iterations']
    warm = steps // 2
    norms = np.linalg.norm(inverse, axis=0)
    axes = inverse / norms
    # Start dispersed near the fit, independently of the first sweep.
    jump = rng.normal(size=(4, dim)) @ transform.T
    span = .2 * (high - low)
    x = np.clip(x0 + np.clip(jump, -span, span), low, high)
    draws = np.empty((4, steps, dim))
    moved = np.zeros(4)
    for i in range(warm + steps):
        if i % 50 == 0:
            progress(int(8 + 90 * i / (warm + steps)), f'四链有界切片采样 · {i} 步')
        # Refresh whitened coordinates every sweep to avoid accumulated drift.
        z = (x - center) @ inverse.T
        if i >= warm:
            previous = x.copy()
        levels = np.expm1(rng.exponential(size=(dim, 4)) * (2. / (df + dim)))
        uniforms = rng.random(size=(dim, 4))
        for j in rng.permutation(dim):
            v = z @ axes[:, j]
            # The slice of (df + ||z||²)^(-(df+dim)/2) is an ellipsoid.
            # Solve its intersection with the j-th line, then clip to the box.
            radius = np.sqrt(v*v + (df + np.sum(z*z, axis=1)) * levels[j])
            a = np.maximum(low[j], x[:, j] - (radius + v) / norms[j])
            b = np.minimum(high[j], x[:, j] + (radius - v) / norms[j])
            if j == squared:
                u = np.sqrt(a)
                value = (u + uniforms[j] * (np.sqrt(b) - u))**2
            else:
                value = a + uniforms[j] * (b - a)
            value = np.clip(value, low[j], high[j])
            z += (value - x[:, j])[:, None] * inverse[:, j]
            x[:, j] = value
        if i >= warm:
            draws[:, i - warm] = x
            moved += np.any(x != previous, axis=1)
    if squared is not None:
        draws[:, :, squared] = np.sqrt(draws[:, :, squared])
    return draws, (moved / steps).tolist()


def sample(d, options, folder, progress):
    """Rebuild the fitted tangent, select training nodes, and return four chains."""
    trace = d['trace']
    record = trace['manual']
    settings = d['settings']
    cfg = manual.adopt(settings['manual'], trace)
    params = manual.Parameters(cfg, d['probe'])
    dim = len(params.free)
    if not dim:
        raise ValueError('人工精修没有独立自由参数。请释放待估参数后按 F9 重新精修。')
    if record['rank'] < dim:
        raise ValueError(f'人工精修雅可比秩亏（{record["rank"]}/{dim}）。请固定冗余项或添加关联后重新精修。')
    if not record['converged']:
        raise ValueError('需要已收敛的人工精修记录。请检查变量、初值和计算上限后按 F9 重新精修。')
    r = np.asarray(d['r'])
    train = manual.training_mask(r, cfg)
    nodes = _nodes(r, train, settings['qmax'])
    if len(nodes) < max(8, dim + 1):
        raise ValueError('留出与近 Nyquist 抽稀后训练节点不足。请扩大拟合范围或减少自由参数后重新精修。')
    obs = np.asarray(d['y'])[nodes]
    calc = np.asarray(trace['calc'])[nodes]
    beta = 1.e-4 * float(obs @ obs)
    if beta <= 0 or not np.isfinite(beta):
        raise ValueError('训练节点信号无效。请检查数据及拟合范围。')
    progress(3, '计算人工精修拟合点的全量数据雅可比')
    model = Model(params, r, settings, d['probe'])
    jac = model.jacobian(params.x)[nodes]
    if not np.allclose(model.curves(params.x).sum(axis=0)[nodes], calc, rtol=1.e-7, atol=1.e-9):
        raise ValueError('当前模型与人工精修记录的计算曲线不一致。请按 F9 重新精修。')
    x, low, high = params.x.copy(), params.lo.copy(), params.hi.copy()
    names = list(params.free)
    squared = None
    if 'qdamp' in names:
        j = names.index('qdamp')
        if np.count_nonzero(params.matrix[:, j]) == 1:
            squared = j
            names[j] = 'qdamp_squared'
            jac[:, j] = -.5 * r[nodes]**2 * calc
            for array in (x, low, high):
                array[j] **= 2
    shift, transform, inverse, df, condition = _student(jac, obs - calc, beta)
    draws, acceptance = _chains(x, low, high, x + shift, transform, inverse, df,
                                 options, progress, squared=squared)
    with (folder/'manual_bayes_design.csv').open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['r', 'obs', 'calc', *('dG_d_' + k for k in names)])
        writer.writerows(np.column_stack([r[nodes], obs, calc, jac]))
    info = dict(approximation='local_linear', free=params.free,
                sampler='bounded_slice_gibbs', design_coordinates=names,
                units=[cfg['params'][k]['unit'] for k in params.free],
                expansion=params.x.tolist(), lower=params.lo.tolist(), upper=params.hi.tolist(),
                bounds=record['bounds'], loss=cfg['loss'], prior='uniform_box',
                variance_prior=dict(distribution='inverse_gamma', shape=1., scale=beta),
                df=df, condition=condition, rank=dim, nodes=len(nodes),
                excluded=int((~train).sum()), nyquist_A=np.pi/settings['qmax'])
    return draws, acceptance, info
