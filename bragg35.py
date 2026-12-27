"""Powder Bragg profiles for the shared-structure refinement.

The ab/c axis convention follows the direct c vector. Positive phase scales
and a signed Chebyshev background are profiled at every trial. No individual
peak areas are fitted. The TOF model uses d**4 at fixed detector angle with
the angular factor absorbed by the phase scale. The 'd' model assumes that
the input is already corrected to integrated m |F|² on the d axis. Both use
a symmetric common-FWHM pseudo-Voigt approximation on a d-spacing grid.
"""
import math

import numpy as np
from scipy.optimize import nnls

from manual_kernel import metric
from userfit import EL, SP, _ops


_FWHM = np.sqrt(8. * np.log(2.))
_AXES = ('a', 'b', 'c', 'alpha', 'beta', 'gamma')


def _orbits(crystal, limits, direction=(0,0,1)):
    """Enumerate a complete box, merging symmetry mates with equal axial tilt.

    hkl are covectors. An operator x' = M x + t acts via h' = h M.
    The subgroup preserving the chosen axis plus inversion groups reflections
    exactly even when a broadening axis splits an otherwise cubic family.
    """
    if math.prod(2 * n + 1 for n in limits) > 2_000_000:
        raise ValueError('Bragg 反射枚举量过大，请提高 d 下限或使用较小的晶胞。')
    if crystal._explicit:
        ops = [_ops(x) for x in crystal._explicit]
    else:
        ops = SP.AllOps(SP.SpcGroup(crystal.sym)[1])[2]
    axis=np.array(direction,float)
    rot = np.unique(np.rint([M for M, t in ops if min(np.linalg.norm(M@axis-axis),
                    np.linalg.norm(M@axis+axis))<1.e-10]).astype(np.int64), axis=0)
    rot = np.unique(np.concatenate((rot, -rot)), axis=0)
    n = np.array(limits)
    hkl = np.indices(2*n+1).reshape(3, -1).T - n
    # Keep one lexicographically maximal representative. Its orbit size
    # comes from the stabilizer, independent of the enumeration box.
    hkl = hkl[(hkl[:, 0] > 0) | ((hkl[:, 0] == 0) & ((hkl[:, 1] > 0) |
                       ((hkl[:, 1] == 0) & (hkl[:, 2] > 0))))]
    base = 2 * int((n @ np.abs(rot)).max()) + 1
    code = np.array([base*base, base, 1])
    own = hkl @ code
    keep = np.ones(len(hkl), bool)
    same = np.zeros(len(hkl), int)
    for M in rot:
        test = hkl @ (M @ code)
        keep &= test <= own
        same += test == own
    return hkl[keep], len(rot) // same[keep]


def _smooth(z):
    u = np.clip(z, 0., 1.)
    return u*u*(3.-2.*u)


def _width(d, u, micro):
    """Return a d FWHM (Å). Instrument resolution and RMS strain are sigmas."""
    a, c = micro.get('size_ab', 0.), micro.get('size_c', 0.)
    e, f = micro.get('strain_ab', 0.), micro.get('strain_c', 0.)
    res = micro.get('bragg_res', .00235)
    if not np.isfinite([a, c, e, f, res]).all() or min(a, c, e, f, res) < 0:
        raise ValueError('Bragg 相干畴尺寸、微应变与仪器展宽须为非负有限数。')
    inv_ab = 1./a if a else 0.
    inv_c = 1./c if c else 0.
    # Scherrer in reciprocal spacing, mapped to d to first order.
    size2 = (.9*d)**2 * ((1.-u)*inv_ab**2 + u*inv_c**2)
    var = res**2 + (1.-u)*e**2 + u*f**2
    width = d*np.sqrt(_FWHM**2*var + size2)
    if np.any(width <= 0) or not np.isfinite(width).all():
        raise ValueError('Bragg 峰宽须为正。请检查仪器展宽、尺寸与微应变。')
    return width


def _profile(grid, d, width, area, eta):
    """Sparse d-space profile with a smooth, finite wing for stable derivatives."""
    # Gaussians are negligible after six FWHM. Distant Lorentzian tails
    # taper smoothly from 24 to 32 FWHM. Restore their total integrated area.
    span = (32. if eta else 6.) * width
    left = np.searchsorted(grid, d-span)
    count = np.searchsorted(grid, d+span, side='right') - left
    peak = np.repeat(np.arange(len(d)), count)
    row = np.arange(len(peak)) + (left - np.cumsum(count) + count)[peak]
    u = (grid[row] - d[peak]) / width[peak]
    z = u*u
    profile = (1.-eta)*np.sqrt(4.*np.log(2.)/np.pi)*np.exp((-4.*np.log(2.))*z)
    if eta:
        profile += eta*(2./np.pi)*_smooth((32.-np.abs(u))/8.)/((1.+4.*z)*_LAREA)
    return np.bincount(row, weights=profile*(area/width)[peak], minlength=len(grid))


# Area under 2/(pi*(1+4u²)) with smooth cutoff, integrated over both wings.
_nodes, _weights = np.polynomial.legendre.leggauss(16)
_LAREA = (2./np.pi)*np.arctan(48.) + (16./np.pi)*np.dot(
    _weights, _smooth((1.-_nodes)/2.) / (1.+4.*(28.+4.*_nodes)**2))


class _Phase:
    def __init__(self, pid, crystal, probe, direction=(0,0,1)):
        self.axis = np.asarray(direction,float)
        self.pid, self.crystal, self.probe = pid, crystal, probe
        self.cell = [pid + '.' + k for k in _AXES]
        self.sites = [pid + '.' + k for k in crystal.sites]
        self.fields = self.cell + [k + '.' + field for k in self.sites
                                   for field in ('x', 'y', 'z', 'occ', 'uiso')]
        labels = list(crystal.sites)
        self.owners = np.array([labels.index(k) for k, e, M, t in crystal.expanded])
        self.rot = np.array([M for k, e, M, t in crystal.expanded])
        self.trans = np.array([t for k, e, M, t in crystal.expanded])
        self.ff = [crystal.ffs[s['element']] for s in crystal.sites.values()]
        self.limits = (0, 0, 0)
        self.last = None

    def structure(self, values, dmin, dmax, tof):
        key = tuple(values[k] for k in self.fields)
        if key == self.last:
            return self.cache
        cell = np.array(key[:6], dtype=float)
        G = metric(cell, np.empty((6, 0)))[0]
        limits = tuple(math.ceil(x/(.75*dmin)) for x in cell[:3])
        if any(a > b for a, b in zip(limits, self.limits)):
            self.limits = tuple(max(a, b) for a, b in zip(limits, self.limits))
            self.hkl, self.mult = _orbits(self.crystal, self.limits, self.axis)
        h = self.hkl
        spacing = 1./np.sqrt(np.einsum('ij,ij->i', h @ np.linalg.inv(G), h))
        keep = (spacing > .75*dmin) & (spacing < 1.25*dmax)
        h, d, mult = h[keep], spacing[keep], self.mult[keep]
        u = np.clip(((h @ self.axis)*d)**2/(self.axis@G@self.axis), 0., 1.)
        sites = np.reshape(key[6:], (-1, 5))
        xyz = np.einsum('ijk,ik->ij', self.rot, sites[self.owners, :3]) + self.trans
        s2 = (.5/d)**2
        if self.probe == 'neutron':
            ff = np.asarray(self.ff)[:, None]
        elif self.probe == 'electron':
            ff = np.array([np.exp(-np.outer(s2, f['fb'])) @ f['fa'] for f in self.ff])
        else:
            ff = np.array([EL.ScatFac(f, s2) for f in self.ff])
        amp = ff * sites[:, 3:4] * np.exp(-8.*np.pi**2*sites[:, 4:5]*s2)
        phase = np.exp((2j*np.pi)*(xyz @ h.T))
        f2 = abs(np.sum(amp[self.owners] * phase, axis=0))**2
        # Exclude systematic cancellations at round-off level. Smoothly
        # attenuate only remote out-of-range reflections, never in-range data.
        valid = f2 > 1.e-24
        h, d, mult, f2, u = (arr[valid] for arr in (h, d, mult, f2, u))
        area = mult*f2*(d**4 if tof else 1.)
        area *= _smooth((d/dmin-.75)/.1)*_smooth((1.25-d/dmax)/.1)
        self.cache = h, mult, d, u, f2, area
        self.last = key
        return self.cache


class Bragg:
    """Shared manual structure, channel data, and variable-projection fit.

    Inputs must be in increasing d with intensities per coordinate interval.
    The caller selects the range, supplies positive SDs (or None for equal
    weighting), and sets profile='tof' or 'd'. Only train rows determine
    backgrounds, scales and normalization. The returned arrays cover all rows.
    """
    def __init__(self, params, probe, d, y, sd, options):
        self.d = np.asarray(d, dtype=float)
        self.y = np.asarray(y, dtype=float)
        if (self.d.ndim != 1 or self.y.shape != self.d.shape or len(self.d) < 2 or
                not np.isfinite(self.d).all() or not np.isfinite(self.y).all() or
                self.d[0] <= 0 or np.any(np.diff(self.d) <= 0)):
            raise ValueError('Bragg 数据需要严格递增的正 d 和等长有限强度。')
        errors = np.ones_like(self.d) if sd is None else np.asarray(sd, dtype=float)
        if errors.shape != self.y.shape or (errors <= 0).any() or not np.isfinite(errors).all():
            raise ValueError('Bragg 标准差须为正，且与强度等长。')
        profile = options.get('profile', 'd')
        if profile not in ('tof', 'd'):
            raise ValueError('请选择固定角 TOF 或已校正的 d 空间强度。')
        if probe not in ('neutron', 'xray', 'electron') or (profile=='tof' and probe!='neutron'):
            raise ValueError('请检查探针。固定角 TOF 模型需要中子散射。')
        self.tof = profile == 'tof'
        self.phases = [_Phase(pid, crystal, probe, options.get('axis',(0,0,1))) for pid, crystal in params.crystals.items()]
        degree = options.get('background', 4)
        if type(degree) is not int or not 0 <= degree <= 12:
            raise ValueError('背景多项式阶数应为 0–12 的整数。')
        t = self.train = np.asarray(options.get('train', np.ones(len(d), bool)))
        if t.dtype != bool or t.shape != self.y.shape or t.sum() <= degree+1+len(self.phases):
            raise ValueError('请检查 Bragg 训练掩码及其有效点数。')
        self.w = 1./errors
        self.target = self.w[t]*self.y[t]
        self.norm = np.linalg.norm(self.target)
        if not np.isfinite(self.norm) or self.norm <= 0.:
            raise ValueError('Bragg 训练区信号为零或无效。')
        x = 2.*(self.d-self.d[0])/np.ptp(self.d)-1.
        self.B = np.polynomial.chebyshev.chebvander(x, degree)
        self.Q, self.R = np.linalg.qr(self.B[t]*self.w[t, None])
        if np.linalg.matrix_rank(self.R) < degree+1:
            raise ValueError('Bragg 背景秩不足，请降低阶数或扩大训练区。')
        self.projected = self.target - self.Q @ (self.Q.T @ self.target)

    def evaluate(self, values, micro, details=False):
        eta = micro.get('bragg_eta', .2)
        if not 0. <= eta <= 1.:
            raise ValueError('Bragg 伪 Voigt 洛伦兹比例应在 0–1 之间。')
        cols = []
        tables = []
        grid = self.d
        for phase in self.phases:
            h, m, d, u, f2, area = phase.structure(values, grid[0], grid[-1], self.tof)
            width = _width(d, u, micro)
            cols.append(_profile(grid, d, width, area, eta))
            if details:
                tables.append((h, m, d, f2, area, width))
        design = np.column_stack(cols)
        weighted = design[self.train] * self.w[self.train, None]
        # Project the unconstrained signed background away before NNLS.
        X = weighted - self.Q @ (self.Q.T @ weighted)
        norm = np.linalg.norm(X, axis=0)
        active = norm > np.linalg.norm(weighted, axis=0)*1.e-12
        scales = np.zeros(len(cols))
        if active.any():
            if len(cols) == 1:
                scales[0] = max(0., (X[:, 0] @ self.projected) / norm[0]**2)
            else:
                a, _ = nnls(X[:, active]/norm[active], self.projected)
                scales[active] = a/norm[active]
        coeff = np.linalg.solve(self.R, self.Q.T @ (self.target-weighted @ scales))
        bkg = self.B @ coeff
        calc = bkg + design @ scales
        result = dict(calc=calc, bkg=bkg, residual=(calc-self.y)*self.w/self.norm,
                      scales={p.pid:float(a) for p,a in zip(self.phases, scales)},
                      reflections=[])
        if details:
            result['components'] = {p.pid:col*a for p,col,a in zip(self.phases, cols, scales)}
            result['background_coefficients'] = coeff.tolist()
            for phase, scale, table in zip(self.phases, scales, tables):
                h, m, d, f2, area, width = table
                for j in np.flatnonzero((d >= grid[0]) & (d <= grid[-1])):
                    result['reflections'].append(dict(
                        phase=phase.pid, h=int(h[j,0]), k=int(h[j,1]), l=int(h[j,2]),
                        d=float(d[j]), multiplicity=int(m[j]), f2=float(f2[j]),
                        intensity=float(area[j]*scale), fwhm=float(width[j])))
            result['reflections'].sort(key=lambda item:-item['d'])
        return result
