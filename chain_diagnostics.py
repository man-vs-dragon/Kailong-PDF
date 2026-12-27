"""Multi-chain diagnostics. See Vehtari et al., Bayesian Analysis (2021)."""
import numpy as np
from scipy.fft import irfft, next_fast_len, rfft
from scipy.special import ndtri
from scipy.stats import rankdata


def _rhat(split):
    within = split.var(axis=1, ddof=1).mean(axis=0)
    across = split.mean(axis=1).var(axis=0, ddof=1)
    ratio = np.divide(across, within, out=np.full_like(within, np.inf), where=within > 0)
    return np.sqrt(1.0 - 1.0 / split.shape[1] + ratio)


def _normal_scores(split):
    flat = split.reshape(-1, split.shape[-1])
    ranks = rankdata(flat, method='average', axis=0)
    return ndtri((ranks - 0.375) / (len(flat) + 0.25)).reshape(split.shape)


def _split(chains):
    """Input axes: chain, retained draw, parameter. Drop the middle draw if odd."""
    x = np.asarray(chains, dtype=float)
    if (x.ndim != 3 or x.shape[0] < 2 or x.shape[1] < 4 or x.shape[2] < 1
            or not np.isfinite(x).all()):
        raise ValueError('需要至少两条采样链，每条链至少四个有效采样值。')
    half = x.shape[1] // 2
    return x, np.concatenate([x[:, :half], x[:, -half:]], axis=0)


def diagnostics(chains):
    """Classic split R-hat, rank-normalized, folded and their conservative max."""
    x, split = _split(chains)
    location = _rhat(_normal_scores(split))
    deviations = np.abs(split - np.median(x, axis=(0, 1)))
    scale = _rhat(_normal_scores(deviations))
    return _rhat(split), location, scale, np.maximum(location, scale)


def _ess(split):
    """Estimate ESS for one scalar estimand using Geyer's initial monotone pairs."""
    m, n = split.shape
    if not np.any(np.ptp(split, axis=1) > 0):
        return np.nan
    means = split.mean(axis=1)
    centered = split - means[:, None]
    within = np.sum(centered**2) / (m * (n - 1))
    if within <= 0:
        return np.nan
    pooled = (n - 1) * within / n + np.var(means, ddof=1)
    # Zero padding prevents the last draw of a chain from wrapping to the first.
    size = next_fast_len(2 * n - 1)
    spectrum = rfft(centered, n=size, axis=1)
    acov = irfft(np.mean(np.abs(spectrum)**2, axis=0), n=size)[:n] / n
    rho = 1 - (within - acov) / pooled
    rho[0] = 1
    pairs = rho[:n - n % 2].reshape(-1, 2).sum(axis=1)
    stop = np.flatnonzero(pairs <= 0)
    if stop.size:
        pairs = pairs[:stop[0]]
    tau = 2 * np.minimum.accumulate(pairs).sum() - 1
    # The Vehtari et al. ceiling allows antithetic draws but limits instability.
    return (m * n) / max(tau, 1 / np.log10(m * n))


def efficiency(chains):
    """Return per-parameter sampling efficiency and uncertainty in the MC mean."""
    x, split = _split(chains)
    scores = _normal_scores(split)
    tail_bounds = np.quantile(x, [.05, .95], axis=(0, 1))
    avg = x.mean(axis=(0, 1))
    sd = x.std(axis=(0, 1), ddof=1)
    sizes = np.full((4, x.shape[-1]), np.nan)
    for j in range(x.shape[-1]):
        # A completely stuck original chain invalidates posterior precision claims.
        if np.any(np.ptp(x[:, :, j], axis=1) == 0):
            continue
        samples = split[:, :, j]
        sizes[0, j] = _ess(scores[:, :, j])
        for i, bound in enumerate(tail_bounds[:, j], start=1):
            sizes[i, j] = _ess((samples <= bound).astype(float))
        sizes[3, j] = _ess(samples)
    bulk, q05, q95, mean = sizes
    return dict(posterior_mean=avg, posterior_sd=sd, ess_bulk=bulk, ess_q05=q05,
                ess_q95=q95, ess_tail=np.minimum(q05, q95), ess_mean=mean,
                mcse_mean=sd / np.sqrt(mean))


def sampling_flags(rhat, estimates, acceptance):
    """Return independent parameter checks and a shared chain acceptance warning."""
    flags = []
    floor = 100 * len(acceptance)
    for j, score in enumerate(rhat):
        reasons = []
        if not np.isfinite(score) or score >= 1.01:
            reasons.append('rhat')
        for field in ('ess_bulk', 'ess_tail'):
            value = estimates[field][j]
            if not np.isfinite(value) or value < floor:
                reasons.append(field)
        if not np.isfinite(estimates['mcse_mean'][j]):
            reasons.append('mcse_mean')
        if min(acceptance) < .05:
            reasons.append('acceptance')
        flags.append('|'.join(reasons) or 'ok')
    return flags
