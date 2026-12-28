import unittest

import numpy as np
import _src  # noqa: F401
from chain_diagnostics import diagnostics, efficiency, sampling_flags


def direct_ess(draws):
    """Time-domain check on short chains, independent of FFT implementation."""
    n = draws.shape[1] // 2
    y = np.vstack([draws[:, :n], draws[:, -n:]])
    w = np.mean([np.var(chain, ddof=1) for chain in y])
    var = w * (n - 1) / n + np.var(y.mean(axis=1), ddof=1)
    c = y - y.mean(axis=1, keepdims=True)
    rho = [1.]
    for lag in range(1, n):
        cov = sum(a[:-lag] @ a[lag:] for a in c) / y.size
        rho.append(1. - (w - cov) / var)
    last, tau = np.inf, -1.
    for lag in range(0, n - 1, 2):
        last = min(last, rho[lag] + rho[lag + 1])
        if last <= 0:
            break
        tau += 2 * last
    return y.size / max(tau, 1. / np.log10(y.size))


class SamplingTests(unittest.TestCase):
    def setUp(self):
        self.draws = np.random.default_rng(290).normal(size=(4, 2001, 2))

    def test_rank_invariance_and_split_drift(self):
        _, loc, fold, score = diagnostics(self.draws)
        self.assertLess(score.max(), 1.01)
        np.testing.assert_array_equal(score, np.maximum(loc, fold))
        np.testing.assert_allclose(loc, diagnostics(np.exp(self.draws))[1])
        self.draws[:, :1000, 1] += 2
        self.assertGreater(diagnostics(self.draws)[1][1], 1.2)

    def test_different_variances_in_chains(self):
        self.draws[0, :, 0] *= 8
        plain, loc, fold, score = diagnostics(self.draws)
        self.assertLess(plain[0], 1.01)
        self.assertGreater(fold[0], 1.10)
        self.assertEqual(score[0], fold[0])

    def test_stuck_and_invalid(self):
        self.assertTrue(np.isinf(diagnostics(np.ones((4, 8, 1)))[-1][0]))
        with self.assertRaises(ValueError):
            diagnostics(np.full((4, 20, 1), np.nan))
        with self.assertRaises(ValueError):
            efficiency(np.full((4, 20, 1), np.nan))
        self.draws[1, :, 1] = 1.
        est = efficiency(self.draws)
        self.assertTrue(np.isnan(est['mcse_mean'][1]))
        flags = sampling_flags(diagnostics(self.draws)[-1], est, [.2, .01, .3, .1])
        self.assertEqual(flags[0], 'acceptance')
        self.assertIn('ess_bulk|ess_tail|mcse_mean|acceptance', flags[1])

    def test_fft_against_direct_lag_sums(self):
        # Odd length leaves a central draw out of the diagnostic split.
        x = np.cumsum(self.draws[:, :303, 0], axis=1)
        est = efficiency(x[:, :, None])
        self.assertAlmostEqual(est['ess_mean'][0], direct_ess(x), places=10)
        for q, key in [(.05, 'ess_q05'), (.95, 'ess_q95')]:
            indicator = (x <= np.quantile(x, q)).astype(float)
            self.assertAlmostEqual(est[key][0], direct_ess(indicator), places=10)
        self.assertEqual(est['ess_tail'][0], min(est['ess_q05'][0], est['ess_q95'][0]))
        self.assertAlmostEqual(est['mcse_mean'][0], x.std(ddof=1) / np.sqrt(direct_ess(x)))

    def test_ess_for_iid_and_autoregressive_samples(self):
        iid = efficiency(self.draws)
        np.testing.assert_allclose(iid['ess_bulk'], 8000, rtol=.1)
        scaled = efficiency(self.draws * 2 + 10)
        for field in ('ess_bulk', 'ess_tail', 'ess_mean'):
            np.testing.assert_allclose(scaled[field], iid[field])
        np.testing.assert_allclose(scaled['mcse_mean'], 2 * iid['mcse_mean'])
        phi = .8
        x = np.random.default_rng(591).normal(size=(4, 16000, 1))
        for i in range(1, x.shape[1]):
            x[:, i] += phi * x[:, i-1]
        est = efficiency(x)
        expected = x.size * (1 - phi) / (1 + phi)
        np.testing.assert_allclose(est['ess_mean'], expected, rtol=.15)
        np.testing.assert_allclose(est['ess_bulk'], expected, rtol=.15)

    def test_parameter_alerts_at_limits(self):
        estimates = dict(ess_bulk=[400, 399], ess_tail=[399, 400], mcse_mean=[.01, .02])
        self.assertEqual(sampling_flags([1.01, 1.009], estimates, [.05]*4),
                         ['rhat|ess_tail', 'ess_bulk'])
