"""End-to-end controls for conditional inference on a manual refinement."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.integrate import quad

import _src  # noqa: F401
import lab
import manual
import manual_bayes as mb
from manual_kernel import Model
import project as P


def quiet(*_):
    pass


class ManualBayes(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.group = P.example()
        self.cfg = manual.make(self.group)
        self.group['settings']['manual'] = self.cfg

    def free(self, *keys):
        for k, v in self.cfg['params'].items():
            v['free'] = k in keys

    def fit(self, name='fit'):
        step = P.calculate(P.request(self.group, False), self.root/name, quiet)
        P.append(self.group, step)
        self.cfg = self.group['settings']['manual']
        return lab.request(self.group, lab.options('bayes', iterations=100))

    def test_multiphase_atg_and_parameter_diagnostics(self):
        self.group = P.mix_example()
        self.fit()
        fit = P.current(self.group)['data']['series'][0]['manual']
        for key in ('info3', 'atg'):
            job = lab.request(self.group, lab.options(key))
            out = lab.compute(job, self.root/key, quiet)
            self.assertTrue(out['curves'])
            if key == 'info3':
                self.assertEqual(out['metrics']['jacobian']['free'], fit['free'])
        with self.assertRaises(ValueError):
            lab.request(self.group, lab.options('joint3'))

    def test_multiphase_linked_uiso_and_holdout(self):
        g = self.group
        manual.add_phase(self.cfg, g['cif'], 'Ni-B', g['probe'])
        self.cfg.update(exclude=[[4., 4.9]], loss='soft_l1')
        self.free('p1.Ni1.uiso', 'p1.scale', 'p2.scale')
        spec = self.cfg['params']
        spec['p2.a']['value'] = 3.60
        spec['p1.Ni1.uiso']['value'] = .0025
        spec['p2.Ni1.uiso'].update(tie=dict(source='p1.Ni1.uiso', factor=1., offset=0.),
                                   min=.002, max=.003)
        r = np.linspace(1.5, 16., 726)
        p = manual.Parameters(self.cfg, g['probe'])
        model = Model(p, r, g['settings'], g['probe'])
        y = model.curves(p.x).sum(axis=0) + np.random.default_rng(552).normal(0., .02, len(r))
        g['gr'] = ''.join(f'{a} {b}\n' for a, b in zip(r, y))
        spec['p1.scale']['value'] = .85
        spec['p2.scale']['value'] = .2
        job = self.fit()
        out = self.root/'bayes'
        report = lab.compute(job, out, quiet)
        info = report['manual_bayes']
        self.assertIn('局部线性近似', report['summary'])
        self.assertIn('稳健损失', report['summary'])
        self.assertEqual(report['sampling_diagnostics']['retained'], 400)
        self.assertEqual(info['rank'], 3)
        self.assertEqual(info['excluded'], 46)
        self.assertEqual(set(info['free']), {'p1.Ni1.uiso', 'p1.scale', 'p2.scale'})
        self.assertEqual(info['expansion'], [job['trace']['manual']['values'][k] for k in info['free']])
        self.assertAlmostEqual(info['expansion'][info['free'].index('p1.scale')], 1., places=2)
        self.assertEqual(self.cfg['params']['p1.scale']['value'], .85)
        with (out/'posterior.csv').open(encoding='utf-8-sig') as stream:
            rows = {row['parameter']: row for row in csv.DictReader(stream)}
        self.assertEqual(set(rows), set(info['free']))
        u = rows['p1.Ni1.uiso']
        self.assertEqual(u['approximation'], 'local_linear')
        self.assertEqual(u['unit'], 'Å²')
        self.assertEqual([float(u['lower']), float(u['upper'])], [.002, .003])
        for key in ('ess_bulk', 'ess_tail', 'mcse_mean'):
            self.assertGreater(float(u[key]), 0.)
        design = np.loadtxt(out/'manual_bayes_design.csv', delimiter=',', skiprows=1)
        self.assertEqual(design.shape, (info['nodes'], 6))
        self.assertLess(info['nodes'], 100)
        self.assertFalse(np.any((design[:, 0] >= 4.) & (design[:, 0] <= 4.9)))
        # Contaminating all held-out observations must not affect the likelihood
        # or the noise prior. Replay with the same seed to check both.
        excluded = ~manual.training_mask(r, self.cfg)
        job['trace']['obs'] = (y + 1.e4 * excluded).tolist()
        lab.compute(job, self.root/'replay', quiet)
        self.assertEqual((out/'draws.csv').read_bytes(), (self.root/'replay/draws.csv').read_bytes())

    def test_refuse_empty_rank_deficient_and_unfinished_fit(self):
        self.free()
        with self.assertRaisesRegex(ValueError, '自由参数'):
            lab.compute(self.fit(), self.root/'empty', quiet)
        self.free('p1.Ni1.occ', 'p1.scale')
        with self.assertRaisesRegex(ValueError, '秩亏'):
            lab.compute(self.fit('degenerate'), self.root/'rejected', quiet)
        self.free('p1.scale')
        job = self.fit('scale')
        job['trace']['manual']['converged'] = False
        with self.assertRaisesRegex(ValueError, '已收敛'):
            lab.compute(job, self.root/'unfinished', quiet)
        with self.assertRaisesRegex(ValueError, '抽稀后雅可比秩亏'):
            mb._student(np.ones((30, 2)), np.ones(30), .1)

    def test_truncated_marginal_against_direct_integration(self):
        # Compute two posterior moments by integrating the untransformed RSS.
        jac = np.linspace(.1, 1., 16)[:, None]
        err = .03 * np.sin(np.arange(16)) + .04 * jac[:, 0]
        beta = .04
        x0 = np.array([.28])
        lo, hi = np.array([.28]), np.array([.33])
        shift, trans, inv, df, _ = mb._student(jac, err, beta)
        draws, _ = mb._chains(x0, lo, hi, x0 + shift, trans, inv, df,
                               dict(seed=409, iterations=4000), quiet)
        self.assertTrue(np.all((draws >= lo) & (draws <= hi)))

        def weight(x):
            diff = err - jac[:, 0] * (x - x0[0])
            return (1. + diff @ diff / (2 * beta)) ** (-1. - len(err) / 2)

        norm = quad(weight, lo[0], hi[0])[0]
        mean = quad(lambda x: x * weight(x), lo[0], hi[0])[0] / norm
        var = quad(lambda x: (x - mean)**2 * weight(x), lo[0], hi[0])[0] / norm
        self.assertAlmostEqual(draws.mean(), mean, delta=.0007)
        self.assertAlmostEqual(draws.std(), np.sqrt(var), delta=.0005)

    def test_squared_damping_keeps_physical_prior_at_a_corner(self):
        # Independent product quadrature over q (not q²) and a correlated
        # linear variable. Both modes would be outside the allowed box.
        jac = np.array([[140., .4], [300., -.2], [-80., .7], [60., .5]])
        obs = jac @ np.array([-.001, .61])
        beta = .12
        shift, transform, inv, df, _ = mb._student(jac, obs, beta)
        lo = np.array([0., 0.])
        hi = np.array([.1**2, .55])
        draws, move = mb._chains(lo, lo, hi, shift, transform, inv, df,
                                 dict(seed=328, iterations=4000), quiet, squared=0)
        self.assertEqual(move, [1.]*4)
        self.assertTrue(np.all((draws >= 0.) & (draws <= [.1, .55])))
        nodes, weights = np.polynomial.legendre.leggauss(72)
        q, y = np.meshgrid((nodes+1)*.05, (nodes+1)*.275)
        rss = sum((a*q*q + b*y - o)**2 for (a,b),o in zip(jac, obs))
        mass = np.outer(weights, weights)*(2*beta + rss)**(-1.-len(obs)/2)
        for k, ref in enumerate((q, y)):
            self.assertAlmostEqual(draws[:,:,k].mean(), np.average(ref, weights=mass),
                                   delta=[.001,.009][k])


if __name__ == '__main__':
    unittest.main()
