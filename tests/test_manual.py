"""Numerical and public workflow controls independent of any research data."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import _src  # noqa: F401
import manual as M
from manual_kernel import Model
import project as P
import userfit as U


def quiet(*_):
    pass


class ManualFits(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_periodic_forward_and_analytic_jacobian(self):
        g = P.p2_example()
        cfg = M.make(g)
        for key in ('p1.O1.z', 'p1.O1.uiso', 'p1.Mn1.occ'):
            cfg['params'][key]['free'] = True
        p = M.Parameters(cfg, g['probe'])
        s = g['settings']
        r = np.arange(1.5, 15.001, .02)
        model = Model(p, r, s, g['probe'])
        template = self.root/'p2.cif'
        template.write_text(g['cif'], encoding='utf8')
        base = U.Powder(template, s['qmin'], s['qmax'], s['rmax'], g['probe'])
        expected = base.profile(r, base.kernel(r, s['window']), [1., .08, .025])
        np.testing.assert_allclose(model.curves(p.x)[0], expected, atol=1.e-10)
        self.assertTrue({'p1.a', 'p1.c', 'p1.O1.z', 'p1.Mn1.occ'} <= set(p.free))
        J = model.jacobian(p.x)
        for i, key in enumerate(p.free):
            dx = np.zeros_like(p.x)
            dx[i] = 1.e-7
            numeric = (model.curves(p.x+dx)-model.curves(p.x-dx))[0]/2.e-7
            self.assertLess(np.linalg.norm(numeric-J[:, i])/np.linalg.norm(numeric), 1.e-5, key)

    def test_two_phase_recovery_and_artifacts(self):
        g = P.mix_example()
        step = P.calculate(P.request(g, False), self.root, quiet)
        P.append(g, step)
        tr = step['data']['series'][0]
        details = tr['manual']
        self.assertTrue(details['converged'])
        self.assertTrue(details['atg']['full_final'])
        self.assertLess(tr['rw'], .7)
        for k, v in {'p1.a':3.55212, 'p2.a':2.875, 'p1.scale':.72, 'p2.scale':.38}.items():
            self.assertAlmostEqual(details['values'][k], v, delta=.001)
        t = np.loadtxt(self.root/'manual_profile.csv', delimiter=',', skiprows=1)
        np.testing.assert_allclose(t[:, 2], t[:, 5]+t[:, 6], atol=1.e-12)
        np.testing.assert_allclose(t[:, 3], t[:, 1]-t[:, 2], atol=1.e-12)
        with (self.root/'manual_parameters.csv').open(encoding='utf-8-sig') as fp:
            self.assertEqual({row['key'] for row in csv.DictReader(fp)}, set(details['values']))
        self.assertIn('Fe', P.get_artifact(step, 'refined_p2.cif'))
        next_cfg = M.adopt(g['settings']['manual'], tr)
        self.assertEqual(next_cfg, P.read_json(self.root/'manual_config.json'))
        self.assertFalse(P.modified(g))

    def test_holdout_excluded_from_objective_and_zero_start(self):
        g = P.example()
        cfg = g['settings']['manual'] = M.make(g)
        cfg['exclude'] = [[4., 6.]]
        cfg['params']['qdamp']['value'] = 0.
        cfg['capacity'] = 100.
        def fit(name):
            return P.calculate(P.request(g, False), self.root/name, quiet)['data']['series'][0]
        first = fit('initial')
        self.assertTrue(first['manual']['converged'])
        self.assertGreater(first['values']['qdamp'], .001)
        tab = np.loadtxt(self.root/'initial'/'input.gr')
        tab[(tab[:, 0] >= 4.) & (tab[:, 0] <= 6.), 1] += 10.
        g['gr'] = ''.join(f'{r:.16g} {y:.16g}\n' for r, y in tab[:, :2])
        perturbed = fit('altered')
        self.assertGreater(perturbed['manual']['rw_holdout'], first['manual']['rw_holdout']+1.)
        for key in first['values']:
            self.assertAlmostEqual(first['values'][key], perturbed['values'][key], places=7)
