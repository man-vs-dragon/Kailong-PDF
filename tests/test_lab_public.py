"""Public single-spectrum analyses using synthetic signals only."""
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import _src  # noqa: F401
import lab
import project as P
from chain_diagnostics import efficiency


def quiet(*_):
    pass


class PublicAnalyses(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.group = P.example()

    def compute(self, method, **params):
        job = lab.request(self.group, lab.options(method, **params))
        result = lab.compute(job, self.folder / method, quiet)
        for panel in [result] + result.get('pages', []):
            for trace in panel['curves'].values():
                self.assertEqual(len(trace), len(panel['x']))
                self.assertTrue(np.isfinite(trace).all())
        return result

    def test_spectral_tools(self):
        self.assertEqual(len(self.compute('wave')['map']['z']), 32)
        curves = self.compute('hermite', sigma=0)['curves']
        np.testing.assert_allclose(curves['Reconvolved'], curves['Deblurred model'], atol=1e-10)
        with self.assertRaises(ValueError):
            lab.request(self.group, lab.options('bayes'))
        P.append(self.group, P.calculate(P.request(self.group, False), self.folder/'fit', quiet))
        gp = self.compute('gp')['curves']
        self.assertTrue(np.all(np.array(gp['Lower 95%']) <= gp['Upper 95%']))
        posterior = self.compute('bayes', iterations=100)
        self.assertEqual(len(posterior['curves']), 4)
        hist = posterior['pages'][0]
        self.assertEqual(sum(hist['curves']['Draws']), 400)
        self.assertEqual(len(hist['posterior_interval']), 3)
        self.assertTrue((self.folder/'bayes'/'chain_acceptance.csv').is_file())
        summary = posterior['sampling_diagnostics']
        self.assertFalse(summary['passed'])
        self.assertEqual(summary['retained'], 400)
        self.assertIn('MCSE', posterior['summary'])
        draws = np.loadtxt(self.folder/'bayes'/'draws.csv', delimiter=',', skiprows=1,
                           encoding='utf-8-sig')[:, 2:].reshape(4, 100, -1)
        estimates = efficiency(draws)
        with (self.folder/'bayes'/'posterior.csv').open(encoding='utf-8-sig') as handle:
            rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), draws.shape[-1])
            for j, row in enumerate(rows):
                for field, expected in estimates.items():
                    self.assertAlmostEqual(float(row[field]), expected[j])
                self.assertEqual(row['diagnostic_status'], summary['flags'][row['parameter']])
                self.assertEqual(float(row['max_rank_folded_Rhat']), max(
                    float(row['rank_normalized_Rhat']),float(row['folded_Rhat'])))
                self.assertLessEqual(float(row['p025']), float(row['median']))
                self.assertLessEqual(float(row['median']), float(row['p975']))
        for method in ('fisher', 'rmc', 'diffusion'):
            with self.subTest(method=method):
                self.compute(method, iterations=3)
                self.assertTrue((self.folder/method/'candidate_1.cif').is_file())

    def test_signed_first_shell(self):
        r = np.linspace(1.35, 2.70, 136)
        y = -np.exp(-0.5*((r-1.97)/0.08)**2)
        self.group['gr'] = ''.join(f'{x} {v}\n' for x,v in zip(r,y))
        self.compute('shell', iterations=20)
        decision = json.loads((self.folder/'shell'/'shell_decision.json').read_text(encoding='utf-8'))
        self.assertEqual(decision['decisions'][0]['conditions'], 3)
        with (self.folder/'shell'/'shell_models.csv').open(encoding='utf-8-sig') as handle:
            self.assertLess(float(next(csv.DictReader(handle))['single_amp']), 0)


if __name__ == '__main__':
    unittest.main()
