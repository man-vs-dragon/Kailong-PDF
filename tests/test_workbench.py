from pathlib import Path
import tempfile
import unittest

import numpy as np

import _src  # noqa: F401
import project as P
import qwindows


class ProjectTests(unittest.TestCase):
    def test_ni_and_project_roundtrip(self):
        with tempfile.TemporaryDirectory() as d:
            dest = Path(d)
            doc = P.new('Ni')
            g = P.example()
            doc['groups'].append(g)
            step = P.calculate(P.request(g, False), dest / 'result', lambda *a: None)
            P.append(g, step)
            path = dest / 'sample.klproj'
            P.save(doc, path)
            result = P.current(P.load(path)['groups'][0])
            tr = result['data']['series'][0]
            self.assertAlmostEqual(tr['params']['a (Å)'], 3.55212, delta=0.0003)
            self.assertAlmostEqual(tr['values']['sigma'], .085, delta=.001)
            self.assertLess(tr['rw'], 2.6)
            np.testing.assert_allclose(np.subtract(tr['obs'], tr['calc']), tr['diff'], atol=1e-8)
            self.assertIn('_cell_length_a', P.get_artifact(result, 'refined_P1.cif'))
            import lab
            import v3_atg
            job = lab.request(g, lab.options('atg'))
            rec = lab.compute(job, dest / 'atg', lambda *a: None)
            self.assertTrue(rec['metrics']['fit_audit']['all_finished_full'])
            self.assertEqual(rec['xlabel'], 'Jacobian evaluation')
            job['fit_runs'][0][0]['rank_lower'] += 1
            with self.assertRaises(ValueError):
                v3_atg.fit_audit(job['fit_runs'])

    def test_reciprocal_columns_are_windowed_once(self):
        from curves import reciprocal_columns
        x = np.linspace(.5, 21, 250)
        y = 1 + np.sin(x) / x
        group = P.example()
        group['spectrum'] = qwindows.source(np.c_[x, y], 'sq')
        group['settings']['window'] = 'lorch'
        table = reciprocal_columns(group)
        q = table['Q']
        np.testing.assert_allclose(table['F(Q)'], np.interp(q, x, np.sin(x)), atol=1e-12)
        np.testing.assert_allclose(table['W(Q) F(Q)'], np.sinc(q/20)*table['F(Q)'], atol=1e-12)

    def test_dataset_specific_legacy_projects(self):
        with tempfile.TemporaryDirectory() as d:
            doc = P.new()
            doc['groups'].append({'kind':'joint'})
            path = Path(d)/'sample.klproj'
            P.save(doc, path)
            with self.assertRaisesRegex(ValueError, '双曝光'):
                P.load(path)
