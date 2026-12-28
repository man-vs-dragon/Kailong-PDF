"""Self-contained P2 layer-model checks. Run with GSAS-II Python."""
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import _src  # noqa: F401
import layerlab as layer


CELL = """data_test
_symmetry_space_group_name_H-M '{group}'
_cell_length_a 2.92
_cell_length_b 2.92
_cell_length_c 11.34
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 120
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
"""
P2 = CELL.format(group='P 63/m m c') + """Mn1 Mn 0 0 0 .75
Mg1 Mg 0 0 0 .25
O1 O 1/3 2/3 .093 1
Na1 Na 0 0 .25 .30
Na2 Na 1/3 2/3 .75 .37
"""
P1 = CELL.format(group='P 1') + """Na1 Na 0 0 .25 .30
Na2 Na 0 0 .75 .30
Na3 Na 1/3 2/3 .75 .37
Na4 Na 2/3 1/3 .25 .37
Mg5 Mg 0 0 0 .25
Mn5 Mn 0 0 0 .75
Mg6 Mg 0 0 .5 .25
Mn6 Mn 0 0 .5 .75
O7 O 1/3 2/3 .093 1
O8 O 2/3 1/3 .593 1
O9 O 2/3 1/3 .907 1
O10 O 1/3 2/3 .407 1
"""


class LayerLab(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = np.linspace(1.25, 15.25, 281)
        cls.model, cls.cell = layer._powder(P2, 1., 21., cls.r[-1])

    def test_precomputed_gr_one_window(self):
        import project as P, lab
        g=P.example()
        with self.assertRaises(ValueError):lab.request(g,lab.options('layer'))
        g.update(cif=P2,relative=True,probe='neutron')
        g['settings']=dict(P.single_settings(1.,21.,1.25,15.25),window='lorch')
        g['gr']='\n'.join(f'{x} {np.sin(x)}' for x in self.r)
        req=lab.request(g,lab.options('layer'))
        with TemporaryDirectory() as tmp:
            result=lab.compute(req,Path(tmp),lambda *a:None)
            self.assertEqual(result['windows'],['lorch'])
            self.assertEqual(len(result['layer_rows']),9)
            self.assertEqual(result['meta']['scope'],'相对 G*')
            np.testing.assert_allclose(result['curves']['Observed'],np.sin(self.r))
            self.assertEqual(len(result['pages']),5)
            self.assertFalse((Path(tmp)/'rectangle_layer_parameters.csv').exists())
        g['settings']['rmax']=13
        with self.assertRaises(ValueError):lab.request(g,lab.options('layer'))

    def test_shell_statistics_from_sublattice_enumeration(self):
        shells, d, count, taper = layer._shells(self.cell['a'], 15.)
        np.testing.assert_array_equal(shells[:3], [1, 3, 4])
        np.testing.assert_array_equal(count[:3], [6] * 3)
        np.testing.assert_allclose(d[:3], [2.92, 2.92 * np.sqrt(3), 5.84])
        self.assertTrue(taper[0] == 1 and 0 < taper[-1] < 1)
        i, j = np.indices((6, 6))
        for pattern, prob in [('sqrt3', .75 * ((i + j) % 3 == 0)),
                              ('2x2', 1. * ((i % 2 == 0) & (j % 2 == 0)))]:
            self.assertEqual(prob.mean(), .25)
            for u in range(-3, 4):
                for v in range(-3, 4):
                    if u or v:
                        covariance = np.mean(prob * np.roll(prob, (u, v), (0, 1))) - prob.mean()**2
                        self.assertEqual(covariance, layer._covariance(u*u + v*v - u*v, pattern))

    def test_random_reduces_to_native_model_minus_excluded_na_pairs(self):
        # Common widths and unsplit average T–O restore the parent pair sum.
        r, model, cell = self.r, self.model, self.cell
        d = np.sqrt(2.92**2 / 3 + (11.34 * .093)**2)
        x = [.12, .12, .12, d, d, .12, .04]
        q, nn = model.q, 2.92 / np.sqrt(3)
        na = 12 / 7.34 * .30 * .37 * model.pairs['Na', 'Na'] * np.sin(q * nn) / nn
        fq = model.fq((1., .12, .04)) - na * np.exp(-.5 * (.12 * q)**2)
        for window, weight in [('rectangle', np.ones_like(q)), ('cosine', np.cos(np.pi * q / 42)),
                               ('lorch', np.sinc(q / 21))]:
            profiles = dict(layer._profiles(model, cell, r, r[-1], window))
            expected = np.exp(-.5 * (.04 * r)**2) * (model.kernel(r) @ (weight * fq))
            np.testing.assert_allclose(profiles['random'](x), expected, atol=1e-10)

    def test_expanded_p1_and_p2_are_equivalent(self):
        other, cell = layer._powder('\ufeff' + P1, 1., 21., self.r[-1])
        self.assertEqual(cell, self.cell)
        self.assertEqual(cell, dict(a=2.92, c=11.34, z=.093, na_2b=.3, na_2d=.37))
        expected = dict(layer._profiles(self.model, self.cell, self.r, self.r[-1], 'cosine'))
        for pattern, profile in layer._profiles(other, cell, self.r, self.r[-1], 'cosine'):
            np.testing.assert_allclose(profile(layer.SEEDS[0]), expected[pattern](layer.SEEDS[0]),
                                       atol=1e-10)

    def test_reject_wrong_stoichiometry_or_site_symmetry(self):
        bad = [
            ('无法建立', 'bad CIF'),
            ('Na0.67', P2.replace('Mg 0 0 0 .25', 'Mg 0 0 0 .20')),
            ('P2 单胞', P1.replace('length_b 2.92', 'length_b 3.1')),
            ('2a', P1.replace('Mg 0 0 0', 'Mg .1 0 0')),
            ('2b', P1.replace('Na 0 0 .25', 'Na .1 0 .25')),
            ('2d', P1.replace('Na 2/3 1/3 .25', 'Na 2/3 1/3 .30')),
            ('2d', P1.replace('.25 .30', '.25 .29').replace('.25 .37', '.25 .38')),
            ('4f', P1.replace('.593 1', '.614 1')),
        ]
        for message, cif in bad:
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                layer._powder(cif, 1., 21., 15.)

    def test_reject_invalid_ranges_and_empty_scores(self):
        r, y = self.r, np.sin(self.r)
        blank = np.where((r >= 4.5) & (r < 5.4), 0., y)
        for x, obs, hi, window, reason in [
                (r[10:], y[10:], 21, 'cosine', '覆盖'), (r[:-10], y[:-10], 21, 'cosine', '覆盖'),
                (r, y, 0, 'cosine', 'Qmin'), (r, blank, 21, 'cosine', '全为零'),
                (r[::-1], y, 21, 'cosine', '递增'), (r, y, 21, 'unknown', '窗')]:
            with self.subTest(reason=reason), TemporaryDirectory() as tmp:
                with self.assertRaisesRegex(ValueError, reason):
                    layer.run(x, obs, P2, 1., hi, window, tmp)
                self.assertFalse(list(Path(tmp).iterdir()))

    def test_masks_cover_decimal_endpoints(self):
        r = np.arange(1.5, 15.01, .02)
        masks = layer._masks(r, np.sin(r))
        for subset, (n, m) in dict(full=(676, 676), omit5=(620, 40), predict_far=(325, 326)).items():
            train, test = masks[subset]
            self.assertEqual((train.sum(), test.sum()), (n, m))
            if subset != 'full':
                self.assertFalse(np.any(train & test))

    def test_signed_recovery_files_and_holdout_isolation(self):
        r = self.r
        profiles = dict(layer._profiles(self.model, self.cell, r, r[-1], 'lorch'))
        truth = [.161, .133, .23, 1.91, 2.06, .078, .044]
        y = .2 * profiles['sqrt3'](truth)
        masks = layer._masks(r, y)
        messages = []
        with TemporaryDirectory() as tmp:
            folder = Path(tmp) / '面内配对'
            result = layer.run(r, y, P1, 1., 21., 'lorch', folder, lambda p, m: messages.append(p))
            json.dumps(result, allow_nan=False)
            self.assertEqual(len(result['rows']), 9)
            self.assertEqual(len(result['curves']), 9)
            self.assertEqual(messages, sorted(messages))
            self.assertEqual(messages[-1], 100)
            table = np.genfromtxt(folder / 'layer_curves.csv', names=True, delimiter=',')
            np.testing.assert_allclose(table['r'], r)
            np.testing.assert_allclose(table['obs'], y)
            with (folder / 'layer_parameters.csv').open(encoding='utf-8') as fp:
                rows = list(csv.DictReader(fp))
            self.assertEqual(len(rows), 9)
            for row, line in zip(result['rows'], rows):
                pattern, subset = row['pattern'], row['subset']
                key = pattern + '_' + subset
                self.assertEqual(line['pattern'], pattern)
                self.assertEqual(line['subset'], subset)
                self.assertEqual(float(line['Rw_eval']), row['Rw_eval'])
                pred = np.array(result['curves'][key])
                np.testing.assert_allclose(pred, table[key])
                if subset == 'full':
                    np.testing.assert_allclose(table[pattern + '_diff'], y - pred)
                train, test = masks[subset]
                for mask, score in ((train, 'Rw_train'), (test, 'Rw_eval')):
                    rw = 100 * np.linalg.norm(y[mask] - pred[mask]) / np.linalg.norm(y[mask])
                    self.assertAlmostEqual(row[score], rw, places=10)
                if pattern == 'sqrt3':
                    self.assertTrue(row['converged'])
                    self.assertLess(row['Rw_eval'], 1e-5)
                    np.testing.assert_allclose([row[k] for k in layer.LABELS], truth, atol=1e-6)
                else:
                    self.assertGreater(row['Rw_eval'], 1.)
            for subset in ('omit5', 'predict_far'):
                train, test = masks[subset]
                noisy = y.copy()
                noisy[~train] += 10.
                _, pred = layer._fit(profiles['sqrt3'], noisy, train)
                np.testing.assert_allclose(pred, y, atol=1e-8)


if __name__ == '__main__':
    unittest.main()
