"""Reference controls for the explicit periodic-box solver in the GSAS-II App."""
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations, product
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import _src  # noqa: F401
import box40 as B
import box40_cli as CLI
import project as P


class BoxTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g, cls.reference = B.example_pair()

    def test_synthetic_and_coordinate_roundtrip(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = B.make(self.g)
            result = B.run(self.g, cfg, root/'合成')
            s = result['summary']
            self.assertEqual(s['n_atoms'], 216)
            self.assertGreater(s['initial_rw'], 30)
            self.assertLess(s['pdf_rw'], 6)
            self.assertGreater(s['accepted'], 0)
            self.assertLess(s['rebuild_error'], 1.e-10)
            self.assertGreaterEqual(s['pairs'][0][-1], 2.)
            self.assertLessEqual(s['max_move'], cfg['limit'])
            r, obs, pre, calc, residual, fit = np.array(result['pdf']).T
            np.testing.assert_allclose(residual, obs-calc)
            self.assertAlmostEqual(s['pdf_rw'], 100*np.linalg.norm(residual)/np.linalg.norm(obs))
            self.assertTrue(np.all(np.diff(np.array(result['trace'])[:, 2]) <= 0))
            step = dict(data=result, settings=cfg, files=P.pack(root/'合成'), when=P.stamp())
            P.unpack(step, root/'解包')
            a, labels, frac = B._xyz(P.get_artifact(step, 'refined.xyz'), [])
            basis, symbols, coords = B._input(dict(self.g, cif=P.get_artifact(step, 'refined_P1.cif')), cfg)
            np.testing.assert_allclose(a, basis, atol=1.e-9)
            np.testing.assert_allclose(frac, coords, atol=1.e-9)
            self.assertEqual(labels, symbols)
            ref = B.run(dict(self.g, cif=self.reference), dict(cfg, steps=0), root/'参考')
            self.assertLess(ref['summary']['pdf_rw'], 1)
            self.assertEqual(ref['summary']['max_move'], 0)

    def test_periodic_pairs_against_direct_signed_sum(self):
        # Compare all three probe kernels directly against distance enumeration.
        basis = np.array([[26., 0., 0.], [5., 24., 0.], [-4., 5., 27.]])
        xyz = np.array([[.96,.4,.48],[.05,.42,.49],[.2,.5,.47],[.24,.58,.54],[.25,.62,.6]])
        elements = np.array(['Mn','O','Mn','Si','O'])
        cfg = dict(B.make(self.g), pair_min={}, frozen=['Si'], dmin=.5)
        shifts = np.array(list(product((-1, 0, 1), repeat=3)))
        for probe in P.PROBES:
            box = B._Box(basis, elements, xyz, probe, cfg)
            model, _ = box.rebuild()
            k = box.kernel
            ff = B._factors(box.names, probe, k.q)[box.types]
            if probe == 'neutron':
                self.assertLess(ff[0, 0]*ff[1, 0], 0.)
            direct = k.baseline.copy()
            for i, j in combinations(range(len(xyz)), 2):
                d = np.min(np.linalg.norm((xyz[i]-xyz[j]+shifts) @ basis, axis=1))
                w = ff[i]*ff[j]/np.mean(ff, axis=0)**2
                fade = np.sin(np.pi*.5*np.clip((k.rc-d)/cfg['padding'], 0., 1.))**2
                direct += 2/len(xyz) * fade*np.sin(k.q*d)/d*w
            self.assertLess(np.linalg.norm(model-direct)/np.linalg.norm(direct), 2.e-4)
            change, diff = box.trial(0, np.array([.09, .03, -.07]))
            box.accept(0, change)
            np.testing.assert_allclose(model+diff, box.rebuild()[0], atol=1.e-11)
            self.assertNotIn(3, box.mobile)

    def test_hard_core_across_faces_and_reindexed_neighbours(self):
        cfg = dict(B.make(self.g), pair_min={'Ar-Ar': 2.}, limit=0.)
        xyz = np.array([[.96,.1,.1],[.01,.1,.1],[.5,.5,.5]])
        box = B._Box(np.eye(3)*50, np.array(['Ar']*3), xyz, 'neutron', cfg)
        self.assertIsNotNone(box.tree)
        fq, nearest = box.rebuild()
        self.assertAlmostEqual(nearest[0,0], 2.5)
        self.assertEqual(box.trial(0, np.array([.8,0,0]))[0], 'distance')
        update, change = box.trial(0, np.array([-1.5,0,0]))
        box.accept(0, update)
        np.testing.assert_allclose(fq+change, box.rebuild()[0], atol=1.e-12)

    def test_holdout_cannot_change_trajectory(self):
        cfg = dict(B.make(self.g), steps=200, holdout=[4., 5.])
        data = np.loadtxt(StringIO(self.g['gr']))
        data[(data[:, 0] >= 4.) & (data[:, 0] <= 5.), 1] += 1.e3
        changed = dict(self.g, gr=B.qwindows.text(data))
        with TemporaryDirectory() as tmp:
            first = B.run(self.g, cfg, Path(tmp)/'a')
            other = B.run(changed, cfg, Path(tmp)/'b')
            self.assertEqual(first['trace'], other['trace'])
            self.assertEqual(first['summary']['pdf_train'], other['summary']['pdf_train'])
            self.assertNotEqual(first['summary']['pdf_holdout'], other['summary']['pdf_holdout'])

    def test_auto_repeat_matches_synthetic_fcc(self):
        g = P.example()
        cfg = dict(B.make(g), steps=0, lattice_scale=1.012, sigma=.085, qdamp=.032)
        with TemporaryDirectory() as tmp:
            s = B.run(g, cfg, tmp)['summary']
        self.assertEqual(s['repeat'], [11]*3)
        self.assertEqual(s['n_atoms'], 5324)
        self.assertLess(s['pdf_rw'], 4.)
        self.assertAlmostEqual(s['scale'], 1.25, delta=.005)

    def test_pack_and_plain_xyz(self):
        values = dict(counts={'Si': 18, 'O': 36}, density=2.2, unit='mass', dmin=1., pair_min={'Si-O': 1.42})
        model = B.random_model(**values)
        self.assertEqual(model, B.random_model(**values))
        basis, names, frac = B._xyz(model['text'], [])
        self.assertAlmostEqual((18*28.086+36*15.999)/(.602214076*np.linalg.det(basis)), 2.2, delta=.005)
        df = frac[:, None, :] - frac
        d = np.linalg.norm((df-np.rint(df)) @ basis, axis=-1)
        self.assertGreaterEqual(d[np.ix_(np.array(names)=='Si', np.array(names)=='O')].min(), 1.42)
        with self.assertRaisesRegex(ValueError, '无晶胞'):
            B._xyz('1\nsample\nO 1 0 0', [])
        b, e, f = B._xyz('1\nsample\nO 1 0 0', [10.,11.,12.])
        self.assertAlmostEqual(f[0,0], .1)
        with self.assertRaisesRegex(ValueError, '周期边界'):
            B._xyz('1\npbc="T T F"\nO 1 0 0', [10.,11.,12.])
        with self.assertRaisesRegex(ValueError, '部分占位'):
            B._xyz('1\nProperties=species:S:1:pos:R:3:occ:R:1\nO 1 0 0 0.5', [10.,11.,12.])

    def test_input_guards(self):
        g = P.example()
        g['cif'] = g['cif'].replace('Ni1 Ni 0 0 0 1', 'Ni1 Ni 0 0 0 0.7')
        with self.assertRaisesRegex(ValueError, '占位'):
            B.inspect(g, B.make(g))
        for change in (dict(holdout=[4., 3.]), dict(steps=-1), dict(seed=3.8), dict(temperature=-1),
                       dict(pair_min={'Si-O': 1., 'O-Si': 1.2}), dict(window='unknown'), dict(repeat=[1, 0, 1])):
            with self.assertRaises(ValueError):
                B.validate(self.g, dict(B.make(self.g), **change))
        with TemporaryDirectory() as tmp, self.assertRaisesRegex(ValueError, '下限'):
            B.run(self.g, dict(B.make(self.g), pair_min={'Ar-Ar': 2.6}), tmp)

    def test_cli_resume_and_no_overwrite(self):
        def invoke(*args):
            with redirect_stdout(StringIO()) as out:
                status = CLI.main(list(map(str, args)))
            return status, json.loads(out.getvalue())
        with TemporaryDirectory() as tmp:
            dest = Path(tmp)/'无序'
            status, a = invoke('--demo', '--steps', '100', '--out', dest)
            self.assertEqual(status, 0, a)
            self.assertTrue((dest/'synthetic_Ar_reference.cif').exists())
            status, b = invoke('--project', dest/'project.klproj', '--resume', '1',
                               '--steps', '0', '--out', Path(tmp)/'继续')
            self.assertEqual(status, 0, b)
            self.assertEqual(b['box_runs'], 2)
            self.assertAlmostEqual(b['initial_rw'], a['pdf_rw'], delta=1.e-7)
            self.assertNotEqual(invoke('--demo', '--out', dest)[0], 0)
            status, c = invoke('--gr', dest/'fit/input.gr', '--model', dest/'fit/refined.xyz',
                               '--q', .6, 20, '--r', 1.5, 7, '--probe', 'neutron', '--window', 'lorch',
                               '--steps', '0', '--out', Path(tmp)/'外部')
            self.assertEqual(status, 0, c)
            self.assertAlmostEqual(c['pdf_rw'], a['pdf_rw'], delta=1.e-7)


if __name__ == '__main__':
    unittest.main()
