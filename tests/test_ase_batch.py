"""Exercise the isolated ASE process and independently reload both CIF encodings."""
import subprocess
import unittest
from unittest.mock import patch

import numpy as np

import _src  # noqa: F401
import ase_bridge as bridge
import layerlab
import project
from test_layerlab import P1, P2


@unittest.skipUnless(bridge.detect(), "Optional ASE runtime not configured")
class P2Batch(unittest.TestCase):
    change = dict(a=2.925, c=11.32, z=.092)

    def test_round_trip(self):
        entries = [dict(a=2.92, c=11.34, z=.093), self.change]
        with patch.object(bridge.subprocess, 'run', wraps=subprocess.run) as run:
            models = bridge.p2_batch(P2, entries)
            self.assertEqual(run.call_count, 1)
        self.assertEqual(len(models), 2)
        for data, point in zip(models, entries):
            self.assertEqual(data['counts'], dict(Na=1.34, Mn=1.5, Mg=.5, O=4.))
            self.assertEqual(data['formula'], 'Na0.67Mg0.25Mn0.75O2')
            self.assertEqual(data['sites'], 10)
            self.assertEqual(data['spec']['na'], .30)
            profiles = []
            for key in ('compact', 'cif'):
                model, cell = layerlab._powder(data[key], 1.57, 25., 7.)
                self.assertEqual(len(model.expanded), 12)
                for name in ('a', 'c', 'z'):
                    self.assertAlmostEqual(cell[name], point[name], places=11)
                self.assertAlmostEqual(cell['na_2b'], .30)
                self.assertAlmostEqual(cell['na_2d'], .37)
                profiles.append(model.fq([1., .115, .04]))
            np.testing.assert_allclose(*profiles, rtol=1.e-9, atol=1.e-9)
        from_p1 = bridge.p2_batch(P1, [self.change])[0]
        self.assertEqual(from_p1['compact'], models[1]['compact'])
        self.assertEqual(from_p1['cif'], models[1]['cif'])
        g = project.example()
        group = project.ase_group(g, from_p1)
        self.assertEqual(group['cif'], from_p1['cif'])
        self.assertEqual(group['ase_spec'], from_p1['spec'])
        self.assertEqual(g['cif_name'], 'synthetic_Ni.cif')

    def test_invalid_basis(self):
        for src in (P2.replace('0 0 0 .25', '0 0 0 .24'),
                    P2.replace('length_b 2.92', 'length_b 2.81'),
                    P1.replace('1/3 2/3 .407', '1/3 2/3 .408'),
                    P1.replace('0 0 .75 .30', '0 0 .75 .31').replace('2/3 1/3 .25 .37', '2/3 1/3 .25 .36')):
            self.assertNotIn(src, (P2, P1))
            with self.assertRaisesRegex(ValueError, 'P2'):
                bridge.p2_batch(src, [self.change])

    def test_batch_limits(self):
        for changes in ([], [self.change]*129, [dict(a=2.9)], [dict(self.change, mg=.24)]):
            with self.assertRaises(ValueError):
                bridge.p2_batch(P2, changes)
        with self.assertRaisesRegex(ValueError, '第 2 个'):
            bridge.p2_batch(P2, [self.change, dict(self.change, z=.25)])
        self.assertEqual(len(bridge.p2_batch(P2, [self.change]*128)), 128)


if __name__ == '__main__':
    unittest.main()
