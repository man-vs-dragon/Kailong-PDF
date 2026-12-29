"""Application-level regression tests for the desktop/headless project boundary."""
import tempfile
from pathlib import Path
import unittest

import numpy as np

import _src  # noqa: F401
from examples_synthetic import make_p2
from kailong_cli import dataset, fit, parse
import project as P


class Headless(unittest.TestCase):
    def test_p2_control_and_project_round_trip(self):
        with tempfile.TemporaryDirectory() as work:
            root=Path(work)
            cif,gr=make_p2(root)
            self.assertEqual(P.p2_example()['cif'],cif.read_text(encoding='utf-8'))
            np.testing.assert_allclose(np.loadtxt(gr),np.loadtxt(P.ROOT/'example'/gr.name),atol=1e-8)
            out=root/'中子 示例'
            opts=parse(['fit','--demo','p2','--analysis','p2core','--out',str(out)])
            summary=fit(opts)
            self.assertEqual(summary['ranges']['window'],'lorch')
            doc=P.load(out/'project.klproj')
            g=doc['groups'][0]
            self.assertEqual(P.current(g)['data']['series'][0]['rw'],summary['rw_percent'])
            rec=g['studies']['0_0_p2core']
            self.assertEqual(rec['data']['metrics'],P.read_json(out/'p2core'/'metrics.json'))
            self.assertIn('local_atg',P.get_artifact(rec,'parameters.csv'))
            rows=rec['data']['metrics']['results']['full']
            row=rows['local_atg']
            self.assertTrue(row['converged'] and row['full_final'])
            self.assertAlmostEqual(row['parameters']['R1'],1.91,places=3)
            self.assertAlmostEqual(row['parameters']['R2'],2.06,places=3)
            self.assertAlmostEqual(row['rw'],rows['local_exact']['rw'],places=5)
            self.assertLess(row['rw'],1.2)
            with self.assertRaises(ValueError):
                fit(opts)

    def test_require_reduction_settings_and_rollback(self):
        with tempfile.TemporaryDirectory() as work:
            out=Path(work)/'new'
            inputs=['fit','--out',str(out),'--gr',str(P.ROOT/'example'/'synthetic_Ni.gr')]
            with self.assertRaisesRegex(ValueError,'--qmax'):
                dataset(parse(inputs))
            opts=parse(inputs+['--cif',str(P.ROOT/'example'/'synthetic_Ni.cif'),'--probe','xray',
                               '--qmin','.75','--qmax','20','--rmin','1.5','--rmax','16',
                               '--window','rectangle','--analysis','p2core'])
            self.assertEqual(dataset(opts)['probe'],'xray')
            gr=opts.gr
            opts.gr=gr.with_suffix('.fq')
            with self.assertRaisesRegex(ValueError,'--gr'):
                dataset(opts)
            opts.gr=gr
            with self.assertRaisesRegex(ValueError,'P2'):
                fit(opts)
            self.assertFalse(list(out.parent.iterdir()))

    def test_previous_project(self):
        with tempfile.TemporaryDirectory() as work:
            path=Path(work)/'old.klproj'
            doc=dict(P.new(),version='3.2',groups=[P.example()])
            P.save(doc,path)
            restored=P.load(path)
            self.assertTrue(restored['_legacy'])
            self.assertEqual(restored['version'],P.VERSION)
            self.assertEqual(restored['groups'],doc['groups'])
