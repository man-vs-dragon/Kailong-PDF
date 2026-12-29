from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
import _src  # noqa: F401
import bragg_input as B
import project as P


class ImportTest(unittest.TestCase):
    def test_d_q_tof_and_error_alignment(self):
        d=np.linspace(1,4,101)
        with TemporaryDirectory() as root:
            p=Path(root)/'角度 样品.csv'
            for axis,x in [('d',d),('q',2*np.pi/d),('tof',11442.02*d+3.59*d*d+13.09)]:
                np.savetxt(p,np.c_[x,d*d,1+d][::-1],delimiter=',')
                source=B.read(p,axis,[11442.02,3.59,13.09])
                np.testing.assert_allclose(B.arrays(source),[d,d*d,1+d],rtol=2.e-12)
                self.assertEqual(source['profile'],'tof' if axis=='tof' else 'd')
            with self.assertRaises(ValueError):B.read(p,'tof')
            np.savetxt(p,np.c_[d,d*d,d-1])
            with self.assertRaises(ValueError):B.read(p)

    def test_legacy_bank_and_synthetic(self):
        d=np.linspace(1,3,51)
        sample={'spectrum':dict(kind='gppd',info=dict(run=1,bank=2,axis='d'),xy=np.c_[d,d].tolist())}
        source=B.from_group(sample)
        self.assertIsNone(B.arrays(source)[2])
        self.assertEqual(B.limits(source),(1.,3.))
        self.assertIsNone(B.from_group(P.example()))
        g=P.joint_example()
        self.assertEqual(B.from_group(g)['profile'],'d')
        self.assertTrue(np.all(B.arrays(g['bragg'])[2]>0))
        x,y,_=B.arrays(g['bragg'])
        for n in [3,4,8,11,12,16]:
            d0=3.55212/np.sqrt(n)
            region=abs(x-d0)<.012
            self.assertAlmostEqual(x[region][np.argmax(y[region])],d0,delta=.001)
