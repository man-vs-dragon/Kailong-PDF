import unittest
import numpy as np
import _src  # noqa: F401
import atg_p2 as A
import p2_kernel as K
import p2_registry as M
import layerlab as L
from test_layerlab import P2

class RegistryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        model,cell=L._powder(P2,1.57,25,15)
        cls.r=np.linspace(1.50,15.,336)
        cls.H=model.kernel(cls.r,'cosine')
        cls.k=K.build(model,cell,15,'sqrt3',True)
        cls.net=M.Registry(cls.k,M.correction(model,cell,15))
    def test_jacobian_and_nesting(self):
        k=self.net
        x=k.seeds[0].copy()
        x[-1]=0.
        np.testing.assert_allclose(k.evaluate(x)[0],self.k.evaluate(x[:-1])[0])
        x[-1]=.12
        f,J=k.evaluate(x)
        for i,e in enumerate(np.eye(len(x))):
            diff=(k.evaluate(x+1.e-6*e)[0]-k.evaluate(x-1.e-6*e)[0])/2.e-6
            np.testing.assert_allclose(diff,J[:,i],rtol=1.e-5,atol=1.e-6)
    def test_recovery_and_holdout(self):
        k=self.net;x=k.seeds[0].copy()
        x[7:]=[-.022,.16,.07]
        y=.2*(self.H@k.evaluate(x)[0])*np.exp(-.5*(self.r*x[6])**2)
        train,test=L._masks(self.r,y)['omit5']
        a,calc,_=A.fit(k,self.H,self.r,y,train,test,.8,8)
        self.assertLess(a['rw'],1.e-4)
        self.assertAlmostEqual(a['parameters']['registry_mix'],.07,places=5)
        y[test]+=3.
        b,other,_=A.fit(k,self.H,self.r,y,train,test,.8,8)
        self.assertEqual(a['parameters'],b['parameters'])
        np.testing.assert_array_equal(calc,other)
        self.assertGreater(b['rw'],20)
if __name__=='__main__':unittest.main()
