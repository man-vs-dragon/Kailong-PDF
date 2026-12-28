"""Numerical checks for the shared-index contraction used by F9 and P2."""
import unittest
import numpy as np
import _src  # noqa: F401
import atg_solver as A
import project as P
import userfit as U

class Core(unittest.TestCase):
    def test_cut(self):
        d=1103
        for ratio in (.5,.8,.97,1.):
            k=A.budget(d,ratio,8)
            self.assertGreaterEqual(A.atg(d,(k/d)**.5,0,8)['rank_lower'],ratio*d)
            self.assertLess(A.atg(d,((k+1)/d)**.5,0,8)['rank_lower'],ratio*d)
        self.assertLess(A.budget(d,.8,2),A.budget(d,.8,16))
        self.assertEqual(A.budget(d,1.,8),0)
    def test_numerical_response(self):
        model=U.Powder(P.ROOT/'example'/'synthetic_Ni.cif',.9,14.,7.5,'neutron')
        r=np.linspace(1.5,7.5,181);H=model.kernel(r,'lorch')
        p=np.array([1.01,.007,.002])
        def f(z):return model.tangent(r,z,np.arange(3))
        target=model.profile(r,H,(1.,.09,.03))*.8
        w=np.linspace(.2,1,len(r))
        for fixed in (None,.5):
            t=A.Tangent(H,target,w,f,np.array([.01,.01,.001]),fixed)
            J=t.jac(p,True)
            h=1.e-7
            B=np.array([(t.value(p+h*d)-t.value(p-h*d))/(2*h) for d in np.eye(3)]).T
            np.testing.assert_allclose(J,B,rtol=1.e-5,atol=1.e-7)
            np.testing.assert_allclose(t.value(p),A.Tangent(H,target,w,f,np.ones(3),fixed,1.).value(p))
        def solve(cap):
            return A.solve(H,target,w,f,p,[.94,.0002,0],[1.06,.09,.03],[.01,.01,.001],capacity=cap)
        trial,check=solve(.8),solve(1.)
        np.testing.assert_allclose(trial.x,check.x,atol=1.e-7)
        np.testing.assert_allclose(trial.x,[1.,.09**2,.03**2],atol=1.e-7)
        self.assertTrue(any(not z['full'] for z in trial.atg_trace))
        self.assertTrue(trial.atg_trace[-1]['polish'])
        for a,b in zip(trial.atg_trace,trial.atg_trace[1:]):
            self.assertGreaterEqual(a['weighted_norm']+1.e-12,b['weighted_norm'])
if __name__=='__main__':unittest.main()
