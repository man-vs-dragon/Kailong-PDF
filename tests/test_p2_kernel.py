"""Regression against the native pair model, independent geometry and derivative checks."""
import unittest
import numpy as np
from scipy.optimize import least_squares
import _src  # noqa: F401
from test_layerlab import P2
import layerlab as L
import p2_kernel as K


class TestP2Kernel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = np.linspace(1.5, 15., 271)
        cls.model, cls.cell = L._powder(P2, 1.5, 25., 15.)

    def build(self,pattern,extended):
        return K.build(self.model,self.cell,self.r[-1],pattern,extended)

    def test_equivalent_profiles(self):
        for win in ('rectangle','cosine','lorch'):
            H = self.model.kernel(self.r, win)
            for pattern, ref in L._profiles(self.model,self.cell,self.r,15.,win):
                for extended in (False,True):
                    kernel = self.build(pattern,extended)
                    for x in kernel.seeds:
                        fq,jac = kernel.evaluate(x)
                        calc = np.exp(-.5*(self.r*x[6])**2)*(H@fq)
                        np.testing.assert_allclose(calc,ref(x[:7]),atol=1e-10,rtol=1e-10)

    def test_oxygen_shell_weight(self):
        # Count all same-plane directed bonds by periodic-cell enumeration,
        # separately from the explicit multiplicity used by the model.
        sites = self.model.expanded
        A,_ = L.userfit.LAT.cell2AB(self.model.cell)
        T = np.indices((5,5,3)).reshape(3,-1).T-[2,2,1]
        a = self.cell['a']
        pairs = []
        for x,e,occ in sites:
            for y,f,oc2 in sites:
                if e!=f or e!='O':continue
                vec = (T+x-y)@A.T
                d = np.linalg.norm(vec,axis=1)
                mask = (abs(vec[:,2])<1.e-7)&(abs(d-a)<1.e-7)
                pairs.extend(occ*oc2*d[mask])
        self.assertEqual(len(pairs),24)
        np.testing.assert_allclose(pairs, a)
        norm = sum(o for x,e,o in sites)
        q = self.model.q
        f = self.model.pairs['O','O']
        params = np.array([.14,.1,.25,1.92,2.06,.06,.045,-.03,.19])
        expected = sum(np.sin(q*(d-.03))/(d-.03)*np.exp(-.5*(q*.19)**2) -
                       np.sin(q*d)/d*np.exp(-.5*(q*.14)**2) for d in pairs)*f/norm
        for pattern in L.PATTERNS:
            amended,_ = self.build(pattern,True).evaluate(params)
            standard,_ = self.build(pattern,False).evaluate(params[:7])
            np.testing.assert_allclose(amended-standard,expected,atol=1.e-11,rtol=1.e-9)

    def test_jacobian(self):
        rng = np.random.default_rng(31)
        for pat in L.PATTERNS:
            for extended in (True,False):
                kernel = self.build(pat,extended)
                x = kernel.lo+(kernel.hi-kernel.lo)*rng.uniform(.1,.9,len(kernel.names))
                fq,jac = kernel.evaluate(x)
                self.assertEqual(jac.shape,(len(fq),len(x)))
                np.testing.assert_array_equal(jac[:,kernel.names.index('damp')],0.)
                for i,h in enumerate(np.eye(len(x))*1.e-6):
                    num = (kernel.evaluate(x+h)[0]-kernel.evaluate(x-h)[0])/(2.e-6)
                    self.assertLess(np.linalg.norm(num-jac[:,i])/max(1.,np.linalg.norm(num)),
                                    2.e-8,kernel.names[i])

    def test_noiseless_fit_and_scale(self):
        kernel = self.build('sqrt3',True)
        truth = np.array([.154,.091,.275,1.926,2.057,.061,.034,-.031,.173])
        H = self.model.kernel(self.r, 'cosine')
        def curve(x):
            return np.exp(-.5*(x[6]*self.r)**2)*(H@kernel.evaluate(x)[0])
        obs = .147*curve(truth)
        def residual(x):
            f = curve(x)
            return f*(f@obs)/(f@f)-obs
        fit = least_squares(residual,kernel.seeds[0],bounds=(kernel.lo,kernel.hi),gtol=1.e-12)
        self.assertTrue(fit.success)
        np.testing.assert_allclose(fit.x,truth,atol=1.e-8)
        f = curve(fit.x)
        self.assertAlmostEqual(f@obs/(f@f),.147,places=8)


if __name__=='__main__':unittest.main()
