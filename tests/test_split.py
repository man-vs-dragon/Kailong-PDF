import json
"""Regression controls for v3_split. Run in GSAS-II Python."""
import unittest

import numpy as np
import _src  # noqa: F401
from v3_split import _Evidence, _model, _wilson, _simultaneous, analyze


from examples_synthetic import control


class SplitTests(unittest.TestCase):
    def test_simultaneous_bounds(self):
        from scipy.stats import binomtest
        k = [0,1,83,99,100]
        lo,hi = _simultaneous(k,k,100)
        confidence = 1-.05/(2*len(k))
        for i,x in enumerate(k):
            for side,actual,attr in [('greater',lo,'low'),('less',hi,'high')]:
                ci = binomtest(x,100,alternative=side).proportion_ci(confidence)
                self.assertAlmostEqual(actual[i],getattr(ci,attr),places=10)
        for n in (114,115):
            _,hi = _simultaneous([n]*16,[0,0],n)
            self.assertEqual(hi.max() <= .05,n>=115)

    def test_positive_and_negative(self):
        for d in [0.,.22]:
            marks = []
            result = analyze(control(d),150,2026,lambda x,s: marks.append(x))
            self.assertEqual(marks[-1],100)
            self.assertEqual(marks,sorted(marks))
            json.dumps(result,allow_nan=False)
            m = result['metrics']
            self.assertAlmostEqual(sum(m['weights'].values()),1.)
            self.assertEqual(m['effective_points'],14)
            self.assertEqual(m['detected'],bool(d),m)
            if d:
                self.assertAlmostEqual(m['split_gap'],d,places=2)
                self.assertGreater(m['weights']['split'],.99)
                self.assertLessEqual(m['threshold'],d)
            self.assertEqual(m['power'][0],m['false_positive'])
            bounds=m['simultaneous']
            self.assertEqual(bounds['positive_gaps'],m['gaps'][1:])
            if m['detected']:
                self.assertLessEqual(max(bounds['single_fpr_upper'],bounds['smooth_fpr_upper']),.05)
                idx=bounds['positive_gaps'].index(m['threshold'])
                self.assertGreaterEqual(min(bounds['recovery_lower'][idx:]),.80)
            for p in result['pages']:
                self.assertTrue(all(len(c)==len(p['x']) for c in p['curves'].values()))

    def test_marginalization_and_permutation(self):
        rec = control(0.)
        rec.update(has_mg=False,window='lorch')
        r = np.linspace(1.5,3.25,14)
        a,b,c = _model(rec,r)
        self.assertEqual(b.shape,(14,7))
        self.assertGreater(np.linalg.eigvalsh(c).min(),0.)
        e = _Evidence(a,b,.02*c)
        # All three hypotheses should be invariant to shuffling the input observations.
        y = a[:,[0,5000,10600]]
        p,d,_ = e.search(y)
        rng = np.random.default_rng(8)
        prob,gaps = e.blind(y,rng,lambda *_:None)
        np.testing.assert_allclose(prob,p[1],atol=1e-12)
        np.testing.assert_array_equal(gaps,d)
        self.assertTrue(np.isfinite(p).all())

    def test_domain(self):
        record = control(0.)
        for kwargs in [dict(qmax=12),dict(qmin=20),dict(window='unknown'),
                       dict(obs=record['obs']*0),dict(probe='unrecognized')]:
            with self.assertRaises(ValueError):
                analyze(dict(record,**kwargs),20,4,lambda *_:None)
        self.assertGreater(_wilson(0,20)[1],.05)
        self.assertLess(_wilson(0,100)[1],.05)


if __name__ == '__main__':
    unittest.main()
