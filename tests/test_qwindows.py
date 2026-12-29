"""Finite-Q consistency for supplied G(r), reciprocal data and restored history."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import _src  # noqa: F401
import project as P, qwindows as W, userfit, scatterio

class Matched(unittest.TestCase):
    def test_filter(self):
        u=np.array([0.,5.,10.])
        np.testing.assert_allclose(W.weights(u,'lorch',10),[1,2/np.pi,0],atol=1e-12)
        np.testing.assert_allclose(W.weights(u,'cosine',10),[1,1/np.sqrt(2),0],atol=1e-12)
        with self.assertRaises(ValueError):W.weights(u,'other',10)
        for key in W.LABELS:
            self.assertEqual(W.weights([11],key,10)[0],0)
            with self.assertRaises(ValueError):W.weights([np.nan],key,10)

    def test_true_endpoints_and_range_guard(self):
        q=np.linspace(.5,12,231)
        tab=np.c_[q,np.ones(len(q))]
        src=W.source(tab,'fq')
        limits=dict(qmin=.517,qmax=11.968,rmin=0.,rmax=5.)
        gr,bounds=scatterio.fourier(tab,'fq',.517,11.968,0.,5.)
        self.assertEqual(bounds,(.517,11.968))
        for key in W.LABELS:
            xy,actual,spectrum=W.transform(src,dict(limits,window=key))
            self.assertEqual(actual,bounds)
            np.testing.assert_allclose(spectrum[[0,-1],0],bounds)
            np.testing.assert_allclose(spectrum[:,1],1)
            if key=='rectangle':
                np.testing.assert_allclose(xy,gr,atol=1.e-12)
                r=gr[1:,0]
                expected=(2/np.pi)*(np.cos(r*bounds[0])-np.cos(r*bounds[1]))/r
                np.testing.assert_allclose(gr[1:,1],expected,atol=.002)
            else:self.assertAlmostEqual(spectrum[-1,2],0.)
        for lo,hi in ((.49,12.),(.5,12.01),(np.nan,12.),(2.,1.)):
            with self.assertRaises(ValueError):W.reciprocal(src,lo,hi)
            with self.assertRaises(ValueError):scatterio.fourier(tab,'fq',lo,hi,0.,5.)
        with self.assertRaisesRegex(ValueError,'两列'):W.source(np.c_[tab,q],'fq')
        with self.assertRaisesRegex(ValueError,'非负'):W.source(np.c_[-q,q],'sq')

    def test_interpolation_cannot_hide_missing_observations(self):
        q=np.r_[np.arange(1.,3.,.05),np.arange(4.,8.,.05)]
        y=1+.02*np.sin(q)
        settings=dict(qmin=1.1,qmax=7.9,rmin=0.,rmax=10.)
        bank=W.bank_source(dict(axis='d'),2*np.pi/q[::-1],y[::-1],[None]*3)
        for src in (bank,W.source(np.c_[q,y],'sq')):
            with self.assertRaisesRegex(ValueError,'缺口'):W.transform(src,settings)
            # An interpolated lower endpoint inside a gap still needs its neighbours.
            with self.assertRaisesRegex(ValueError,'缺口'):W.transform(src,dict(settings,qmin=3.95))
            self.assertGreater(len(W.transform(src,dict(settings,qmin=4.1))[0]),20)
        few=np.linspace(1.,7.,7)
        with self.assertRaisesRegex(ValueError,'8'):
            W.transform(W.bank_source(dict(axis='d'),2*np.pi/few[::-1],few,[None]*3),
                        dict(settings,qmin=1.1,qmax=6.9,rmax=2.))
    def test_switch(self):
        g=P.example();s=g['settings']
        raw=g['gr'];s['window']='cosine'
        self.assertEqual(W.observation(g),raw)
        model=userfit.Powder(P.ROOT/'example'/'synthetic_Ni.cif',s['qmin'],s['qmax'],s['rmax'])
        g['spectrum']=W.source(np.c_[model.q,model.fq([1.,.096,0])],'fq')
        doc=P.new();doc['groups']=[g]
        with TemporaryDirectory() as td:
            tmp=Path(td);curves=[]
            for key in W.LABELS:
                g['settings']['window']=key
                step=P.calculate(P.request(g,False),tmp/key,lambda *a:None);P.append(g,step)
                tr=step['data']['series'][0];curves.append(tr['obs'])
                self.assertLess(tr['rw'],.002)
                self.assertEqual(tr['ranges']['window'],key)
                self.assertEqual(sum(a['n'] for a in tr['segments']),len(tr['r']))
                self.assertIn('F_windowed',P.get_artifact(step,'window.csv'))
                self.assertIn('SSE_pct',P.get_artifact(step,'residual_segments.csv'))
            self.assertGreater(np.linalg.norm(np.subtract(curves[0],curves[1])),.1)
            P.select(g,1);self.assertEqual(g['settings']['window'],'cosine')
            P.save(doc,tmp/'历史.klproj');h=P.load(tmp/'历史.klproj')['groups'][0]
            self.assertEqual(W.observation(h).splitlines(),P.get_artifact(P.current(h),'input.gr').splitlines())
            h['settings']['qmax']=21
            with self.assertRaises(ValueError):W.observation(h)
    def test_sq(self):
        q=np.linspace(.5,25,700);y=np.sinc(q)
        s=P.single_settings(.65,20.35,1.5,10.)
        a=W.source(np.c_[q,y+1],'sq');b=W.source(np.c_[q,q*y],'fq')
        np.testing.assert_allclose(W.transform(a,s)[0],W.transform(b,s)[0],atol=1.e-10)
    def test_shell_from_reciprocal(self):
        import lab
        from unittest.mock import patch
        g=P.example();g['settings'].update(rmin=4.,window='cosine')
        q=np.linspace(.5,25,700)
        g['spectrum']=W.source(np.c_[q,np.sin(1.95*q)],'fq')
        req=lab.request(g,lab.options('shell',iterations=20))
        with TemporaryDirectory() as temp,patch('shelllab.run',side_effect=RuntimeError('received')) as run:
            with self.assertRaisesRegex(RuntimeError,'received'):lab.compute(req,temp,None)
            self.assertLessEqual(run.call_args.args[0][0],1.35)
            self.assertEqual(run.call_args.kwargs['window'],'cosine')
        self.assertEqual(g['settings']['rmin'],4.)
if __name__=='__main__':unittest.main()
