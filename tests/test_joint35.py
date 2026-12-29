"""Numerical controls for shared parameters, local shells and directional broadening."""
import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
from copy import deepcopy

import numpy as np
import _src  # noqa: F401
import project as P
import manual_kernel
import micro35
import joint35 as J


def calculate(g,cfg,preview=False):
    with TemporaryDirectory() as temp:
        return J.run(g,cfg,Path(temp),lambda *_:None,preview)


class JointTests(unittest.TestCase):
    def test_ellipsoid_has_spherical_limit_and_axial_cutoff(self):
        d=np.linspace(.1,40,35)
        z=.2*d
        model=micro35.envelope
        np.testing.assert_allclose(model(d,z,0,0,0,.2)[0],np.ones_like(d))
        ref=np.where(d<=25,1-1.5*d/25+.5*(d/25)**3,0)
        np.testing.assert_allclose(model(d,z,25,25,0,.2)[0],ref,atol=1.e-12)
        self.assertEqual(model(d,d,0,20,.04,.2)[0][-1],0.)
        np.testing.assert_allclose(model(d,np.zeros_like(d),0,20,.04,.2)[0],1.)

    def test_zero_microstructure_agrees_with_periodic_kernel(self):
        for g in [P.example(),P.p2_example(),P.mix_example()]:
            f=J.Problem(g,J.make(g))
            p=f.params
            base=manual_kernel.Model(p,f.pdf[0],g['settings'],g['probe'])
            old=base.curves(p.x)
            current=f.model.curves(f.start)
            self.assertLess(np.linalg.norm(old-current)/np.linalg.norm(old),3.e-6)

    def test_directional_derivatives_with_local_shell(self):
        g=P.p2_example()
        cfg=J.make(g)
        m=cfg['micro']
        m['p2_local']['value']=1.
        m['qbroad']['value']=.003
        for k in ('p1.O1.z','p1.O1.uiso'):cfg['manual']['params'][k]['free']=True
        for k,v in dict(size_ab=165.,size_c=300.,strain_ab=.0023,strain_c=.0052,
                        delta2=.61,fault=.031,mn_o=1.904,mg_o=2.073,mo_sigma=.065).items():
            m[k].update(value=v,free=True)
            if k.startswith('size'):m[k]['min']=30.
        f=J.Problem(g,cfg)
        x=f.start
        jac=f.model.jacobian(x)
        for i,key in enumerate(f.keys):
            dx=np.zeros_like(x)
            dx[i]=max(abs(x[i])*1.e-6,5.e-8)
            diff=(f.model.curves(x+dx)-f.model.curves(x-dx))[0]/(2*dx[i])
            err=np.linalg.norm(diff-jac[:,i])/max(np.linalg.norm(diff),1.e-9)
            self.assertLess(err,2.e-5,key)
        m['delta1'].update(value=.2)
        with self.assertRaisesRegex(ValueError,'δ'):J.validate(g,cfg)
        m['delta2'].update(value=0.,free=False)
        m['qbroad']['free']=True
        with self.assertRaisesRegex(ValueError,'简并'):J.validate(g,cfg)

    def test_holdouts_do_not_influence_training_or_background(self):
        g=P.joint_example()
        cfg=J.make(g)
        cfg['manual']['exclude']=[[5.,7.]]
        cfg['exclude_d']=[[1.6,1.85]]
        original=J.Problem(g,cfg)
        changed=deepcopy(cfg)
        count=0
        for row in changed['bragg']['data']:
            if 1.6<=row[0]<=1.85:
                count+=1
                row[1]+=1.e5
        self.assertGreater(count,10)
        other=J.Problem(g,changed)
        np.testing.assert_allclose(original.residual(original.x0),other.residual(other.x0),atol=1.e-13)
        self.assertFalse(original.pdf[2].all())
        self.assertFalse(original.br[3].all())
        expected=original.pdf[2].sum()+original.br[3].sum()
        self.assertEqual(len(other.residual(original.x0)),expected)

    def test_joint_recovery_and_full_derivative_control(self):
        g=P.joint_example()
        cfg=J.make(g)
        s=calculate(g,cfg)['summary']
        self.assertTrue(s['converged'])
        self.assertLess(abs(s['values']['p1.a']-3.55212),.0001)
        self.assertLess(s['pdf_rw'],3.)
        self.assertLess(s['bragg_rwp'],4.)
        self.assertAlmostEqual(s['joint_score'],np.hypot(s['pdf_rw'],s['bragg_rwp'])/np.sqrt(2))
        self.assertTrue(s['atg']['full_final'])
        cfg['manual']['capacity']=100.
        control=calculate(g,cfg)['summary']
        self.assertAlmostEqual(s['joint_score'],control['joint_score'],places=4)
        self.assertEqual(control['atg']['compressed'],0)

    def test_all_fixed_preview_and_stress_units(self):
        g=P.p2_example()
        cfg=J.make(g)
        for z in cfg['manual']['params'].values():z['free']=False
        cfg['elastic_gpa']=122.
        cfg['micro']['strain_ab']['value']=.001
        r=calculate(g,cfg,True)
        self.assertIsNone(r['bragg'])
        self.assertEqual(r['summary']['rank'],0)
        self.assertEqual(r['summary']['stress_scale_mpa']['ab'],122.)
        self.assertIsNone(r['summary']['converged'])
        self.assertEqual(J.adopt(cfg,r),cfg)

    def test_mismatched_run_and_false_shared_diagnostics(self):
        g=P.joint_example()
        cfg=J.make(g)
        g['spectrum']=dict(kind='gppd',info=dict(run=1234))
        cfg['bragg']['run']=2345
        with self.assertRaisesRegex(ValueError,'测次'):J.validate(g,cfg)
        g.pop('spectrum')
        for z in cfg['manual']['params'].values():z['free']=False
        self.assertTrue(any('同时约束' in s for s in J.validate(g,cfg)['notes']))
