"""Non-layered and mixed-site local PDF controls."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np

import _src  # noqa: F401
import joint35 as J
import project as P
import pairs40 as A


def run(g,cfg):
    with TemporaryDirectory() as temp:
        return J.run(g,cfg,Path(temp),lambda *_:None)


def select(g,cfg):
    rules=[]
    for row in A.catalog(g,cfg,.5,2.3):
        r=A.rule(row)
        if row['ea']==row['eb']=='Na':
            r['exclude']=True
            for k in ('center','width'):r[k]['free']=False
        else:
            r['width'].update(value=.075,link='first')
            r['center'].update(value=1.92 if 'Mn' in (row['ea'],row['eb']) else 2.05)
        rules.append(r)
    cfg['pairs']=rules


class ShellTests(unittest.TestCase):
    def test_shell_counts_and_stable_classification(self):
        g=P.example()
        c=J.make(g)
        shell=A.catalog(g,c)[0]
        self.assertEqual((shell['coord_a'],shell['mult']),(12.,24))
        rule=A.rule(shell)
        c['pairs']=[rule]
        rule.update(lo=shell['d']-1.e-4,hi=shell['d']+1.e-4)
        f=J.Problem(g,c)
        x=f.start.copy()
        x[f.keys.index('p1.a')]+=.03
        x1=x.copy()
        x1[f.keys.index('pair1.center')]+=.02
        self.assertGreater(np.linalg.norm(f.model.curves(x1)-f.model.curves(x)),.01)
        self.assertEqual(len(A.angles(f.params,c,f.params.start)),4)
        c['pairs'].append(deepcopy(rule))
        with self.assertRaisesRegex(ValueError,'重复'):J.validate(g,c)

    def test_exclusion_links_and_equivalence_to_special_model(self):
        g=P.p2_example()
        c=J.make(g)
        special=deepcopy(c)
        special['micro']['p2_local']['value']=1
        select(g,c)
        a,b=J.Problem(g,special),J.Problem(g,c)
        np.testing.assert_allclose(a.residual(a.x0),b.residual(b.x0),atol=1.e-11)
        self.assertEqual(len(b.keys)-len(a.keys),3)
        result=run(g,c)
        self.assertEqual(len(result['summary']['local_pairs']),3)
        self.assertEqual(len(result['pdf']['average']),len(result['pdf']['obs']))
        f=J.adopt(c,result)
        self.assertEqual(f['pairs'][1]['width'],f['pairs'][2]['width'])
        c['pairs'][1]['width']['min']=.01
        with self.assertRaisesRegex(ValueError,'关联组'):J.validate(g,c)

    def test_binary_sro_and_derivatives_on_a_general_axis(self):
        g=P.p2_example()
        c=J.make(g)
        select(g,c)
        c['order']=[A.order_options(g,c)[0]['rule']]
        c['order'][0]['alpha']['value']=-.11
        c['axis']=[1,2,3]
        for k,v in (('size_ab',160.),('size_c',360.),('strain_ab',.002),('strain_c',.004)):
            c['micro'][k].update(value=v,free=True,min=.00001)
        c['manual']['params']['p1.O1.z']['free']=True
        problem=J.Problem(g,c)
        x=problem.start
        jac=problem.model.jacobian(x)
        for i,key in enumerate(problem.keys):
            h=np.zeros_like(x)
            h[i]=max(3.e-8,1.e-6*abs(x[i]))
            num=(problem.model.curves(x+h)-problem.model.curves(x-h))[0]/(2*h[i])
            err=np.linalg.norm(num-jac[:,i])/max(1.e-8,np.linalg.norm(num))
            self.assertLess(err,3.e-5,key)
        c['order'][0]['alpha']['min']=-.51
        with self.assertRaisesRegex(ValueError,'物理范围'):J.validate(g,c)
        c['order']=[]
        c['axis']=[0,0,0]
        with self.assertRaisesRegex(ValueError,'方向|晶向'):J.validate(g,c)

    def test_rotated_bragg_and_multi_phase_isolation(self):
        g=P.joint_example()
        cfg=J.make(g)
        cfg['micro']['strain_c']['value']=.004
        def values(axis):
            cfg['axis']=axis
            f=J.Problem(g,cfg)
            return f.residual(f.x0)
        reference=values([1,0,0])
        np.testing.assert_allclose(reference,values([0,0,-3]),atol=2.e-10)
        self.assertGreater(np.linalg.norm(reference-values([1,1,1])),.001)
        g=P.mix_example()
        c=J.make(g)
        before=J.Problem(g,c)
        r=A.rule(next(t for t in A.catalog(g,c) if t['phase']=='p2'))
        r['center']['value']+=.08
        c['pairs']=[r]
        after=J.Problem(g,c)
        diff=after.model.curves(after.start)-before.model.curves(before.start)
        np.testing.assert_allclose(diff[0],0,atol=1.e-10)
        self.assertGreater(np.linalg.norm(diff[1]),.01)
