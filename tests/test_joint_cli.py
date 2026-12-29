"""Exercise the joint protocol through the public command dispatcher."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import _src  # noqa: F401
import kailong_cli
import project as P


class JointCLI(unittest.TestCase):
    def setUp(self):
        temp=TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root=Path(temp.name)/'联合 复核'
        self.root.mkdir()

    def call(self,*args,rc=0):
        with redirect_stdout(StringIO()) as output:
            status=kailong_cli.main(['joint',*map(str,args)])
        answer=json.loads(output.getvalue())
        self.assertEqual(status,rc,answer)
        self.assertEqual(answer['ok'],rc==0,answer)
        return answer

    def test_catalog_selection_and_direction(self):
        base=self.root/'initial'
        self.call('init','--demo','ni','--out',base)
        args=['--config',base/'config.json']
        info=self.call('catalog',*args,'--radius',4)
        self.assertEqual([r['a'] for r in info['catalog']],['Ni1','Ni1'])
        pair=['--pair','p1:Ni1:Ni1:1','--direction',1,1,0]
        r=self.call('run',*args,*pair,'--set','pair1.center=2.5','--only','pair1.center','--out',self.root/'run')
        self.assertEqual(r['axis'],[1.,1.,0.])
        self.assertEqual(r['free'],['pair1.center'])
        self.assertEqual(len(r['local_pairs']),1)
        self.assertTrue(r['angles'])
        self.assertTrue((self.root/'run/fit/local_effect.csv').is_file())
        self.call('validate',*args,*pair,'--pair','p1:Ni1:Ni1:1',rc=1)
        self.call('validate',*args,'--pair','p1:Fe1:O1:1',rc=1)
        self.call('validate',*args,'--direction',0,0,0,rc=1)
        self.call('validate',*args,'--pair','wrong',rc=2)

    def test_pair_links_survive_patch_and_freeze(self):
        base=self.root/'initial'
        self.call('init','--demo','ni','--pair','p1:Ni1:Ni1:1','--pair','p1:Ni1:Ni1:2','--out',base)
        config=base/'config.json'
        rows=P.read_json(config)['pairs']
        rows[0]['width']['link']='shared'
        rows[1]['width']=rows[0]['width'].copy()
        patch=self.root/'pair.json'
        patch.write_text(json.dumps({'pairs':rows}))
        args=['--config',config,'--patch',patch]
        r=self.call('validate',*args,'--only','pair2.width','--set','pair2.width=0.09')
        self.assertEqual(r['free'],['pair1.width'])
        self.assertEqual(r['values']['pair1.width'],.09)
        self.assertEqual(r['values']['pair2.width'],.09)
        self.assertFalse(self.call('validate',*args,'--freeze-all')['free'])
        self.assertEqual(self.call('validate',*args,'--clear-pairs')['pair_count'],0)
        patch.write_text('{"order":0}')
        self.call('validate',*args,rc=1)

    def test_schema_and_machine_errors(self):
        schema=self.call('schema')['schema']
        self.assertEqual(schema['properties']['schema']['const'],1)
        self.assertIn('manual',schema['required'])
        self.assertIn('p1.a',schema['properties']['manual']['properties']['params']['required'])
        keys=schema['properties']['micro']['required']
        self.assertTrue({'p2_local','mn_o','mg_o','mo_sigma'}<=set(keys))
        self.assertEqual(schema['$defs']['param'],P.read_json(P.ROOT/'docs'/'manual.schema.json')['$defs']['param'])
        self.assertEqual(self.call('run','--config','x',rc=2)['code'],'arguments')
        self.assertEqual(self.call('inspect','--project',self.root/'missing.klproj',rc=1)['code'],'file')
        self.call('run','--config','x','--weight','nan','--out',self.root/'bad',rc=2)
        self.assertFalse(any(self.root.iterdir()))

    def test_pdf_only_manual_continuation_preserves_history(self):
        g=P.example()
        P.append(g,P.calculate(P.request(g,False),self.root/'f9',lambda *_:None))
        old=dict(P.new('3.4'),groups=[P.p2_example(),g],version='3.4.0rc1')
        project=self.root/'original.klproj'
        P.save(old,project)
        original=project.read_bytes()
        initial=self.root/'config'
        state=self.call('init','--project',project,'--group',2,'--only','p1.a','p1.scale','--out',initial)
        self.assertEqual(state['group'],2)
        self.assertEqual(state['weight'],0.)
        self.assertIsNone(state['bragg'])
        cfg=initial/'config.json'
        valid=self.call('validate','--config',cfg,'--set','strain_ab=0.001','--only','strain_ab',
                        '--exclude','4.4','5.5','--elastic-gpa','110')
        self.assertEqual(valid['free'],['strain_ab'])
        self.assertEqual(valid['values']['strain_ab'],.001)
        self.assertEqual(valid['elastic_gpa'],110.)
        self.assertEqual(P.read_json(cfg)['manual']['exclude'],[])
        preview=self.root/'preview'
        p=self.call('run','--config',cfg,'--preview','--out',preview)
        self.assertTrue(p['preview'])
        self.assertEqual(p['joint_runs'],1)
        self.assertIsNone(p['bragg_rwp'])
        stage=self.root/'stage'
        fitted=self.call('run','--config',preview/'config.json','--out',stage)
        self.assertFalse(fitted['preview'])
        self.assertEqual(fitted['joint_runs'],2)
        self.assertEqual(fitted,P.read_json(stage/'summary.json'))
        restored=P.load(stage/'project.klproj')
        self.assertEqual(restored['active'],1)
        self.assertEqual(restored['groups'][0],old['groups'][0])
        current=restored['groups'][1]
        for key in ('settings','runs','selected','cif','gr'):
            self.assertEqual(current[key],g[key])
        self.assertEqual(current['joint_config'],P.read_json(stage/'config.json'))
        self.assertAlmostEqual(current['joint_config']['manual']['params']['p1.a']['value'],fitted['values']['p1.a'])
        self.assertEqual(len(current['joint_runs']),2)
        self.assertEqual(self.call('inspect','--project',stage/'project.klproj')['groups'][1]['joint_runs'],2)
        self.assertEqual(self.call('run','--config',cfg,'--out',stage,rc=1)['code'],'file')
        self.assertEqual(project.read_bytes(),original)

    def test_patch_and_structural_constraints(self):
        dst=self.root/'p2'
        self.call('init','--demo','p2','--out',dst)
        cfg=dst/'config.json'
        patch=self.root/'edits.json'
        patch.write_bytes(P.encode({'manual':{'params':{'p1.O1.uiso':{'value':.008,'max':.025}},
                                           'loss':'soft_l1','max_nfev':30},
                                    'micro':{'strain_c':{'value':.001,'free':True}},'elastic_gpa':85}))
        valid=self.call('validate','--config',cfg,'--patch',patch,'--set','strain_c=0.002',
                        '--only','p1.O1.uiso','strain_c','--max-nfev','40','--capacity','85')
        self.assertEqual(set(valid['free']),{'p1.O1.uiso','strain_c'})
        self.assertEqual(valid['values']['p1.O1.uiso'],.008)
        self.assertEqual(valid['values']['strain_c'],.002)
        self.assertEqual(valid['max_nfev'],40)
        self.assertEqual(valid['capacity'],85)
        self.call('validate','--config',cfg,'--set','p1.a=abc',rc=2)
        self.assertEqual(valid['loss'],'soft_l1')
        patch.write_bytes(P.encode({'manual':{'params':{
            'p1.Mn1.occ':{'value':.78,'min':.75,'max':1.,'free':True},
            'p1.Mg1.occ':{'tie':{'source':'p1.Mn1.occ','factor':-1.,'offset':1.}}}},
            'micro':{'size_ab':{'min':30.,'value':150.,'free':True}}}))
        tied=self.call('validate','--config',cfg,'--patch',patch)
        self.assertAlmostEqual(tied['values']['p1.Mg1.occ'],.22)
        self.assertIn('size_ab',tied['free'])
        self.call('validate','--config',cfg,'--patch',patch,'--only','p1.Mg1.occ',rc=1)
        for edits in (['--only','p1.O1.x'],['--only','layer_step'],['--only','unknown'],
                      ['--set','size_ab=150','--only','size_ab'],
                      ['--set','delta1=0.1','--set','delta2=0.2'],['--weight','.2']):
            self.call('validate','--config',cfg,*edits,rc=1)
        for bad in ({'micro':{'fault':{'tie':None}}},{'params':{}},{'micro':{'bad_key':{'value':.1}}}):
            patch.write_bytes(P.encode(bad))
            self.call('validate','--config',cfg,'--patch',patch,rc=1)
        self.call('validate','--config',cfg,'--axis','tof',rc=2)
        self.call('init','--demo','ni','--qmax',20,'--out',self.root/'bad',rc=2)
        self.assertFalse((self.root/'bad').exists())

    def test_p2_first_shell_requires_explicit_opt_in_and_fixed_composition(self):
        stage=self.root/'p2'
        start=self.call('init','--demo','p2','--freeze-all','--out',stage)
        self.assertEqual(start['values']['p2_local'],0)
        cfg=stage/'config.json'
        self.call('validate','--config',cfg,'--only','mn_o',rc=1)
        self.call('validate','--config',cfg,'--only','p2_local',rc=1)
        self.call('validate','--config',cfg,'--set','p2_local=0.5',rc=1)
        self.call('validate','--config',cfg,'--set','p2_local=1','--only','p1.Mn1.occ',rc=1)
        self.call('init','--demo','ni','--set','p2_local=1','--out',self.root/'bad',rc=1)
        local=self.root/'local'
        generic=['p1.scale','p1.sigma','qdamp','p1.Na1.uiso','p1.Na2.uiso']
        keys=generic+['mn_o','mg_o','mo_sigma']
        result=self.call('run','--config',cfg,'--preview','--set','p2_local=1',
                         '--set','p1.scale=0.2','--set','p1.sigma=0.15','--set','qdamp=0.04',
                         '--only',*keys,'--out',local)
        self.assertEqual(set(result['free']),set(keys))
        self.assertEqual(result['values']['p2_local'],1.)
        self.assertTrue(np.isfinite(result['pdf_rw']))
        fitted=self.root/'local-fit'
        final=self.call('run','--config',local/'config.json','--out',fitted)
        self.assertTrue(final['converged'])
        self.assertAlmostEqual(final['values']['mn_o'],1.91,delta=.01)
        self.assertAlmostEqual(final['values']['mg_o'],2.06,delta=.01)
        self.assertAlmostEqual(final['values']['mo_sigma'],.078,delta=.01)
        next_cfg=fitted/'config.json'
        self.assertEqual(self.call('validate','--config',next_cfg)['free'],result['free'])
        self.assertEqual(set(self.call('validate','--config',next_cfg,'--set','p2_local=0')['free']),set(generic))
        self.call('validate','--config',next_cfg,'--set','p2_local=0','--only','mg_o',rc=1)

    def test_reduced_curve_external_bragg_and_phase_changes(self):
        d=np.linspace(1.5,2.3,801)
        y=5+np.exp(-.5*((d-2.03)/.005)**2)*180
        table=self.root/'bragg.dat'
        np.savetxt(table,np.c_[d,y,np.sqrt(y)])
        ex=P.ROOT/'example'
        dst=self.root/'external'
        r=self.call('init','--gr',ex/'synthetic_Ni.gr','--cif',ex/'synthetic_Ni.cif',
                    '--probe','xray','--qmin','.75','--qmax','20','--rmin','1.5','--rmax','16',
                    '--window','rectangle','--bragg',table,'--axis','d','--background','2',
                    '--add-phase',ex/'synthetic_Fe.cif','--freeze-all','--out',dst)
        self.assertEqual(r['weight'],.5)
        self.assertEqual(len(r['phases']),2)
        self.assertEqual(r['free'],[])
        self.assertEqual(r['bragg']['rows'],len(d))
        cfg=dst/'config.json'
        a=self.call('validate','--config',cfg,'--remove-phase','p2','--weight','0')
        self.assertEqual(len(a['phases']),1)
        self.assertGreater(a['n_bragg'],0)
        self.assertIsNone(self.call('validate','--config',cfg,'--detach-bragg')['bragg'])
        self.call('validate','--config',cfg,'--weight','1',rc=1)
        self.call('validate','--config',cfg,'--dmin','2.2','--dmax','1.7',rc=1)
        mix=self.call('init','--demo','mix','--only','p1.scale','p2.scale','--out',self.root/'mix')
        self.assertEqual(set(mix['free']),{'p1.scale','p2.scale'})

    def test_tof_calibration_and_bragg_weight_switch(self):
        d=np.linspace(1.,3.,401)
        y=100+np.sin(d)
        tof=self.root/'tof.txt'
        prm=self.root/'bank.prm'
        np.savetxt(tof,np.c_[d*4000+2*d**2-10,y])
        prm.write_text('INS  2 ICONS 4000 2 -10\n',encoding='ascii')
        dst=self.root/'tof'
        base=self.call('init','--demo','p2','--bragg',tof,'--axis','tof','--prm',prm,
                       '--exclude-d','1.8','2.0','--out',dst)
        self.assertTrue({'bragg_eta','bragg_res'}<=set(base['free']))
        cfg=dst/'config.json'
        raw=P.read_json(cfg)
        np.testing.assert_allclose(np.array(raw['bragg']['data'])[:,0],d)
        self.assertEqual(raw['bragg']['profile'],'tof')
        no_weight=self.call('validate','--config',cfg,'--weight','0')
        self.assertNotIn('bragg_eta',no_weight['free'])
        self.assertNotIn('bragg_res',no_weight['free'])
        self.assertEqual(no_weight['n_bragg'],base['n_bragg'])
        self.call('validate','--config',cfg,'--weight','0','--only','bragg_res',rc=1)
        reloaded=self.call('validate','--config',cfg,'--bragg',tof,'--axis','tof',
                           '--calibration','4000','2','-10')
        self.assertEqual(reloaded['exclude_d'],[])
        self.assertGreater(reloaded['n_bragg'],base['n_bragg'])
        self.call('validate','--config',cfg,'--bragg',tof,'--axis','tof',rc=1)

    def test_dual_domain_holdout_and_continuation(self):
        dst=self.root/'dual'
        base=self.call('init','--demo','joint','--weight','0.4','--out',dst)
        self.assertGreater(base['n_bragg'],0)
        detached=self.root/'detach'
        self.call('init','--project',dst/'project.klproj','--detach-bragg','--out',detached)
        paired=self.call('validate','--config',detached/'config.json','--group-bragg')
        self.assertEqual(paired['n_bragg'],base['n_bragg'])
        width=base['dmax']-base['dmin']
        lo=base['dmin']+.35*width
        hi=lo+.06*width
        result=self.root/'fit'
        first=self.call('run','--config',dst/'config.json','--exclude','4.4','5.5',
                        '--exclude-d',lo,hi,'--only','p1.scale','p1.a','--out',result)
        self.assertEqual(first['weight'],.4)
        for key in ('pdf_rw','pdf_train','pdf_holdout','bragg_rwp','bragg_train','bragg_holdout'):
            self.assertTrue(np.isfinite(first[key]),key)
        self.assertEqual(P.read_json(result/'fit'/'config.json')['manual']['params']['p1.a']['value'],
                         base['values']['p1.a'])
        for name,score in [('pdf','pdf_rw'),('bragg','bragg_rwp')]:
            tab=np.genfromtxt(result/'fit'/(name+'_profile.csv'),delimiter=',',names=True)
            train=tab['train'].astype(bool)
            weight=1./tab['sd'] if name=='bragg' else np.ones(len(tab))
            for target,mask in [(score,slice(None)),(name+'_train',train),(name+'_holdout',~train)]:
                rw=100*np.linalg.norm((tab['diff']*weight)[mask])/np.linalg.norm((tab['obs']*weight)[mask])
                self.assertAlmostEqual(first[target],rw)
        expected=np.hypot(np.sqrt(.6)*first['pdf_train'],np.sqrt(.4)*first['bragg_train'])
        self.assertAlmostEqual(first['joint_score'],expected)
        resumed=self.call('init','--project',result/'project.klproj','--include-all','--include-all-d',
                          '--out',self.root/'resume')
        self.assertEqual(resumed['values'],first['values'])
        self.assertEqual(resumed['exclude'],[])
        self.assertEqual(resumed['exclude_d'],[])


if __name__=='__main__':
    unittest.main()
