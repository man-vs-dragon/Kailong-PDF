"""Headless protocol, round-trip continuation, phase changes and error handling."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import _src  # noqa: F401
import manual_cli as cli
import project as P


class ManualCLI(unittest.TestCase):
    def setUp(self):
        temp=TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root=Path(temp.name)/'参数 复核'
        self.root.mkdir()

    def call(self,*args,rc=0):
        with redirect_stdout(StringIO()) as output:
            code=cli.main([str(a) for a in args])
        report=json.loads(output.getvalue())
        self.assertEqual(code,rc,report)
        self.assertEqual(report['ok'],rc==0,report)
        return report

    def test_mix_preloaded_and_repeatable(self):
        model=self.root/'two phases'
        self.call('init','--demo','mix','--out',model)
        out=self.call('run','--config',model/'config.json','--out',self.root/'run')
        self.assertTrue(out['converged'])
        self.assertEqual(len(out['phases']),2)
        self.assertAlmostEqual(out['values']['p2.a'],2.875,places=4)
        self.assertLess(out['rw_percent'],.7)

    def test_protocol_errors_and_duplicate_keys(self):
        schema=self.call('schema')['schema']
        self.assertEqual(schema['properties']['schema']['const'],1)
        self.assertEqual(self.call('init','--demo','p2',rc=2)['code'],'arguments')
        self.assertEqual(self.call('inspect','--project',self.root/'missing',rc=1)['code'],'file')
        bad=self.root/'bad.json'
        bad.write_text('{"params":{},"params":{}}',encoding='utf-8-sig')
        with self.assertRaisesRegex(ValueError,'重复'):
            cli.read(bad)
        bad.write_text('{"capacity":NaN}',encoding='utf-8')
        with self.assertRaises(ValueError):
            cli.read(bad)
        cfg={'params':{'p1.a':{'lock':'','free':True,'tie':None},
                       'p1.b':{'lock':'symmetry'}}}
        for patch in ({'unknown':42},{'params':{'p1.a':{'frog':42}}},
                      {'params':{'p1.b':{'free':True}}},{'params':{'p1.extra':{'free':False}}}):
            with self.assertRaises(ValueError):
                cli.apply_patch(cfg,patch)

    def test_inspect_and_continue_a_selected_group(self):
        doc=P.new('保留原有工程')
        doc['groups']=[P.p2_example(),P.example()]
        src=self.root/'original.klproj'
        P.save(doc,src)
        original=src.read_bytes()
        self.assertEqual([g['group'] for g in self.call('inspect','--project',src)['groups']],[1,2])
        stage=self.root/'input'
        self.call('init','--project',src,'--group',0,'--out',stage,rc=1)
        self.assertFalse(stage.exists())
        init=self.call('init','--project',src,'--group',2,'--only','p1.scale','--out',stage)
        self.assertEqual(init['free'],['p1.scale'])
        config=stage/'config.json'
        self.assertEqual(self.call('validate','--config',config)['group'],2)
        preview=self.root/'preview'
        p=self.call('run','--config',config,'--set','p1.a=3.54','--preview','--out',preview)
        self.assertTrue(p['preview'])
        self.assertAlmostEqual(p['values']['p1.a'],3.54)
        dest=self.root/'second'
        final=self.call('run','--config',preview/'config.json','--only','p1.a','p1.scale',
                        '--exclude','4.4','5.5','--out',dest)
        self.assertFalse(final['preview'])
        self.assertEqual(final['group'],2)
        self.assertIsNotNone(final['rw_holdout'])
        self.assertEqual(final,P.read_json(dest/'summary.json'))
        restored=P.load(dest/'project.klproj')
        self.assertEqual(restored['active'],1)
        self.assertEqual(restored['groups'][0],doc['groups'][0])
        self.assertEqual(len(restored['groups'][1]['runs']),2)
        tr=P.current(restored['groups'][1])['data']['series'][0]
        self.assertEqual(tr['manual']['values'],final['values'])
        self.assertEqual(tr['rw'],final['rw_percent'])
        self.assertEqual(P.read_json(dest/'config.json')['params']['p1.a']['value'],final['values']['p1.a'])
        self.assertTrue((dest/'fit'/'manual_profile.csv').exists())
        resumed=self.call('init','--project',dest/'project.klproj','--include-all','--out',self.root/'next')
        self.assertEqual(resumed['values'],final['values'])
        self.assertEqual(resumed['exclude'],[])
        self.assertEqual(self.call('run','--config',config,'--out',dest,rc=1)['code'],'file')
        self.assertEqual(src.read_bytes(),original)

    def test_site_patch_phase_operations_and_validation(self):
        stage=self.root/'recipe'
        self.call('init','--demo','p2','--out',stage)
        cfg=stage/'config.json'
        patch=self.root/'changes.json'
        patch.write_bytes(P.encode({'params':{
            'p1.O1.uiso':{'value':.009,'min':.001,'max':.02,'free':True},
            'p1.Mn1.occ':{'value':.79},
            'p1.Mg1.occ':{'tie':{'source':'p1.Mn1.occ','factor':-1.,'offset':1.}},
        },'max_nfev':36,'loss':'soft_l1','capacity':95}))
        report=self.call('validate','--config',cfg,'--patch',patch,'--only','p1.O1.uiso',
                         '--capacity','100','--rmax','14')
        self.assertEqual(report['free'],['p1.O1.uiso'])
        self.assertAlmostEqual(report['values']['p1.Mg1.occ'],.21)
        self.assertEqual(report['capacity'],100)
        self.assertEqual(report['ranges']['rmax'],14.)
        self.assertEqual(report['loss'],'soft_l1')
        self.assertEqual(report['max_nfev'],36)
        self.assertEqual(report['holdout_points'],0)
        self.call('validate','--config',cfg,'--exclude','15.4','18.5',rc=1)
        self.call('validate','--config',cfg,'--exclude','0','15',rc=1)
        subset=self.call('validate','--config',cfg,'--exclude','4.4','5.5')
        self.assertGreater(subset['holdout_points'],0)
        self.assertEqual(subset['points'],subset['training_points']+subset['holdout_points'])
        self.assertEqual(P.read_json(cfg)['params']['p1.Mn1.occ']['value'],.75)
        for key in ('p1.Mg1.occ','p1.O1.x','unknown'):
            self.call('validate','--config',cfg,'--only',key,rc=1)
        multi=self.root/'2 phase'
        self.call('init','--demo','p2','--add-phase',P.ROOT/'example'/'synthetic_Ni.cif',
                  '--freeze-all','--out',multi)
        added=P.read_json(multi/'config.json')
        self.assertIn('p2.a',added['params'])
        reduced=self.call('validate','--config',multi/'config.json','--remove-phase','p2')
        self.assertNotIn('p2.a',reduced['values'])

    def test_text_and_relative_scope(self):
        ex=P.ROOT/'example'
        dest=self.root/'text'
        args=['init','--gr',ex/'synthetic_Ni.gr','--cif',ex/'synthetic_Ni.cif','--probe','xray',
              '--qmin','.75','--qmax','20','--rmin','1.5','--rmax','16','--relative','--out',dest]
        self.call(*args,rc=1)
        self.assertFalse(dest.exists())
        report=self.call(*args,'--window','rectangle')
        self.assertEqual(report['scope'],'相对 G*')
        cfg=dest/'config.json'
        bad=self.root/'unfinished'
        self.call('run','--config',cfg,'--rmax','1.51','--out',bad,rc=1)
        self.assertFalse(bad.exists())
        self.assertFalse(any(self.root.glob('.kailong-*')))


if __name__=='__main__':
    unittest.main()
