"""Synthetic controls for CIF block selection, ASE and PDF/ASU round trips."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import _src  # noqa: F401
import ase40
import cif40
from crystal_edit import Structure
import userfit as U


ROOT = Path(__file__).resolve().parents[1]
NI = ROOT / 'example' / 'synthetic_Ni.cif'
FE = ROOT / 'example' / 'synthetic_Fe.cif'
CELL = """data_Cart
_cell.length_a 4.0(2)
_cell.length_b 5
_cell.length_c 6
_cell.angle_alpha 90
_cell.angle_beta 90
_cell.angle_gamma 90
_symmetry.Int_Tables_number 2
"""
CART = CELL + """loop_
_atom_site.label
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.U_iso_or_equiv
D1 1.0(1) 3/2 2 1 .012(1)
"""
MIX = CELL.replace('number 2', 'number 1') + """loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_B_iso_or_equiv
M1 Mn3+ 1/2 1/2 .5 .6 0.78956835
M2 Mg2+ 1/2 1/2 .5 .4 .
D1 ? 0 0 0 .5 .
O3 O2- 0 .25 .2 1 .
"""


class CIFInput(unittest.TestCase):
    def test_multi_block_and_metadata(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / '选择.cif'
            p.write_text("data_Reference\n_publ_section_title 'Synthetic control'\n" +
                         CART + NI.read_text(encoding='utf-8'), encoding='utf-8-sig')
            self.assertEqual(cif40.blocks(p), ['Cart', 'synthetic_Ni'])
            with self.assertRaisesRegex(ValueError, 'block'):
                cif40.read(p)
            with self.assertRaisesRegex(ValueError, '未找到'):
                cif40.read(p, block='NoSuch')
            txt = cif40.read(p, block='cART')
            self.assertIn('Synthetic control', txt)
            self.assertIn('data_Cart', txt)
            self.assertNotIn('data_synthetic_Ni', txt)
            self.assertIn('SHA256', txt)
            self.assertIn('_atom_site_fract_x', txt)
            p.write_text(txt, encoding='utf-8')
            self.assertEqual(cif40.blocks(p), ['Cart'])
            _, _, _, group, atoms, ffs = U._crystal(p, 'neutron')
        self.assertEqual(group, 'P -1')
        self.assertEqual(len(atoms), 2)
        self.assertEqual(ffs, {'D': U._factor('D', 'neutron')})
        self.assertNotEqual(ffs['D'], U._factor('H', 'neutron'))
        np.testing.assert_allclose(atoms[0][0], [.25, .3, 1/3])
        edit = Structure(txt, 'neutron')
        self.assertEqual(list(edit.sites), ['D1'])
        self.assertAlmostEqual(edit.sites['D1']['uiso'], .012)
        self.assertEqual(len(edit.expanded), 2)

    def test_matrix_and_explicit_ops(self):
        transform = ''.join(f'_atom_sites.fract_transf_matrix[{i}][{j}] {m}\n'
                            for i, row in enumerate([[.25,0,0], [0,.2,0], [0,0,1/6]], 1)
                            for j, m in enumerate(row, 1)) + '_atom_sites.fract_transf_vector[1] 0.25\n'
        txt = CART.replace('_symmetry.Int_Tables_number 2', transform +
                           "loop_\n_space_group_symop.operation_xyz\n'x, y, z'\n'-x,-y,-z'")
        s = Structure(cif40.normalize(txt), 'neutron')
        self.assertEqual(len(s.expanded), 2)
        np.testing.assert_allclose(s.sites['D1']['xyz'], [.5, .3, 1/3])
        self.assertIn("'-x,-y,-z'", s.render('p', {k:v['value'] for k,v in s.specs('p').items()}))
        with self.assertRaisesRegex(ValueError, '恒等'):
            cif40.normalize(txt.replace("'x, y, z'\n", ''))

    def test_empty_fractional_columns_and_invalid_sibling(self):
        txt = CART.replace('D1 1.0', '_atom_site.fract_x\n_atom_site.fract_y\n_atom_site.fract_z\nD1 1.0')
        txt = txt.replace('.012(1)', '.012(1) ? ? ?')
        bad = MIX.replace('data_Cart', 'data_overfull').replace('.6 0.789', '.7 0.789')
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / '结构.cif'
            p.write_text(bad + txt, encoding='utf8')
            self.assertEqual(cif40.blocks(p), ['Cart'])
            result = cif40.read(p)
            self.assertNotIn('data_overfull', result)
            np.testing.assert_allclose(Structure(result, 'neutron').sites['D1']['xyz'], [.25, .3, 1/3])

    def test_mixed_occupancy_and_validation(self):
        s = Structure(MIX, 'neutron')
        self.assertEqual(s.mixed, [['M1', 'M2']])
        self.assertAlmostEqual(s.sites['M1']['uiso'], .01)
        self.assertEqual(s.sites['D1']['element'], 'D')
        self.assertEqual(cif40.read(NI), NI.read_text(encoding='utf-8'))
        for bad, err in [
            (MIX.replace('.6 0.789', '.7 0.789'), '总占位'),
            (MIX.replace('0 .5 .', '0 ? .'), '占位率'),
            (MIX.replace('D1 ?', 'X1 ?'), '确定元素'),
            (MIX.replace('number 1', 'number 231'), '空间群编号'),
            (MIX.replace('_symmetry.Int_Tables_number 1', ''), '缺少空间群')]:
            with self.subTest(err=err), self.assertRaisesRegex(ValueError, err):
                U._expand_block(cif40.parse(bad), 'neutron')

    def test_periodic_overlap_and_multiplicity(self):
        with self.assertRaisesRegex(ValueError, '总占位'):
            U._expand_block(cif40.parse(MIX.replace('0 .25 .2 1', '.999999 0 0 1')), 'neutron')
        with self.assertRaisesRegex(ValueError, '多重性'):
            U._expand_block(cif40.parse(CART.replace('D1 1.0', '_atom_site.multiplicity\nD1 1.0')
                                        .replace('.012(1)', '.012(1) 3')), None)

    def test_numeric_space_group_cubic_locks(self):
        txt = NI.read_text(encoding='utf8').replace("_symmetry_space_group_name_H-M 'F m -3 m'",
                                                  '_space_group.IT_number 225')
        s = Structure(txt, 'xray')
        self.assertEqual(s.specs('p')['p.c']['tie']['source'], 'p.a')
        self.assertEqual(len(s.expanded), 4)
        self.assertEqual(len(U._expand_block(cif40.parse(txt), 'xray')[4]), 4)


@unittest.skipUnless(ase40.detect(), 'Set KAILONG_ASE to the optional ASE interpreter')
class GeneralASE(unittest.TestCase):
    def test_periodic_defects_keep_ids_and_replay(self):
        before = sys.modules.get('ase')
        spec = dict(path=FE, repeat=[2, 2, 2], operations=[
            dict(kind='vacancy', ids=[1]), dict(kind='substitute', ids=[2], symbol='Si'),
            dict(kind='displace', ids=[2], shift=[.1, 0, 0]),
            dict(kind='interstitial', symbol='D', frac=['1/8', .2, .3])])
        result = ase40.build(spec)
        self.assertEqual(result['counts'], {'Fe':14., 'Si':1., 'D':1.})
        self.assertEqual(result['sites'], 16)
        self.assertEqual(result['rows'][0][0], 2)
        self.assertAlmostEqual(result['rows'][0][3], .25 + .1/result['cell'][0])
        self.assertEqual(result['rows'][-1][0], 17)
        self.assertEqual(ase40.build(json.loads(json.dumps(result['spec'])))['cif'], result['cif'])
        self.assertEqual(len(U._expand_block(cif40.parse(result['cif']), 'neutron')[4]), 16)
        self.assertIs(sys.modules.get('ase'), before)

    def test_mixed_and_sampled_occupancy(self):
        ref = ase40.build(dict(cif=MIX, repeat=[3, 1, 2]))
        self.assertEqual(ref['sites'], 18)
        self.assertEqual(len(ref['mixed']), 6)
        self.assertEqual(ref['mixed'][0], [1, 2])
        self.assertAlmostEqual(ref['counts']['Mg'], 2.4)
        self.assertEqual(ref['counts']['D'], 3)
        s = Structure(ref['cif'], 'neutron')
        self.assertEqual(len(s.mixed), 6)
        self.assertAlmostEqual(s.sites['M1_1']['uiso'], .01)
        sampled = ase40.build(dict(ref['spec'], seed=42, operations=[dict(kind='realize')]))
        self.assertEqual(sampled['sites'], len(sampled['rows']))
        self.assertTrue(all(row[6] == 1 for row in sampled['rows']))
        self.assertEqual(sampled['counts']['Mn'] + sampled['counts']['Mg'], 6)
        self.assertEqual(sampled['cif'], ase40.build(sampled['spec'])['cif'])

    def test_xyz_box_and_plane(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / '无序.xyz'
            path.write_text('3\nsynthetic\nD 0 0 0\nFe 1 2 2\nO 2 3 4\n', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, '周期盒长'):
                ase40.build(dict(path=path))
            model = ase40.build(dict(path=path, box=[10, 10, 10],
                                     operations=[dict(kind='plane', normal=[0,0,1], at=.2,
                                                      shift=['1/2',0,0])]))
            self.assertEqual(model['counts'], {'D':1, 'Fe':1, 'O':1})
            self.assertEqual(model['history'][0]['ids'], [2,3])
            np.testing.assert_allclose([r[3] for r in model['rows']], [0,.15,.25])
            path.write_text('Changed', encoding='utf8')
            with self.assertRaisesRegex(ValueError, '来源'):
                ase40.build(model['spec'])

    def test_large_reproducible_random_model(self):
        spec = dict(path=NI, repeat=[15, 15, 12], seed=137, operations=[
            dict(kind='random_vacancy', element='Ni', count=7),
            dict(kind='random_substitute', element='Ni', count=15, symbol='Co'),
            dict(kind='random_displace', element='Co', count=15, sigma=.03)])
        model = ase40.build(spec)
        self.assertEqual(model['counts'], {'Ni':10778, 'Co':15})
        self.assertEqual(len(U._expand_block(cif40.parse(model['cif']), 'xray')[4]), 10793)
        self.assertEqual(ase40.build(spec)['rows'], model['rows'])

    def test_invalid_operations(self):
        for op, err in [
            (dict(kind='interstitial', symbol='O', frac=[0, 0, 1]), '总占位'),
            (dict(kind='random_vacancy', element='Mn', count=1), '满占'),
            (dict(kind='substitute', ids=[5], symbol='Co'), '行号'),
            (dict(kind='vacancy', ids=[1, 1]), '行号'),
            (dict(kind='displace', ids=[2], shift=[0, 'NaN', 0]), '操作失败')]:
            with self.subTest(kind=op['kind']), self.assertRaisesRegex(ValueError, err):
                ase40.build(dict(cif=MIX, operations=[op]))


if __name__ == '__main__':
    unittest.main()
