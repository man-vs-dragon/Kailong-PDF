"""Symmetry and round-trip controls for the manual structure editor."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import _src  # noqa: F401
from crystal_edit import CELL, Structure
from examples_synthetic import CIF, P2_CIF
import userfit as U


def make_cif(sym, cell, atoms, extra='', ops=''):
    lines = ['data_control', f"_symmetry_space_group_name_H-M '{sym}'"]
    lines.extend('_cell_' + ('length_' if i < 3 else 'angle_') + k + ' ' + str(cell[i])
                 for i, k in enumerate(CELL))
    if ops:
        lines.extend(['loop_', '_space_group_symop_operation_xyz', ops])
    lines.extend(['loop_', '_atom_site_label', '_atom_site_type_symbol', '_atom_site_fract_x',
                  '_atom_site_fract_y', '_atom_site_fract_z', '_atom_site_occupancy'])
    if extra:
        lines.append(extra)
    return '\n'.join(lines + [atoms]) + '\n'


def initial(structure):
    return {k:v['value'] for k, v in structure.specs('p1').items()}


class SiteControls(unittest.TestCase):
    def test_p2_special_sites_and_uiso_roundtrip(self):
        s = Structure(P2_CIF, 'neutron')
        cfg = s.specs('p1')
        json.dumps(cfg, allow_nan=False)
        self.assertEqual(s.mixed, [['Mn1','Mg1']])
        self.assertEqual(cfg['p1.b']['tie']['source'], 'p1.a')
        self.assertTrue(cfg['p1.O1.x']['lock'])
        self.assertFalse(cfg['p1.O1.z']['lock'])
        self.assertFalse(cfg['p1.Mg1.occ']['lock'])
        self.assertEqual(cfg['p1.Mg1.occ']['tie'], {'source':'p1.Mn1.occ','factor':-1.,'offset':1.})
        vals = initial(s)
        vals.update({'p1.a':2.93,'p1.b':2.93,'p1.c':11.25,'p1.O1.z':.089,
                     'p1.Mn1.occ':.78,'p1.Mg1.occ':.22,'p1.O1.uiso':.009})
        text = s.render('p1', vals)
        other = Structure(text, 'neutron')
        np.testing.assert_allclose(list(initial(other).values()),list(vals.values()),atol=1.e-12)
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/'结构.cif'
            path.write_text(text, encoding='utf8')
            cell, _, _, sym, sites, ffs = U._crystal(path, 'neutron')
        self.assertEqual(sym, s.sym)
        self.assertEqual(ffs, s.ffs)
        self.assertEqual(len(sites), len(s.expanded))
        np.testing.assert_allclose(cell, [2.93,2.93,11.25,90,90,120])
        for label,e,M,t in s.expanded:
            x = M @ [vals[f'p1.{label}.{k}'] for k in 'xyz'] + t
            self.assertTrue(any(e == el and np.max(abs((pos-x+.5)%1-.5)) < 1.e-9 and
                                occ == vals[f'p1.{label}.occ'] for pos,el,occ in sites))

    def test_cell_modes_from_symmetry(self):
        controls = [
            ('P 1',[4,5,6,81,96,113],CELL),
            ('P 1 21/c 1',[4,5,6,90,109,90],('a','b','c','beta')),
            ('P m m m',[4,5,6,90,90,90],('a','b','c')),
            ('I 4/m m m',[4,4,6,90,90,90],('a','c')),
            ('R -3 m:R',[4,4,4,82,82,82],('a','alpha')),
            ('R -3 m',[4,4,6,90,90,120],('a','c')),
            ('F m -3 m',[4,4,4,90,90,90],('a',))]
        for sym,cell,expected in controls:
            with self.subTest(sym=sym):
                text = make_cif(sym,cell,'Ni1 Ni 0 0 0 1')
                cfg = Structure(text,'xray').specs('p3')
                self.assertEqual(tuple(k for k in CELL if not cfg['p3.'+k]['lock']),expected)
        with self.assertRaisesRegex(ValueError,'对称操作不符'):
            Structure(CIF.replace('_cell_length_b 3.510','_cell_length_b 3.600'),'xray')

    def test_affine_special_site_and_bounds(self):
        text = make_cif('P 63/m m c',[2.9,2.9,11,90,90,120],
                        'O1 O .12 .24 .25 1\nNa1 Na .3333 .6667 .25 1')
        site = Structure(text,'neutron')
        cfg = site.specs('p1')
        self.assertEqual(cfg['p1.O1.y']['tie'],{'source':'p1.O1.x','factor':2.,'offset':0.})
        self.assertTrue(cfg['p1.O1.z']['lock'])
        self.assertEqual(len(site.sites['O1']['ops']),6)
        self.assertAlmostEqual(cfg['p1.Na1.x']['value'],1/3)
        vals = initial(site)
        vals['p1.O1.x']=.13
        with self.assertRaisesRegex(ValueError,'特殊位点'):
            site.check('p1',vals)
        vals['p1.O1.y']=.26
        site.check('p1',vals)
        vals['p1.O1.x']=vals['p1.O1.y']=0.
        with self.assertRaisesRegex(ValueError,'多重性改变'):
            site.render('p1',vals)

    def test_special_link_with_translation(self):
        text = make_cif('P 1',[4,4,5,90,90,90],'O1 O .136 .636 .28 1',
                        ops="'x,y,z'\n'y-1/2,x+1/2,z'")
        cfg = Structure(text, 'neutron').specs('p1')
        self.assertEqual(cfg['p1.O1.y']['tie'],{'source':'p1.O1.x','factor':1.,'offset':.5})
        self.assertEqual(cfg['p1.b']['tie']['source'],'p1.a')

    def test_explicit_ops_mixed_and_zero_occupancy(self):
        text = make_cif('P -1',[3,4,5,85,93,99],
                        'M.1 Ni .10 .21 .31 .6 0.7895683521\n'
                        'M.1 Fe .90 .79 .69 .25 .\n'
                        'O1 O 0 0 0 0 0', '_atom_site_B_iso_or_equiv',
                        "'x,y,z'\n'-x,-y,-z'")
        site = Structure(text,'xray')
        self.assertEqual(site.mixed,[['M_1','M_1_2']])
        self.assertIn('O',site.ffs)
        self.assertEqual(len(site.expanded),5)
        cfg = site.specs('p1')
        self.assertAlmostEqual(cfg['p1.M_1.uiso']['value'],.01,places=9)
        self.assertAlmostEqual(cfg['p1.M_1_2.occ']['tie']['offset'],.85)
        self.assertEqual(cfg['p1.M_1_2.x']['tie']['source'],'p1.M_1.x')
        vals = initial(site)
        vals['p1.O1.occ'] = .95
        restored = Structure(site.render('p1',vals),'xray')
        self.assertEqual(initial(restored).keys(),vals.keys())
        self.assertEqual(restored.sites['O1']['occ'],.95)
        vals['p1.M_1.occ']=.9
        with self.assertRaisesRegex(ValueError,'总占位超过'):
            site.check('p1',vals)

    def test_invalid_physics(self):
        with self.assertRaisesRegex(ValueError,'总占位超过'):
            Structure(P2_CIF.replace('0 .75','0 .76'),'neutron')
        with self.assertRaisesRegex(ValueError,'非负'):
            Structure(make_cif('P 1',[3,4,5,90,90,90],'O1 O .1 .2 .3 1 -.01',
                               '_atom_site_U_iso_or_equiv'),'xray')
        with self.assertRaisesRegex(ValueError,'晶胞体积'):
            Structure(make_cif('P 1',[3,4,5,1,10,175],'O1 O .1 .2 .3 1'),'xray')
        s=Structure(make_cif('P 1',[3,4,5,90,90,90],'O1 O .1 .2 .3 1\nNa Na .2 .2 .3 1'),'xray')
        with self.assertRaisesRegex(ValueError,'重合'):
            s.check('p1',{**initial(s),'p1.Na.x':.1})


if __name__ == '__main__':
    unittest.main()
