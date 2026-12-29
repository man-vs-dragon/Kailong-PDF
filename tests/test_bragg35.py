"""Independent checks for constrained powder intensities and profiled nuisance terms."""
import unittest

import numpy as np
from scipy.optimize import least_squares

import _src  # noqa: F401
import bragg35 as B
import manual as M
import project as P


def nickel():
    group = P.example()
    group['probe'] = 'neutron'
    return M.Parameters(M.make(group), group['probe'])


def cubic_signal(d, a, b, volume, families, sd, uiso=0., tof=True):
    """Direct calculation for a test interval containing only the stated peaks."""
    y = np.zeros_like(d)
    for h2, multiplicity in families:
        spacing = a / np.sqrt(h2)
        f2 = (b*volume)**2 * np.exp(-4*np.pi**2*uiso / spacing**2)
        area = multiplicity * f2 * (spacing**4 if tof else 1.)
        sigma = spacing * sd
        y += area * np.exp(-.5*((d-spacing)/sigma)**2) / (np.sqrt(2*np.pi)*sigma)
    return y


class BraggProfiles(unittest.TestCase):
    def test_fcc_multiplicity_absence_thermal_motion_and_lorentz(self):
        p = nickel()
        b = p.crystals['p1'].ffs['Ni']
        values = p.start | {'p1.Ni1.uiso': .012}
        d = np.linspace(1.6, 2.7, 1300)
        for profile in ['tof', 'd']:
            y = cubic_signal(d, 3.51, b, 4, [(3,8), (4,6)], .002,
                             uiso=.012, tof=profile=='tof')
            obs = y*1.e-6 - .25
            br = B.Bragg(p, 'neutron', d, obs, None, dict(profile=profile, background=0))
            out = br.evaluate(values, dict(bragg_res=.002, bragg_eta=0.), True)
            np.testing.assert_allclose(out['calc'], obs, atol=2.e-12)
            np.testing.assert_allclose(out['bkg'], -.25, atol=2.e-12)
            self.assertAlmostEqual(out['scales']['p1'], 1.e-6, places=13)
            ref = out['reflections']
            self.assertEqual(sum(r['multiplicity'] for r in ref if r['d']>2.), 8)
            self.assertEqual(sum(r['multiplicity'] for r in ref if r['d']<2.), 6)
            self.assertFalse(any(abs(r['d'] - 3.51/np.sqrt(2)) < .01 for r in ref))

    def test_two_phases_optimizing_the_shared_lattice(self):
        p = M.Parameters(P.mix_example()['settings']['manual'], 'neutron')
        d = np.linspace(1.6, 2.3, 1600)
        ni = cubic_signal(d, 3.519, p.crystals['p1'].ffs['Ni'], 4, [(3,8),(4,6)], .0025)
        fe = cubic_signal(d, 2.855, p.crystals['p2'].ffs['Fe'], 2, [(2,12)], .0025)
        w = np.linspace(.01, .02, len(d))
        obs = 1.e-6*ni + 2.e-6*fe + .3*d - .7
        br = B.Bragg(p, 'neutron', d, obs, w, dict(profile='tof', background=1))
        def run(a, details=False):
            x = p.x.copy()
            x[p.free.index('p1.a')] = a
            return br.evaluate(p.values(x), dict(bragg_res=.0025, bragg_eta=0.), details)
        result = least_squares(lambda x:run(x[0])['residual'], [3.51], bounds=(3.49, 3.54))
        self.assertAlmostEqual(result.x[0], 3.519, places=8)
        out = run(result.x[0], True)
        np.testing.assert_allclose(out['components']['p1'], ni*1.e-6, atol=2.e-8)
        np.testing.assert_allclose(out['components']['p2'], fe*2.e-6, atol=2.e-8)
        np.testing.assert_allclose(sum(out['components'].values()) + out['bkg'], out['calc'])
        negative = B.Bragg(p, 'neutron', d, .3*d-.7 - 1.e-6*ni, w,
                           dict(profile='tof', background=1))
        self.assertEqual(negative.evaluate(p.start, {})['scales']['p1'], 0.)

    def test_signed_neutron_sites_and_basal_reflections(self):
        p = M.Parameters(M.make(P.p2_example()), 'neutron')
        d = np.linspace(1.7, 3.95, 900)
        br = B.Bragg(p, 'neutron', d, np.ones_like(d), None, dict(profile='tof'))
        ff = p.crystals['p1'].ffs
        self.assertLess(ff['Mn'], 0.)
        for z, mn in [(.093, .75), (.09, .8)]:
            v = p.start|{'p1.O1.z':z, 'p1.Mn1.occ':mn, 'p1.Mg1.occ':1.-mn}
            rows = br.evaluate(v, {}, True)['reflections']
            basal = {r['l']:r for r in rows if r['h']==0 and r['k']==0}
            self.assertEqual(set(basal), {4, 6})
            for l, item in basal.items():
                self.assertEqual(item['multiplicity'], 2)
                self.assertAlmostEqual(item['d'], 11.34/l)
                sf = 2*(ff['Mn']*mn+ff['Mg']*(1.-mn)) + 2*ff['Na']*.67*(-1)**(l//2)
                sf += 4*ff['O']*np.cos(2*np.pi*l*z)
                self.assertAlmostEqual(item['f2'], sf**2, places=8)

    def test_holdout_cannot_affect_projection_or_normalization(self):
        p = nickel()
        d = np.linspace(1.6, 2.2, 1151)
        train = (d<1.7) | (d>1.82)
        errors = np.linspace(.1, .16, len(d))
        signal = cubic_signal(d, 3.51, 10., 4, [(3,8),(4,6)], .0022)
        obs = 1.e-6*signal + .3 + .007*np.sin(30.*d)
        def run(y):
            br = B.Bragg(p, 'neutron', d, y, errors, dict(profile='tof', train=train))
            return br.evaluate(p.start, dict(bragg_eta=.2))
        first, second = run(obs), run(obs+1.e4*~train)
        self.assertGreater(first['scales']['p1'], 0.)
        for k in ['bkg','calc']:
            np.testing.assert_array_equal(first[k], second[k])
        np.testing.assert_array_equal(first['residual'][train], second['residual'][train])
        target = (first['calc']-obs)/errors/np.linalg.norm((obs/errors)[train])
        np.testing.assert_allclose(first['residual'], target)
        self.assertGreater(np.linalg.norm(second['residual'][~train]), 10.)

    def test_axial_width_limits_and_area(self):
        u = np.array([0., 1., .5])
        d = np.full_like(u, 2.)
        w = B._width(d, u, dict(strain_ab=.003, strain_c=.004, bragg_res=.001,
                                 size_ab=0., size_c=100.))
        self.assertAlmostEqual(w[0], 2.*np.sqrt(8*np.log(2)*(.003**2+.001**2)))
        self.assertAlmostEqual(w[1]**2, 4.*8*np.log(2)*(.004**2+.001**2)+(.9*4/100)**2)
        self.assertAlmostEqual(w[2]**2, .5*(w[0]**2+w[1]**2))
        x = np.linspace(1., 3., 20001)
        for eta in [0., .42, 1.]:
            y = B._profile(x, d[:1], w[:1], np.array([7.]), eta)
            self.assertAlmostEqual(np.trapezoid(y, x), 7., places=8)

    def test_invalid_mask_or_axis(self):
        p = nickel()
        d = np.linspace(1., 3., 100)
        with self.assertRaises(ValueError):
            B.Bragg(p, 'neutron', d[::-1], d, None, {})
        with self.assertRaises(ValueError):
            B.Bragg(p, 'neutron', d, d, None, dict(train=d>3))
        with self.assertRaises(ValueError):
            B.Bragg(p, 'neutron', d, d, np.zeros_like(d), {})
        with self.assertRaises(ValueError):
            B.Bragg(p, 'neutron', d, d, None, {}).evaluate(p.start, dict(bragg_res=0.))
