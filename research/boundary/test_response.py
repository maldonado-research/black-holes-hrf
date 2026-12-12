"""Checks against the complex port, including deliberate failure cases."""
import unittest
from math import exp, log, sqrt

import numpy as np

if __package__:
    from .response import DEMO, GAP, TAU, Material, clock, matched_latitudes, two_bin_bound
else:
    from response import DEMO, GAP, TAU, Material, clock, matched_latitudes, two_bin_bound


def gauss(order, lower, upper):
    x, w = np.polynomial.legendre.leggauss(order)
    return lower + (x+1)*(upper-lower)/2, w*(upper-lower)/2


class Boundary(unittest.TestCase):
    def test_power_and_reality(self):
        x = np.geomspace(1e-5, 1e5, 2001)
        for y in (0., .25, 1., 1.5):
            for g in (0., .025, 2.):
                mat = Material(y, .05, g)
                r = mat.reflection(x)
                np.testing.assert_allclose(abs(r)**2, mat.power(x), atol=2e-14, rtol=0)
                np.testing.assert_array_equal(mat.reflection(-x), r.conj())
                self.assertLessEqual(abs(r).max(), 1+1e-15)
                self.assertAlmostEqual(abs(mat.reflection(0))**2, mat.baseline)

    def test_flat_power_nonconstant_phase(self):
        y, d = .25, .05
        mat = Material(y, d, d*(1-y*y)/y)
        r = mat.reflection(np.geomspace(.1, 10, 501))
        np.testing.assert_allclose(abs(r)**2, mat.baseline, atol=1e-15, rtol=0)
        self.assertGreater(abs(mat.reflection(0) - mat.reflection(1)), 1)
        # Equal incident amplitudes on two patches, retain only symmetric mode.
        a, b = mat.reflection([.98, 1.02])
        self.assertGreater(abs((a-b)/2)**2, .01)
        self.assertAlmostEqual(mat.baseline - abs((a+b)/2)**2, abs((a-b)/2)**2)

    def test_excluded_domains(self):
        for kw in (dict(a=1), dict(r=1.6), dict(omega=1.)):
            with self.assertRaises(ValueError):
                clock(1., **kw)
        with self.assertRaises(ValueError):
            Material(0., -.01, 1.)
        with self.assertRaises(ValueError):
            two_bin_bound(.1, .01, .2, (.05, .01), .02)

    def test_kerr_alias(self):
        n = clock(np.linspace(0, 1, 2001))
        self.assertTrue(np.all(np.diff(n) < 0))
        self.assertGreater(log(n[0]/n[-1]), GAP)
        c = clock(matched_latitudes()) * TAU
        x = np.geomspace(.01, 10, 5001)
        np.testing.assert_allclose(DEMO.reflection(x/c[0]), DEMO.reflection(x/c[1]),
                                   rtol=0, atol=2e-14)

    def test_extended_illumination(self):
        # Independently integrate each angular profile in v, not center space.
        # A compact C^infinity bump in common log center, with Jacobian |d log N/dv|.
        q = np.geomspace(.55, .8, 121)
        spectra = []
        a, r = .7, 2.4
        b = r*r+a*a
        om = 2*a*r/(b*b-a*a*(b-2*r))
        for order in (256, 512):
            v, w = gauss(order, 0., 1.)
            n = clock(v)
            ratio = (1-a*om*v)/(b-a*a*v)
            dn2 = -om*om*b - 2*r*(a*a*ratio**2 - 2*a*om*ratio)
            for tau in TAU:
                z = np.log(n*tau/.6567)/.009
                density = np.zeros_like(z)
                mask = abs(z) < 1
                density[mask] = np.exp(-1/(1-z[mask]**2))
                weights = w*density*(-dn2)/(2*n*n)
                reflected = DEMO.reflection(q[:, None]/(n*tau))
                spectra.append(abs(reflected)**2 @ (weights/weights.sum()))
        self.assertGreater(np.ptp(spectra[0]), .3)
        for spectrum in spectra[:-1]:
            np.testing.assert_allclose(spectrum, spectra[-1], atol=2e-9, rtol=0)

    def test_touching_and_no_margin(self):
        # Choosing log K endpoints differing by GAP absorbs the change in tau.
        self.assertAlmostEqual(TAU[0]*exp(GAP), TAU[1])
        self.assertEqual(two_bin_bound(GAP, GAP, .2, (.04, .12), .03), 0)
        self.assertEqual(two_bin_bound(GAP, .002, 0, (.04, .12), .03), 0)
        self.assertEqual(two_bin_bound(GAP, .002, .2, (.04, .12), .001), 0)

    def test_uniform_two_bin_certificate(self):
        # Vary directions independently at the two frequencies. Invert the
        # y=0 material formulas to hit both exact linewidth endpoints at A=.15.
        span, amin, widths = .002, .15, (.04, .12)
        frac = (1-sqrt(1-amin))/2
        for h in (.0011, GAP/2, .03):
            cert = two_bin_bound(GAP, span, amin, widths, h)
            self.assertGreater(cert, 0.)
            margins = []
            for b in np.linspace(*widths, 41):
                mat = Material(0, b*(1-frac), b*frac)
                for sign in (-1, 1):
                    centers = np.exp(sign*GAP/2 + np.linspace(-span/2, span/2, 51))
                    low = abs(mat.reflection(exp(-h)/centers))**2
                    high = abs(mat.reflection(exp(h)/centers))**2
                    margins.append(np.min(sign*(low[:, None] - high)))
            self.assertAlmostEqual(min(margins), cert, delta=2e-14)

    def test_polarity_and_small_h_controls(self):
        # Upper class, peak instead of dip. A dip classifier gives the wrong sign.
        mat = Material(.25, .05, .3)
        self.assertLess(mat.contrast, 0.)
        self.assertLess(mat.power(exp(-GAP)) - mat.power(1), 0.)
        # Even for a dip, chromatic weights can reverse a too-close comparison.
        h, span = .0005, .002
        far_edge, near_edge = (GAP+span)/2, (GAP-span)/2
        wrong = DEMO.power(exp(-h-near_edge)) - DEMO.power(exp(h-far_edge))
        self.assertLess(wrong, 0.)

    def test_integral_recovery_and_band_bias(self):
        n = clock(np.array([.15, .49, .88]))
        w = np.array([.2, .35, .45])
        w0 = 1.6
        for low, high in ((0, np.pi/2), (.6, .79)):
            t, weights = gauss(384, low, high)
            q = .75*np.tan(t)
            dq = weights*.75/np.cos(t)**2
            r = DEMO.reflection(q[:, None]/(w0*n))
            diff = DEMO.baseline - abs(r)**2 @ w
            estimate = sqrt((dq @ diff) / (dq @ (diff/q**2)) * (w @ (1/n))/(w @ n))
            if low == 0:
                self.assertAlmostEqual(estimate, w0, delta=1e-8)
            else:
                self.assertGreater(abs(estimate - w0), .01)


if __name__ == "__main__":
    unittest.main()
