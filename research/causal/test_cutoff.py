"""Independent controls for the compact-time counterexample."""
from fractions import Fraction as F
from math import sqrt
import unittest

import numpy as np

if __package__:
    from . import coherent as model, cutoff
else:
    import coherent as model
    import cutoff


class CompactTests(unittest.TestCase):
    def test_polynomial_clock(self):
        P, D = cutoff.geometry()
        self.assertEqual(P, [F(25056, 19975), F(3035256, 15960025), F(69629, 12768020)])
        for v in (P, D):
            self.assertLess(sum(v[1:])/v[0], F(".16"))
        b, c = -2*P[1]*D[1]+4*P[2]*D[0], P[1]**2-4*P[0]*P[2]
        self.assertLess(b*b-4*D[1]**2*c, 0)

    def test_sign_enclosures(self):
        with self.assertRaises(ArithmeticError):
            cutoff.certificate(2)
        rows = cutoff.certificate()
        for row in rows:
            for value in row:
                self.assertGreater(value.lo, F("3.19e-10"))
                self.assertLess(value.hi-value.lo, F("4.2e-26"))
        for column in zip(*rows):
            diff = column[0]+column[1]-column[2]-column[3]
            self.assertLessEqual(diff.lo, 0)
            self.assertGreaterEqual(diff.hi, 0)

    def test_moments_from_direct_quadrature(self):
        # Reconstruct the first coordinate in physical units and integrate
        # the moments directly from the scalar clock, without a root expansion.
        u, w = np.polynomial.legendre.leggauss(128)
        a, r = .7, 2.4
        omega = 2*a*r/((r*r+a*a)**2-a*a*(r*r+a*a-2*r))
        v = 1-u*u
        sigma = r*r+a*a*u*u
        lapse = np.sqrt(1-omega**2*v*(r*r+a*a)-2*r*(1-a*omega*v)**2/sigma)
        P, D = cutoff.geometry()
        for index, (first, second) in enumerate(cutoff.endpoints()):
            n = model.TAU[index//2]*lapse
            weights = w*v**2*lapse**3*sigma**2.5*u**(2*(index%2))
            weights /= weights.sum()
            expected = [weights@n, -weights@(1/n), weights@(n*n), weights@(1/n**2)]
            actual = [v.mid()*sqrt(float(D[0]/P[0])) for v in first]
            actual.extend([second[0].mid(), second[2].mid()])
            np.testing.assert_allclose(actual, expected, atol=2e-14, rtol=0)

    def test_full_gram_both_frequency_signs(self):
        grid = np.geomspace(.01, 30, 1501)
        for order in (64, 112):
            pin, pref, cross, _ = model.measurements(np.r_[-grid, 0., grid], order)
            self.assertTrue(np.all(pin > 0))
            np.testing.assert_allclose(pin[0], pin[1], rtol=5e-13, atol=0)
            for a, b in (pref, cross):
                np.testing.assert_allclose(a, b, atol=2e-14, rtol=0)
            self.assertTrue(np.all(abs(cross)**2 <= pref+1e-14))

    def test_finite_history(self):
        # Independent compact beta envelope, with derivatives through order
        # five and no endpoint impulses. Integrate its drive in time directly.
        u, flux, coefficients = model.synthesis(48)
        t, w = np.polynomial.legendre.leggauss(64)
        pulse = np.polynomial.Polynomial([1., 0., -1.])**6
        duration = 16.
        half = duration/2
        q = np.array([-.662, .4, .626, .662, .73])
        derivatives = np.array([(1j/half)**j*pulse.deriv(j)(t) for j in range(6)])
        histories = derivatives.T @ coefficients
        fourier = half*w*np.exp(1j*q[:, None]*half*(t+1))
        expected = model.signals(q, 48)[2]*(fourier@pulse(t))[:, None]
        np.testing.assert_allclose(fourier@histories, expected, atol=3e-16, rtol=0)

    def test_angular_control(self):
        _, pref, _, weighted = model.measurements([.626])
        self.assertAlmostEqual(pref[0, 0], .21390045, places=7)
        self.assertLess(weighted[0, 0], .17430)
        self.assertGreater(weighted[1, 0], .17950)
        u, flux, inc, out = model.signals([.626])
        # Swapping the incident fields while retaining the same port law
        # breaks the equality. The construction depends on independent fits.
        swapped = (abs(inc[1]*out[0]/inc[0])**2 @ flux)/(abs(inc[1])**2 @ flux)
        self.assertGreater(abs(swapped[0]-pref[0, 0]), .005)


if __name__ == "__main__":
    unittest.main()
