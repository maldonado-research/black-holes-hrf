"""13 December 2026. Check the rational separation and angular integration."""

from fractions import Fraction as F
import unittest

import numpy as np

if __package__:
    from . import gate
else:
    import gate

from research.boundary.response import DEMO, TAU, clock


class GateTests(unittest.TestCase):
    def test_separation_and_coarse_failure(self):
        gate.check_gate()
        with self.assertRaises(ArithmeticError):
            gate.check_gate(32)

    def test_overlap_loss_is_outward(self):
        d = .018
        actual = (float(gate.RATIO)**2*np.sin(d)**2 - 4*np.sin(d/2)**2)/(2*np.cos(d))
        self.assertGreater(float(gate.overlap_loss()), actual)
        self.assertLess(float(gate.overlap_loss())-actual, 1e-12)

    def test_interpolation_weights_integrate_linear_functions(self):
        n = 7
        for j in range(3):
            for degree in (0, 1):
                total = 0
                for i in range(n):
                    left, right = gate.cell_weights(i, n)
                    self.assertGreater(min(*left, *right), 0)
                    total += left[j]*i**degree + right[j]*(i+1)**degree
                k = 2*j+degree+1
                expected = F(1, k)-F(2, k+2)+F(1, k+4)
                self.assertEqual(F(total, 2520*n**(9+degree)), expected)

    def test_against_direct_quadrature(self):
        u, w = np.polynomial.legendre.leggauss(160)
        v = 1-u*u
        n = clock(v)
        h = n*np.sqrt(2.4**2+.7**2*u*u)
        bare = w*v*v/2
        basis = bare*np.array([np.ones_like(u), u*u, u**4])
        values = [h]
        for tau in TAU:
            for q in gate.PROBES:
                values.append(h*abs(DEMO.reflection(float(q)/(tau*n)))**2)
        reference = np.array(values) @ basis.T
        count = 128
        interpolated = np.array(gate.moments(count), float)
        h_error, p_error = gate.errors(count)
        error = np.array([h_error]+[p_error]*4, float)[:, None]*basis.sum(axis=1)
        self.assertTrue(np.all(abs(interpolated-reference) < error))


if __name__ == "__main__":
    unittest.main()
