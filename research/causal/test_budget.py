"""Verify the two-frequency budget with independent source constructions."""
from fractions import Fraction
import math
import unittest

import numpy as np

if __package__:
    from .budget import min_ratio, sine_cap
else:
    from budget import min_ratio, sine_cap


def ray_sine(x, y):
    u = x / np.linalg.norm(x)
    v = y / np.linalg.norm(y)
    return np.linalg.norm(v - u*np.vdot(u, v))


class BudgetTests(unittest.TestCase):
    def test_edges(self):
        self.assertEqual(min_ratio(0, 0), 1)
        self.assertEqual(min_ratio(.1, 0), math.inf)
        self.assertEqual(sine_cap(4, 0), 0)
        self.assertEqual(sine_cap(1, 2), 0)
        self.assertEqual(sine_cap(2, 5), 1)
        self.assertAlmostEqual(min_ratio(1, 4), math.sqrt(2))
        self.assertAlmostEqual(sine_cap(2, 1e-10), math.sqrt(3)*5e-11,
                               delta=1e-24)
        for fn, x, span in ((min_ratio, 1.01, 2), (min_ratio, .2, -1),
                            (sine_cap, .9, 1), (sine_cap, 2, math.inf)):
            with self.assertRaises(ValueError):
                fn(x, span)

    def test_two_pulse_witnesses(self):
        # Solve the complex Fourier system directly, including carrier phases.
        for span in (.1, .45, 1.6, math.pi, 8.0):
            for h in (.01, .37, .9, 1.0):
                r = math.sqrt(1 - h*h)
                half_arc = min(span/2, math.acos(r / (1+h)))
                times = span/2 + np.array([-half_arc, half_arc])
                matrix = np.exp(1j * np.outer([.626, 1.626], times))
                rays = np.array([[1, 0], [r, 1j*h]], dtype=complex)
                rays[1] *= np.exp(1j*span/2)
                pulses = np.linalg.solve(matrix, rays)
                ratio = np.linalg.norm(pulses, axis=1).sum()
                self.assertAlmostEqual(ratio, min_ratio(h, span), delta=1e-13)
                self.assertAlmostEqual(sine_cap(ratio, span), h, delta=1e-13)
                self.assertAlmostEqual(ray_sine(*(matrix @ pulses)), h)

    def test_integrable_optimum(self):
        # A uniform density on [-d,d] has centered characteristic value sinc(d).
        # Two orthogonal coefficient vectors keep the source norm constant.
        d = 1.25
        rho = math.sin(d)/d
        u, w = np.polynomial.legendre.leggauss(64)
        t = d * (1+u)
        z = np.exp(1j*d*u)
        source = np.column_stack([np.ones_like(t), z.conj()])
        source *= np.exp(-1j*.626*t[:, None]) / (2*d)
        x, y = np.exp(1j * np.outer([.626, 1.626], t)) @ ((w*d)[:, None]*source)
        budget = (w*d) @ np.linalg.norm(source, axis=1)
        floor = min(np.linalg.norm(x), np.linalg.norm(y))
        h = (1-rho**2) / (1+rho**2)
        self.assertAlmostEqual(ray_sine(x, y), h)
        self.assertAlmostEqual(budget/floor, min_ratio(h, 2*d))

    def test_random_sources_and_angular_measurement(self):
        rng = np.random.default_rng(821)
        for span in (.02, .6, 3, 7):
            for _ in range(25):
                times = rng.uniform(0, span, 8)
                p = rng.normal(size=(8, 3, 2))
                pulses = p[..., 0] + 1j*p[..., 1]
                x, y = np.exp(1j * np.outer([.626, 1.626], times)) @ pulses
                cost = np.linalg.norm(pulses, axis=1).sum()
                floor = min(np.linalg.norm(x), np.linalg.norm(y))
                h = ray_sine(x, y)
                self.assertLessEqual(h, sine_cap(cost/floor, span)+1e-13)
                q = np.linalg.qr(rng.normal(size=(16, 3)))[0]
                a, b = (abs(q @ v / np.linalg.norm(v))**2 for v in (x, y))
                self.assertLessEqual(.5*abs(a-b).sum(), h+1e-13)

    def test_l4_margin(self):
        # Rational proof in BUDGET.md, independent of floating point trig.
        d = Fraction(9, 10000)
        cap = Fraction(156, 100000)
        self.assertLess(3*d*d/(1-d*d/2), cap**2)
        self.assertEqual(Fraction(".00010") - Fraction(".0559")*cap,
                         Fraction(".000012796"))
        self.assertAlmostEqual(sine_cap(2, .036*.05), .001558845305924,
                               delta=1e-15)
        self.assertLess(sine_cap(2, .036*.054), .0017)
        self.assertGreater(sine_cap(2, .036*.055), .0017)


if __name__ == "__main__":
    unittest.main()
