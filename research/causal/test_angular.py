"""Regression tests for the synthetic angular power certificate."""

from fractions import Fraction as F
from math import log, sqrt
import unittest

if __package__:
    from . import angular as model
else:
    import angular as model

from research.boundary.certify import geometry


class AngularTests(unittest.TestCase):
    def test_bernstein_subdivision(self):
        # (x-1/2)^2 + .01 is positive despite a negative middle coefficient.
        p = (F(".26"), -1, 1)
        with self.assertRaises(ArithmeticError):
            model.positive(p, depth=0)
        self.assertEqual(model.positive(p), 2)
        for c in [F(".25"), F(".24")]:
            with self.assertRaises(ArithmeticError):
                model.positive((c, -1, 1))
        with self.assertRaises(TypeError):
            model.positive((0.26, -1, 1))

    def test_port_identity(self):
        # Independent complex impedance calculation versus cleared polynomials.
        for probe in (model.QUADRATIC, model.AFFINE):
            q, weight, _, _ = probe
            for tau in (F("1.3802695723157803"), F.from_float(log(4))):
                num = model.residual(weight, F(0), tau/q)
                neg = model.residual(weight, F(1), tau/q)
                for i in range(17):
                    u = F(i, 16)
                    x = u*u
                    a, b = model.evaluate(num, x), model.evaluate(neg, x)
                    s = -1j*float(q/tau)/sqrt(geometry(u)[0])
                    y = .25 + .025*s/(s*s+.05*s+1)
                    w = 1-.620*float(x)+.255*float(x)**2 if q < .7 else .949+.051*float(x)
                    self.assertAlmostEqual(float(a/(a-b)), w*abs((1-y)/(1+y))**2,
                                           delta=1e-13)

    def test_thresholds(self):
        for probe, error, mid, radius in (
            (model.QUADRATIC, 0, ".17690", ".00260"),
            (model.QUADRATIC, model.ERROR, ".17645", ".00114"),
            (model.AFFINE, 0, ".31803", ".00034"),
            (model.AFFINE, model.ERROR, ".31798", ".00008"),
        ):
            self.assertEqual(model.certify(probe, error)[:2], (F(mid), F(radius)))

    def test_common_gain(self):
        left, threshold, right = model.ratio_test()
        self.assertLess(left, threshold)
        self.assertLess(threshold, right)
        for gain in (F(1, 1000), F(1000)):
            for clock, direction in ((0, -1), (1, 1)):
                a = model.QUADRATIC[3][1][clock]*gain
                b = model.AFFINE[3][1][clock]*gain
                self.assertGreater(direction*(a/b-threshold), 0)

    def test_error_and_calibration_controls(self):
        for probe in (model.QUADRATIC, model.AFFINE):
            with self.assertRaises(ArithmeticError):
                model.certify(probe, 2*model.ERROR)
            q, _, side, bounds = probe
            with self.assertRaises(ArithmeticError):
                model.certify((q, (F(1),), side, bounds), 0)
        model.crossing(model.QUADRATIC, F(".176"), (0, F(1, 2)))
        model.crossing(model.AFFINE, F(".3179"), (1, F(1, 2)))


if __name__ == "__main__":
    unittest.main()
