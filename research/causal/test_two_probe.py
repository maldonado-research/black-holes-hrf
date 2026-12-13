"""13 December 2026. Regression tests for the two-probe causal source."""

import unittest

import numpy as np

if __package__:
    from . import two_probe as model
else:
    import two_probe as model


class TwoProbeTests(unittest.TestCase):
    def test_rational_certificate(self):
        bound = model.certify_pulses()
        self.assertLess(bound, model.COST_LIMIT**2)
        self.assertGreater(bound, 1)

    def test_coarse_enclosures_fail_closed(self):
        with self.assertRaises(ArithmeticError):
            model.certify_pulses(count=32)

    def test_direct_time_integral(self):
        # Real orthogonal directions and unequal components expose swapped
        # boxes, wrong carrier sign, or missing Fourier phase.
        x = np.array([1., 0.])
        y = np.array([np.cos(.008), np.sin(.008)])
        areas = model.pulse_areas(x, y)
        qa, qb = map(float, model.PROBES)
        q = np.array([qa, qb, 0., 2., 23.])
        nodes, weights = np.polynomial.legendre.leggauss(16)
        width = float(model.WIDTH)
        direct = np.zeros((len(q), 2), complex)
        for start, area in zip([0., 1-width], areas):
            t = start + width*(nodes+1)/2
            source = np.exp(-.644j*(t-.5))[:, None]*area/width
            direct += np.exp(1j*np.outer(q, t)) @ (source*weights[:, None]*width/2)
        np.testing.assert_allclose(direct, model.spectrum(areas, q),
                                   rtol=0, atol=2e-14)
        expected = np.exp(.5j*q[:2, None])*np.array([x, y])
        np.testing.assert_allclose(direct[:2], expected, rtol=0, atol=2e-14)

    def test_power_and_budget(self):
        for i in range(2):
            for order in (96, 192):
                roots, cost, amplitudes, powers = model.replay(i, order)
                self.assertTrue(1 < cost < float(model.COST_LIMIT))
                self.assertNotAlmostEqual(*roots)
                np.testing.assert_allclose(amplitudes, 1, rtol=0, atol=1e-13)
                np.testing.assert_allclose(powers, [.21, .0824], rtol=0, atol=1e-13)


if __name__ == "__main__":
    unittest.main()
