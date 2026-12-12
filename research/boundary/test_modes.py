"""Cross-check the finite-mode examples and computer-assisted inequalities."""
import unittest
import numpy as np

if __package__:
    from . import modes, certify, match, pair
else:
    import modes
    import certify
    import match
    import pair


class AngularTests(unittest.TestCase):
    def test_envelopes(self):
        q = modes.FREQUENCIES
        for limit in (2, 3, 4):
            a = modes.ranges(q, limit)
            b = modes.ranges(q, limit, 192)
            np.testing.assert_allclose(a, b, atol=2e-14, rtol=0)
            if limit > 2:
                self.assertTrue(np.all(a[..., 0] <= previous[..., 0] + 1e-14))
                self.assertTrue(np.all(a[..., 1] >= previous[..., 1] - 1e-14))
            previous = a
        gap = modes.separation(modes.ranges(q, 3))
        self.assertTrue(np.all(gap[:2] < 0))
        self.assertAlmostEqual(gap[2], .0001737896032, delta=1e-12)
        self.assertTrue(np.all(modes.separation(previous) < 0))

    def test_parity_witness(self):
        bound = certify.two_mode_witness()
        numerical = modes.separation(modes.ranges([modes.PROBE], 3))[0]
        self.assertLess(.0001, bound)
        self.assertLess(bound, numerical)

    def test_smooth_coherent_match(self):
        q = np.geomspace(.01, 30, 1501)
        weights, powers = match.match(q)
        self.assertTrue(np.all(weights > 0))
        self.assertGreater(np.ptp(weights[:, 0, 0]), .1)
        self.assertGreater(np.ptp(powers[:, 0]), .3)
        np.testing.assert_allclose(powers[:, 0], powers[:, 1], atol=2e-14, rtol=0)

    def test_fixed_profile_score(self):
        certify.fixed_shape_witness()
        a, b = modes.forms([.626, .662], 4)
        eig = np.linalg.eigvalsh(.57*a+.43*b)
        self.assertLess(eig[0, -1], .15505)
        self.assertGreater(eig[1, 0], .15525)
        # Allow independent profiles and the linear score ranges overlap again.
        loose = .57*np.linalg.eigvalsh(a)+.43*np.linalg.eigvalsh(b)
        self.assertGreater(loose[0, -1], loose[1, 0])

    def test_four_mode_pair(self):
        pair.pair_witness()
        # Solve independently using Gaussian quadrature.
        # Use explicit shapes in u instead of relying on a particular QR sign.
        u, w = np.polynomial.legendre.leggauss(96)
        n = modes.clock(1-u*u)
        w *= n*np.sqrt(2.4**2+.7**2*u*u)*(1-u*u)**2
        segments = []
        for tau, k in zip(modes.TAU, (3, 1)):
            power = modes.DEMO.power(np.array([.626, .662])[:, None]/(tau*n))
            odd = w*(u*(1-k*u*u))**2
            segments.append((power @ odd/odd.sum(), power @ w/w.sum()))
        (a, b), (c, d) = segments
        x, y = np.linalg.solve(np.column_stack((b-a, c-d)), c-a)
        self.assertTrue(0 < x < 1 and 0 < y < 1)
        np.testing.assert_allclose(a+x*(b-a), c+y*(d-c), atol=1e-14, rtol=0)

    def test_whole_axis(self):
        self.assertGreater(certify.certify()[2], 0)
        with self.assertRaises(ArithmeticError):
            certify.certify(max_depth=1)


if __name__ == "__main__":
    unittest.main()
