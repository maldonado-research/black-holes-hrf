"""Checks for the positive-k comparison theorem, including a coupled control."""

from fractions import Fraction as F
from math import asinh, atanh, log, sqrt, tanh
import unittest

import numpy as np

if __package__:
    from . import bound
else:
    import bound

from research.boundary.response import DEMO, TAU


class BoundTests(unittest.TestCase):
    def test_exact_bounds(self):
        bound.certify()
        for name, value in (("eta", ".11585"), ("amplitude", ".05787"), ("power", ".04454")):
            with self.assertRaises(ArithmeticError):
                bound.certify(**{name: F(value)})
        with self.assertRaises(ValueError):
            bound.certify(eta=0.12)

    def test_local_line_peak(self):
        # Recover Y from the original complex reflection function.
        t = np.sinh(log(TAU[1]/TAU[0])/2)
        peak = .4*t/(.0075+4*t*t)
        self.assertLess(peak, float(bound.ETA))
        for lapse in (.46, .48):
            centers = lapse*np.array(TAU)
            q = np.sqrt(np.prod(centers))*np.exp(np.linspace(-2, 2, 801))
            r = DEMO.reflection(q[:, None]/centers)
            y0, y1 = ((1-r)/(1+r)).T
            eta = abs(y1-y0)/np.sqrt(y0.real*y1.real)
            self.assertEqual(eta.argmax(), 400)
            self.assertAlmostEqual(eta.max(), peak, delta=2e-14)

    def test_envelope_extrema(self):
        self.assertEqual(bound.envelopes(0), (0, 0))
        with self.assertRaises(ValueError):
            bound.envelopes(-1)
        for eta in (.001, .1158521, 1., 10.):
            amplitude, power = bound.envelopes(eta)
            self.assertAlmostEqual(amplitude, 2*tanh(asinh(eta/2)/2))
            # Independently solve the stationarity equation by bisection.
            def upper(a):
                return tanh(atanh(a) + asinh(eta/2))
            left, right = 0., 1.
            for _ in range(52):
                a = (left+right)/2
                b = upper(a)
                if a*a + a*b + b*b < 1:
                    left = a
                else:
                    right = a
            self.assertAlmostEqual(power, b*b - a*a, delta=1e-14)

    def test_coupled_flux_and_reciprocity(self):
        # Synthetic radial traces obeying the Wronskian, no Kerr solver.
        # Two angular columns mix three absorbing samples with positive weights.
        modes = np.array([[1., 1.], [1., 0.], [1., -1.]])/np.sqrt([3., 2.])
        weights = np.array([3., 4., 5.])
        omega, k = .8, .65
        d = np.array([.6+.7j, 1.3-.4j])
        e = d*(np.array([.4, -.3])+1j*omega/abs(d)**2)
        x = np.array([1., 2j])/sqrt(5)
        z = np.array([1j, -1.])/sqrt(2)

        def scatter(tau):
            r = DEMO.reflection(k/(tau*np.array([.47, .475, .48])))
            y = (1-r)/(1+r)
            m = modes.T @ np.diag(weights*y) @ modes
            # Direct Robin matching with no use of the resolvent formula.
            s = np.linalg.solve(np.diag(e)+1j*k*m*d,
                                -np.diag(e.conj())-1j*k*m*d.conj())
            f = np.diag(d.conj())+d[:, None]*s
            adj = s.conj().T
            np.testing.assert_allclose(s, s.T, atol=1e-14, rtol=0)
            np.testing.assert_allclose(omega*(np.eye(2)-adj@s),
                                       k*f.conj().T@m.real@f, atol=1e-14, rtol=0)
            return s, f, m

        s0, f0, m0 = scatter(TAU[0])
        s1, f1, m1 = scatter(TAU[1])
        lhs = z.conj()@(s1-s0)@x
        rhs = -k/(2*omega)*(f1@z.conj()).T@(m1-m0)@(f0@x)
        self.assertAlmostEqual(lhs, rhs, delta=1e-14)
        self.assertGreater(abs(lhs), 1e-4)
        loss = (1-np.linalg.norm(s0@x)**2)*(1-np.linalg.norm(s1.conj().T@z)**2)
        self.assertLess(abs(lhs), float(bound.ETA)/2*sqrt(loss))
        self.assertLess(np.linalg.norm(s1-s0, 2), float(bound.AMPLITUDE))
        diff = s1.conj().T@s1-s0.conj().T@s0
        self.assertLess(np.linalg.norm(diff, 2), float(bound.POWER))


if __name__ == "__main__":
    unittest.main()
