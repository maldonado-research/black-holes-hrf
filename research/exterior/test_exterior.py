"""Regression and adversarial controls for the synthetic Kerr comparison."""
import unittest
from fractions import Fraction as F

import numpy as np
from numpy.linalg import norm
from scipy.special import obl_cv

from research.exterior import bound, delay, experiment as ex, kerr
from research.exterior.fit import fit


class Propagation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models = [kerr.exterior(q/1000, kerr.FINE) for q in (*ex.GRID, 730)]
        cls.pairs = [model.pair() for model in cls.models]

    def test_angular(self):
        for m in self.models:
            p = m.modes
            np.testing.assert_allclose(p.T@(m.weights[:, None]*p), np.eye(p.shape[1]),
                                       atol=2e-13, rtol=0)
            np.testing.assert_allclose(m.view(-m.u), p*(-1)**np.arange(p.shape[1]), atol=3e-13)
            for j, a in enumerate(m.eig):
                self.assertLess(abs(a - obl_cv(2, j+2, kerr.A*m.omega)), 3e-12)

    def test_flux_reciprocity_and_residual(self):
        for m, pair in zip(self.models, self.pairs):
            self.assertLess(max(abs(m.raw_flux_error[:3])), 2e-11)
            for r in pair:
                s, f = r.far, r.trace
                self.assertLess(norm(s.T-s), 1e-13)
                self.assertLess(norm(s[::2, 1::2]), 1e-13)
                self.assertLess(norm(s, 2), 1+1e-13)
                loss = m.omega*(np.eye(len(s))-s.conj().T@s)
                self.assertLess(norm(loss-m.q*f.conj().T@r.projected.real@f), 2e-13)
                self.assertLess(norm(m.modes.T@(m.weights[:, None]*r.residual)), 1e-12)
                self.assertLess(norm(np.sqrt(m.weights[:, None])*r.residual, 2), 2.1e-6)

    def test_same_input_bounds(self):
        for m, (a, b) in zip(self.models, self.pairs):
            diff = b.far-a.far
            self.assertLess(norm(diff, 2), float(bound.AMPLITUDE))
            identity = -m.q/(2*m.omega)*b.trace.T@(b.projected-a.projected)@a.trace
            self.assertLess(norm(diff-identity), 1e-13)
            power = b.far.conj().T@b.far-a.far.conj().T@a.far
            self.assertLess(norm(power, 2), float(bound.POWER))

    def test_power_overlap(self):
        for i, limits in [(2, (.17430, .17950)), (-1, (.31837, .31769))]:
            a, b = [ex.sky_power(self.models[i], r) for r in self.pairs[i]]
            sign = 1 if i == 2 else -1
            self.assertLess(sign*(a[0]-limits[0]), 0)
            self.assertGreater(sign*(b[0]-limits[1]), 0)
            self.assertLess(max(a[3], b[3]), min(a[4], b[4]))
            if i == 2:
                np.testing.assert_allclose([a[1], b[1]], [.03816774954, .05173146244],
                                           atol=2e-10, rtol=0)

    def test_committed_table_and_refinement(self):
        for j, q in enumerate(ex.GRID):
            fine = ex.transfer(self.models[j], self.pairs[j])
            np.testing.assert_allclose(ex.read()[j], fine, atol=2e-11, rtol=0)
            base = kerr.exterior(q/1000)
            np.testing.assert_allclose(ex.transfer(base, base.pair()), fine, atol=3e-9, rtol=0)

    def test_domain(self):
        for q in [0., -.6, .9, float("nan")]:
            with self.assertRaises(ValueError):
                kerr.exterior(q)


class Delay(unittest.TestCase):
    def test_rational_brackets(self):
        delay.certify(delay.load())

    def test_negative_controls(self):
        a, b = delay.matrices(delay.load(), 2, delay.GRID[1:-1])
        with self.assertRaises(ArithmeticError):
            delay.check_gap(a, a, F(".00001"))
        with self.assertRaises(ArithmeticError):
            delay.check_gap(a, b, F(".0035"))
        with self.assertRaises(ArithmeticError):
            delay.upper_witness(a, b, F(".00349"), F(".001414"))
        with self.assertRaises(ValueError):
            delay.scaled(".0000000000001")

    def test_chart_against_complex_gram(self):
        for d, lo, hi, _, _ in delay.CASES:
            grid = delay.GRID[1:-1] if d == 2 else delay.GRID
            a, b = delay.matrices(delay.load(), d, grid)
            left, right = [np.array([[complex(*v)/delay.SCALE for v in row] for row in m])
                           for m in (a, b)]
            for gap in [F(lo), F(hi)]:
                p = delay.det(delay.block(a, b, gap=gap))
                h = max(map(abs, p))
                scale = (gap.denominator*delay.SCALE)**(4*d)
                for sign in (1, -1):
                    c = delay.chart(p, sign)
                    for t in (F(-1), F(-1, 4), F(1, 3), F(1)):
                        z = sign*(1+1j*float(t))/(1-1j*float(t))
                        m = np.c_[z**np.arange(len(a))[:, None]*left, right]
                        gram = m.conj().T@m
                        gram[:d, :d] *= 1-float(gap)**2
                        actual = sum(v*t**j for j, v in enumerate(c))/(1+t*t)**h/scale
                        self.assertAlmostEqual(float(actual), np.linalg.det(gram).real,
                                               delta=1e-10*abs(float(actual))+1e-21)

    def test_exact_alias_dimensions(self):
        for section, d in [(slice(1, 5), 3), (slice(1, 4), 2), (slice(5), 3)]:
            a, b = ex.read()[section, :, :d].transpose(1, 0, 2)
            for phase in [0., .317, np.pi]:
                left = np.exp(1j*phase*np.arange(len(a)))[:, None]*a
                v = np.linalg.svd(np.c_[left, -b])[2][-1].conj()
                self.assertGreater(norm(left@v[:d]), .001)
                self.assertLess(norm(left@v[:d]-b@v[d:]), 1e-13)

    def test_finite_pulse_and_recovery(self):
        for section, d, duration, noise in [(slice(1, 5), 2, 3., .0002),
                                             (slice(None), 3, .8, .00005)]:
            q = np.array(ex.GRID)[section]/1000
            spectrum = np.cos((q-q.mean())*duration/2)
            phase = np.exp(2.7j*np.arange(len(q)))
            matrices = ex.read()[section, :, :d].transpose(1, 0, 2)
            for i, m in enumerate(matrices):
                q0, r0 = np.linalg.qr(m)
                alt = matrices[1-i]
                q1 = np.linalg.qr(alt)[0]
                u = np.exp(.004j*np.arange(len(q)))[:, None]*q0
                v = np.linalg.svd(u-q1@(q1.conj().T@u))[2][-1].conj()
                source = np.linalg.solve(r0, v)
                y = phase*(m@source)
                self.assertLess(fit(y, m)[0], 1e-11)
                noisy = spectrum*phase*((m+1e-7)@source)+noise/np.sqrt(len(q))
                self.assertLess(fit(noisy, m)[0], fit(noisy, alt)[0])
        with self.assertRaises(ValueError):
            fit(np.zeros(4), np.eye(4))

    def test_refitted_envelope(self):
        a, b = ex.read()[:, :, 0].T
        nodes = np.exp(1j*np.array(ex.GRID)*3/1000)
        basis = np.vander(nodes, increasing=True)
        u, v = np.linalg.solve(basis, b), np.linalg.solve(basis, a)
        self.assertGreater(norm(a*b), .1)
        self.assertLess(norm(a*(basis@u)-b*(basis@v)), 1e-9)


if __name__ == "__main__":
    unittest.main()
