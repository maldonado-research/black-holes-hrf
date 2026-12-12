"""Independent balance checks for a real scalar on a rotating timelike tube.

Conventions: G = c = M = 1, signature (-+++), outward (increasing r) normal,
positive rates into the surface, and harmonics exp(i m phi - i omega t).
"""

import unittest

import numpy as np


Y0, COUPLING, GAMMA, W0 = 0.18, 1.4, 0.38, 2.3
R, A, OMEGA, M_MODE = 1.9, 0.8, 0.2, 2
DELTA = R**2 - 2 * R + A**2


def metric(theta):
    """Kerr metric in Boyer-Lindquist order (t, r, theta, phi)."""
    sigma = R**2 + A**2 * np.cos(theta)**2
    b = np.sin(theta)**2
    g = np.diag([-1.0, sigma / DELTA, sigma, (R**2 + A**2) * b])
    v = np.array([1, 0, 0, -A * b])
    return g + (2 * R / sigma) * np.outer(v, v)


def stress_rates(theta, omega, lapse):
    """Time-average the full canonical stress tensor at one latitude."""
    g = metric(theta)
    inverse = np.linalg.inv(g)
    normal = np.array([0, 1 / np.sqrt(g[1, 1]), 0, 0])
    field = np.sin(theta)**2
    s = -1j * (omega - M_MODE * OMEGA) / lapse
    oscillator = np.sqrt(COUPLING) * s * field / (s**2 + GAMMA * s + W0**2)
    normal_derivative = Y0 * s * field + np.sqrt(COUPLING) * s * oscillator
    gradient = np.array([-1j * omega * field, normal_derivative / normal[1],
                         np.sin(2 * theta), 1j * M_MODE * field])
    phases = np.exp(2j * np.pi * np.arange(16) / 16)
    samples = (phases[:, None] * gradient).real
    product = samples.T @ samples / len(samples)
    stress = product - 0.5 * g * np.trace(inverse @ product)
    # Inward Killing fluxes for energy, angular momentum, and helical energy.
    generators = np.array([[1, 0, 0, 0], [0, 0, 0, -1], [1, 0, 0, OMEGA]])
    return normal @ stress @ generators.T


class BalanceTests(unittest.TestCase):
    def test_proper_time_storage(self):
        # The implicit midpoint rule balances quadratic storage exactly.
        step = 0.005
        drive = np.repeat([1.0, -0.2, 0.0], [150, 50, 600])
        for y, gamma in [(Y0, GAMMA), (0.0, 0.0)]:
            q = v = work = heat = 0.0
            powers = []
            for u in drive:
                vm = (v + step * (np.sqrt(COUPLING) * u - W0**2 * q) / 2) / (
                    1 + step * gamma / 2 + (step * W0 / 2)**2)
                q, v = q + step * vm, 2 * vm - v
                traction = y * u + np.sqrt(COUPLING) * vm
                powers.append(traction * u)
                work += step * powers[-1]
                heat += step * (y * u**2 + gamma * vm**2)
                storage = 0.5 * (v**2 + W0**2 * q**2)
                self.assertAlmostEqual(work, storage + heat, delta=2e-13)
            self.assertLess(min(powers), 0)  # Stored energy can return.
            self.assertGreater(storage, 0)
            self.assertEqual(heat > 0, gamma > 0)

    def test_timelike_and_area(self):
        self.assertGreater(R, 1 + np.sqrt(1 - A**2))
        # Sigma N² decreases with b = sin²(theta) for 0 <= A Omega <= 1.
        self.assertTrue(0 <= A * OMEGA <= 1)
        lower = DELTA * (1 - A * OMEGA)**2 - (A - (R**2 + A**2) * OMEGA)**2
        self.assertGreater(lower, 0)
        chi = np.array([1, 0, 0, OMEGA])
        for theta in np.linspace(0.03, np.pi - 0.03, 41):
            g = metric(theta)
            lapse = np.sqrt(-chi @ g @ chi)
            b = np.sin(theta)**2
            bound = DELTA * (1 - A * OMEGA * b)**2 - b * (A - (R**2 + A**2) * OMEGA)**2
            self.assertAlmostEqual(g[2, 2] * lapse**2, bound)
            self.assertGreaterEqual(bound, lower)
            u_cov = g @ chi / lapse
            rest = (g + np.outer(u_cov, u_cov))[2:, 2:]
            tube = g[np.ix_([0, 2, 3], [0, 2, 3])]
            measure = np.sqrt(DELTA * g[2, 2]) * np.sin(theta)
            self.assertAlmostEqual(np.sqrt(-np.linalg.det(tube)), measure)
            self.assertAlmostEqual(lapse * np.sqrt(np.linalg.det(rest)), measure)

    def test_signed_rates(self):
        # Identical quadrature nodes isolate flux algebra from integration error.
        nodes, weights = np.polynomial.legendre.leggauss(40)
        for omega in (0.25, 0.4, 0.8):
            k = omega - M_MODE * OMEGA
            actual = np.zeros(3)
            integral = 0.0
            for x, weight in zip(nodes, weights):
                theta = np.arccos(x)
                g = metric(theta)
                lapse = np.sqrt(-g[0, 0] - 2 * OMEGA * g[0, 3] - OMEGA**2 * g[3, 3])
                tube = g[np.ix_([0, 2, 3], [0, 2, 3])]
                area = 2 * np.pi * weight * np.sqrt(-np.linalg.det(tube)) / np.sin(theta)
                actual += area * stress_rates(theta, omega, lapse)
                nu = k / lapse
                loss = Y0 + COUPLING * GAMMA * nu**2 / ((W0**2 - nu**2)**2 + (GAMMA * nu)**2)
                rest = 2 * np.pi * weight * np.sqrt(DELTA * (R**2 + A**2 * x**2)) / lapse
                integral += rest * loss * (1 - x**2)**2
            expected = 0.5 * k * np.array([omega, M_MODE, k]) * integral
            np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-13)
            self.assertEqual(np.sign(actual[0]), np.sign(k))
            self.assertEqual(np.sign(actual[1]), np.sign(k))
            self.assertGreaterEqual(actual[2], 0)


if __name__ == "__main__":
    unittest.main()
