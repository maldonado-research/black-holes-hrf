"""13 December 2026. Finite causal pulses matching two synthetic scalar powers.

The certificate uses rational arithmetic. The separate numerical replay
integrates the reflected field over all angles, including interference.
"""

from fractions import Fraction as F
from pathlib import Path
import sys

import numpy as np

if not __package__:  # Allow direct execution from any working directory.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from research.causal import gate
from research.boundary import certify
from research.boundary.response import DEMO, TAU, clock


PROBES = gate.PROBES
TARGETS = (F(".21"), F(".0824"))
WIDTH = F(".001")  # Duration is one. Pulse supports are [0,w], [1-w,1].
# Rows are hypotheses, columns are probes. Each bracket is verified below.
BRACKETS = (
    ((F("7.2418"), F("7.2423")), (F("6.9671"), F("6.9675"))),
    ((F("1.4449"), F("1.4451")), (F("1.5213"), F("1.5214"))),
)
SIN_LIMIT = F(".00831")
COST_LIMIT = F("1.102")


def quadratic(moments, k):
    return moments[0] + 2*k*moments[1] + k*k*moments[2]


def verify_bracket(norm, power, error, target, bracket):
    """Prove a strict sign change in the unnormalized power residual."""
    residual = [p-target*m for p, m in zip(power, norm)]
    lo = [x-e for x, e in zip(residual, error)]
    hi = [x+e for x, e in zip(residual, error)]

    def sign(k):
        if quadratic(lo, k) > 0:
            return 1
        if quadratic(hi, k) < 0:
            return -1
        raise ArithmeticError("unresolved endpoint sign")

    left, right = bracket
    if not (0 < left < right and sign(left) != sign(right)):
        raise ArithmeticError("root not bracketed")


def certify_pulses(count=gate.COUNT):
    """Check the power matches exist and the displayed L1 cap suffices."""
    moments = gate.moments(count)
    eh, ep = gate.errors(count)
    bare = [certify.mass(F(1), j) for j in range(3)]
    lo = [m-eh*b for m, b in zip(moments[0], bare)]
    hi = [m+eh*b for m, b in zip(moments[0], bare)]
    for i, brackets in enumerate(BRACKETS):
        for j, (target, bracket) in enumerate(zip(TARGETS, brackets)):
            error = [(ep+target*eh)*b for b in bare]
            verify_bracket(moments[0], moments[1+2*i+j], error, target, bracket)
        # Gram determinant of v and v*u² in the surface flux norm.
        a, b = brackets
        distance = max(abs(x-y) for x in a for y in b)
        sin2 = distance**2*(hi[0]*hi[2] - lo[1]**2)
        sin2 /= quadratic(lo, a[0])*quadratic(lo, b[0])
        if not 0 < sin2 < SIN_LIMIT**2:
            raise ArithmeticError("unresolved angle bound")

    # Both shapes are nonnegative, hence cos(beta) >= 1 - sin²(beta).
    half_sin2 = SIN_LIMIT**2 / (2*(2-SIN_LIMIT**2))
    h = (PROBES[1]-PROBES[0])*(1-WIDTH)/4
    z = (PROBES[1]-PROBES[0])*WIDTH/4
    if not 0 < z < h < 1:
        raise ArithmeticError("outside trigonometric bounds")
    cost2 = 1/(1-h*h/2)**2 + half_sin2/(h-h**3/6)**2
    cost2 /= (1-z*z/6)**2
    if cost2 >= COST_LIMIT**2:
        raise ArithmeticError("unresolved pulse cost")
    return cost2


def pulse_areas(x, y):
    """Integrated vector coefficients before applying the common carrier."""
    delta = float(PROBES[1]-PROBES[0])
    w = float(WIDTH)
    h, z = delta*(1-w)/4, delta*w/4
    even = (x+y)/(2*np.cos(h))
    odd = (y-x)/(2j*np.sin(h))
    return np.array([even-odd, even+odd]) / (2*np.sinc(z/np.pi))


def spectrum(areas, q):
    """Exact box integrals with the exp(+i q t) transform convention."""
    w = float(WIDTH)
    q = np.asarray(q)
    offset = q - float(sum(PROBES)/2)
    carrier = np.exp(0.5j*q)*np.sinc(offset*w/(2*np.pi))
    phase = np.exp(0.5j*offset*(1-w))
    return carrier[..., None]*(phase.conj()[..., None]*areas[0] +
                               phase[..., None]*areas[1])


def replay(index, order=128):
    """Solve for the two shapes and recompute both normalized powers."""
    u, w = np.polynomial.legendre.leggauss(order)
    v = 1-u*u
    n = clock(v)
    flux = w*n*np.sqrt(2.4**2+.7**2*u*u)

    def norm(field):
        return np.sqrt(abs(field)**2 @ flux)

    probes = np.asarray(PROBES, float)
    reflection = DEMO.reflection(probes[:, None]/(TAU[index]*n))
    shapes, roots = [], []
    for r, target, bracket in zip(reflection, TARGETS, BRACKETS[index]):
        integrand = flux*v*v*(abs(r)**2-float(target))
        coeffs = [integrand @ (u**4), 2*(integrand @ (u*u)), integrand.sum()]
        a, b = map(float, bracket)
        k, = [z.real for z in np.roots(coeffs) if np.isreal(z) and a < z.real < b]
        roots.append(k)
        field = v*(1+k*u*u)
        shapes.append(field/norm(field))

    areas = pulse_areas(*shapes)
    incident = spectrum(areas, probes)
    amplitudes = norm(incident)
    powers = (norm(incident*reflection)/amplitudes)**2
    return np.array(roots), norm(areas).sum(), amplitudes, powers


if __name__ == "__main__":
    certify_pulses()
    print("PASS  T=1, both amplitudes 1, L1 cost below 1.102")
    for i in range(2):
        roots, cost, amplitudes, powers = replay(i)
        np.testing.assert_allclose(amplitudes, 1, atol=1e-13, rtol=0)
        np.testing.assert_allclose(powers, np.asarray(TARGETS, float), atol=1e-13, rtol=0)
        print(f"tau{i}  k={roots}  cost={cost:.9f}  powers={powers}")
