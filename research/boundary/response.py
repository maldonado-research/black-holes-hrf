"""Dimensionless synthetic rotating scalar surface, with angular frequencies.

Run from this directory with Python and NumPy. No observational inputs.
"""
from dataclasses import dataclass
from math import isfinite, log, sinh, sqrt

import numpy as np


@dataclass(frozen=True)
class Material:
    """y, damping gamma/omega0 and coupling g/omega0 in the note."""
    y: float
    damping: float
    coupling: float

    def __post_init__(self):
        if not all(map(isfinite, (self.y, self.damping, self.coupling))):
            raise ValueError("non-finite material")
        if self.y < 0 or self.damping <= 0 or self.coupling < 0:
            raise ValueError("outside passive domain")

    @property
    def width(self):
        return self.damping + self.coupling / (1 + self.y)

    @property
    def baseline(self):
        return ((1 - self.y) / (1 + self.y))**2

    @property
    def contrast(self):
        y, d, g = self.y, self.damping, self.coupling
        return 4*g*(d*(1-y*y)-y*g) / ((1+y)**4 * self.width**2)

    def reflection(self, x):
        """Complex outgoing/incoming port amplitude, x = (omega-m*Omega)/center."""
        p = -1j*np.asarray(x)
        impedance = self.y + self.coupling*p / (1 + self.damping*p + p*p)
        return (1 - impedance) / (1 + impedance)

    def power(self, x):
        """Analytic line in log frequency, x positive."""
        x = np.asarray(x)
        if np.any(x <= 0):
            raise ValueError("positive frequency ratio required")
        return self.baseline - self.contrast / (1 + ((x - 1/x)/self.width)**2)


def clock(v, r=2.4, a=0.7, omega=None):
    """Kerr M=1, v=sin(theta)^2, default rigid equatorial ZAMO rate."""
    if abs(a) >= 1 or r <= 1 + sqrt(1 - a*a):
        raise ValueError("subextremal exterior required")
    v = np.asarray(v)
    if not np.all((0 <= v) & (v <= 1)):
        raise ValueError("invalid sin^2 theta")
    b = r*r + a*a
    if omega is None:
        omega = 2*a*r / (b*b - a*a*(b - 2*r))
    n2 = 1 - omega**2*b*v - 2*r*(1-a*omega*v)**2/(b-a*a*v)
    if not np.all(n2 > 0):
        raise ValueError("surface velocity must be timelike")
    return np.sqrt(n2)


def two_bin_bound(gap, span, min_contrast, widths, h):
    """Lower bound on the absolute power difference, allowing chromatic weights.

    gap and span are natural log lengths. The returned zero means this
    construction certifies no positive margin. Assumes common contrast sign.
    """
    lo, hi = widths
    if not all(map(isfinite, (gap, span, min_contrast, lo, hi, h))):
        raise ValueError("non-finite input")
    if min(gap, span, h) < 0 or not 0 <= min_contrast <= 1 or not 0 < lo <= hi:
        raise ValueError("invalid domain")
    if gap <= span or h <= span/2:
        return 0.0
    near = abs(h - gap/2) + span/2
    far = h + (gap - span)/2
    if far > 100 or lo < 1e-12 or hi > 1e12:
        raise ValueError("outside numerical range of this example")
    u, v = 4*sinh(near)**2, 4*sinh(far)**2
    return min_contrast * min(
        b*b*(v-u)/((b*b+u)*(b*b+v)) for b in (lo, hi)
    )


# v72 historical design benchmark. No measured precision implied.
TAU = (1.3802695723157803, log(4))
GAP = log(TAU[1]/TAU[0])
DEMO = Material(0.25, 0.05, 0.025)


def matched_latitudes():
    """Hold K and delay fixed. Retune latitude to preserve N*tau."""
    first = 0.4
    target = clock(first) * TAU[0] / TAU[1]
    left, right = 0., 1.
    if not clock(right) < target < clock(left):
        raise ValueError("no interior match")
    for _ in range(55):
        mid = (left + right)/2
        if clock(mid) > target:
            left = mid
        else:
            right = mid
    return first, (left + right)/2


def example():
    v = matched_latitudes()
    n = clock(v)
    c = n*np.array(TAU)  # s=K=1
    q = np.geomspace(0.1, 3, 2001)
    error = abs(DEMO.reflection(q/c[0]) - DEMO.reflection(q/c[1]))
    print(f"log gap = {GAP:.12f}, Kerr log span = {log(clock(0)/clock(1)):.12f}")
    print("sin^2(theta) =", *[f"{x:.12f}" for x in v])
    print("centers =", *[f"{x:.12f}" for x in c])
    print(f"max sampled local complex discrepancy = {error.max():.3g}")
    for h in (GAP/2, 0.03):
        bound = two_bin_bound(GAP, 0.002, 0.15, (0.04, 0.12), h)
        print(f"h = {h:.9f}, margin bound ~ {bound:.9g}, "
              f"half-bound ~ {bound/2:.9g}")


if __name__ == "__main__":
    example()
