"""13 December 2026. Exact one-bin angular tests for the synthetic scalar port."""

from fractions import Fraction as F
from itertools import zip_longest
from math import comb
from pathlib import Path
import sys

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from research.boundary.certify import tau_intervals


# Polynomials in x = cos²(theta), ascending powers, rational coefficients.
def scale(p, a):
    return tuple(a*c for c in p)


def add(p, q):
    return tuple(a+b for a, b in zip_longest(p, q, fillvalue=0))


def mul(p, q):
    out = [F(0)]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return tuple(out)


def evaluate(p, x):
    return sum(a*x**i for i, a in enumerate(p))


def positive(p, depth=12):
    """Strict positivity on [0,1] by Bernstein bounds and midpoint subdivision."""
    if not p or any(not isinstance(a, (F, int)) for a in p):
        raise TypeError("an exact nonempty rational polynomial is required")
    n = len(p)-1
    coeff = [sum(F(comb(i, j), comb(n, j))*p[j] for j in range(i+1))
             for i in range(n+1)]

    def check(row, remaining):
        if min(row) > 0:
            return 1
        if remaining == 0 or min(row[0], row[-1]) <= 0:
            raise ArithmeticError("strict positivity not certified")
        left, right = [row[0]], [row[-1]]
        while len(row) > 1:
            row = [(a+b)/2 for a, b in zip(row, row[1:])]
            left.append(row[0])
            right.append(row[-1])
        return check(left, remaining-1) + check(right[::-1], remaining-1)

    return check(coeff, depth)


def geometry():
    """Numerator and denominator of N² for the boundary example."""
    a, r = F(7, 10), F(12, 5)
    b = r*r + a*a
    omega = 2*a*r/(b*b-a*a*(b-2*r))
    sigma = (r*r, a*a)
    term = (1-a*omega, a*omega)
    w = omega**2*b
    return add(mul((1-w, w), sigma), scale(mul(term, term), -2*r)), sigma


def residual(weight, threshold, ratio):
    """Polynomial with the sign of W|r|² - threshold, ratio = adjusted tau/q."""
    n, v = geometry()
    u = scale(n, ratio**2)
    diff = add(u, scale(v, -1))
    uv = mul(u, v)
    denom = add(mul(diff, diff), scale(uv, F(49, 10000)))
    return add(mul(add(scale(weight, F(9, 25)), (-threshold,)), denom),
               scale(mul(weight, uv), -F(416, 250000)))


# q, W, sign of z-1 for z=(center/q)^2, two rows of (tau0, tau1) bounds.
QUADRATIC = (F(".626"), (F(1), F("-.620"), F(".255")), 1,
             ((F(".1743"), F(".1795")), (F(".17531"), F(".17759"))))
AFFINE = (F(".73"), (F(".949"), F(".051")), -1,
          ((F(".31837"), F(".31769")), (F(".31806"), F(".31790"))))
ERROR = F(1, 5000)


def certify(probe, error=ERROR):
    q, weight, side, bounds = probe
    if not isinstance(error, (F, int)) or not 0 <= error < 1:
        raise ValueError("use an exact relative error in [0,1)")
    levels = bounds[0 if error == 0 else 1]
    n, v = geometry()
    for p in (n, v, weight):
        positive(p)
    stretch = (1+error)/(F(1)-error)
    leaves = []
    for i, (lo, hi) in enumerate(tau_intervals()):
        ratios = (lo/q/stretch, hi/q*stretch)
        # Verify the entire uncertainty range stays on one side of resonance.
        for ratio in ratios:
            positive(scale(add(scale(n, ratio**2), scale(v, -1)), side))
        # tau0 uses the largest z, tau1 the smallest, on either branch.
        p = residual(weight, levels[i], ratios[1-i])
        leaves.append(positive(scale(p, (2*i-1)*side)))
    low, high = sorted(levels)
    if side*(levels[1]-levels[0]) <= 0:
        raise ArithmeticError("no positive gap")
    return (low+high)/2, (high-low)/2, leaves


def crossing(probe, target, points):
    """At twice the declared errors, bracket the same score in both models."""
    q, weight, side, _ = probe
    if len(points) != 2 or not all(isinstance(x, (F, int)) and 0 <= x <= 1 for x in points):
        raise ValueError("two exact latitudes in [0,1] required")
    stretch = (1+2*ERROR)/(1-2*ERROR)
    n, v = geometry()
    positive(n)
    positive(v)
    for i, interval in enumerate(tau_intervals()):
        for tau in interval:
            ratio = tau/q*(stretch if i == 0 else 1/stretch)
            positive(scale(add(scale(n, ratio**2), scale(v, -1)), side))
            p = residual(weight, target, ratio)
            for sign, x in zip((-1, 1), points):
                if sign*evaluate(p, x) <= 0:
                    raise ArithmeticError("target not bracketed")


def ratio_test():
    """Certify under unknown common positive gain and relative gain drift."""
    for probe in (QUADRATIC, AFFINE):
        certify(probe)
    u, l = QUADRATIC[3][1]
    v, k = AFFINE[3][1]
    drift = F(".006")
    threshold = F(".5549")
    left, right = (1+drift)*u/v, (1-drift)*l/k
    if not left < threshold < right:
        raise ArithmeticError("unresolved ratio at this differential calibration")
    return left, threshold, right


if __name__ == "__main__":
    print("Common-gain ratio bounds", *(float(x) for x in ratio_test()))
    for example in (QUADRATIC, AFFINE):
        for err in (F(0), ERROR):
            threshold, radius, cells = certify(example, err)
            print(f"q={float(example[0]):.3f}, scale errors {float(err):.2%}, "
                  f"threshold {float(threshold):.5f}, radius {float(radius):.5f}, "
                  f"Bernstein cells {cells}")
    crossing(QUADRATIC, F(".176"), (F(0), F(1, 2)))
    crossing(AFFINE, F(".3179"), (F(1), F(1, 2)))
    print("PASS: each single score admits an overlap at 0.04% errors")
