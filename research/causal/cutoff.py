"""Exact interval certificate for the finite-duration example. Standard library.

All polynomials use ascending powers. Fractions are exact. The root-moment
integrals omit their common factor sqrt(P[0]) or sqrt(D[0]) as in PROOF.md.
"""
from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True)
class Box:
    lo: F
    hi: F

    def __post_init__(self):
        if self.hi < self.lo:
            raise ValueError("empty interval")

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        return Box(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Box(min(products), max(products))

    def __truediv__(self, other):
        if other.lo <= 0:
            raise ValueError("need a positive denominator")
        return self * Box(1/other.hi, 1/other.lo)

    def mid(self):
        return float((self.lo+self.hi)/2)


def convolve(a, b, zero=F(0)):
    result = [zero]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] = result[i+j] + x*y
    return result


def geometry():
    r, a = F(12, 5), F(7, 10)
    B = r*r+a*a
    omega = 2*a*r/(B*B-a*a*(B-2*r))
    D = [r*r, a*a]
    # P = D*(1 - omega² B (1-x)) - 2r*(1 - a omega (1-x))²
    p = convolve(D, [1-omega**2*B, omega**2*B])
    v = [1-a*omega, a*omega]
    P = [t-2*r*s for t, s in zip(p, convolve(v, v))]
    # Check the hypotheses of the complex continuation argument.
    pole = -D[0]/D[1]
    if not (min(P) > 0 and P[1]*D[0] > P[0]*D[1] and
            P[0]+P[1]*pole+P[2]*pole**2 < 0):
        raise ArithmeticError("geometry assumptions violated")
    return P, D


def candidates():
    count = 24
    low = F("1.3802695723157803")
    log4 = sum(F(4, (2*j+1)*3**(2*j+1)) for j in range(count))
    tail = F(4, (2*count+1)*3**(2*count+1))*F(9, 8)
    if low >= log4:
        raise ArithmeticError("clock order not certified")
    return Box(low, low), Box(log4, log4+tail)


def root_integral(poly, root, j, order):
    """Integral on u in [0,1] of x^j(1-x)² poly(x) sqrt(root(x)/root(0))."""
    if order < 2 or order % 2:
        raise ValueError("need a positive even truncation order")
    h = [F(0)] + [a/root[0] for a in root[1:]]
    if min(h) < 0 or sum(h) >= 1 or min(poly) < 0:
        raise ValueError("outside alternating-series bounds")
    series, term, factor = F(0), list(poly), F(1)
    for k in range(order+2):
        # Integrate exactly. At even order the partial sum is a lower bound.
        integral = sum(8*c / ((2*n+1)*(2*n+3)*(2*n+5))
                       for n, c in enumerate(term, start=j))
        series += factor*integral
        if k == order:
            lo = series
        factor *= (F(1, 2)-k)/(k+1)
        term = convolve(term, h)
    # Enlarge outwards to limit integer sizes in subsequent arithmetic.
    scale = 10**25
    return Box(F((lo*scale)//1, scale), F((series*scale)//1+1, scale))


def endpoints(order=24):
    P, D = geometry()
    DD, PD, PP = [convolve(*pair) for pair in ((D, D), (P, D), (P, P))]
    moments = []
    for j in (0, 1):
        mass = root_integral(PD, P, j, order)
        a = root_integral(DD, P, j, order)/mass
        c = root_integral(PP, P, j, order)/mass
        r = root_integral(PP, D, j, order)/mass
        s = root_integral(PD, D, j, order)/mass
        moments.append((a, c, r, s))
    # Coordinates are polynomials in w=q². The first coordinate has
    # the common positive factor sqrt(D[0]/P[0]) removed.
    return [([tau*r, -s/tau], [tau*tau*c, Box(F(0), F(0)), a/(tau*tau)])
            for tau in candidates() for a, c, r, s in moments]


def difference(a, b):
    return [x-y for x, y in zip(a, b)]


def orientation(a, b, c):
    dx, dy = difference(b[0], a[0]), difference(b[1], a[1])
    ex, ey = difference(c[0], a[0]), difference(c[1], a[1])
    zero = Box(F(0), F(0))
    return difference(convolve(dx, ey, zero), convolve(dy, ex, zero))


def certificate(order=24):
    a, b, c, d = endpoints(order)
    rows = [[-v for v in orientation(c, d, b)], orientation(c, d, a),
            orientation(a, b, d), [-v for v in orientation(a, b, c)]]
    if any(len(row) != 4 or min(box.lo for box in row) <= 0 for row in rows):
        raise ArithmeticError("strict sign of every coefficient required")
    return rows


if __name__ == "__main__":
    rows = certificate()
    print("PASS: all 16 coefficient intervals are strictly positive")
    for i, row in enumerate(rows):
        print(f"H{i//2}{i%2}:", *(f"{x.mid():.10g}" for x in row))
    print("Smallest lower endpoint (rounded):", float(min(x.lo for row in rows for x in row)))
    print("Largest enclosure width:", float(max(x.hi-x.lo for row in rows for x in row)))
