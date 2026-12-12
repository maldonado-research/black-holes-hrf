"""A fixed-shape ambiguity for the two powers at q=.626,.662 with l up to 5."""

from fractions import Fraction as F
from itertools import product

if __package__:
    from .certify import S, enclose, geometry, tau_intervals
else:
    from certify import S, enclose, geometry, tau_intervals


def primitive(i, n, k):
    """Exact integrals on [0,i/n] of the squared odd and even patterns,
    multiplied by the common denominator 3465 n^11.
    """
    def moment(j):
        return sum(c*(3465//d)*i**d*n**(11-d)
                   for c, d in ((1, j+1), (-2, j+3), (1, j+5)))

    return moment(2) - 2*k*moment(4) + k*k*moment(6), moment(0)


def segment(tau, k, n):
    """Endpoint boxes for v u(1-k u²) and v, v=1-u², in rescaled coordinates."""
    cells = []
    lo, hi = [0, 0], [0, 0]
    z0, h0 = geometry(0)
    prev = primitive(0, n, k)
    for i in range(1, n+1):
        z1, h1 = geometry(F(i, n))
        cur = primitive(i, n, k)
        weights = []
        for j in range(2):
            mass = cur[j] - prev[j]
            if mass <= 0:
                raise ArithmeticError("nonpositive angular mass")
            lower, upper = mass*h0, mass*(h1+1)
            weights.append((lower, upper))
            lo[j] += lower
            hi[j] += upper
        cells.append(((S*z0*tau[0]**2)//1, (S*z1*tau[1]**2)//1+1, weights))
        z0, h0, prev = z1, h1, cur

    # At each frequency actual power is a common invertible affine transform
    # of the enclosed quantity. Segment intersection is unchanged.
    boxes = [[], []]
    d = 1 << 48
    for q in (F(".626"), F(".662")):
        p = q*q/(1+q*q)
        lower, upper = enclose((cells, lo, hi), (d*p)//1, d)
        for j in range(2):
            boxes[j].append((lower[j], upper[j]))
    return [list(product(*box)) for box in boxes]


def orientation(a, b, c):
    """Signed double area is affine in each coordinate, so check all vertices."""
    values = [(x1-x0)*(y2-y0)-(y1-y0)*(x2-x0)
              for (x0,y0), (x1,y1), (x2,y2) in product(a,b,c)]
    if min(values) > 0:
        return 1
    if max(values) < 0:
        return -1
    raise ArithmeticError("unresolved orientation")


def pair_witness(n=4096):
    t0, t1 = tau_intervals()
    a, b = segment(t0, 3, n)
    c, d = segment(t1, 1, n)
    if (orientation(a,b,c) == orientation(a,b,d) or
            orientation(c,d,a) == orientation(c,d,b)):
        raise ArithmeticError("segments do not cross")


if __name__ == "__main__":
    pair_witness()
    print("PASS: fixed l=2..5 shapes can match both powers at .626 and .662")
