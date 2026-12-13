"""13 December 2026. Exact separation for the two synthetic probes.

Bound weighted angular integrals with linear interpolation, then prove
positivity of two six-dimensional forms. See GATE.md for the error proof.
"""

from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))


from research.boundary import certify


PROBES = (F(".626"), F(".662"))
COUNT = 4096
RATIO = F("1.098")
WEIGHT = F(".567819")
# Coefficients selected by exploratory numerical optimization. Each limit
# below is subsequently checked over the whole admitted illumination class.
LIMITS = (F(".1548518"), F(".1548522"))
PENALTIES = (F("3.607"), F("3.193"))
NU = F(".04288")
S = certify.S


def weighted_power(q, z0, z1, h):
    """Enclose H times local reflected power at one interpolation node.

    The squared center is in [z0,z1]/S and H is in [h,h+1]/S.
    """
    Q = int(q*q*S)
    if Q != q*q*S:
        raise ArithmeticError("inexact probe")
    low = 10000*max(z0-Q, Q-z1, 0)**2 + 49*Q*z0
    high = 10000*max((z0-Q)**2, (Q-z1)**2) + 49*Q*z1
    # P = 9/25 - (416/25) Q z / (10000 (Q-z)^2 + 49 Q z).
    bottom = h*(9*low - 416*Q*z1)//(25*low)
    top = (h+1)*(9*high - 416*Q*z0)//(25*high) + 1
    if not (0 < bottom <= top <= bottom+S//10**12):
        raise ArithmeticError("unresolved node")
    return bottom


def cell_weights(i, n):
    """Integrate linear basis functions against v² u^(2j) on cell i.

    The common integer scale 2520 n^9 handles powers 0,2,...,8.
    """
    left, right = [], []
    for k in range(0, 9, 2):
        scale = 2520*n**(8-k)
        mass = ((i+1)**(k+1)-i**(k+1))*scale//(k+1)
        first = ((i+1)**(k+2)-i**(k+2))*scale//(k+2)
        left.append((i+1)*mass - first)
        right.append(first - i*mass)

    def weighted(row):
        return [row[j]-2*row[j+1]+row[j+2] for j in range(3)]

    return weighted(left), weighted(right)


@lru_cache(maxsize=2)
def moments(n=COUNT):
    """Integrate interpolants of H, then H P_a, H P_b for each clock."""
    taus = certify.tau_intervals()
    sums = [[0]*3 for _ in range(5)]
    for i in range(n+1):
        n2, h = certify.geometry(F(i, n))
        node = [h]
        for t0, t1 in taus:
            z0, z1 = (S*n2*t0*t0)//1, (S*n2*t1*t1)//1+1
            node.extend(weighted_power(q, z0, z1, h) for q in PROBES)
        if i:
            l, r = cell_weights(i-1, n)
            for row, x, y in zip(sums, prev, node):
                for j in range(3):
                    row[j] += l[j]*x + r[j]*y
        prev = node
    scale = 2520*n**9*S
    return tuple(tuple(F(value, scale) for value in row) for row in sums)


def errors(n):
    """Uniform errors on H and H P including nodal rounding."""
    return (F(1, 10**12) + F(1, 32*n*n),
            F(1, 10**12) + F(50, 8*n*n))


def overlap_loss():
    """Rational upper bound on 1 - |<x,y>| for normalized probe fields."""
    d = (PROBES[1]-PROBES[0])/2
    cos_lo = 1 - d*d/2
    sin_hi = d - d**3/6 + d**5/120
    return (RATIO**2*sin_hi**2 - d*d + d**4/12)/(2*cos_lo)


def positive(matrix):
    """Positive pivots of exact Schur complements certify Hermitian positivity."""
    while matrix:
        pivot = matrix[0][0]
        if pivot <= 0:
            return False
        matrix = [[a-b*row[0]/pivot for a, b in zip(row[1:], matrix[0][1:])]
                  for row in matrix[1:]]
    return True


def gram(row, col, values):
    """Even weight on [-1,1]. Drop a common factor of two."""
    degree = row+col
    return 0 if degree % 2 else values[degree//2]


def check_gate(n=COUNT):
    values = moments(n)
    err_h, err_p = errors(n)
    bare = [certify.mass(F(1), j) for j in range(3)]
    for i, sign in enumerate((1, -1)):
        lam, nu = PENALTIES[i], -sign*NU
        cap = (sign*LIMITS[i]-lam*overlap_loss())/2
        error = (abs(cap)+abs(nu)+lam)*err_h + max(WEIGHT, 1-WEIGHT)*err_p

        def entry(m, k):
            a, j = divmod(m, 3)
            b, l = divmod(k, 3)
            h = gram(j, l, values[0])
            if a != b:
                return -lam*h/2
            p = gram(j, l, values[1+2*i+a])
            weight = WEIGHT if a == 0 else 1-WEIGHT
            bias = nu if a == 0 else -nu
            return ((cap-bias+lam/2)*h - sign*weight*p
                    - error*gram(j, l, bare))

        if not positive([[entry(m, k) for k in range(6)] for m in range(6)]):
            raise ArithmeticError(f"unresolved score for candidate {i}")


if __name__ == "__main__":
    check_gate()
    print("PASS  T=1, B/m0 <= 1.098, S0 < 0.1548518 and S1 > 0.1548522")
