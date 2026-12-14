"""Exact tests on transfer.csv. Standard library only, no ODE error claim."""
import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path
import sys

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from research.causal.angular import positive


TABLE = Path(__file__).with_name("transfer.csv")
SCALE = 10**12
GRID = (578, 602, 626, 650, 674, 698)
# Number of modes, strict lower and upper gaps, tangent for an upper witness,
# lower singular value bound for each individual response matrix.
CASES = ((2, ".003498", ".003499", ".001414", ".33"),
         (3, ".000704", ".000705", ".002592", ".051"))


def scaled(value):
    n = F(value)*SCALE
    if n.denominator != 1:
        raise ValueError("table must be on the declared decimal grid")
    return int(n)


def load(path=TABLE):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    data = {(int(r["q_milli"]), int(r["clock"]), int(r["ell"])):
            (scaled(r["real"]), scaled(r["imag"])) for r in rows}
    if len(data) != len(rows) or set(data) != {
            (q, i, ell) for q in GRID for i in range(2) for ell in range(2, 5)}:
        raise ValueError("unexpected transfer table")
    return data


def matrices(data, d, grid):
    return tuple([[data[q, i, ell] for ell in range(2, 2+d)] for q in grid]
                 for i in (0, 1))


# Laurent polynomials map an integer exponent to a Gaussian integer pair.
ZERO = (0, 0)


def accumulate(poly, k, x, y):
    a, b = poly.get(k, ZERO)
    poly[k] = (a+x, b+y)


def block(a, b, gap=F(0), floor=F(0)):
    """Scaled Gram matrix for ||D A x + B y||² - gap² ||A x||².

    For separate rank checks, pass B with zero columns and use floor to
    subtract floor² times the identity in unscaled response units.
    """
    d = len(a[0])
    width = d+len(b[0])
    scale = (gap.denominator*floor.denominator)**2
    out = [[{} for _ in range(width)] for _ in range(width)]
    for j, (left, right) in enumerate(zip(a, b, strict=True)):
        row = left+right
        for r, (x, y) in enumerate(row):
            for c, (u, v) in enumerate(row):
                k = j*((c < d)-(r < d))
                w = int(scale*(1-gap**2)) if r < d and c < d else scale
                accumulate(out[r][c], k, w*(x*u+y*v), w*(x*v-y*u))
    if floor:
        for j in range(width):
            accumulate(out[j][j], 0, -int(scale*floor**2)*SCALE**2, 0)
    return out


def det(matrix):
    """Exact signed sum over permutations, grouped by columns used."""
    sums = {0: {0: (1, 0)}}
    for row in matrix:
        new = {}
        for used, prev in sums.items():
            for j, entry in enumerate(row):
                if used & (1 << j):
                    continue
                target = new.setdefault(used | (1 << j), {})
                sign = (-1)**((used >> (j+1)).bit_count())
                for k, (x, y) in entry.items():
                    for h, (u, v) in prev.items():
                        accumulate(target, k+h, sign*(x*u-y*v), sign*(x*v+y*u))
        sums = new
    return {k: value for k, value in next(iter(sums.values())).items() if value != ZERO}


def check_at_one(matrix):
    for n in range(1, len(matrix)+1):
        p = det([row[:n] for row in matrix[:n]])
        if sum(x for x, _ in p.values()) <= 0 or sum(y for _, y in p.values()):
            raise ArithmeticError("leading minor failed at z=1")


def chart(poly, sign):
    """(1+t²)^h det evaluated at z=±(1+it)/(1-it), ascending powers."""
    h = max(map(abs, poly), default=0)
    out = {}
    for k, (x, y) in poly.items():
        for a in range(h+k+1):
            for b in range(h-k+1):
                weight = comb(h+k, a)*comb(h-k, b)*(-1)**b*sign**abs(k)
                u, v = ((x, y), (-y, x), (-x, -y), (y, -x))[(a+b) % 4]
                accumulate(out, a+b, weight*u, weight*v)
    if any(y for _, y in out.values()):
        raise ArithmeticError("determinant must be real on the circle")
    return [out.get(j, ZERO)[0] for j in range(2*h+1)]


def check_gap(a, b, lower):
    matrix = block(a, b, gap=lower)
    check_at_one(matrix)
    p = det(matrix)
    leaves = []
    for sign in (1, -1):
        c = chart(p, sign)
        # Map t in [-1,1] to t=2x-1 for the Bernstein test.
        coeff = [2**j*sum((-1)**(k-j)*comb(k, j)*c[k] for k in range(j, len(c)))
                 for j in range(len(c))]
        leaves.append(positive(coeff, depth=40))
    return leaves


def upper_witness(a, b, upper, t):
    c = chart(det(block(a, b, gap=upper)), 1)
    if sum(v*t**j for j, v in enumerate(c)) >= 0:
        raise ArithmeticError("no negative determinant at upper witness")


def rank(a, floor=F(0)):
    check_at_one(block(a, [[] for _ in a], floor=floor))


def certify(data):
    for d, lo, hi, t, floor in CASES:
        grid = GRID[1:-1] if d == 2 else GRID
        a, b = matrices(data, d, grid)
        for matrix in (a, b):
            rank(matrix, F(floor))
            for j in range(len(grid)):
                rank(matrix[:j]+matrix[j+1:])  # survives any single row deletion
        duration, noise = (F(3), F(".0002")) if d == 2 else (F(".8"), F(".00005"))
        pulse = (F(grid[-1]-grid[0], 1000)*duration)**2/32
        room = F(lo)/2 - pulse - noise
        # Entrywise modulus <= 10^-7 implies spectral norm <= sqrt(N d)*10^-7.
        if room <= 0 or room**2*F(floor)**2 <= (1+pulse)**2*len(grid)*d*F("1e-14"):
            raise ArithmeticError("pulse error allowance exceeds the half-gap")
        leaves = check_gap(a, b, F(lo))
        upper_witness(a, b, F(hi), F(t))
        print(f"PASS {d} modes, {len(grid)} bins: {lo} < gap < {hi}, "
              f"chart leaves {leaves}, sigma_min > {floor}")
    for matrix in matrices(data, 3, GRID[1:-1]):
        rank(matrix)
    print("PASS four bins with three modes and all one-row deletions admit exact matches")


if __name__ == "__main__":
    certify(load())
