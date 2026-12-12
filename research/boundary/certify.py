"""All-frequency certificate for one scalar example. Python integers only at run time
in the interval loop. No floating-point samples enter the proof.
"""
from fractions import Fraction as F
from math import isqrt

S = 10**16
BINS = 128
DEPTH = 24


def tau_intervals():
    # ln(4) = 4 atanh(1/3). Bound the positive remainder by a geometric series.
    terms = 20
    lower = sum(F(4, (2*j+1)*3**(2*j+1)) for j in range(terms))
    upper = lower + F(4, (2*terms+1)*3**(2*terms+1))*F(9, 8)
    low = F("1.3802695723157803")
    return [(low, low), (lower, upper)]


def geometry(u):
    """Exact N² and floor(S sqrt(Sigma N²)) for u in [0,1]."""
    a, r = F(7, 10), F(12, 5)
    b = r*r + a*a
    omega = 2*a*r/(b*b-a*a*(b-2*r))
    v = 1-u*u
    sigma = b-a*a*v
    n2 = 1-omega**2*b*v-2*r*(1-a*omega*v)**2/sigma
    # N² is concave in v. Its derivative at 0 is already strictly negative.
    if -omega**2*b - 2*r*(a*a/b**2-2*a*omega/b) >= 0 or n2 <= 0:
        raise ArithmeticError("invalid clock bounds")
    return n2, isqrt((S*S*sigma*n2)//1)


def mass(u, j):
    """Integral of u^(2j) (1-u²)² from 0 to u."""
    k = 2*j+1
    return u**k/k - 2*u**(k+2)/(k+2) + u**(k+4)/(k+4)


def angular_bins(tau, count):
    edges = [F(i, count) for i in range(count+1)]
    geo = [geometry(u) for u in edges]
    cells = []
    norm_lo, norm_hi = [0]*3, [0]*3
    for i, (left, right) in enumerate(zip(edges, edges[1:])):
        (n0, a0), (n1, a1) = geo[i:i+2]
        z0 = (S*n0*tau[0]**2)//1
        z1 = (S*n1*tau[1]**2)//1 + 1
        # Common denominator for the three exact polynomial masses.
        weights = []
        for j in range(3):
            val = (mass(right, j)-mass(left, j)) * (315*count**9)
            if val.denominator != 1 or val <= 0:
                raise ArithmeticError("unexpected angular mass")
            lo, hi = val.numerator*a0, val.numerator*(a1+1)
            weights.append((lo, hi))
            norm_lo[j] += lo
            norm_hi[j] += hi
        cells.append((z0, z1, weights))
    return cells, norm_lo, norm_hi


def enclose(data, m, d):
    """Average z/[(p-(1-p)z)² + .0049 p(1-p)z], p in [m/d,(m+1)/d]."""
    cells, norm_lo, norm_hi = data
    low, high = [0]*len(norm_lo), [0]*len(norm_hi)
    # Denominator scaled by 10000*d²*S². Bound p and 1-p separately.
    scale = 10000*d*d*S*S
    f0, f1 = 49*m*(d-m-1)*S, 49*(m+1)*(d-m)*S
    for z0, z1, weights in cells:
        a = m*S-(d-m)*z1
        b = (m+1)*S-(d-m-1)*z0
        denom0 = 10000*max(a, -b, 0)**2 + f0*z0
        denom1 = 10000*max(a*a, b*b) + f1*z1
        if denom0 == 0:
            return None
        # z0,z1 already scaled by S, so bounds below are in units of 1/S.
        lo, hi = z0*scale//denom1, z1*scale//denom0 + 1
        for j, (wl, wh) in enumerate(weights):
            low[j] += wl*lo
            high[j] += wh*hi
    return ([x//n for x, n in zip(low, norm_hi)],
            [x//n+1 for x, n in zip(high, norm_lo)])


def certify(count=BINS, max_depth=DEPTH):
    models = [angular_bins(t, count) for t in tau_intervals()]
    todo = [(0, 0)]
    leaves = deepest = 0
    slack = None
    while todo:
        m, depth = todo.pop()
        d = 1 << depth
        a, b = [enclose(model, m, d) for model in models]
        # A pattern in either class beats some pattern in the other.
        if a is not None and b is not None:
            gap = min(max(a[0])-min(b[1]), max(b[0])-min(a[1]))
            if gap > 0:
                slack = gap if slack is None else min(slack, gap)
                deepest = max(deepest, depth)
                leaves += 1
                continue
        if depth >= max_depth:
            raise ArithmeticError(f"unresolved interval [{m}/{d}, {m+1}/{d}]")
        todo.extend([(2*m, depth+1), (2*m+1, depth+1)])
    return leaves, deepest, slack


def two_mode_witness():
    """Power gap at q=0.6526 for l=2,3 only. Cross term vanishes by parity."""
    q = F("0.6526")
    p = q*q/(1+q*q)
    d = 2**28
    a, b = [enclose(angular_bins(t, 2048), (p*d)//1, d) for t in tau_intervals()]
    # Exact DEMO parameters and baseline-minus-power contrast.
    y, gamma, g = F(1, 4), F(1, 20), F(1, 40)
    width = gamma + g/(1+y)
    if width**2 != F(49, 10000):
        raise ArithmeticError("inconsistent example")
    factor = 4*g*(gamma*(1-y*y)-y*g)/(1+y)**4
    gap = F(min(b[0][:2])-max(a[1][:2]), S) * factor*p*(1-p)
    if gap <= F(1, 10000):
        raise ArithmeticError("two-mode gap not certified")
    return gap


def fixed_shape_witness(count=4096):
    """Strict form bounds including all interference for one shared L=4 profile."""
    y, gamma, g = F(1, 4), F(1, 20), F(1, 40)
    baseline = ((1-y)/(1+y))**2
    factor = 4*g*(gamma*(1-y*y)-y*g)/(1+y)**4
    # Bound the variation of local power at the second probe over all latitudes.
    c0, c1, q2 = F(".6441"), F(".668"), F(".662")
    for t0, t1 in tau_intervals():
        if not c0**2 < geometry(0)[0]*t0**2 or not geometry(1)[0]*t1**2 < c1**2:
            raise ArithmeticError("center range")
    width2 = (gamma + g/(1+y))**2
    z = max((q2/c-c/q2)**2 for c in (c0, c1))
    if factor*z/(width2*(width2+z)) >= F(".130"):
        raise ArithmeticError("variation bound")
    for tau, threshold, sign in zip(tau_intervals(), [F(".15505"), F(".15525")], [-1, 1]):
        data = angular_bins(tau, count)
        _, norm_lo, norm_hi = data
        # Lower bounds on signed, normalized moments of score minus threshold.
        bounds = [sign*(baseline-threshold)]*3
        upper = bounds[1]
        for q, weight in [(F(".626"), F(".57")), (F(".662"), F(".43"))]:
            p = q*q/(1+q*q)
            lo, hi = enclose(data, p.numerator, p.denominator)
            for j in range(3):
                bounds[j] -= sign*weight*factor*p*(1-p)*F((hi if sign > 0 else lo)[j], S)
            upper -= sign*weight*factor*p*(1-p)*F((lo if sign > 0 else hi)[1], S)
        # Undo normalization. Odd and even sectors decouple. The even
        # determinant needs an upper bound on the positive cross moment.
        if min(bounds) <= 0 or bounds[0]*bounds[2]*norm_lo[0]*norm_lo[2] <= (upper*norm_hi[1])**2:
            raise ArithmeticError("unresolved fixed-illumination form")


if __name__ == "__main__":
    fixed_shape_witness()
    print("PASS: fixed l=2,3,4 profile score gap > 0.00020")
    two_mode_witness()
    print("PASS: l=2,3 power gap > 0.0001 at q=0.6526")
    leaves, depth, slack = certify()
    print(f"PASS: {leaves} frequency intervals, max depth {depth}, "
          f"min directed slack >= {slack}/{S} in rescaled units")
