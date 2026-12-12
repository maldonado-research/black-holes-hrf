"""Optimize synthetic reflected power over incident scalar spherical modes."""
import numpy as np

if __package__:
    from .response import DEMO, TAU, clock
else:
    from response import DEMO, TAU, clock


PAIR = .469 * np.sqrt(np.prod(TAU)) * np.exp(np.array([-.03, .03]))
PROBE = .6526
FREQUENCIES = np.array([*PAIR, PROBE, PROBE-.0001, PROBE+.0001])


def forms(q, ell_max, order=96):
    """Matrices of total reflected power in an orthonormal incident basis."""
    if not 2 <= ell_max < order:
        raise ValueError("need 2 <= ell_max < quadrature order")
    u, w = np.polynomial.legendre.leggauss(order)
    n = clock(1-u*u)
    flux = w*n*np.sqrt(2.4**2 + .7**2*u*u)
    # At m=2, scalar Y_lm span (1-u²) times all polynomials through l_max-2.
    basis = (1-u*u)[:, None] * np.polynomial.legendre.legvander(u, ell_max-2)
    Q = np.linalg.qr(np.sqrt(flux)[:, None]*basis)[0]
    x = np.asarray(q)[:, None, None]/(np.array(TAU)[:, None]*n)
    power = abs(DEMO.reflection(x))**2
    # Project multiplication by |r|², retaining ALL reflected channels.
    matrices = Q.T @ (power[..., None]*Q)
    return matrices


def ranges(q, ell_max, order=96):
    matrices = forms(q, ell_max, order)
    return np.linalg.eigvalsh(matrices)[..., [0, -1]]


def separation(intervals):
    """Positive for disjoint intervals. Negative gives minus overlap length."""
    return intervals[..., 0].max(axis=-1) - intervals[..., 1].min(axis=-1)


if __name__ == '__main__':
    a, b = forms([.626, .662], 4)
    print("Fixed-profile score ranges:")
    print(np.linalg.eigvalsh(.57*a+.43*b)[:, [0, -1]])
    print(" L      q           low tau range          high tau range        signed gap")
    for limit in (2, 3, 4):
        result = ranges(FREQUENCIES, limit)
        for q, pair, gap in zip(FREQUENCIES, result, separation(result)):
            print(f"{limit:2d}  {q:.8f}  " + "  ".join(
                f"[{lo:.8f}, {hi:.8f}]" for lo, hi in pair) + f"  {gap: .9f}")
