"""Independent outgoing radial reference for the massless scalar Kerr probes.

Run with mpmath 1.3.0. The only output file, if desired, is the CSV obtained
by redirecting stdout. Add --convergence to repeat at higher precision and
report maximum changes to stderr. The convergence checks are numerical.

Use exp(i m phi - i omega t), M=1, a=0.7, m=2, surface r=2.4. At infinity
U ~ exp(i omega r*) / r with no additive constant in r* (see solve).
At the surface Z = Delta U'/U. Both parts of Z come from the derivative,
so the conserved flux checks the result without entering the computation.
"""

import argparse
import csv
import sys
from typing import NamedTuple

import mpmath as mp


class Resolution(NamedTuple):
    digits: int
    radius: int
    inverse_order: int
    taylor_order: int
    step_cap: int
    horizon_fraction: str
    angular_cap: int


BASE = Resolution(58, 80, 48, 72, 4, ".20", 28)
FINE = Resolution(80, 120, 70, 96, 3, ".15", 40)
# Six experimental detunings, followed by a separate high-frequency check.
PROBES = ("0.578", "0.602", "0.626", "0.650", "0.674", "0.698", "0.730")
AZIMUTH = 2


def _eigenvalue(c, ell, cap):
    """Oblate scalar eigenvalue of diag(l(l+1)) - c² cos²(theta).

    In normalized associated Legendre functions, multiplication by cos(theta)
    couples k and k-1 with squared coefficient b(k). For fixed parity the
    resulting angular matrix has only three diagonals. Eliminate both ends toward ell.
    """
    def b(k):
        return mp.mpf(k*k - AZIMUTH*AZIMUTH) / (4*k*k - 1)

    degrees = range(AZIMUTH + (ell-AZIMUTH) % 2, cap+1, 2)
    diag = [k*(k+1) - c*c*(b(k) + b(k+1)) for k in degrees]
    off_squared = [c**4 * b(k+1)*b(k+2) for k in degrees[:-1]]
    center = degrees.index(ell)

    def residual(value):
        left = right = 0
        for j in range(center):
            left = off_squared[j] / (diag[j] - value - left)
        for j in range(len(diag)-1, center, -1):
            right = off_squared[j-1] / (diag[j] - value - right)
        return diag[center] - value - left - right

    eigenvalue = mp.findroot(residual, diag[center])
    # Perturbation by -c² cos²(theta) shifts the eigenvalue by at most c².
    if not ell*(ell+1)-c*c <= eigenvalue <= ell*(ell+1):
        raise ArithmeticError("angular eigenvalue outside its mode interval")
    return eigenvalue


def _far_data(a, omega, separation, radius, order):
    """Outgoing residual F = sum_{n>=0} f_n / r^(n+1), f_0=1."""
    coeff = [1]
    for n in range(1, order+1):
        term = (n*(n-1) - separation)*coeff[-1]
        if n >= 2:
            term -= 2*(n-1)*(n-1 + 1j*(omega*a*a - a*AZIMUTH))*coeff[-2]
        if n >= 3:
            term += a*a*(n-2)*(n-1)*coeff[-3]
        coeff.append(term / (2j*omega*n))
    value = sum(f / radius**(n+1) for n, f in enumerate(coeff))
    deriv = -sum((n+1)*f / radius**(n+2) for n, f in enumerate(coeff))
    return value, deriv


def _step(a, omega, separation, r, value, deriv, h, order):
    """Continue F and F' from r to r+h using the polynomial-coefficient ODE.

    With K = omega (r²+a²) - am and the outgoing phase removed,
    Delta F'' + (Delta' + 2i K) F' + (2i omega r - separation) F = 0.
    Equating the coefficient of degree n gives b_{n+2} from three predecessors.
    """
    delta = r*r - 2*r + a*a
    delta_prime = 2*r - 2
    k = omega*(r*r + a*a) - a*AZIMUTH
    iw2 = 2j*omega
    ik2 = 2j*k
    iwr2 = iw2*r
    prev, cur, nxt = 0, value, deriv
    value += h*deriv
    power = 1
    for n in range(order-1):
        term = ((n+1)*delta_prime + ik2)*(n+1)*nxt
        term += (n*(n+1) + iwr2*(2*n+1) - separation)*cur
        term += iw2*n*prev
        new = -term / (delta*(n+2)*(n+1))
        power *= h
        value += h*power*new
        deriv += (n+2)*power*new
        prev, cur, nxt = cur, nxt, new
    return value, deriv


def solve(q, ell, *, refined=False):
    """Return (A, U, Z, signed relative flux error) as mpmath numbers.

    q is one of the detunings in PROBES, as a decimal string or float.
    Keep a high-precision mpmath context for arithmetic on the return values.
    """
    if not isinstance(ell, int) or not AZIMUTH <= ell <= 12:
        raise ValueError("reference covers integer degrees 2 through 12")
    cfg = FINE if refined else BASE
    with mp.workdps(cfg.digits):
        q = mp.mpf(str(q))
        if q not in tuple(map(mp.mpf, PROBES)):
            raise ValueError("expected one of the reference detunings " + ", ".join(PROBES))
        a, surface = mp.mpf(".7"), mp.mpf("2.4")
        b = surface**2 + a*a
        delta = b - 2*surface
        rotation = 2*a*surface / (b*b - a*a*delta)
        omega = q + AZIMUTH*rotation
        rp, rm = 1+mp.sqrt(1-a*a), 1-mp.sqrt(1-a*a)
        eigenvalue = _eigenvalue(a*omega, ell, cfg.angular_cap)
        separation = eigenvalue + (a*omega)**2 - 2*a*AZIMUTH*omega

        r = mp.mpf(cfg.radius)
        f, df = _far_data(a, omega, separation, r, cfg.inverse_order)
        while r > surface:
            h = -min(cfg.step_cap, mp.mpf(cfg.horizon_fraction)*(r-rp), r-surface)
            f, df = _step(a, omega, separation, r, f, df, h, cfg.taylor_order)
            r += h

        # U=exp(i phase) F, phase'=K/Delta. The extra logarithm vanishes
        # at infinity and makes the residual ODE coefficients polynomial.
        tortoise = r + 2*(rp*mp.log(r-rp) - rm*mp.log(r-rm))/(rp-rm)
        phase = omega*tortoise - a*AZIMUTH*mp.log((r-rp)/(r-rm))/(rp-rm)
        u = mp.exp(1j*phase)*f
        z = delta*df/f + 1j*(omega*b - a*AZIMUTH)
        flux_error = abs(u)**2*z.imag/omega - 1
        if not abs(flux_error) < mp.mpf("1e-20"):
            raise ArithmeticError(f"outgoing flux check failed for q={q}, ell={ell}")
        return eigenvalue, u, z, flux_error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-ell", choices=range(AZIMUTH, 13), type=int, default=10)
    parser.add_argument("--convergence", action="store_true",
                        help="also run the refined solver and compare with baseline CSV")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("q", "ell", "A", "U_re", "U_im", "Z_re", "Z_im", "flux_error"))
    with mp.workdps(FINE.digits):
        for q in PROBES:
            worst = [0]*4
            for ell in range(AZIMUTH, args.max_ell+1):
                a, u, z, error = solve(q, ell)
                row = (a, u.real, u.imag, z.real, z.imag, error)
                writer.writerow([q, ell, *(mp.nstr(x, 22) for x in row)])
                if args.convergence:
                    a2, u2, z2, _ = solve(q, ell, refined=True)
                    changes = [abs(a-a2), abs(u/u2-1), abs(z.real-z2.real),
                               abs(z.imag/z2.imag-1)]
                    worst = list(map(max, worst, changes))
            if args.convergence:
                print(f"q={q} max changes (abs A, rel U, abs Re Z, rel Im Z):",
                      *(mp.nstr(x, 5) for x in worst), file=sys.stderr)
                if not max(worst) < mp.mpf("1e-20"):
                    raise ArithmeticError("radial reference did not converge")


if __name__ == "__main__":
    main()
