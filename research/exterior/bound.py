"""14 December 2026. Synthetic scalar comparison bounds for k > 0.

The certificate uses only rational arithmetic. The floating-point function
evaluates the analytic envelopes for cross-checks, outside the certificate.
"""

from fractions import Fraction as F
from math import hypot, isfinite, sqrt
from pathlib import Path
import sys

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from research.boundary.certify import tau_intervals


ETA = F(".1158521")
AMPLITUDE = F(".057878")
POWER = F(".044542")


def envelopes(eta):
    """Largest amplitude and power contrasts allowed by the scalar bounds."""
    if not isfinite(eta) or eta < 0:
        raise ValueError("expected finite nonnegative eta")
    h = hypot(2, eta)
    delta = eta/h
    v = 2*delta/(3 + sqrt(9 - 8*delta**2))
    return 2*(eta/(h+2)), 4*v*sqrt((1-v**2)/3)


def certify(eta=ETA, amplitude=AMPLITUDE, power=POWER):
    """Check strict upper bounds in BOUND.md using rational comparisons."""
    if not all(isinstance(x, F) and x > 0 for x in (eta, amplitude, power)):
        raise ValueError("use positive Fraction bounds")
    (tau0, _), (lo, hi) = tau_intervals()
    if not 0 < tau0 < lo <= hi:
        raise ArithmeticError("expected ordered clocks")

    # t² increases with tau1, and eta_max² increases while 4t² < b.
    t2 = (hi-tau0)**2/(4*hi*tau0)
    b = F(3, 400)
    if not 0 < 4*t2 < b:
        raise ArithmeticError("wrong branch for the line contrast")
    if F(4, 25)*t2 >= eta**2*(b+4*t2)**2:
        raise ArithmeticError("material bound unresolved")

    # The amplitude bound is the nonnegative root of d = eta/2 (1-d²/4).
    if amplitude <= eta/2*(1-amplitude**2/4):
        raise ArithmeticError("amplitude bound unresolved")

    # Both 3v/(1+2v²) and 4v sqrt((1-v²)/3) increase on [0, 1/2].
    v = F(".0192908")
    if not 0 < 2*v < 1 or (3*v/(1+2*v*v))**2 <= eta**2/(4+eta**2):
        raise ArithmeticError("power optimizer unresolved")
    if 16*v*v*(1-v*v) >= 3*power**2:
        raise ArithmeticError("power bound unresolved")


if __name__ == "__main__":
    certify()
    print(f"PASS: eta < {float(ETA):.7f}, amplitude contrast < {float(AMPLITUDE):.6f}, "
          f"power contrast < {float(POWER):.6f}")
