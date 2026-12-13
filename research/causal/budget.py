"""Sharp two-frequency ray bounds for the complex scalar source in BUDGET.md.

The phase span is abs(q_b - q_a) * T. Ratios are B / m0. These formulas
describe the closure of admissible output pairs with free individual phases.
"""
from math import cos, hypot, inf, isfinite, pi, sin, sqrt, tan


def _arc(span):
    if not isfinite(span) or span < 0:
        raise ValueError("expected a finite nonnegative phase span")
    if span >= pi:
        return 0.0, 1.0, 1.0
    d = span / 2
    return cos(d), sin(d), tan(d / 2)


def min_ratio(sine, span):
    """Infimum B/m0 to obtain two rays with sin(projective angle) = sine."""
    if not 0 <= sine <= 1:
        raise ValueError("expected an angle sine in [0, 1]")
    c, s, t = _arc(span)
    if sine <= s*s / (1 + c*c):
        return sqrt(1 + sine)
    if s == 0:
        return inf
    overlap = sqrt((1 - sine) * (1 + sine))
    # Evaluate 1 - cos(theta) via sine**2 / (1 + cos(theta)).
    return hypot(1, t, sqrt(2*c / (1 + overlap)) * sine / s)


def sine_cap(ratio, span):
    """Supremal sin(projective angle), hence an upper bound on angular TV."""
    if not isfinite(ratio) or ratio < 1:
        raise ValueError("expected a finite B/m0 >= 1")
    c, s, t = _arc(span)
    if s == 0:
        return 0.0
    excess = (ratio - 1) * (ratio + 1)
    if excess <= s*s / (1 + c*c) or c == 0:
        return min(1.0, excess)
    # k = 1 - cos(theta_max). Scale before multiplying at short durations.
    k = (((ratio - 1)*s) * ((ratio + 1)*s) - (t*s)**2) / (2*c)
    if k >= 1:
        return 1.0
    return sqrt(k * (2 - k))


if __name__ == "__main__":
    print("Synthetic L=4 probes with spacing 0.036 and B/m0 = 2")
    print("    T     sine cap    B/m0 needed for sine 0.0017")
    for duration in (.01, .05, .054, .055, .1, 1, 5):
        span = .036 * duration
        print(f"{duration:5.3f}   {sine_cap(2, span):.9f}   "
              f"{min_ratio(.0017, span):.9f}")
