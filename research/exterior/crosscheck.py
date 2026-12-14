"""Optional numerical replay of the complex sightline amplitudes in transfer.csv.

Use a Jacobi weak form, a large-radius expansion in exp(i omega r) times
complex powers of r, and direct Robin matching. This shares SciPy's DOP853
integrator with the production calculation. Agreement checks reproducibility
at the two cutoffs, without certifying the infinite-mode or ODE error.
"""
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.special import eval_jacobi


TABLE = Path(__file__).with_name("transfer.csv")
GRID = (578, 602, 626, 650, 674, 698)
CLOCKS = (1.3802695723157803, np.log(4.0))
SPIN, RADIUS, M = 0.7, 2.4, 2  # Mass = 1, M is the azimuthal order.
B = RADIUS**2 + SPIN**2
OMEGA = 2*SPIN*RADIUS / (B**2 - SPIN**2*(B - 2*RADIUS))
VIEW = 0.4  # cos(theta), with exp(i m phi) / sqrt(2 pi) suppressed
TOLERANCE = 1e-10


def load_table():
    with TABLE.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    keys = [(int(r["q_milli"]), int(r["clock"]), int(r["ell"])) for r in rows]
    if keys != [(q, i, ell) for q in GRID for i in (0, 1) for ell in (2, 3, 4)]:
        raise ValueError("unexpected transfer table layout")
    values = [complex(float(r["real"]), float(r["imag"])) for r in rows]
    return np.asarray(values).reshape(len(GRID), 2, 3)


def delta(r):
    return r*r - 2*r + SPIN**2


def initial(omega, separation, far, terms=45):
    """Outgoing U = exp(i omega r) r^p sum_j c_j r^(-j), with c_0 = 1.

    The tortoise convention has r* - r - 2 log r -> 0. Strip only the
    exponential, multiply the radial equation by Delta, and form polynomial
    coefficients of the remaining function and its first two derivatives.
    """
    p = -1 + 2j*omega
    g = Polynomial([SPIN**2, -2, 1])
    k = Polynomial([omega*SPIN**2 - SPIN*M, 0, omega])
    second = g*g
    first = 2j*omega*second + g*g.deriv()
    constant = k*k - omega**2*second + 1j*omega*g*g.deriv()

    def contribution(j, lag):
        # Contribution from c_j to r^(p+3-n), where lag = n - j.
        exponent = p - j
        parts = ((constant, 3-lag, 1), (g, 3-lag, -separation),
                 (first, 4-lag, exponent), (second, 5-lag, exponent*(exponent-1)))
        return sum(poly.coef[i]*factor for poly, i, factor in parts
                   if 0 <= i < len(poly.coef))

    coeff = [np.ones_like(separation)]
    for n in range(1, terms+1):
        # The coefficient multiplying c_n is -2 i omega n.
        residual = sum(contribution(n-h, h)*coeff[n-h]
                       for h in range(1, min(5, n)+1))
        coeff.append(residual/(2j*omega*n))
    phase = np.exp(1j*omega*far)*far**p
    field = phase*sum(z*far**(-j) for j, z in enumerate(coeff))
    deriv = phase*sum(z*far**(-j)*(1j*omega + (p-j)/far)
                      for j, z in enumerate(coeff))
    return np.concatenate([field, delta(far)*deriv])


def radial(omega, separation):
    """Integrate the original field and its radial flux derivative together."""
    def rhs(r, state):
        field, flux = state.reshape(2, -1)
        k = (r*r + SPIN**2)*omega - SPIN*M
        return np.concatenate([flux/delta(r), (separation - k*k/delta(r))*field])

    far = 100.0
    start = initial(omega, separation, far)
    solution = solve_ivp(rhs, (far, RADIUS), start, method="DOP853",
                         rtol=3e-14, atol=1e-16)
    if not solution.success:
        raise ArithmeticError(solution.message)
    return solution.y[:, -1].reshape(2, -1)


def angular(c, last, u, weights):
    """Solve the generalized eigenproblem in (1-u²) P_j^(2,2)(u)."""
    t = np.append(u, VIEW)[:, None]
    v = 1 - t*t
    j = np.arange(last+12)
    jacobi = eval_jacobi(j, 2, 2, t)
    basis = v*jacobi
    derivative = -2*t*jacobi
    derivative[:, 1:] += v*(j[1:]+5)/2*eval_jacobi(j[1:]-1, 3, 3, t)
    # Reserve the final row for sightline evaluation, outside the quadrature.
    phi, grad, v = basis[:-1], derivative[:-1], v[:-1]
    w = weights[:, None]
    stiffness = grad.T @ (w*v*grad) + phi.T @ (w*(M*M/v - (c*t[:-1])**2)*phi)
    mass = phi.T @ (w*phi)
    eig, vectors = eigh(stiffness, mass)
    size = last - M + 1
    modes = basis @ vectors[:, :size]
    return eig[:size], modes[:-1], modes[-1]


def transfer(q, last, u, weights):
    omega = q + M*OMEGA
    c = SPIN*omega
    eig, modes, sightline = angular(c, last, u, weights)
    field, flux = radial(omega, eig + c*c - 2*M*c)
    x = u*u
    # Real spherical m=2 input profiles for ell=2,3,4. Normalize in du.
    inputs = (1-x[:, None])*np.column_stack([np.ones_like(u), u, 7*x-1])
    inputs /= np.sqrt(weights @ (inputs**2))
    projected = modes.T @ (weights[:, None]*inputs)

    sigma = RADIUS**2 + SPIN**2*x
    h2 = delta(RADIUS)*(1-SPIN*OMEGA*(1-x))**2 - (SPIN-B*OMEGA)**2*(1-x)
    lapse = np.sqrt(h2/sigma)
    values = []
    for tau in CLOCKS:
        z = tau*lapse/q - q/(tau*lapse)
        admittance = 0.25 + 0.025/(0.05 + 1j*z)
        robin = 1j*q*admittance*np.sqrt(delta(RADIUS)*sigma)/lapse
        # Form the Robin data of both waves directly at the angular nodes.
        incoming = modes*(flux.conj() + robin[:, None]*field.conj())
        outgoing = modes*(flux + robin[:, None]*field)
        scale = abs(field)
        left = modes.T @ (weights[:, None]*(outgoing/scale))
        right = modes.T @ (weights[:, None]*(incoming/scale))
        scaled = -np.linalg.solve(left, right)
        far = scaled*scale[None, :]/scale[:, None]
        # Undoing column scaling amplifies roundoff above the diagonal.
        # Use transpose symmetry to recover those entries from the lower half.
        scattering = np.tril(far) + np.tril(far, -1).T
        values.append(sightline @ scattering @ projected)
    return np.array(values)


def main():
    expected = load_table()
    u, weights = leggauss(244)
    for last in (22, 28):
        actual = np.array([transfer(q/1000, last, u, weights) for q in GRID])
        error = np.max(abs(actual - expected))
        if not np.isfinite(error) or error > TOLERANCE:
            raise ArithmeticError(f"ell <= {last}: max absolute error {error:.6g}")
        print(f"PASS ell <= {last}, {actual.size} entries, "
              f"max absolute error {error:.6g}")


if __name__ == "__main__":
    main()
