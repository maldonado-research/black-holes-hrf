"""Stationary, minimally coupled massless scalar on the exterior of a Kerr tube.

Conventions and numerical limits in METHOD.md. The settings are for the
published probes, not a general-purpose solver for arbitrary Kerr parameters.
"""
from dataclasses import dataclass
import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import solve_ivp
from scipy.special import gammaln, lpmv, roots_legendre

from research.boundary.response import DEMO, TAU, clock


A, R, M = .7, 2.4, 2  # spin parameter, surface radius, azimuthal index (mass = 1)
B = R**2 + A**2
DELTA = B - 2*R
OMEGA = 2*A*R/(B**2 - A**2*DELTA)


@dataclass(frozen=True)
class Settings:
    last: int = 14
    extra: int = 10
    nodes: int = 96
    far: float = 140.
    order: int = 20
    tolerance: float = 2e-12


BASE = Settings()
FINE = Settings(22, 16, 192, 220., 28, 6e-14)


def harmonics(omega, settings):
    """Expansion in unit du-norm associated Legendre functions, fixed parity."""
    ell = np.arange(M, settings.last + settings.extra + 1)
    j = ell + 1.
    off = np.sqrt((j*j - M*M)/(4*j*j - 1))
    cosine = np.diag(off, 1) + np.diag(off, -1)
    h = np.diag(ell*(ell+1)) - (A*omega)**2*(cosine@cosine)[:-1, :-1]
    eig = np.zeros(len(ell))
    rotation = np.zeros_like(h)
    for parity in (0, 1):
        block = np.s_[parity::2]
        eig[block], rotation[block, block] = np.linalg.eigh(h[block, block])
    rotation *= np.sign(np.diag(rotation))
    size = settings.last - M + 1
    return eig[:size], rotation[:, :size]


def spherical(u, size):
    ell = np.arange(M, M+size)
    norm = np.sqrt((ell+.5)*np.exp(gammaln(ell-M+1) - gammaln(ell+M+1)))
    return norm*lpmv(M, ell, np.asarray(u)[..., None])


def initial(omega, separation, far, order):
    """Asymptotic data for outgoing U and Delta U', with exp(i omega r*) restored."""
    r = Polynomial([0, 1])
    b = r*r+A*A
    delta = b-2*r
    p2 = delta**2
    p1 = delta*(delta.deriv()+2j*omega*b)
    p0 = delta*(2j*omega*r)-2*A*M*omega*b+(A*M)**2

    def coeff(p, i):
        return p.coef[i] if 0 <= i <= p.degree() else 0

    # Each r^(-n) contributes powers 3-n through -2-n.
    terms = [np.ones_like(separation, dtype=complex)]
    for n in range(2, order+1):
        residual = 0
        for j in range(1, min(n, 6)):
            m = n-j
            factor = (m*(m+1)*coeff(p2, 5-j) - m*coeff(p1, 4-j)
                      + coeff(p0, 3-j) - separation*coeff(delta, 3-j))
            residual += factor*terms[m-1]
        terms.append(residual/(2j*omega*(n-1)))
    powers = np.arange(1, order+1)[:, None]
    scaled = np.asarray(terms)*float(far)**(-powers)
    g = np.sum(scaled, axis=0)
    dg = -np.sum(powers*scaled, axis=0)/far
    rp, rm = 1+np.sqrt(1-A*A), 1-np.sqrt(1-A*A)
    star = far+2*(rp*np.log(far-rp)-rm*np.log(far-rm))/(rp-rm)
    return np.exp(1j*omega*star)*np.array([g, delta(far)*dg + 1j*omega*b(far)*g])


def radial(omega, eig, settings):
    separation = eig + (A*omega)**2 - 2*A*M*omega
    y0 = initial(omega, separation, settings.far, settings.order)

    def derivative(r, y):
        b = r*r + A*A
        delta = b - 2*r
        u, v = y.reshape(2, -1)
        return np.concatenate((v/delta, (separation - (omega*b-A*M)**2/delta)*u))

    tol = settings.tolerance
    sol = solve_ivp(derivative, (settings.far, R), y0.ravel(), method="DOP853",
                    rtol=tol, atol=tol*1e-3, t_eval=[R])
    if not sol.success:
        raise ArithmeticError(sol.message)
    u, v = sol.y[:, -1].reshape(2, -1)
    # Flux in evanescent modes is a small difference of large terms.
    raw = v/u
    return u, raw.real + 1j*omega/abs(u)**2, raw.imag*abs(u)**2/omega - 1


@dataclass
class Exterior:
    q: float
    omega: float
    eig: np.ndarray
    rotation: np.ndarray
    u: np.ndarray
    weights: np.ndarray
    modes: np.ndarray
    outgoing: np.ndarray
    z: np.ndarray
    raw_flux_error: np.ndarray

    def view(self, u):
        return spherical(u, len(self.rotation)) @ self.rotation

    def scatter(self, tau):
        """Columns are unit incoming spheroidal modes. Return all output modes."""
        n = clock(1-self.u**2, R, A, OMEGA)
        sigma = R*R + (A*self.u)**2
        c = np.sqrt(DELTA*sigma)/n
        refl = DEMO.reflection(self.q/(n*tau))
        admittance = (1-refl)/(1+refl)
        cy = c*admittance
        projected = self.modes.T @ ((self.weights*cy)[:, None]*self.modes)
        inv = 1/self.outgoing
        forcing = np.diag(2j*self.omega*inv)
        trace = np.linalg.solve(np.diag(self.z)+1j*self.q*projected, forcing)
        far = inv[:, None]*trace - np.diag(self.outgoing.conj()*inv)
        field = self.modes @ trace
        derivative = self.modes @ (self.z[:, None]*trace - forcing)
        residual = derivative + (1j*self.q*cy)[:, None]*field
        proper = (-1j*self.q/n)[:, None]*field
        normal = derivative/np.sqrt(DELTA*sigma)[:, None]
        return Response(far, trace, projected, residual, (proper+normal)/2,
                        (proper-normal)/2, n*np.sqrt(sigma), c)

    def pair(self):
        return tuple(self.scatter(t) for t in TAU)


@dataclass
class Response:
    far: np.ndarray
    trace: np.ndarray
    projected: np.ndarray
    residual: np.ndarray
    incoming: np.ndarray
    reflected: np.ndarray
    h: np.ndarray
    c: np.ndarray


def exterior(q, settings=BASE):
    if not .55 <= q <= .8:
        raise ValueError("solver configured for positive detunings 0.55 to 0.8")
    if settings.last < M or settings.nodes <= settings.last or settings.extra < 2:
        raise ValueError("inadequate angular settings")
    omega = q + M*OMEGA
    eig, rotation = harmonics(omega, settings)
    u, weights = roots_legendre(settings.nodes)
    modes = spherical(u, len(rotation)) @ rotation
    return Exterior(q, omega, eig, rotation, u, weights, modes, *radial(omega, eig, settings))
