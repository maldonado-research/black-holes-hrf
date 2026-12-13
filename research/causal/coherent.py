"""Floating-point synthesis and checks for the exact result in PROOF.md."""
import numpy as np

if __package__:
    from .cutoff import candidates, certificate, geometry
else:
    from cutoff import candidates, certificate, geometry


TAU = [t.mid() for t in candidates()]
B = .07
LAMBDA = 1-B**2/2 + 1j*B*np.sqrt(1-B**2/4)
Y, GAMMA, G = .25, .05, .025


def factors():
    """Polynomials h(q) with |h(q)|² = H(q²) on the real axis."""
    out = []
    for row in certificate():
        coefficients = np.zeros(7)
        coefficients[::2] = [x.mid() for x in row]
        roots = np.polynomial.polynomial.polyroots(coefficients)
        upper = roots[roots.imag > 0]
        if len(upper) != 3:
            raise ArithmeticError("spectral factorization failed")
        h = np.polynomial.polynomial.polyfromroots(upper)*np.sqrt(coefficients[-1])
        np.testing.assert_allclose(np.convolve(h, h.conj()), coefficients,
                                   rtol=2e-12, atol=1e-19)
        out.append(h)
    return np.array(out).reshape(2, 2, 4)


def synthesis(order=112):
    """Coefficients of q^n at each latitude. The common envelope is omitted."""
    u, w = np.polynomial.legendre.leggauss(order)
    x = u*u
    P, D = [np.polynomial.polynomial.polyval(x, np.array(t, float)) for t in geometry()]
    flux = w*np.sqrt(P)
    masses = np.array([flux @ ((1-x)**2*x**j*P*D) for j in range(2)])
    a = np.zeros((2, 6, order), complex)
    for i, (h0, h1) in enumerate(factors()):
        tau = TAU[i]
        angular = (1-x)/tau * (h0[:, None]/np.sqrt(masses[0])
                               + h1[:, None]*u/np.sqrt(masses[1]))
        a[i, :4] -= LAMBDA*tau**2*P*angular
        a[i, 2:] += D*angular
    return u, flux, a


def signals(q, order=112):
    """Return the individual incident fields, outgoing fields and flux weights."""
    u, flux, a = synthesis(order)
    q = np.asarray(q, float)
    powers = q[:, None]**np.arange(6)
    incident = powers @ a
    # Recompute the clock via the metric contraction, independently of P.
    r, spin, v = 2.4, .7, 1-u*u
    radius = r*r+spin*spin
    omega = 2*spin*r/(radius**2-spin**2*(radius-2*r))
    lapse = np.sqrt(1-omega**2*radius*v - 2*r*(1-spin*omega*v)**2/(radius-spin**2*v))
    s = -1j*q[None, :, None]/(np.array(TAU)[:, None, None]*lapse)
    impedance = Y + G*s/(1+GAMMA*s+s*s)
    outgoing = incident*(1-impedance)/(1+impedance)
    return u, flux, incident, outgoing


def measurements(q, order=112):
    """Input, reflected fraction, complex overlap, and angularly weighted fraction."""
    u, flux, inc, out = signals(q, order)
    power = abs(inc)**2 @ flux
    reflected = (abs(out)**2 @ flux)/power
    overlap = ((inc.conj()*out) @ flux)/power
    mask = 1-.620*u**2+.255*u**4
    weighted = (abs(out)**2 @ (flux*mask))/power
    return power, reflected, overlap, weighted


if __name__ == "__main__":
    q = np.geomspace(.01, 30, 1501)
    power, reflected, overlap, _ = measurements(q)
    print("Relative incident mismatch:", np.max(abs(power[0]/power[1]-1)))
    print("Absolute reflected fraction mismatch:", np.max(abs(reflected[0]-reflected[1])))
    print("Absolute complex overlap mismatch:", np.max(abs(overlap[0]-overlap[1])))
    for name, result in zip(("incident (envelope omitted)", "reflected fraction",
                             "complex overlap", "weighted fraction"), measurements([.626])):
        print(name, result[:, 0])
