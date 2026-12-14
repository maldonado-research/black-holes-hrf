"""Numerical receiver for a vector of coherent synthetic frequency samples.

Profile over all source coefficients and one phase increment between bins.
The exact worst-case result in delay.py does not rely on root finding.
"""
import numpy as np


def fit(y, matrix):
    """Return relative residual, phase increment and source coefficients."""
    y, matrix = np.asarray(y, complex), np.asarray(matrix, complex)
    if (y.ndim != 1 or matrix.ndim != 2 or len(y) != len(matrix)
            or not np.isfinite(y).all() or not np.isfinite(matrix).all()
            or np.linalg.norm(y) == 0 or np.linalg.matrix_rank(matrix) != matrix.shape[1]):
        raise ValueError("nonzero data vector and full column rank response required")
    q = np.linalg.qr(matrix)[0]
    # Maximize ||Q* diag(exp(-ij phi)) y||² over the circle. Its derivative
    # is a Laurent polynomial. Include zero phase in the constant case.
    terms = q.conj().T*y
    power = sum(np.correlate(row, row, mode="full") for row in terms)
    order = np.arange(1-len(y), len(y))
    derivative = -1j*order*power
    roots = np.polynomial.polynomial.polyroots(derivative)
    phases = np.r_[0., -np.angle(roots)]
    # Re-evaluate every candidate by direct projection for small residuals.
    shifted = np.exp(-1j*phases[:, None]*np.arange(len(y)))*y
    residuals = np.linalg.norm(shifted - (shifted@q.conj())@q.T, axis=1)
    i = residuals.argmin()
    source = np.linalg.lstsq(matrix, shifted[i], rcond=None)[0]
    return residuals[i]/np.linalg.norm(y), phases[i], source
