"""Construct smooth, frequency-dependent incident profiles with equal power."""
import numpy as np

if __package__:
    from .response import DEMO, TAU, clock
else:
    from response import DEMO, TAU, clock


def match(q, order=96):
    """Return weights [frequency, hypothesis, pattern] and direct coherent powers."""
    q = np.asarray(q, dtype=float)
    if q.ndim != 1 or not np.all(np.isfinite(q) & (q > 0)):
        raise ValueError("provide positive frequencies")
    u, w = np.polynomial.legendre.leggauss(order)
    n = clock(1-u*u)
    flux = w*n*np.sqrt(2.4**2 + .7**2*u*u)
    shapes = np.array([(1-u*u)*u**j for j in range(3)])
    shapes /= np.sqrt(shapes**2 @ flux)[:, None]
    z = (np.array(TAU)[:, None]*n)**2
    p = (q*q/(1+q*q))[:, None, None]
    line = z/((p-(1-p)*z)**2 + DEMO.width**2*p*(1-p)*z)
    scores = line @ (shapes**2*flux).T
    # Common affine rescaling improves conditioning of the scalar root.
    span = np.ptp(scores, axis=(1, 2), keepdims=True)
    scaled = (scores - scores.mean(axis=(1, 2), keepdims=True))/span

    def evaluate(t):
        logits = t[:, None, None]*scaled*np.array([1, -1])[:, None]
        raw = np.exp(logits-logits.max(axis=2, keepdims=True))
        weights = raw/raw.sum(axis=2, keepdims=True)
        means = (weights*scaled).sum(axis=2)
        return means[:, 0]-means[:, 1], weights

    lo, hi = np.full(len(q), -128.), np.full(len(q), 128.)
    if not np.all((evaluate(lo)[0] < 0) & (evaluate(hi)[0] > 0)):
        raise ArithmeticError("root not bracketed")
    for _ in range(60):
        mid = (lo+hi)/2
        diff, weights = evaluate(mid)
        lo, hi = np.where(diff < 0, mid, lo), np.where(diff < 0, hi, mid)
    field = (np.sqrt(weights)*[1, 1, 1j]) @ shapes
    reflection = DEMO.reflection(q[:, None, None]/(np.array(TAU)[:, None]*n))
    incident = abs(field)**2 @ flux
    np.testing.assert_allclose(incident, 1, atol=1e-13, rtol=0)
    return weights, abs(reflection*field)**2 @ flux


if __name__ == "__main__":
    q = np.geomspace(.01, 30., 1501)
    weights, powers = match(q)
    print("Max sampled coherent mismatch:", abs(powers[:, 0]-powers[:, 1]).max())
    print("Minimum sampled weight:", weights.min())
