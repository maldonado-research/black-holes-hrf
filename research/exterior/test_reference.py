"""Optional check of the production radial solver against the Taylor solver."""

from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

import numpy as np

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from research.exterior import kerr


def discrepancies(q):
    """Errors by degree 2..10 in A, complex U, Re Z and restored Im Z."""
    import mpmath as mp
    from research.exterior import reference

    model = kerr.exterior(float(q), kerr.FINE)
    errors = []
    with mp.workdps(reference.BASE.digits):
        for i, ell in enumerate(range(2, 11)):
            a, u, z, _ = reference.solve(q, ell)
            # Compare both complex amplitude and phase. In high modes the
            # small imaginary part of Z needs its own relative comparison.
            errors.append((
                abs(mp.mpf(float(model.eig[i])) - a),
                abs(mp.mpc(complex(model.outgoing[i]))/u - 1),
                abs(mp.mpf(float(model.z[i].real)) - z.real),
                abs(mp.mpf(float(model.z[i].imag))/z.imag - 1),
            ))
    return np.asarray(errors, dtype=float)


@unittest.skipUnless(find_spec("mpmath"), "requires reference-requirements.txt")
class ReferenceTests(unittest.TestCase):
    def test_fine_against_independent_reference(self):
        from research.exterior import reference

        for q in reference.PROBES:
            errors = discrepancies(q)
            if __name__ == "__main__":
                print(f"q={q} maxima (abs A, rel U, abs Re Z, rel Im Z)",
                      *(f"{e:.6g}" for e in errors.max(axis=0)))
            for ell, row in enumerate(errors, start=2):
                with self.subTest(q=q, ell=ell):
                    self.assertLess(row[0], 1e-12)
                    self.assertLess(row[1], 1e-11)
                    self.assertLess(row[2], 1e-12)
                    self.assertLess(row[3], 1e-11)


if __name__ == "__main__":
    unittest.main()
