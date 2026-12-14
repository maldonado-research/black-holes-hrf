"""Generate the synthetic far-field table and numerical diagnostics."""
import argparse
import csv
from pathlib import Path

import numpy as np
from numpy.linalg import eigvalsh, norm, qr, svd

from .kerr import BASE, FINE, Settings, exterior


GRID = (578, 602, 626, 650, 674, 698)
VIEW = .4
DEEP = Settings(30, 20, 256, 260., 32, 5e-14)
TABLE = Path(__file__).with_name("transfer.csv")


def transfer(model, pair, count=3, view=VIEW):
    # Fixed spherical source projected into the frequency-dependent basis.
    inputs = model.rotation[:count].T
    return np.array([model.view(view) @ response.far @ inputs for response in pair])


def write(path, table):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["q_milli", "clock", "ell", "real", "imag"])
        for q, row in zip(GRID, table, strict=True):
            for i, samples in enumerate(row):
                for ell, z in enumerate(samples, 2):
                    writer.writerow([q, i, ell, f"{z.real:.12f}", f"{z.imag:.12f}"])


def read(path=TABLE):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    order = [(q, i, ell) for q in GRID for i in range(2) for ell in range(2, 5)]
    if [(int(r["q_milli"]), int(r["clock"]), int(r["ell"])) for r in rows] != order:
        raise ValueError("unexpected transfer table layout")
    return np.array([complex(float(r["real"]), float(r["imag"])) for r in rows]).reshape(-1, 2, 3)


def separation(a, b, phase):
    """Relative residual after fitting source coefficients. Angles in radians."""
    qa, qb = qr(a)[0], qr(b)[0]
    phase = np.asarray(phase)
    delayed = np.exp(1j*phase[..., None, None]*np.arange(len(a))[:, None])*qa
    residual = delayed - qb @ (qb.conj().T @ delayed)
    return svd(residual, compute_uv=False)[..., -1]


def sky_power(model, response):
    """Surface and distant readouts for pure spheroidal degree 2 at infinity."""
    u, w = model.u, model.weights
    if model.q == .626:
        mask = 1-.620*u**2+.255*u**4
    elif model.q == .730:
        mask = .949+.051*u**2
    else:
        raise ValueError("no specified surface mask at this detuning")
    den = (w*response.h) @ abs(response.incoming[:, 0])**2
    surface = (w*mask*response.h) @ abs(response.reflected[:, 0])**2 / den
    sky = model.modes @ response.far[:, :2]
    masked = sky.conj().T @ ((w*mask)[:, None]*sky)
    return surface, norm(response.far[:, 0])**2, masked[0, 0].real, *eigvalsh(masked)


def report(settings):
    values = []
    residual, flux = 0., 0.
    for q in (*GRID, 730):
        model = exterior(q/1000, settings)
        pair = model.pair()
        for i, response in enumerate(pair):
            s, f = response.far, response.trace
            error = (model.omega*(np.eye(len(s))-s.conj().T@s)
                     - model.q*f.conj().T@response.projected.real@f)
            flux = max(flux, norm(error, 2))
            residual = max(residual, norm(np.sqrt(model.weights[:, None])*response.residual, 2))
            if q in (626, 730):
                print(f"{q} clock {i}  surface, total, masked, min, max",
                      *(f"{x:.10f}" for x in sky_power(model, response)))
        if q in GRID:
            values.append(transfer(model, pair))
    print(f"ell <= {settings.last}  flux {flux:.4g}  sampled Robin residual {residual:.4g}")
    table = np.array(values)
    for section, d in ((slice(1, 5), 2), (slice(None), 3)):
        a, b = table[section, :, :d].transpose(1, 0, 2)
        print(f"{d} modes  zero-delay gap {separation(a, b, 0.):.9g}",
              "min singular values", *(f"{svd(m, compute_uv=False)[-1]:.9g}" for m in (a, b)))
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path, help="save the fine table to this CSV")
    parser.add_argument("--deep", action="store_true", help="add a third resolution")
    args = parser.parse_args()
    base = report(BASE)
    fine = report(FINE)
    if args.write:
        write(args.write, fine)
    print(f"max entry change, base to fine {np.max(abs(base-fine)):.4g}")
    if args.deep:
        deep = report(DEEP)
        print(f"max entry change, fine to deep {np.max(abs(fine-deep)):.4g}")


if __name__ == "__main__":
    main()
