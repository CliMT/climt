"""Best band layouts and g-point splits for an Earth shortwave table (climt-dev).

Fluxes of different bands add, so the error of every interval between the edges
``sw_kfit_screen.FINE`` needs computing only once per quadrature (``intervals``);
a layout's error is a sum. ``best`` finds, by dynamic programming, the layout of
each number of bands with the least

    sum over bands of max over columns, mu0 of max(|TOA up|, |surface down|, |absorbed| error),

which one band's error cannot lower by cancelling another's. The error that is
printed beside it is the layout's own, cancellation included. Two columns choose
the layout and measure it, so a third would show larger errors.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=1 python scripts/experiments/spectral/sw_kfit_layouts.py intervals --case earth_rce
    PYTHONPATH=$PWD python scripts/experiments/spectral/sw_kfit_layouts.py best
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sw_kfit_screen as K  # noqa: E402

QUADS = [(n, None) for n in (2, 3, 4, 5, 6, 8)] + [
    (n, (s, lo)) for n in (3, 4, 5, 6) for s in (0.5, 0.7, 0.8, 0.9, 0.95)
    for lo in range(1, n) if abs(2 * lo - n) <= 2]
NE = K.FINE.size


def intervals(case):
    """(nquad, NE, NE, nmu, 3) error and (nquad, NE, NE, nmu, nlay) heating error."""
    C = K.Column(case)
    nlay = C.d["dm"].size
    err = np.full((len(QUADS), NE, NE, len(K.MU0), 3), np.nan)
    heat = np.full((len(QUADS), NE, NE, len(K.MU0), nlay), np.nan)
    for i in range(NE - 1):
        for j in range(i + 1, min(NE, i + 9)):       # no band wider than 8 narrow ones
            edges = K.FINE[[i, j]]
            for iq, (n, split) in enumerate(QUADS):
                fl = C.layout(edges, n, split)
                for im, mu0 in enumerate(K.MU0):
                    e, q = C.errors(edges, fl, mu0)
                    err[iq, i, j, im], heat[iq, i, j, im] = e[:, 0], q
    np.savez(K.CACHE / f"intervals_{case}.npz", err=err, heat=heat, p=C.d["p"])
    print("wrote", case)


def path(cost, nb, i0):
    """Edge indices of the nb bands from i0 to the last edge with the least summed cost."""
    f = np.full((nb + 1, NE), np.inf)
    prev = np.zeros((nb + 1, NE), int)
    f[0, i0] = 0.0
    for b in range(1, nb + 1):
        t = f[b - 1][:, None] + cost
        prev[b], f[b] = t.argmin(0), t.min(0)
    ix = [NE - 1]
    for b in range(nb, 0, -1):
        ix.append(prev[b, ix[-1]])
    return np.array(ix[::-1]), f[nb, -1]


def best(nbands, start):
    d = [np.load(K.CACHE / f"intervals_{c}.npz") for c in K.S.CASES]
    err = np.stack([x["err"] for x in d], axis=3)      # (nq, NE, NE, ncase, nmu, 3)
    heat = np.stack([x["heat"] for x in d], axis=3)
    p = d[0]["p"]
    cost = np.nan_to_num(np.abs(err).max(axis=(3, 4, 5)), nan=np.inf)
    i0 = int(np.searchsorted(K.FINE, start))
    print("bands g  n   score | layout's own worst: TOA up, surface down, absorbed W m^-2; heating K/day "
          "p > 100, 100 > p > 1 hPa | split per band or for all")
    for n in (3, 4, 5, 6, 8):
        qs = [q for q, (m, _) in enumerate(QUADS) if m == n]
        for nb in nbands:
            options = [("each", cost[qs].min(0), np.array(qs)[cost[qs].argmin(0)])]
            whole = min(qs, key=lambda q: path(cost[q], nb, i0)[1])
            options.append(("one", cost[whole], np.full((NE, NE), whole)))
            for lab, c, pick in options:
                ix, score = path(c, nb, i0)
                if not np.isfinite(score):
                    continue
                q = [pick[a, b] for a, b in zip(ix[:-1], ix[1:])]
                e = sum(err[k, a, b] for k, a, b in zip(q, ix[:-1], ix[1:]))
                h = np.abs(sum(heat[k, a, b] for k, a, b in zip(q, ix[:-1], ix[1:])))
                w = np.abs(e).max(axis=(0, 1))
                s = [QUADS[k][1] for k in (q if lab == "each" else q[:1])]
                print(f"{nb:4d} {n:2d} {nb * n:3d} {score:6.2f}  | {w[0]:5.2f} {w[1]:5.2f} {w[2]:5.2f}  "
                      f"{h[..., p > 1e4].max():5.2f} {h[..., (p <= 1e4) & (p > 100)].max():5.2f} | {lab} "
                      f"{' '.join('GL' if x is None else f'{x[0]:g}/{x[1]}' for x in s)} | "
                      f"{' '.join(f'{x:g}' for x in K.FINE[ix])}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("intervals", "best"))
    ap.add_argument("--case", choices=K.S.CASES)
    ap.add_argument("--start", type=float, default=2000.0)
    ap.add_argument("--bands", type=int, nargs="+", default=[6, 7, 8, 9, 10, 12, 14])
    a = ap.parse_args()
    intervals(a.case) if a.what == "intervals" else best(a.bands, a.start)
