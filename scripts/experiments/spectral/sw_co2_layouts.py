"""Band layouts and g splits for shortwave tables whose main k has H2O and CO2 axes.

``sw_kfit_layouts.py`` with two changes: H2O and CO2 are sorted together at each
layer's amounts (a CO2 axis), instead of CO2 being added by random overlap, and
every layout is measured at 0, 1, 2 and 4 times the column's CO2. O3, O2 and CH4 are
still added by random overlap. (``sw_co2_band.py`` says why.)

    prepare    histograms of k_H2O + x k_CO2 and the reference's fluxes, per column
    intervals  error of every band between the edges ``sw_kfit_screen.FINE``
    splits     best g split in each band of a given layout
    tune       g splits from a finer set, scored on the whole table's error
    best       best layout of each size; the cost adds the error of the change in
               absorption on doubling CO2 to the largest flux error

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=2 python scripts/experiments/spectral/sw_co2_layouts.py prepare --case earth_rce
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sw_kfit_layouts as Y  # noqa: E402
import sw_kfit_screen as K  # noqa: E402

from climt._components.cork.optics.minor_gases import add_minor_gases  # noqa: E402

S, FINE, MU0, NE = K.S, K.FINE, K.MU0, K.FINE.size
CO2 = (0.0, 1.0, 2.0, 4.0)
MAX_WIDTH = 10                                  # fine bands in one band


def prepare(case):
    R = S.Reference(case)
    nb = NE - 1
    band = np.clip(np.searchsorted(FINE, R.nu + 1e-9, side="right") - 1, 0, nb - 1).astype(np.int64)
    out = {}
    for x in CO2:
        out[f"h_{x:g}"] = K._hist(R.k["H2O"] + np.float32(x) * R.k["CO2"], R.S, band, nb)
        for mu0 in MU0:
            out[f"up_{mu0}_{x:g}"], out[f"dn_{mu0}_{x:g}"] = R.flux(
                FINE, mu0, K.ALBEDO, {g: x if g == "CO2" else 1.0 for g in S.GASES})
        print(case, x, flush=True)
    np.savez(K.CACHE / f"co2_{case}.npz", **out)


def cdf_nodes(h, g):
    """k (g.size, nlay) at the g nodes, of one band's histograms (nlay, nbin)."""
    c = np.cumsum(h, axis=-1)
    mid = (c - 0.5 * h) / c[:, -1:]
    return np.stack([np.interp(g, mid[i, h[i] > 0], K._CENTRE[h[i] > 0]) for i in range(h.shape[0])], axis=1)


class Bands:
    """Errors of any band between two edges of ``FINE``, for many quadratures in one pass."""

    def __init__(self, case, quads):
        self.C, d = K.Column(case), np.load(K.CACHE / f"co2_{case}.npz")
        self.d = {k: d[k] for k in d.files}
        self.nq, self.size = len(quads), np.array([q[0] for q in quads])
        self.g, self.w = (np.concatenate([K.g_quadrature(*q)[i] for q in quads]) for i in (0, 1))
        self.of = np.repeat(np.arange(self.nq), self.size)

    def errors(self, i, j):
        """err (nquad, nco2, nmu, 3), heat (nquad, nco2, nmu, nlay) of the band FINE[i]-FINE[j]."""
        C, d, g, w, of, nq = self.C.d, self.d, self.g, self.w, self.of, self.nq
        dm, e0 = C["dm"], np.zeros((1, 1))
        minor = [cdf_nodes(C[f"h_{x}_solar"][:, i:j].sum(1), g) for x in ("O3", "O2", "CH4")]
        sun = C["sun"][i:j].sum()
        ray = np.full(g.size, C["ray"][i:j].sum() / sun)
        err = np.empty((nq, len(CO2), len(MU0), 3))
        heat = np.empty(err.shape[:-1] + (dm.size,))
        for ix, x in enumerate(CO2):
            tau = cdf_nodes(d[f"h_{x:g}"][:, i:j].sum(1), g) * dm
            for n in np.unique(self.size):
                m, nb = self.size[of] == n, int((self.size == n).sum())
                t = tau[m].reshape(nb, n, -1, 1)
                for k in minor:
                    t = add_minor_gases(np, t, k[m].reshape(t.shape), dm[None, :, None],
                                        w[m].reshape(nb, n).copy(), [(0, b) for b in range(nb)])
                tau[m] = t.reshape(-1, dm.size)
            for im, mu0 in enumerate(MU0):
                up, dn = (f.sum(0) for f in S._solve(tau.T.copy(), ray, dm, sun * w, e0, e0, e0, of, nq,
                                                     mu0, K.ALBEDO))
                ru, rd = (d[f"{f}_{mu0}_{x:g}"][i:j].sum(0) for f in ("up", "dn"))
                net, ref = dn - up, rd - ru
                err[:, ix, im] = np.stack([up[:, -1] - ru[-1], dn[:, 0] - rd[0],
                                           net[:, -1] - net[:, 0] - ref[-1] + ref[0]], axis=-1)
                heat[:, ix, im] = np.diff(net - ref, axis=-1) / dm / C["cp"] * 86400.0
        return err, heat


def intervals(case):
    """err (nquad, NE, NE, nco2, nmu, 3) and heat (..., nlay), as in ``sw_kfit_layouts``."""
    B = Bands(case, Y.QUADS)
    shape = (B.nq, NE, NE, len(CO2), len(MU0))
    err = np.full(shape + (3,), np.nan, np.float32)
    heat = np.full(shape + (B.C.d["dm"].size,), np.nan, np.float32)
    for i in range(NE - 1):
        for j in range(i + 1, min(NE, i + 1 + MAX_WIDTH)):
            err[:, i, j], heat[:, i, j] = B.errors(i, j)
        print(case, FINE[i], flush=True)
    np.savez(K.CACHE / f"co2_intervals_{case}.npz", err=err, heat=heat, p=B.C.d["p"])


def tune(edges, n, starts=20):
    """g splits, from a finer set than ``Y.QUADS``, that give the whole table the least
    error; bands may offset one another. Descent over one band and pairs of bands at a time."""
    ix = np.searchsorted(FINE, edges)
    assert np.all(FINE[ix] == np.asarray(edges, float)), edges
    quads = [(n, (k / 20, lo)) for k in range(6, 20) for lo in range(1, n)]
    pairs = list(zip(ix[:-1], ix[1:]))
    cols = [Bands(c, quads) for c in S.CASES]
    out = [[B.errors(a, b) for a, b in pairs] for B in cols]
    err = np.array([[o[0] for o in col] for col in out]).transpose(1, 2, 0, 3, 4, 5)   # band, quad, case, co2, mu0, 3
    heat = np.array([[o[1] for o in col] for col in out]).transpose(1, 2, 0, 3, 4, 5)
    nb, p = len(pairs), cols[0].C.d["p"]
    q_scale = np.where(p > 1e4, 1.0, 0.3)                    # W m^-2 per K/day: 0.3 in the stratosphere

    def score(e, h):
        ax = (-4, -3, -2, -1)
        return (np.abs(e[..., 1, :, :]).max(axis=(-3, -2, -1)) + 0.3 * np.abs(e).max(axis=ax)
                + np.abs(e[..., 2, :, :] - e[..., 1, :, :]).max(axis=(-3, -2, -1))
                + (np.abs(h[..., 1, :, :]) * q_scale * (p > 100.0)).max(axis=(-3, -2, -1)))
    rng, found = np.random.default_rng(0), {}
    for k in range(starts):
        q = rng.integers(len(quads), size=nb)
        if k == 0:
            q = np.array([np.argmin(score(err[b], heat[b])) for b in range(nb)])
        last = np.inf
        while True:
            for b in rng.permutation(nb):
                rest_e = sum(err[c, q[c]] for c in range(nb) if c != b)
                rest_h = sum(heat[c, q[c]] for c in range(nb) if c != b)
                q[b] = np.argmin(score(rest_e + err[b], rest_h + heat[b]))
            now = score(sum(err[b, q[b]] for b in range(nb)), sum(heat[b, q[b]] for b in range(nb)))
            if now > last - 1e-6:
                break
            last = now
        found[tuple(q)] = now
    q = min(found, key=found.get)
    e, h = sum(err[b, q[b]] for b in range(nb)), np.abs(sum(heat[b, q[b]] for b in range(nb)))[:, 1]
    w, d = np.abs(e[:, 1]).max(axis=(0, 1)), np.abs(e[:, 2] - e[:, 1]).max(axis=(0, 1))
    print(f"{nb} x {n} = {nb * n:3d} g | today {w[0]:4.2f} {w[1]:4.2f} {w[2]:4.2f} | 2x-1x {d[0]:4.2f} {d[1]:4.2f} "
          f"{d[2]:4.2f} | any CO2 {np.abs(e).max():4.2f} | heating {h[..., p > 1e4].max():4.2f} "
          f"{h[..., (p <= 1e4) & (p > 100)].max():4.2f} | "
          f"{[list(quads[k][1]) for k in q]} | {' '.join(f'{x:g}' for x in edges)}", flush=True)


def load():
    d = [np.load(K.CACHE / f"co2_intervals_{c}.npz") for c in S.CASES]
    return [np.stack([x[k] for x in d], axis=3) for k in ("err", "heat")] + [d[0]["p"]]


def cost(err):
    """Largest flux error at 0-4 x CO2, plus the largest error of 2 x CO2 minus 1 x CO2."""
    ax = tuple(range(err.ndim - 4, err.ndim))   # case, co2, mu0, quantity
    d = np.abs(err[..., 2, :, :] - err[..., 1, :, :]).max(axis=ax[:-1])
    return np.nan_to_num(np.abs(err).max(axis=ax) + d, nan=np.inf)


def describe(err, heat, p, ix, qs):
    e = sum(err[q, a, b] for q, a, b in zip(qs, ix[:-1], ix[1:]))     # case, co2, mu0, 3
    h = np.abs(sum(heat[q, a, b] for q, a, b in zip(qs, ix[:-1], ix[1:])))[:, 1]
    w, d = np.abs(e[:, 1]).max(axis=(0, 1)), np.abs(e[:, 2] - e[:, 1]).max(axis=(0, 1))
    n = sum(Y.QUADS[q][0] for q in qs)
    s = " ".join("GL" if Y.QUADS[q][1] is None else f"{Y.QUADS[q][1][0]:g}/{Y.QUADS[q][1][1]}" for q in qs)
    print(f"{len(qs):2d} bands {n:3d} g | today {w[0]:5.2f} {w[1]:5.2f} {w[2]:5.2f} | 2x-1x {d[0]:4.2f} {d[1]:4.2f} "
          f"{d[2]:4.2f} | any CO2 {np.abs(e).max():5.2f} | heating {h[..., p > 1e4].max():4.2f} "
          f"{h[..., (p <= 1e4) & (p > 100)].max():5.2f} | {s} | {' '.join(f'{x:g}' for x in FINE[ix])}", flush=True)


HEAD = ("largest errors, W m^-2 (TOA up, surface down, absorbed): with today's CO2; of the change on doubling it; "
        "of any flux at 0-4 x CO2; heating K/day, p > 100 and 1-100 hPa | g_s/n_low per band | edges")


def splits(edges, n):
    err, heat, p = load()
    c, ix = cost(err), np.searchsorted(FINE, edges)
    print(HEAD)
    for m in n:
        qs = [q for q, (k, _) in enumerate(Y.QUADS) if k == m]
        pick = [min(qs, key=lambda q: c[q, a, b]) for a, b in zip(ix[:-1], ix[1:])]
        describe(err, heat, p, ix, pick)


def best(nbands, n, start):
    err, heat, p = load()
    c, i0 = cost(err), int(np.searchsorted(FINE, start))
    print(HEAD)
    for m in n:
        qs = np.array([q for q, (k, _) in enumerate(Y.QUADS) if k == m])
        cm, pick = c[qs].min(0), qs[c[qs].argmin(0)]
        for nb in nbands:
            ix, score = Y.path(cm, nb, i0)
            if np.isfinite(score):
                describe(err, heat, p, ix, [pick[a, b] for a, b in zip(ix[:-1], ix[1:])])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("what", choices=("prepare", "intervals", "splits", "best", "tune"))
    ap.add_argument("--case", choices=S.CASES)
    ap.add_argument("--edges", type=float, nargs="+", default=[2000, 3250, 7700, 12850, 22650, 30000, 34000, 57000])
    ap.add_argument("--gpts", dest="n", type=int, nargs="+", default=[2, 3, 4, 5, 6])
    ap.add_argument("--bands", type=int, nargs="+", default=[3, 4, 5, 6, 7, 8])
    ap.add_argument("--start", type=float, default=2000.0)
    a = ap.parse_args()
    if a.what in ("prepare", "intervals"):
        globals()[a.what](a.case)
    elif a.what == "tune":
        print(HEAD)
        for n in a.n:
            tune(a.edges, n)
    elif a.what == "splits":
        splits(a.edges, a.n)
    else:
        best(a.bands, a.n, a.start)
