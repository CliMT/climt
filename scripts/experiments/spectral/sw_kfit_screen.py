"""Band layouts for an Earth shortwave table, against ``sw_lbl.py`` (climt-dev).

The k-distributions are taken at the exact state of every layer, so the errors
are those of the bands, the g-points, the overlap of the gases and the band-mean
Rayleigh scattering, and not of interpolating a table in T, p and X_H2O.

    k_gas(g)   sorted k of the gas alone in the band, read at the g nodes; the
               cumulative g counts sunlight (``--weight solar``) or wavenumbers
    tau(g)     H2O's, with each other gas added by random overlap, re-sorted and
               averaged back (``minor_gases.add_minor_gases``, the runtime's rule)
    ``mixed``  the sorted k of all gases together instead (no overlap assumption)

``prepare`` stores, per column, histograms of k on the narrow bands ``FINE`` and
the reference's fluxes there; ``screen`` adds them up for any layout made of them.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=2 python scripts/experiments/spectral/sw_kfit_screen.py prepare --case earth_rce
    PYTHONPATH=$PWD NUMBA_NUM_THREADS=2 python scripts/experiments/spectral/sw_kfit_screen.py screen
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from numba import njit, prange

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sw_lbl as S  # noqa: E402
from climt._components.cork.optics.minor_gases import add_minor_gases  # noqa: E402
from scripts.spectral.cork.k_distribution import g_quadrature  # noqa: E402

CACHE = S.L.REPO / "spectral_build" / "sw_screen"
FINE = np.array([2000, 2600, 3250, 4000, 4650, 5150, 6150, 7700, 8050, 10000, 12850, 14000, 16000,
                 19000, 22650, 27000, 30000, 32000, 34000, 36000, 40000, 46000, 57000], float)
MU0, ALBEDO = (0.25, 0.5, 1.0), 0.15
LK0, LK1, NBIN = -14.0, 4.0, 3600      # log10 k (m^2 per kg of air), 200 bins a decade
WEIGHTS = ("solar", "uniform")

LAYOUTS = {
    "shipped 3": [3250, 8050, 14000, 30000],
    "4": [2000, 8050, 14000, 30000, 57000],
    "5": [2000, 5150, 8050, 14000, 30000, 57000],
    "6": [2000, 4000, 5150, 8050, 14000, 30000, 57000],
    "7": [2000, 4000, 5150, 8050, 12850, 16000, 30000, 57000],
    "8": [2000, 4000, 5150, 8050, 12850, 16000, 30000, 36000, 57000],
    "9": [2000, 3250, 4000, 5150, 8050, 12850, 16000, 30000, 36000, 57000],
    "10": [2000, 3250, 4650, 5150, 6150, 8050, 12850, 16000, 30000, 36000, 57000],
    "all": list(FINE.astype(int)),
}


@njit(parallel=True)
def _hist(k, w, band, nband):
    """(nlay, nband, NBIN + 1): weight per log10-k bin; bin 0 holds k below the range."""
    nlay, n = k.shape
    h = np.zeros((nlay, nband, NBIN + 1))
    for i in prange(nlay):
        for j in range(n):
            v = k[i, j]
            b = 0
            if v > 0.0:
                b = min(NBIN, max(0, 1 + int((np.log10(v) - LK0) / (LK1 - LK0) * NBIN)))
            h[i, band[j], b] += w[j]
    return h


def prepare(case):
    R = S.Reference(case)
    nb = FINE.size - 1
    band = np.clip(np.searchsorted(FINE, R.nu + 1e-9, side="right") - 1, 0, nb - 1).astype(np.int64)
    out = {"dm": R.dm, "p": np.asarray(R.c["p_mid"])[::-1], "cp": float(R.c["cp"]),
           "sun": np.bincount(band, R.S, nb), "ray": np.bincount(band, R.S * R.ray, nb),
           "width": np.bincount(band, R.dnu, nb)}
    total = np.zeros_like(R.k["H2O"], dtype=np.float64)
    for g in S.GASES:
        total += R.k[g]
        for w, x in zip(WEIGHTS, (R.S, R.dnu)):
            out[f"h_{g}_{w}"] = _hist(R.k[g], x, band, nb)
    out["h_mixed_solar"] = _hist(total, R.S, band, nb)
    del total
    for mu0 in MU0:
        out[f"up_{mu0}"], out[f"dn_{mu0}"] = R.flux(FINE, mu0, ALBEDO)
        for g in S.GASES:
            am = {x: 1.0 for x in S.GASES if x != g}
            up, dn = R.flux(FINE, mu0, ALBEDO, am)
            out[f"up_{mu0}_no{g}"], out[f"dn_{mu0}_no{g}"] = up, dn
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez(CACHE / f"{case}.npz", **out)
    print("wrote", CACHE / f"{case}.npz")


_CENTRE = np.concatenate(([0.0], 10 ** (LK0 + (np.arange(NBIN) + 0.5) * (LK1 - LK0) / NBIN)))


def nodes(h, g):
    """k at the g nodes, (nlay, nband, ngpt), of histograms (nlay, nband, nbin)."""
    c = np.cumsum(h, axis=-1)
    tot = c[..., -1:]
    mid = (c - 0.5 * h) / tot
    out = np.empty(h.shape[:2] + (g.size,))
    for i in range(h.shape[0]):
        for b in range(h.shape[1]):
            m = h[i, b] > 0
            out[i, b] = np.interp(g, mid[i, b, m], _CENTRE[m])
    return out


class Column:
    def __init__(self, case):
        self.d = dict(np.load(CACHE / f"{case}.npz"))

    def merge(self, a, ix, axis):
        return np.add.reduceat(a, ix[:-1], axis=axis)[(slice(None),) * axis + (slice(0, ix.size - 1),)] \
            if ix[-1] == FINE.size - 1 else np.add.reduceat(a, ix, axis=axis).take(range(ix.size - 1), axis)

    def layout(self, edges, ngpt, split, weight="solar", mixed=False, without=None):
        d, ix = self.d, np.searchsorted(FINE, edges)
        assert np.all(FINE[ix] == np.asarray(edges, float)), edges
        g, w = g_quadrature(ngpt, split)
        nb, nlay = len(edges) - 1, d["dm"].size
        if mixed:
            k = nodes(self.merge(d["h_mixed_solar"], ix, 1), g)
            tau = np.moveaxis(k, 0, 2) * d["dm"]
        else:
            ks = {x: np.moveaxis(nodes(self.merge(d[f"h_{x}_{weight}"], ix, 1), g), 0, 2)
                  for x in S.GASES if x != without}
            tau = ks.pop("H2O", np.zeros((nb, ngpt, nlay))) * d["dm"]
            pairs = [(0, b) for b in range(nb)]
            for k in ks.values():
                tau = add_minor_gases(np, tau[..., None], k[..., None], d["dm"][None, :, None],
                                      np.broadcast_to(w, (nb, ngpt)).copy(), pairs)[..., 0]
        sun = self.merge(d["sun"], ix, 0)
        ray = self.merge(d["ray"], ix, 0) / sun
        band = np.repeat(np.arange(nb), ngpt)
        e = np.zeros((1, 1))
        flux = {}
        for mu0 in MU0:
            up, dn = S._solve(np.moveaxis(tau, 2, 0).reshape(nlay, -1), np.repeat(ray, ngpt), d["dm"],
                              (sun[:, None] * w).ravel(), e, e, e, band, nb, mu0, ALBEDO)
            flux[mu0] = up.sum(0), dn.sum(0)
        return flux

    def reference(self, edges, mu0, without=None):
        ix = np.searchsorted(FINE, edges)
        s = f"{mu0}" + (f"_no{without}" if without else "")
        return self.merge(self.d["up_" + s], ix, 0), self.merge(self.d["dn_" + s], ix, 0)

    def heating(self, up, dn):
        return np.diff((dn - up).sum(0)) / self.d["dm"] / self.d["cp"] * 86400.0

    def errors(self, edges, flux, mu0, without=None):
        """Error of (TOA up, surface down, absorbed) per band, and of heating."""
        def f(up, dn):
            net = dn - up
            return np.array([up[:, -1], dn[:, 0], net[:, -1] - net[:, 0]])
        ref = self.reference(edges, mu0, without)
        return f(*flux[mu0]) - f(*ref), self.heating(*flux[mu0]) - self.heating(*ref)


def screen(layouts, gpts, per_band):
    cols = {c: Column(c) for c in S.CASES}
    print("worst error over 2 columns and mu0 0.25, 0.5, 1 (W m^-2); heating K/day, p > 1 hPa")
    print(f"{'layout':10s} {'g':>10s} {'rule':8s} {'n':>4s}  TOA up  sfc dn  absorb  heat>100hPa  heat<100hPa")
    for name in layouts:
        for ngpt, split in gpts:
            for rule in ("solar", "uniform", "mixed"):
                w, h, low = [], [], []
                for c, C in cols.items():
                    fl = C.layout(LAYOUTS[name], ngpt, split, "solar" if rule == "mixed" else rule, rule == "mixed")
                    for mu0 in MU0:
                        e, q = C.errors(LAYOUTS[name], fl, mu0)
                        w.append(e.sum(1))
                        p = C.d["p"]
                        low.append(np.abs(q[p > 1e4]).max())
                        h.append(np.abs(q[(p <= 1e4) & (p > 100)]).max())
                        if per_band and rule == "solar" and mu0 == 0.5:
                            print(f"      {c} absorbed error per band {np.round(e[2], 2)}")
                w = np.array(w)
                m = w[np.abs(w).argmax(0), [0, 1, 2]]
                g = str(ngpt) if split is None else f"{ngpt}@{split[0]}/{split[1]}"
                print(f"{name:10s} {g:>10s} {rule:8s} {(len(LAYOUTS[name]) - 1) * ngpt:4d} "
                      f"{m[0]:+7.2f} {m[1]:+7.2f} {m[2]:+7.2f} {max(low):9.3f} {max(h):12.3f}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("prepare", "screen"))
    ap.add_argument("--case", choices=S.CASES)
    ap.add_argument("--layout", nargs="+", default=[x for x in LAYOUTS if x != "shipped 3"])
    ap.add_argument("--per-band", action="store_true")
    a = ap.parse_args()
    if a.what == "prepare":
        for c in S.CASES if a.case is None else (a.case,):
            prepare(c)
    else:
        screen(a.layout, [(2, None), (3, (0.9, 2)), (4, (0.9, 2)), (8, None)], a.per_band)


if __name__ == "__main__":
    main()
