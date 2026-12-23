"""Why ``earth_sw`` absorbs about twice too much extra sunlight when CO2 is doubled.

One band (default 3250-7700 cm^-1), sunlight absorbed by the air, zenith cosine 0.5.
Every rung keeps the exact state of each layer and changes one thing:

    lbl      the reference, wavenumber by wavenumber
    mixed    k(g) of all gases together, sorted anew in every layer: only the
             assumption that the ranks of k line up in the vertical is made
    axis     k(g) of H2O and CO2 together (a table with a CO2 axis); O2 and CH4 by
             random overlap
    random   each gas's k(g) alone, all by random overlap (``earth_sw``'s way)

``mixed``, ``axis`` and ``random`` use the band's g-points: ``fine`` (32 Gauss-Legendre
nodes) or the table's 6. A band may be cut into several (``--cuts``), and ``--gpts`` gives
the nodes, one ``g_s/n_low`` or ``GL`` per piece, with the number of g-points first.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=3 python scripts/experiments/spectral/sw_co2_band.py --case earth_rce
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sw_table_check as T  # noqa: E402,F401  (adds the earth_tropics column)
import sw_lbl as S  # noqa: E402
from climt._components.cork.optics.minor_gases import add_minor_gases  # noqa: E402
from scripts.spectral.cork.k_distribution import g_quadrature  # noqa: E402

ALBEDO = 0.15
CO2 = (0.0, 0.5, 1.0, 2.0, 4.0)
SPLITS = {"6 g": (6, (0.5, 3)), "32 g": (32, None)}
E0 = np.zeros((1, 1))


class Band:
    """k (nlay, nnu), bottom-up, per kg of air, of each gas in one band."""

    def __init__(self, R, lo, hi):
        m = (R.nu >= lo) & (R.nu < hi)
        self.R, self.k = R, {g: R.k[g][:, m].astype(float) for g in S.GASES}
        self.sun, self.ray = R.S[m], R.ray[m]
        self.ray_mean = (self.ray * self.sun).sum() / self.sun.sum()

    def solve(self, tau, ray, sun, mu0):
        up, dn = S._solve(tau, ray, self.R.dm, sun, E0, E0, E0, np.zeros(sun.size, np.int64), 1, mu0, ALBEDO)
        net = (dn - up).sum(0)[0]
        return net[-1] - net[0]

    def lbl(self, co2, mu0=0.5):
        t = sum(k * (co2 if g == "CO2" else 1.0) for g, k in self.k.items())
        return self.solve(t * self.R.dm[:, None], self.ray, self.sun, mu0)

    def nodes(self, k, g):
        """(ngpt, nlay): k(g), g counting sunlight."""
        out = np.empty((g.size, k.shape[0]))
        for i, x in enumerate(k):
            o = np.argsort(x)
            w = self.sun[o]
            out[:, i] = np.interp(g, (np.cumsum(w) - 0.5 * w) / w.sum(), x[o])
        return out

    def table(self, how, co2, quad, mu0=0.5):
        g, w = g_quadrature(*quad)
        amount = {x: (co2 if x == "CO2" else 1.0) for x in S.GASES}
        together = {"mixed": S.GASES, "axis": ("H2O", "CO2"), "random": ("H2O",)}[how]
        tau = self.nodes(sum(self.k[x] * amount[x] for x in together), g) * self.R.dm
        for x in S.GASES:
            if x not in together and amount[x] and self.k[x].any():
                kx = self.nodes(self.k[x], g) * amount[x]
                tau = add_minor_gases(np, tau[None, ..., None], kx[None, ..., None], self.R.dm[None, :, None],
                                      w[None].copy(), [(0, 0)])[0, ..., 0]
        return self.solve(tau.T.copy(), np.full(g.size, self.ray_mean), w * self.sun.sum(), mu0)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--case", default="earth_rce", choices=S.CASES + ("earth_tropics",))
    ap.add_argument("--band", type=float, nargs=2, default=(3250.0, 7700.0))
    a = ap.parse_args()
    B = Band(S.Reference(a.case), *a.band)
    print(f"{a.case}, {a.band[0]:g}-{a.band[1]:g} cm^-1: absorbed W m^-2")
    print(f"{'CO2 amount':14s}" + "".join(f"{x:9g}" for x in CO2) + f"{'2x - 1x':>12s}{'4x - 1x':>10s}")
    rows = {"lbl": [B.lbl(x) for x in CO2]}
    for s, q in SPLITS.items():
        for how in ("mixed", "axis", "random"):
            rows[f"{how} {s}"] = [B.table(how, x, q) for x in CO2]
    for name, v in rows.items():
        print(f"{name:14s}" + "".join(f"{x:9.2f}" for x in v) + f"{v[3] - v[2]:12.2f}{v[4] - v[2]:10.2f}", flush=True)


if __name__ == "__main__":
    main()
