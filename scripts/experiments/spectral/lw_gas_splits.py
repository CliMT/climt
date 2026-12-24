"""Band edge and g splits of earth_lw, chosen for the response to each gas as well as the total.

``earth_lw`` adds O3, CH4 and N2O by random overlap, resorted and averaged back onto the band's
g-points (``minor_gases.overlap_rorr``). With the bands and the single split it had until 24 Dec
2026 (edges 1080 and 1250, 0.9/2 in every band), doubled CH4 raised the surface flux of the
mid-latitude summer column by 0.51 W m^-2 against 0.28 line by line. Nearly all the excess is in
1080-1250 cm^-1, where CH4 absorbs only at the top of the band; 8 g-points do not remove it
(0.42 against 0.20 in that band), an edge at 1210 does.

As in ``kfit_overlap.py``: exact layer states (no table, no interpolation), the runtime's overlap,
every g-point emitting the band Planck, against the monochromatic column of ``kfit_gases.py``.

    kappa   line-by-line absorption of a column, cached (``earth_tropics`` is not used to choose)
    tune    splits that give the whole table the least error on earth_rce and earth_mls
    check   errors on one column of the recipe's splits, or of --splits

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=2 python scripts/experiments/spectral/lw_gas_splits.py tune --gpts 3
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import earth_kfit_ladder as L  # noqa: E402
import kfit_gases as KG  # noqa: E402
import sw_table_check  # noqa: E402,F401  (adds the earth_tropics column)

from climt._components.cork.optics.minor_gases import overlap_rorr  # noqa: E402
from scripts.spectral.cork.k_distribution import g_quadrature  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402

RECIPE = L.REPO / "scripts/spectral/recipes/cork/earth_lw.toml"
GASES = KG.GASES
ALL = {g: 1.0 for g in GASES}
# (amounts of the minor gases, CO2 factor); the first is today's
STATES = ([(ALL, 1), (ALL, 2), (ALL, 4), ({}, 1)]
          + [({**ALL, g: x}, 1) for g in GASES for x in (0.0, 2.0, 4.0)])
NAMES = ["today", "2xCO2", "4xCO2", "no gases"] + [f"{x}x{g}" for g in GASES for x in (0, 2, 4)]
DOUBLED = [NAMES.index(n) for n in ("2xCO2", "2xO3", "2xCH4", "2xN2O")]


class Column:
    """Per band: sorted absorption of the main gases and of each minor gas, and the reference."""

    def __init__(self, case, edges=None):
        r = load(str(RECIPE))
        e = np.asarray(r.band_edges, float)
        self.ranges = {g: [(e[b], e[b + 1]) for b in bands] for g, bands in r.minor_gases.items()}
        self.edges = e if edges is None else np.asarray(edges, float)
        self.splits = r.g_split
        G = KG.GasCase(case)
        C = G.C
        self.p, self.dm, self.heating = C.c["p_mid"], C.dmass, C.heating
        nb = self.edges.size - 1
        self.ref = np.zeros((len(STATES), nb, 2))
        self.net = np.zeros((len(STATES), nb, self.p.size + 1))
        for i, (a, x) in enumerate(STATES):
            up, dn = G.lbl(a, x)
            for b in range(nb):
                m = C.m(self.edges, b)
                self.ref[i, b] = up[0, m].sum(), dn[-1, m].sum()
                self.net[i, b] = (up[:, m] - dn[:, m]).sum(1)
        self.main, self.gas, self.B, self.Bs, self.cont = {}, {}, [], [], L.band_mean(C.kc, C.nu, self.edges)
        for b in range(nb):
            m = C.m(self.edges, b)
            for x in (1, 2, 4):
                self.main[x, b] = np.sort(C.kl[x][:, m], axis=1)
            for g in GASES:
                if self.stored(g, b):
                    self.gas[g, b] = np.sort(G.kg[g][:, m], axis=1)
            self.B.append(C.piB[:, m].sum(1))
            self.Bs.append(C.piBs[m].sum())

    def stored(self, g, b):
        """In the bands of which the recipe's bands with this gas cover a third or more."""
        lo, hi = self.edges[b], self.edges[b + 1]
        return sum(max(0.0, min(hi, d) - max(lo, c)) for c, d in self.ranges.get(g, ())) > 0.33 * (hi - lo)

    def errors(self, b, g, w):
        """(state, 2) flux errors (OLR, surface down) and (state, nlay+1) net-flux errors of band b."""
        def nodes(s):
            return np.stack([np.interp(g, (np.arange(s.shape[1]) + 0.5) / s.shape[1], row) for row in s], axis=1)
        dm = self.dm[None, :]
        main = {x: nodes(self.main[x, b]) * dm for x in (1, 2, 4)}
        gas = {h: nodes(self.gas[h, b]) * dm for h in GASES if (h, b) in self.gas}
        e, n = np.zeros((len(STATES), 2)), np.zeros((len(STATES), self.dm.size + 1))
        for i, (a, x) in enumerate(STATES):
            tau = main[x]
            for h, t in gas.items():
                if a.get(h, 0.0):
                    tau = overlap_rorr(np, tau, a[h] * t, w)
            tau = tau + self.cont[:, b] * dm
            up, dn = L.rt(np.repeat(self.B[b][:, None], w.size, 1), np.full(w.size, self.Bs[b]), tau.T)
            e[i] = up[0] @ w - self.ref[i, b, 0], dn[-1] @ w - self.ref[i, b, 1]
            n[i] = (up - dn) @ w - self.net[i, b]
        return e, n


def report(col, e, net, label):
    """Errors of the whole table: e (state, 2), net (state, nlay+1)."""
    q = np.abs(col.heating(net[0]))
    print(f"{label}: OLR {e[0, 0]:+.2f} surface {e[0, 1]:+.2f}; heating below / above 100 hPa "
          f"{q[col.p > 1e4].max():.2f} / {q[(col.p <= 1e4) & (col.p > 100)].max():.2f} K/day")
    for i, n in enumerate(NAMES[1:], 1):
        lb = (col.ref[i] - col.ref[0]).sum(0)
        print(f"    {n:9s} change line by line {lb[0]:+6.2f} {lb[1]:+6.2f}, error {e[i, 0] - e[0, 0]:+5.2f} "
              f"{e[i, 1] - e[0, 1]:+5.2f}", flush=True)


def score(e, net, cols):
    """e (..., case, state, 2), net (..., case, state, nlay+1): the largest flux error today, the largest
    plus twice the mean error of the change on doubling a gas (weight 2; CO2's, whose change is 3-5 times
    larger, 0.6), the largest of any change (0.3), and the largest heating error (0.5 W m^-2 per K/day;
    0.15 above 100 hPa)."""
    d = np.abs(e[..., 1:, :] - e[..., :1, :])
    two = d[..., [i - 1 for i in DOUBLED], :] * np.array([0.6, 2.0, 2.0, 2.0])[:, None]
    s = (np.abs(e[..., 0, :]).max((-1, -2)) + 0.3 * d.max((-1, -2, -3))
         + two.max((-1, -2, -3)) + 2.0 * two.mean((-1, -2, -3)))
    for c, col in enumerate(cols):
        p = col.p
        h = np.abs(np.diff(net[..., c, 0, :], axis=-1)) / col.dm * HEAT
        s = s + 0.5 * (h * np.where(p > 1e4, 1.0, 0.3) * (p > 100.0)).max(-1)
    return s


HEAT = 86400.0 / 1004.0


def tune(n, edges=None, starts=40):
    quads = [(k / 20, lo) for k in range(6, 20) for lo in range(1, n)]
    cols = [Column(c, edges) for c in KG.CASES]
    nb, nl = cols[0].edges.size - 1, max(c.dm.size for c in cols)
    assert all(c.dm.size == nl for c in cols)
    E, N = np.zeros((nb, len(quads), 2, len(STATES), 2)), np.zeros((nb, len(quads), 2, len(STATES), nl + 1))
    for c, col in enumerate(cols):
        for b in range(nb):
            for k, q in enumerate(quads):
                E[b, k, c], N[b, k, c] = col.errors(b, *g_quadrature(n, q))
    old = [quads.index((0.9, n - 1))] * nb
    rng, found = np.random.default_rng(0), {}
    for k in range(starts):
        q = np.array(old) if k == 0 else rng.integers(len(quads), size=nb)
        last = np.inf
        while True:
            for b in rng.permutation(nb):
                r = [c for c in range(nb) if c != b]
                q[b] = np.argmin(score(E[r, q[r]].sum(0) + E[b], N[r, q[r]].sum(0) + N[b], cols))
            b = np.arange(nb)
            now = score(E[b, q].sum(0)[None], N[b, q].sum(0)[None], cols)[0]
            if now > last - 1e-6:
                break
            last = now
        found[tuple(int(v) for v in q)] = now
    b = np.arange(nb)
    for lab, q in (("0.9 in every band", old), ("best", min(found, key=found.get))):
        q = np.array(q)
        print(f"\n{nb} x {n}, {lab}, score {score(E[b, q].sum(0)[None], N[b, q].sum(0)[None], cols)[0]:.2f}: "
              f"{json.dumps([list(quads[k]) for k in q])}")
        for c, col in enumerate(cols):
            report(col, E[b, q].sum(0)[c], N[b, q].sum(0)[c], KG.CASES[c])


def check(case, splits, n, edges=None):
    col = Column(case, edges)
    r = [col.errors(b, *g_quadrature(n, s)) for b, s in enumerate(splits or col.splits)]
    report(col, sum(x[0] for x in r), sum(x[1] for x in r), case)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("what", choices=("kappa", "tune", "check"))
    ap.add_argument("--case", default="earth_tropics", choices=KG.CASES + ("earth_tropics",))
    ap.add_argument("--gpts", dest="n", type=int, default=3)
    ap.add_argument("--splits", type=json.loads, help="JSON list of [g_s, n_low], one per band")
    ap.add_argument("--edges", type=float, nargs="+", help="other band edges than earth_lw's, cm^-1")
    a = ap.parse_args()
    if a.what == "kappa":
        KG.GasCase(a.case)
    elif a.what == "tune":
        tune(a.n, a.edges)
    else:
        check(a.case, a.splits, a.n, a.edges)
