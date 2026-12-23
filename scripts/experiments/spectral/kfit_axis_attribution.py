"""Interpolation error of the Earth CORK table, one axis at a time (climt-dev).

For each layer of a test column and each table axis a ∈ {T, ln p, ln X_H2O,
ln X_CO2}, the k-distribution is computed exactly (as the builder does: lines
sorted per band, read at 8 Gauss-Legendre g; continuum band mean) at the two
grid nodes that bracket the layer's coordinate on that axis, with the other
three coordinates at the layer's own values. The two are then interpolated
with a rule (k linear, or ln k linear, in the axis coordinate), and the column
fluxes are compared with R3 of ``earth_kfit_ladder`` (the same fit at the
layer's own state, no interpolation):

    k_a(g) = rule(k(g; ..., a_0, ...), k(g; ..., a_1, ...), f_a),
    f_a = (a − a_0)/(a_1 − a_0)

so the difference is the error that interpolating along axis a alone adds.
κ at a node is the table's: q_H2O(X, C) k_H2O(ν; T, p, f = X) + q_CO2(X, C)
k_CO2(ν; T, p, f = C), with the mass fractions of the node's composition, and
the continuum q_H2O(X) k_cont(ν; T, p, X) (``kappa.kappa_grid``).

Also ``--node-check``: the shipped table's k at one grid node against this
script's exact computation at that node (the table and this script fit the same
κ the same way).

Usage: python scripts/experiments/spectral/kfit_axis_attribution.py --case earth_rce
         [--grid recipe|fine|proposed|small] [--node-check TABLE]
Writes ``debug_data/spectral/kfit/axes_<case>_<grid>.csv``.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import earth_kfit_ladder as L  # noqa: E402
from scripts.spectral.data import continua  # noqa: E402
from scripts.spectral.data.kappa import mass_fractions  # noqa: E402

FINE = dict(T=np.arange(130.0, 311.0, 20.0), p=10.0 ** np.arange(2.0, 5.26, 0.25))
# the fixed recipe's grids (earth_high_res_lw.toml)
PROPOSED = dict(T=np.array([50.0, 110.0] + list(np.arange(150.0, 331.0, 20.0))
                           + [350.0, 410.0, 470.0, 530.0, 590.0, 650.0, 1000.0]),
                x=10.0 ** np.array([-8.0, -6.0, -5.0, -4.0, -3.5, -3.0, -2.5, -2.0, -1.75,
                                    -1.5, -1.25, -1.0, 0.0]))


SMALL_GRIDS = {
    "small_a": dict(T=np.array([100.0, 160.0, 200.0, 230.0, 260.0, 290.0, 320.0, 360.0, 600.0]),
                    p=np.array([1.0, 10.0, 100.0, 316.22777, 1e3, 3162.2777, 1e4, 31622.777, 1e5, 1e6]),
                    x=10.0 ** np.array([-8.0, -6.0, -5.0, -4.0, -3.5, -3.0, -2.75, -2.5, -2.25,
                                        -2.0, -1.75, -1.5, -1.0, 0.0]),
                    c=10.0 ** np.array([-5.0, -4.0, -3.5, -3.0, -2.5, -2.0])),
    "small_b": dict(T=np.array([100.0, 160.0, 200.0, 240.0, 270.0, 300.0, 340.0, 600.0]),
                    p=np.array([1.0, 10.0, 100.0, 316.22777, 1e3, 3162.2777, 1e4, 31622.777, 1e5, 1e6]),
                    x=10.0 ** np.array([-8.0, -6.0, -5.0, -4.0, -3.5, -3.0, -2.67, -2.33,
                                        -2.0, -1.67, -1.33, -1.0, 0.0]),
                    c=10.0 ** np.array([-5.0, -4.0, -3.5, -3.0, -2.5, -2.0])),
}


class Kappa:
    """κ_lines, κ_cont at (T, p, X, C) as the table's node would hold them."""

    def __init__(self, recipe):
        n = int(round((L.lc.NU_MAX - L.lc.NU_MIN) / L.lc.DNU)) + 1
        self.lk = L.lc.LayerKappa(recipe, L.lc.NU_MIN, L.lc.DNU, n, cia=False)
        self.recipe = recipe
        self.nu = L.builder_nu()     # band masks as the builder bins
        self.cache = {}

    def line(self, g, T, p, f):
        key = (g, T, p, f)
        if key not in self.cache:
            self.cache[key] = self.lk.line_k(g, T, p, f)
        return self.cache[key]

    def __call__(self, T, p, X, C):
        v = {"H2O": X, "CO2": C}
        q = mass_fractions(v, self.recipe.background_gas)
        kl = q["H2O"] * self.line("H2O", T, p, X) + q["CO2"] * self.line("CO2", T, p, C)
        qc = mass_fractions({"H2O": X}, self.recipe.background_gas)["H2O"]
        rho = X * p / (continua.K_BOLTZ * T) * continua.M_H2O * 1e-3 / continua.N_A
        kc = continua.mtckd_self_k(self.nu, T) * rho + continua.mtckd_foreign_k(self.nu, p, T) * (1 - X)
        return kl, qc * np.maximum(kc, 0.0)


def kfit(kap, kl, kc, edges, g8):
    """(nband, 8) lines k at GL g, (nband,) band-mean continuum."""
    nu = kap.nu
    a = L.exact_kg(kl[None], nu, edges, g8)[0]
    b = L.band_mean(kc[None], nu, edges)[0]
    return a, b


def blend(a0, a1, f, rule):
    if rule == "lin":
        return a0 * (1 - f) + a1 * f
    ok = (a0 > 0) & (a1 > 0)
    lg = np.exp(np.log(np.where(ok, a0, 1)) * (1 - f) + np.log(np.where(ok, a1, 1)) * f)
    return np.where(ok, lg, a0 * (1 - f) + a1 * f)


def bracket(grid, v, log):
    g = np.log(grid) if log else np.asarray(grid, float)
    x = np.log(v) if log else v
    i = int(np.clip(np.searchsorted(g, x) - 1, 0, len(g) - 2))
    f = float(np.clip((x - g[i]) / (g[i + 1] - g[i]), 0, 1))
    return grid[i], grid[i + 1], f


def run(case, grid="recipe", node_check=None):
    rec = L.lc.apply_overrides(L.load(str(L.RECIPE_PATH)))
    c = L.column(case)
    edges = np.asarray(rec.band_edges, float)
    kap = Kappa(rec)
    grids = dict(T=np.asarray(rec.T_grid, float), p=np.asarray(rec.p_grid, float),
                 x=np.asarray(rec.h2o_vmr_grid, float), c=np.asarray(rec.co2_vmr_grid, float))
    if grid == "fine":
        grids.update(FINE)
    elif grid == "proposed":
        grids.update(PROPOSED)
    elif grid == "small":
        # the small-table candidates' grids (kfit_recipes/earth_lw_small*.toml)
        sm = L.load(str(HERE / "kfit_recipes" / "earth_lw_small42.toml"))
        grids = dict(T=np.asarray(sm.T_grid, float), p=np.asarray(sm.p_grid, float),
                     x=np.asarray(sm.h2o_vmr_grid, float), c=np.asarray(sm.co2_vmr_grid, float))
    elif grid.startswith("small_"):
        # refinements of the small grids, to choose the build's (see SMALL_GRIDS)
        grids.update(SMALL_GRIDS[grid])
    g8, w8 = L.gl(8)
    vm = L.lc.layer_vmrs(rec, c, "cork")
    st = [dict(T=float(T), p=float(p), x=float(v["H2O"]), c=float(v["CO2"]))
          for T, p, v in zip(c["T_mid"], c["p_mid"], vm)]
    if node_check:
        return check_node(node_check, kap, edges, g8, grids)
    nl = len(st)
    exact = np.zeros((nl, len(edges) - 1, 8))
    var = {(a, r): np.zeros_like(exact) for a in "Tpxc" for r in ("lin", "log")}
    t0 = time.time()
    for i, s in enumerate(st):
        s_cl = dict(s, x=float(np.clip(s["x"], grids["x"][0], grids["x"][-1])))
        a, b = kfit(kap, *kap(s["T"], s["p"], s_cl["x"], s["c"]), edges, g8)
        exact[i] = a + b[:, None]
        for ax in "Tpxc":
            lo, hi, f = bracket(grids[ax], s_cl[ax], log=ax != "T")
            here = dict(T=s_cl["T"], p=s_cl["p"], X=s_cl["x"], C=s_cl["c"])
            name = {"T": "T", "p": "p", "x": "X", "c": "C"}[ax]
            k0 = kap(**{**here, name: float(lo)})
            k1 = kap(**{**here, name: float(hi)})
            a0, b0 = kfit(kap, *k0, edges, g8)
            a1, b1 = kfit(kap, *k1, edges, g8)
            for r in ("lin", "log"):
                # the continuum is ln-interpolated on every axis at runtime
                var[(ax, r)][i] = blend(a0, a1, f, r) + blend(b0, b1, f, "log")[:, None]
        kap.cache.clear()
        print(f"  layer {i + 1}/{nl} ({time.time() - t0:.0f} s)", flush=True)
    dmass = np.diff(c["p_lay_int"]) / float(c["g"])
    Bl = L.band_planck(kap.nu, c["T_mid"], edges)
    Bs = L.band_planck(kap.nu, np.array([float(c["Ts"])]), edges)[0]
    lt, ls = L.lbl_bands(case, edges)
    et, es = L.ck_fluxes(exact, w8, Bl, Bs, dmass)
    rows = [dict(case=case, grid=grid, axis="none (R3)", rule="-", band=b + 1,
                 nu_lo=edges[b], nu_hi=edges[b + 1], d_toa=et[b] - lt[b], d_sfc=es[b] - ls[b],
                 axis_toa=0.0, axis_sfc=0.0) for b in range(len(edges) - 1)]
    for (ax, r), k in var.items():
        t, s_ = L.ck_fluxes(k, w8, Bl, Bs, dmass)
        rows += [dict(case=case, grid=grid, axis=ax, rule=r, band=b + 1, nu_lo=edges[b],
                      nu_hi=edges[b + 1], d_toa=t[b] - lt[b], d_sfc=s_[b] - ls[b],
                      axis_toa=t[b] - et[b], axis_sfc=s_[b] - es[b])
                 for b in range(len(edges) - 1)]
    return pd.DataFrame(rows)


def check_node(table, kap, edges, g8, grids):
    """Table k at (T=230, p=1e4, X=1e-3, C=4.64e-4) vs this script's fit there."""
    from climt._components.cork.optics.correlated_k import load_k_table
    t = load_k_table(table)
    iT = int(np.argmin(abs(t["temperature_grid"] - 230.0)))
    iP = int(np.argmin(abs(t["pressure_grid_log"] - np.log(1e4))))
    iX = int(np.argmin(abs(np.log(t["h2o_vmr_grid"]) - np.log(1e-3))))
    iC = int(np.argmin(abs(np.log(t["co2_vmr_grid"]) - np.log(4.64e-4))))
    T = float(t["temperature_grid"][iT])
    p = float(np.exp(t["pressure_grid_log"][iP]))
    X, C = float(t["h2o_vmr_grid"][iX]), float(t["co2_vmr_grid"][iC])
    a, b = kfit(kap, *kap(T, p, X, C), edges, g8)
    tk = np.asarray(t["k_coefficients"])[0, :, :, iT, iP, iX, iC]
    tc = np.asarray(t["continuum_kappa"])[:, iT, iP, iX]
    print(f"node T {T} p {p:.4g} X {X:.4g} C {C:.4g}")
    print("max |table/exact - 1| lines:", np.max(np.abs(tk / np.maximum(a, 1e-300) - 1)),
          " continuum:", np.max(np.abs(tc / np.maximum(b, 1e-300) - 1)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="earth_rce")
    ap.add_argument("--grid", choices=("recipe", "fine", "proposed", "small", "small_a", "small_b"),
                    default="recipe")
    ap.add_argument("--node-check")
    a = ap.parse_args()
    df = run(a.case, a.grid, a.node_check)
    if df is not None:
        L.OUT.mkdir(parents=True, exist_ok=True)
        df.to_csv(L.OUT / f"axes_{a.case}_{a.grid}.csv", index=False)
        tot = df.groupby(["axis", "rule"], sort=False)[["d_toa", "d_sfc", "axis_toa", "axis_sfc"]].sum()
        print(tot.round(2).to_string())
