"""Interpolation error of a CORK table against its T and p node spacing (climt-dev).

Takes a table built on a fine grid (``cf_fine_tp``: T every 20 K over
130–310 K, p every quarter decade over 1e2–1.8e5 Pa) and makes coarser tables
by keeping every n-th node (the kept nodes' k are unchanged, so a coarse table
is exactly what the builder would write on that coarse grid). Each is run on
the line-by-line reference's layers (``earth_kfit_ladder``: R4 with the
table's own Planck fraction, R4p with the exact band Planck), with climt's
runtime rule (k linear in T and ln p) and with ln k linear in T and ln p.
Minus R3 (the exact-state decoupled 8-g fit, no table) this is the error the
table grid adds.

Usage: python scripts/experiments/spectral/kfit_grid_spacing.py --table PATH [--cases ...]
Writes ``debug_data/spectral/kfit/grid_spacing.csv``.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import earth_kfit_ladder as L  # noqa: E402
from climt._components.cork.optics.correlated_k import load_k_table  # noqa: E402


def subset(t, iT, iP):
    s = dict(t)
    k = np.asarray(t["k_coefficients"])
    s["k_coefficients"] = np.ascontiguousarray(k[:, :, :, iT][:, :, :, :, iP])
    s["temperature_grid"] = np.asarray(t["temperature_grid"])[iT]
    s["pressure_grid_log"] = np.asarray(t["pressure_grid_log"])[iP]
    s["planck_fraction"] = np.asarray(t["planck_fraction"])[:, :, iT]
    if "continuum_kappa" in t:
        s["continuum_kappa"] = np.asarray(t["continuum_kappa"])[:, iT][:, :, iP]
    return s


def keep(n, step):
    """Every step-th index, always with both ends."""
    i = list(range(0, n, step))
    if i[-1] != n - 1:
        i.append(n - 1)
    return np.array(i)


def run(table, cases):
    t = load_k_table(table)
    nT, nP = len(t["temperature_grid"]), len(t["pressure_grid_log"])
    rec = L.lc.apply_overrides(L.load(str(L.lc.RECIPES / f"{L.RECIPE}.toml")))
    rows = []
    for case in cases:
        c = L.column(case)
        nu, kl, kc = L.exact_kappa(case)
        dmass = np.diff(c["p_lay_int"]) / float(c["g"])
        edges = np.asarray(rec.band_edges, float)
        lt, ls = L.lbl_bands(case, edges)
        Bl = L.band_planck(nu, c["T_mid"], edges)
        Bs = L.band_planck(nu, np.array([float(c["Ts"])]), edges)[0]
        sig_l, sig_s = L.SIGMA * c["T_mid"] ** 4, L.SIGMA * float(c["Ts"]) ** 4
        g8, w8 = L.gl(8)
        r3t, r3s = L.ck_fluxes(L.exact_kg(kl, nu, edges, g8)
                               + L.band_mean(kc, nu, edges)[:, :, None], w8, Bl, Bs, dmass)
        for sT in (1, 2, 3):
            for sP in (1, 2, 4):
                s = subset(t, keep(nT, sT), keep(nP, sP))
                dT = 20.0 * sT
                dP = 0.25 * sP
                for rule_name, rule in (("lin-k", None), ("ln-k", dict(T="log", p="log"))):
                    k, w, f_lay, f_sfc, _ = L.table_kg(s, c, rec, rule=rule)
                    for pl_name, (sl, ss) in (("table Planck", (f_lay * sig_l[:, None], f_sfc * sig_s)),
                                              ("exact Planck", (Bl, Bs))):
                        toa, sfc = L.ck_fluxes(k, w[0], sl, ss, dmass)
                        rows.append(dict(case=case, dT_K=dT, dlogp_decades=dP, rule=rule_name,
                                         planck=pl_name, d_toa=toa.sum() - lt.sum(),
                                         d_sfc=sfc.sum() - ls.sum(),
                                         grid_toa=toa.sum() - r3t.sum(),
                                         grid_sfc=sfc.sum() - r3s.sum()))
        print(f"{case}: R3 (no table) d_toa {r3t.sum() - lt.sum():+.2f}, "
              f"d_sfc {r3s.sum() - ls.sum():+.2f}")
    return pd.DataFrame(rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--cases", nargs="*", default=["earth_rce", "earth_mls"])
    ap.add_argument("--out", default=str(L.OUT / "grid_spacing.csv"))
    a = ap.parse_args()
    df = run(a.table, a.cases)
    df.to_csv(a.out, index=False)
    pd.set_option("display.width", 200)
    print(df.round(2).to_string(index=False))
