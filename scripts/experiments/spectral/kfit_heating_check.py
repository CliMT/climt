"""LW heating-rate profiles of the Earth CORK tables against line-by-line (climt-dev).

Same layers and two-stream as earth_kfit_ladder.py (the R4 rung: the table through
climt's own interpolators, with its Planck fraction), but keeping the flux
profiles: Q = (g / c_p) d(F_up - F_dn)/dp, in K/day per layer, TOA first.

    PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_heating_check.py \
        --case earth_rce --table fixed=... --table old=...
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import earth_kfit_ladder as L  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402

lc = L.lc


def heating(up, dn, p_int, g, cp):
    net = up - dn                                       # (nlev,), TOA first
    return g / cp * np.diff(net) / np.diff(p_int) * 86400.0


def table_profile(path, c, recipe, dmass):
    k, w, f_lay, f_sfc, _ = L.table_kg(path, c, recipe)
    nlay, nb, ng = k.shape
    sig_l = L.SIGMA * c["T_mid"] ** 4
    sig_s = L.SIGMA * float(c["Ts"]) ** 4
    sl = np.repeat(f_lay * sig_l[:, None], ng, axis=1)
    ss = np.repeat(f_sfc * sig_s, ng)
    up, dn = L.rt(sl, ss, (k * dmass[:, None, None]).reshape(nlay, nb * ng))
    ww = np.tile(w[0], nb)
    return up @ ww, dn @ ww


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    ap.add_argument("--table", action="append", default=[], metavar="LABEL=PATH")
    a = ap.parse_args()
    recipe = lc.apply_overrides(load(str(lc.RECIPES / f"{L.RECIPE}.toml")))
    c = L.column(a.case)
    g, cp = float(c["g"]), float(c["cp"])
    p_int = c["p_lay_int"]
    dmass = np.diff(p_int) / g
    lbl = np.load(Path(L.LBL_DIR) / f"lbl_{a.case}.npz")
    assert np.allclose(lbl["p_int_lbl"], p_int)
    dnu = float(lbl["dnu"])
    up0, dn0 = lbl["lw_up"].sum(1) * dnu, lbl["lw_dn"].sum(1) * dnu
    assert abs(up0[0] - float(lbl["olr"])) < 0.01, (up0[0], float(lbl["olr"]))
    q0 = heating(up0, dn0, p_int, g, cp)
    cols = {}
    for spec in a.table:
        lab, path = spec.split("=", 1)
        up, dn = table_profile(path, c, recipe, dmass)
        cols[lab] = heating(up, dn, p_int, g, cp) - q0
    p_mid = c["p_mid"] / 100.0
    print(f"{'p (hPa)':>9s} {'T (K)':>7s} {'LBL Q':>7s} " + " ".join(f"{k:>9s}" for k in cols)
          + "   (CORK minus LBL, K/day)")
    rows = []
    for i in range(len(p_mid)):
        print(f"{p_mid[i]:9.1f} {c['T_mid'][i]:7.1f} {q0[i]:7.2f} "
              + " ".join(f"{cols[k][i]:+9.3f}" for k in cols))
        rows.append([p_mid[i], c["T_mid"][i], q0[i]] + [cols[k][i] for k in cols])
    out = L.OUT / f"heating_{a.case}.csv"
    np.savetxt(out, np.array(rows), delimiter=",", fmt="%.5g",
               header="p_hPa,T_K,lbl_Q_K_per_day," + ",".join(f"d_{k}" for k in cols), comments="")


if __name__ == "__main__":
    main()
