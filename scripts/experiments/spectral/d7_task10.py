"""CORK re-validation, Phase 3's D7 checks on old and new tables (plan Task 10; climt-dev).

For every linepyline-built table (old: ``--old-dir``, the shipped
``climt/_data/cork/correlated_k``; new: ``--new-dir``, the Task 10 builds
``spectral_build/task10/<stem>/<name>.nc``) on its test column(s):

- LW against line-by-line: OLD − LBL(old settings) and NEW − LBL(new
  settings), both from ``lbl_column.py`` (shared engine). LBL(new settings)
  is the recipe; LBL(old settings) is the recipe with every gas at
  isotopologue 1 and cut at 25 cm^-1 (linepyline's line list and cut-off).
  Binning and heating as Phase 3's ``accuracy.py`` (``lbl_binned``,
  ``lbl_heating``, ``lw_keep``: the LBL net flux interpolated in ln p onto
  climt's interfaces, and layers above the first interior LBL interface
  left out of the |ΔQ| statistics).
- SW against a 32-g-point table: OLD − old g32 (Phase 3's
  ``scripts/experiments/socrates_phase3/tables/<planet>_sw_g32.nc``) and
  NEW − new g32 (``--g32-dir``/<planet>_sw_g32.nc, built from the new
  recipe's kappa).
- NEW − OLD on the same column (no reference).

Measures (all W m^-2 or K/day): per band and broadband TOA up and surface
down; max and pressure-weighted column-mean |ΔQ|; max |ΔQ| below 0.1 p_s
(p_mid > 0.1 p_s, the large-change rule's region); SW also atmospheric
absorption. The 2-vs-8 g error of a family is |F(g2) − F(g8)| for each
broadband quantity, from the old tables (Phase 3's D7 pair) and the new.

Writes ``<out>/d7_rows.csv`` (long format) and prints the summary tables.

Usage:
    python scripts/experiments/spectral/d7_task10.py [--families F ...]
        [--old-dir D] [--new-dir D] [--g32-dir D] [--lbl-dir D] [--out D]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "scripts" / "experiments" / "socrates_phase3"))
import task10_columns as tc  # noqa: E402
from accuracy import lbl_binned, lbl_heating, lw_keep  # noqa: E402

OLD = REPO / "climt" / "_data" / "cork" / "correlated_k"
NEW = REPO / "spectral_build" / "task10"
P3_TABLES = REPO / "scripts" / "experiments" / "socrates_phase3" / "tables"
LBL = REPO / "debug_data" / "spectral" / "task10"
OUT = LBL

# family -> (kind, cases, [(table name, new recipe stem)]); the first case has the reference.
FAMILIES = {
    "trappist1e_hab1_lw": ("lw", ["trappist1e_hab1"], "trappist1e_hab1_lw_g8"),
    "trappist1e_hab2_lw": ("lw", ["trappist1e_hab2"], "trappist1e_hab2_lw_g8"),
    "mars_lw": ("lw", ["mars"], "mars_lw_g8"),
    "earth_low_res_lw": ("lw", ["earth_mls"], "earth_hifi_lw"),
    "titan_lw": ("lw", ["titan", "titan_testcol"], "titan_lw"),
    "trappist1e_hab1_sw": ("sw", ["trappist1e_hab1"], None),
    "trappist1e_hab2_sw": ("sw", ["trappist1e_hab2"], None),
    "mars_sw": ("sw", ["mars"], None),
    "titan_sw": ("sw", ["titan", "titan_testcol"], None),
}
RECIPE_STEM = {"earth_low_res_lw": "earth_hifi_lw"}   # table name -> recipe stem, when they differ


def members(family):
    """Table names of a family: g2, g8 and the unsuffixed default where they exist."""
    names = [f"{family}_g2", f"{family}_g8", family]
    return [n for n in names if (OLD / f"{n}.nc").exists()]


def new_path(name, new_dir):
    stem = RECIPE_STEM.get(name, name)
    return Path(new_dir) / stem / f"{name}.nc"


def col(diag, key):
    v = np.asarray(diag[key].values)
    return v.reshape(v.shape[0], -1, *v.shape[3:])[:, 0]     # (nlev[, nband]), bottom-up


def edges_of(table):
    import xarray as xr
    with xr.open_dataset(table) as ds:
        lim = ds["band_wavenumber_limits"].values
    return np.concatenate([lim[:, 0], lim[-1:, 1]]).astype(float)


def cork_out(case, kind, table):
    state, diag, g, cp = tc.run_cork(case, kind, table)
    p_int = np.asarray(state["air_pressure_on_interface_levels"].values).reshape(-1)
    p_mid = np.asarray(state["air_pressure"].values).reshape(-1)
    w = "longwave" if kind == "lw" else "shortwave"
    up = col(diag, f"upwelling_{w}_flux_in_air_per_band")
    dn = col(diag, f"downwelling_{w}_flux_in_air_per_band")
    q = col(diag, f"air_temperature_tendency_from_{w}")
    return dict(up_b=up[-1], dn_b=dn[0], up=up, dn=dn, q=q, p_int=p_int, p_mid=p_mid,
                g=g, cp=cp, edges=edges_of(table), ps=float(p_int[0]))


def lbl_out(lbl, ref_like):
    """The LBL reference in cork_out's shape on ``ref_like``'s band edges and layers."""
    up_b, dn_b = lbl_binned(lbl, ref_like["edges"])
    q = lbl_heating(lbl, ref_like["edges"], ref_like["g"], ref_like["cp"], ref_like["p_int"])
    return dict(up_b=up_b, dn_b=dn_b, q=q, keep=lw_keep(lbl, ref_like["p_int"]))


def dq_stats(dq, p_int, p_mid, keep=None):
    w = np.abs(np.diff(p_int))
    k = np.ones(dq.size, bool) if keep is None else keep
    wk = w[k] / w[k].sum()
    low = p_mid > 0.1 * p_int[0]
    return (float(np.max(np.abs(dq[k]))), float(np.sum(wk * np.abs(dq[k]))),
            float(np.max(np.abs(dq[low]))))


def sw_abs(o):
    net = o["dn"] - o["up"]
    return (net[-1] - net[0]).sum()


def rows_for(family, case, kind, name, a, b, comparison, keep=None):
    """Rows of a − b (each a cork_out- or lbl_out-like dict)."""
    base = dict(family=family, case=case, kind=kind, table=name, comparison=comparison)
    out = []
    e = a.get("edges", b.get("edges"))
    for qn, key in (("toa_up", "up_b"), ("sfc_dn", "dn_b")):
        out.append({**base, "band": "total", "nu_lo": e[0], "nu_hi": e[-1], "quantity": qn,
                    "a": float(np.sum(a[key])), "b": float(np.sum(b[key]))})
        for i in range(len(a[key])):
            out.append({**base, "band": i + 1, "nu_lo": e[i], "nu_hi": e[i + 1], "quantity": qn,
                        "a": float(a[key][i]), "b": float(b[key][i])})
    ref = a if "p_int" in a else b
    mx, mean, low = dq_stats(a["q"] - b["q"], ref["p_int"], ref["p_mid"], keep)
    for qn, v in (("max_abs_dQ", mx), ("mean_abs_dQ", mean), ("max_abs_dQ_below_0.1ps", low)):
        out.append({**base, "band": "total", "quantity": qn, "a": v, "b": 0.0})
    if kind == "sw" and "dn" in a and "dn" in b:
        out.append({**base, "band": "total", "quantity": "abs_atm", "a": sw_abs(a), "b": sw_abs(b)})
    return out


def family_rows(family, old_dir, new_dir, g32_dir, lbl_dir):
    kind, cases, _ = FAMILIES[family]
    planet = family[: -len("_lw")] if family.endswith("_lw") else family[: -len("_sw")]
    rows = []
    for case in cases:
        refs = {}
        if kind == "lw" and case == cases[0]:
            for which, tag in (("new", ""), ("old", "_old")):
                p = Path(lbl_dir) / f"lbl_{case}{tag}.npz"
                refs[which] = dict(np.load(p)) if p.exists() else None
        if kind == "sw" and case == cases[0]:
            for which, p in (("old", P3_TABLES / f"{planet}_sw_g32.nc"),
                             ("new", Path(g32_dir) / f"{planet}_sw_g32.nc")):
                refs[which] = cork_out(case, kind, p) if p.exists() else None
        for name in members(family):
            old = cork_out(case, kind, Path(old_dir) / f"{name}.nc")
            npth = new_path(name, new_dir)
            new = cork_out(case, kind, npth) if npth.exists() else None
            if new is not None:
                rows += rows_for(family, case, kind, name, new, old, "new_vs_old")
            for which, o in (("old", old), ("new", new)):
                r = refs.get(which)
                if o is None or r is None:
                    continue
                if kind == "lw":
                    lo = lbl_out(r, o)
                    rows += rows_for(family, case, kind, name, o, lo, f"{which}_vs_ref",
                                     keep=lo["keep"])
                else:
                    rows += rows_for(family, case, kind, name, o, r, f"{which}_vs_ref")
            print(f"  {family} {case} {name}: done", flush=True)
    return rows


def summary(df):
    tot = df[df.band == "total"].copy()
    tot["d"] = tot.a - tot.b
    piv = tot.pivot_table(index=["family", "case", "table"], columns=["comparison", "quantity"],
                          values="d", aggfunc="first")
    return piv


def g_errors(df):
    """|F(g2) − F(g8)| per family, case, quantity, for old and new tables."""
    out = []
    tot = df[(df.band == "total") & (df.comparison == "new_vs_old")]
    for (fam, case), d in tot.groupby(["family", "case"]):
        for q in ("toa_up", "sfc_dn"):
            s = d[d.quantity == q].set_index("table")
            g2, g8 = f"{fam}_g2", f"{fam}_g8"
            if g2 in s.index and g8 in s.index:
                out.append(dict(family=fam, case=case, quantity=q,
                                old_g2_minus_g8=float(s.loc[g2, "b"] - s.loc[g8, "b"]),
                                new_g2_minus_g8=float(s.loc[g2, "a"] - s.loc[g8, "a"])))
    return pd.DataFrame(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--families", nargs="*", default=list(FAMILIES))
    ap.add_argument("--old-dir", default=str(OLD))
    ap.add_argument("--new-dir", default=str(NEW))
    ap.add_argument("--g32-dir", default=str(NEW / "phase3_tables"))
    ap.add_argument("--lbl-dir", default=str(LBL))
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args()
    rows = []
    for fam in a.families:
        rows += family_rows(fam, a.old_dir, a.new_dir, a.g32_dir, a.lbl_dir)
    df = pd.DataFrame(rows)
    df["diff"] = df.a - df.b
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    tag = "" if a.families == list(FAMILIES) else "_" + "_".join(a.families)
    df.to_csv(out / f"d7_rows{tag}.csv", index=False, float_format="%.5g")
    ge = g_errors(df)
    ge.to_csv(out / f"d7_gerr{tag}.csv", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    print(summary(df).round(3).to_string())
    print(ge.round(3).to_string())
