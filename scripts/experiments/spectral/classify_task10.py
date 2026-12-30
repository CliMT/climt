"""Large-change classification of the rebuilt CORK tables (plan Task 10 Step 3; climt-dev).

Reads ``d7_rows*.csv`` (``d7_task10.py``) and applies the plan's rule to
NEW − OLD on every test column:

    large  if  |ΔF_TOA| or |ΔF_sfc| > max(1 W m^-2, |F(g2) − F(g8)| of the old tables)
           or  max |ΔQ| over layers with p > 0.1 p_s > 0.1 K/day,

with F the broadband TOA upward and surface downward flux (LW and SW) and
|F(g2) − F(g8)| the family's 2-vs-8 g-point error from the old (Phase 3 D7)
tables on that column (1 W m^-2 alone where a family has no g2/g8 pair).

For LW it also splits NEW − OLD by the bookkeeping identity

    NEW − OLD = (NEW − LBL_new) − (OLD − LBL_old) + (LBL_new − LBL_old)

(correlated-k error of the new table, minus that of the old, plus the change
of the line-by-line reference), and the reference change into its
counterfactual parts from ``lbl_<case>_<variant>.npz`` (fluxes; for heating,
the max over p > 0.1 p_s of |Q_a - Q_b| for the same pairs, ``*_dQlow``):
    width   = LBL(iso1, cut 25, engine widths) − LBL_old (linepyline widths)
    cut-off = LBL_new − LBL(cut25)       (all isotopologues; CO2 100 vs 25 cm^-1)
    iso     = LBL_new − LBL(iso1)        (cut-offs of the new recipe)
    rest    = (LBL_new − LBL_old) − width − cut-off − iso (interaction)

Writes ``classification.csv`` and prints it.
"""
from __future__ import annotations

import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
D = REPO / "debug_data" / "spectral" / "task10"


def lbl_total(case, tag, edges):
    p = D / f"lbl_{case}{'_' + tag if tag else ''}.npz"
    if not p.exists():
        return None
    z = np.load(p)
    nu, dnu = z["nu"], float(z["dnu"])
    m = (nu >= edges[0] - 1e-6) & (nu < edges[1] - 1e-6)
    return np.array([z["lw_up"][0, m].sum() * dnu, z["lw_dn"][-1, m].sum() * dnu])


def lbl_heat(case, tag, edges):
    """LBL heating (K/day, bottom-up) on climt's layers, as d7_task10 / accuracy.lbl_heating."""
    p = D / f"lbl_{case}{'_' + tag if tag else ''}.npz"
    if not p.exists():
        return None, None
    sys.path.insert(0, str(REPO / "scripts" / "experiments" / "socrates_phase3"))
    from accuracy import lbl_heating
    c = np.load(D / f"columns_{case}.npz")
    q = lbl_heating(dict(np.load(p)), np.asarray(edges), float(c["g"]), float(c["cp"]), c["p_int"])
    return q, np.asarray(c["p_mid"]) > 0.1 * float(c["ps"])


def main(files):
    df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True).drop_duplicates(
        subset=["family", "case", "table", "comparison", "band", "quantity"], keep="last")
    tot = df[df.band == "total"]
    out = []
    for (fam, case, table), d in tot.groupby(["family", "case", "table"]):
        nv = d[d.comparison == "new_vs_old"].set_index("quantity")
        if nv.empty:
            continue
        g = tot[(tot.family == fam) & (tot.case == case) & (tot.comparison == "new_vs_old")]
        thr = {}
        for q in ("toa_up", "sfc_dn"):
            s = g[g.quantity == q].set_index("table")
            g2, g8 = f"{fam}_g2", f"{fam}_g8"
            err = abs(s.loc[g2, "b"] - s.loc[g8, "b"]) if g2 in s.index and g8 in s.index else 0.0
            thr[q] = (max(1.0, err), err)
        r = dict(family=fam, case=case, table=table, kind=d.kind.iloc[0])
        for q in ("toa_up", "sfc_dn"):
            r[f"d_{q}"] = nv.loc[q, "diff"]
            r[f"thr_{q}"] = thr[q][0]
            r[f"g2g8_old_{q}"] = thr[q][1]
        r["dQ_low"] = nv.loc["max_abs_dQ_below_0.1ps", "a"]
        r["dQ_max"] = nv.loc["max_abs_dQ", "a"]
        r["dQ_mean"] = nv.loc["mean_abs_dQ", "a"]
        r["large"] = bool(abs(r["d_toa_up"]) > r["thr_toa_up"] or abs(r["d_sfc_dn"]) > r["thr_sfc_dn"]
                          or r["dQ_low"] > 0.1)
        for which in ("old", "new"):
            s = d[d.comparison == f"{which}_vs_ref"].set_index("quantity")
            for q in ("toa_up", "sfc_dn"):
                r[f"{which}_err_{q}"] = s.loc[q, "diff"] if q in s.index else np.nan
            r[f"{which}_err_dQmean"] = s.loc["mean_abs_dQ", "a"] if "mean_abs_dQ" in s.index else np.nan
        if r["kind"] == "lw":
            e = (float(nv.loc["toa_up", "nu_lo"]), float(nv.loc["toa_up", "nu_hi"]))
            L = {t: lbl_total(case, t, e) for t in ("", "old", "iso1", "cut25", "iso1_cut25")}
            if L[""] is not None and L["old"] is not None:
                ref = L[""] - L["old"]
                parts = {
                    "width": (L["iso1_cut25"] - L["old"]) if L["iso1_cut25"] is not None else np.nan * ref,
                    "cutoff": (L[""] - L["cut25"]) if L["cut25"] is not None else np.nan * ref,
                    "iso": (L[""] - L["iso1"]) if L["iso1"] is not None else np.nan * ref,
                }
                # The same split for heating: max |dQ| over layers with p > 0.1 p_s.
                H = {t: lbl_heat(case, t, e) for t in ("", "old", "iso1", "cut25", "iso1_cut25")}
                if H[""][0] is not None and H["old"][0] is not None:
                    low = H[""][1]

                    def mx(a, b):
                        return float(np.max(np.abs(H[a][0] - H[b][0])[low])) \
                            if H[a][0] is not None and H[b][0] is not None else np.nan
                    r["lbl_change_dQlow"] = mx("", "old")
                    r["width_dQlow"] = mx("iso1_cut25", "old")
                    r["cutoff_dQlow"] = mx("", "cut25")
                    r["iso_dQlow"] = mx("", "iso1")
                for i, q in enumerate(("toa", "sfc")):
                    r[f"lbl_change_{q}"] = ref[i]
                    for k, v in parts.items():
                        r[f"{k}_{q}"] = v[i]
                    r[f"rest_{q}"] = ref[i] - sum(v[i] for v in parts.values())
                    r[f"dkerr_{q}"] = r[f"d_{'toa_up' if q == 'toa' else 'sfc_dn'}"] - ref[i]
        out.append(r)
    res = pd.DataFrame(out)
    res.to_csv(D / "classification.csv", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 60)
    cols = ["table", "case", "d_toa_up", "d_sfc_dn", "thr_toa_up", "thr_sfc_dn", "dQ_low", "large"]
    print(res[cols].round(3).to_string(index=False))
    lw = res[res.kind == "lw"]
    extra = [c for c in lw.columns if c.startswith(("lbl_change", "width", "cutoff", "iso_",
                                                     "rest", "dkerr"))]
    extra = [c for c in extra if not c.endswith("dQlow")] + [c for c in extra if c.endswith("dQlow")]
    if extra:
        print(lw[["table", "case"] + extra].round(2).to_string(index=False))
    return res


if __name__ == "__main__":
    main(sys.argv[1:] or sorted(glob.glob(str(D / "d7_rows*.csv"))))
