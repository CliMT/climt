"""Phase 3's band-by-band CORK vs SOCRATES on the rebuilt tables (plan Task 10; climt-dev).

Runs ``scripts/experiments/socrates_phase3/compare_bands.py`` unchanged in its
logic, with its inputs pointed elsewhere (module globals and two functions
replaced, nothing edited):

- CORK tables: ``--tables`` (default ``spectral_build/task10/phase3_tables``,
  written by ``phase3_tables_task10.py`` from the new recipes) instead of
  ``scripts/experiments/socrates_phase3/tables``;
- line-by-line (the ``kdist`` counterfactual): the shared-engine reference
  ``debug_data/spectral/task10/lbl_<planet>.npz`` (``lbl_column.py``, the new
  recipe's settings) instead of linepyline's;
- SOCRATES: ``--soc reference`` (the files Phase 3 used: Giri's TRAPPIST-1e,
  the DSA Mars files) or ``--soc refit`` (Task 9's refits of those files in
  ``spectral_build/<stem>/``, where one exists; Hab2 SW has none and keeps the
  reference). Counterfactual copies (no continuum, no Rayleigh) are made from
  whichever file is used;
- the line-variant counterfactuals of Phase 3 (CO2 cut 100, all
  isotopologues) are gone: the new tables already have both. Their place is
  taken, in LW, by line-by-line variants (``lbl_<planet>_<variant>.npz``:
  ``iso1`` = every gas at isotopologue 1, ``cut25`` = CO2 cut at 25 cm^-1,
  ``old`` = both) entered as more ``kdist``-like counterfactuals, and by
  ``lbl_nocont``: line-by-line against SOCRATES without its continua.

Outputs ``debug_data/spectral/task10/bands_<soc>/bands_<planet>.{csv,png}``.

Usage: python scripts/experiments/spectral/compare_bands_task10.py --soc reference|refit
           [--tables DIR] [--planets P ...]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
P3 = REPO / "scripts" / "experiments" / "socrates_phase3"
sys.path.insert(0, str(P3))
import compare_bands as cb  # noqa: E402
import counterfactual_files as cff  # noqa: E402
import spectral_text as st  # noqa: E402
from accuracy import lbl_binned  # noqa: E402

LBL = REPO / "debug_data" / "spectral" / "task10"
REFIT = {  # (planet, kind) -> Task 9 refit of the file Phase 3 compared with
    ("trappist1e_hab1", "lw"): "trappist1e_lw17/sp_lw_17_trappist1e",
    ("trappist1e_hab1", "sw"): "trappist1e_sw42/sp_sw_42_trappist1e",
    ("trappist1e_hab2", "lw"): "mars_lw17/sp_lw_17_dsa_mars",
    ("mars", "lw"): "mars_lw17/sp_lw_17_dsa_mars",
    ("mars", "sw"): "mars_sw42/sp_sw_42_dsa_mars_sun",
}
LBL_VARIANTS = ("iso1", "cut25", "old")


def soc_file(planet, kind, which):
    if which == "refit" and (planet, kind) in REFIT:
        return REPO / "spectral_build" / REFIT[(planet, kind)]
    return cff.socrates_path(st.PLANET_FILES[planet][kind])


def setup(which, tables, out):
    out.mkdir(parents=True, exist_ok=True)
    cb.OUT = out
    cb.TABLES = Path(tables)
    cb.CF_TABLES = out / "tables_cf"
    cb.LINE_VARIANTS = {}

    def socrates_path(name):
        for (planet, kind), _ in REFIT.items():
            if st.PLANET_FILES[planet][kind] == name and which == "refit":
                return soc_file(planet, kind, which)
        return cff.socrates_path(name)

    def make_counterfactuals(planet, out_dir=out / "spectral_cf"):
        d = Path(out_dir) / planet
        d.mkdir(parents=True, exist_ok=True)
        res = {"no_continuum": {}, "no_rayleigh": {}}
        for kind in ("lw", "sw"):
            src = soc_file(planet, kind, which)
            res["no_continuum"][kind] = st.copy_without_blocks(
                src, d / f"{src.name}_no_continuum", {18, 19}, cff.NO_CONTINUUM_HEADER)
        src = soc_file(planet, "sw", which)
        res["no_rayleigh"]["sw"] = st.copy_with_zero_rayleigh(src, d / f"{src.name}_no_rayleigh")
        return res

    def lbl_on_soc_edges(planet, soc, tag=""):
        lbl = dict(np.load(LBL / f"lbl_{planet}{tag}.npz"))
        edges, perm = st.cork_edges(soc)
        up, dn = lbl_binned(lbl, edges)
        return up[perm], dn[perm]

    cb.socrates_path = socrates_path
    cb.make_counterfactuals = make_counterfactuals
    cb.lbl_on_soc_edges = lbl_on_soc_edges
    return lbl_on_soc_edges, make_counterfactuals


def lbl_extras(planet, frame, lbl_on, cf):
    """LW: line-by-line variants and LBL against SOCRATES without its continua."""
    soc = cb.socrates_path(st.PLANET_FILES[planet]["lw"])
    df = frame.copy()
    for v in LBL_VARIANTS:
        if (LBL / f"lbl_{planet}_{v}.npz").exists():
            up, dn = lbl_on(planet, soc, "_" + v)
            df[f"dF_toa_lbl_{v}"] = up - df.toa_up_soc
            df[f"dF_sfc_lbl_{v}"] = dn - df.sfc_dn_soc
    nc = cb.band_differences(planet, "lw", cb.table(planet, "lw"), cf["no_continuum"]["lw"])
    up, dn = lbl_on(planet, soc)
    df["toa_up_soc_nocont"] = nc.toa_up_soc.to_numpy()
    df["sfc_dn_soc_nocont"] = nc.sfc_dn_soc.to_numpy()
    df["dF_toa_lbl_nocont"] = up - df.toa_up_soc_nocont
    df["dF_sfc_lbl_nocont"] = dn - df.sfc_dn_soc_nocont
    return df


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--soc", choices=("reference", "refit"), default="reference")
    ap.add_argument("--tables", default=str(REPO / "spectral_build" / "task10" / "phase3_tables"))
    ap.add_argument("--planets", nargs="*", default=list(cb.PLANETS))
    ap.add_argument("--kinds", nargs="*", default=["lw", "sw"])
    a = ap.parse_args()
    out = LBL / f"bands_{a.soc}"
    lbl_on, mk = setup(a.soc, a.tables, out)
    for planet in a.planets:
        for kind in a.kinds:
            print(f"{planet} {kind}: SOCRATES {soc_file(planet, kind, a.soc)}", flush=True)
        frames = {kind: cb.planet_kind(planet, kind) for kind in a.kinds}
        if "lw" in frames:
            frames["lw"] = lbl_extras(planet, frames["lw"], lbl_on, mk(planet))
        plain = [pd.DataFrame(df.to_dict("list")) for df in frames.values()]
        sfx = "" if len(a.kinds) == 2 else "_" + a.kinds[0]
        pd.concat(plain, ignore_index=True).to_csv(out / f"bands_{planet}{sfx}.csv", index=False,
                                                   float_format="%.4f")
        for kind, df in frames.items():
            dq = df.attrs.get("dQ")
            if dq is not None:
                np.savez(out / f"dQ_{planet}_{kind}.npz", dQ=dq, p_mid=df.attrs["p_mid"])
        if len(frames) == 2:
            cb.figure(planet, frames)
        for kind, df in frames.items():
            print(f"\n=== {planet} {kind} ({a.soc}): ΣΔF_toa {df.dF_toa.sum():+.2f}  "
                  f"ΣΔF_sfc {df.dF_sfc.sum():+.2f} W/m^2")
            cols = ["band", "nu_lo", "nu_hi", "toa_up_soc", "dF_toa", "sfc_dn_soc", "dF_sfc",
                    "max_dQ"] + [c for c in df.columns if c.startswith("f_")] + ["tag"]
            print(df[cols].to_string(index=False, float_format=lambda v: f"{v:.3g}"))
            if kind == "lw":
                ex = [c for c in df.columns if "lbl_" in c]
                print(df[["band"] + ex].to_string(index=False, float_format=lambda v: f"{v:.3g}"))
