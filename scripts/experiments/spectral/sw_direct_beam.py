"""Direct-beam SW absorption on a test column, line by line (plan Task 10; climt-dev).

A counterfactual for the SW tables, which have no line-by-line reference:
the same absorption as ``lbl_column.py`` (a CORK SW recipe's lines, cut-off,
continuum and CIA at each layer's p, T, composition), with line-list variants
(``--iso1``, ``--cutoff``, ``--self-width linepyline``), and only the direct
beam (no Rayleigh scattering, no surface reflection):

    F↓(z) = Σ_ν S(ν) Δν μ0 exp(−τ(ν, z)/μ0),   μ0 = cos 45°,

S(ν) the recipe's stellar spectrum scaled to its TOA irradiance times the
column's flux adjustment. It prints, per band of the recipe, the direct beam
reaching the surface and absorbed in the column. Differences between
variants are the direct-beam part of what the line-list change does to a
table (scattering and reflection change it at second order).

Usage: python scripts/experiments/spectral/sw_direct_beam.py --case mars --recipe mars_sw_g8
           [--iso1] [--cutoff CO2=25] [--self-width linepyline] [--dnu 0.1] [--tag T]
           [--flux-adjustment F]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lbl_column as L  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402

FLUX_ADJ = {"mars": (1.0 / 1.523679) ** 2}


def run(case, recipe_stem, *, iso1=False, cutoffs=None, self_width="engine", dnu=0.1,
        flux_adjustment=None, mu0=np.cos(np.pi / 4), tag=""):
    recipe = L.apply_overrides(load(str(L.RECIPES / f"{recipe_stem}.toml")), iso1, cutoffs)
    fa = FLUX_ADJ.get(case, 1.0) if flux_adjustment is None else flux_adjustment
    c = L.load_column(case)                                # TOA first
    p_int = np.asarray(np.load(L.OUT / f"columns_{case}.npz")["p_int"])[::-1]   # climt's, TOA first
    vmrs = L.layer_vmrs(recipe, c, "cork")
    star = np.load(recipe.stellar_file)
    wn, irr = np.asarray(star["wavenumber"], float), np.asarray(star["irradiance"], float)
    o = np.argsort(wn)
    wn, irr = wn[o], irr[o]
    total = np.trapezoid(irr, wn)
    edges = recipe.band_edges
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        n = int(round((hi - lo) / dnu))
        lk = L.LayerKappa(recipe, lo, dnu, n, self_width=self_width)
        S = np.interp(lk.nu, wn, irr) * recipe.toa_irradiance_W_m2 / total * fa
        tau = np.zeros(n)
        F = [float((S * dnu * mu0).sum())]
        for i in range(c["p_mid"].size):
            tau += lk(float(c["T_mid"][i]), float(c["p_mid"][i]), vmrs[i]) \
                * (p_int[i + 1] - p_int[i]) / float(c["g"])
            F.append(float((S * dnu * mu0 * np.exp(-tau / mu0)).sum()))
        F = np.array(F)
        heat = -float(c["g"]) / float(c["cp"]) * np.diff(F) / np.diff(p_int) * 86400.0
        rows.append(dict(lo=lo, hi=hi, toa=F[0], sfc=F[-1], absorbed=F[0] - F[-1],
                         heat_top=heat[0], heat=heat.tolist()))
        print(f"  {lo:g}-{hi:g}: TOA {F[0]:.3f}, surface {F[-1]:.3f}, absorbed "
              f"{F[0] - F[-1]:.3f} W/m^2, top layer {heat[0]:.2f} K/day", flush=True)
    tot = {k: sum(r[k] for r in rows) for k in ("toa", "sfc", "absorbed")}
    print(f"[{case}/{recipe_stem}{'/' + tag if tag else ''}] direct beam: TOA {tot['toa']:.3f}, "
          f"surface {tot['sfc']:.3f}, absorbed {tot['absorbed']:.3f} W/m^2")
    out = L.OUT / f"swdb_{case}{'_' + tag if tag else ''}.json"
    out.write_text(json.dumps(dict(case=case, recipe=recipe_stem, iso1=iso1, cutoffs=cutoffs,
                                   self_width=self_width, dnu=dnu, bands=rows, total=tot,
                                   p_int=p_int.tolist()), indent=1))
    return tot


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    ap.add_argument("--recipe", required=True)
    ap.add_argument("--iso1", action="store_true")
    ap.add_argument("--cutoff", nargs="*", metavar="GAS=CM1")
    ap.add_argument("--self-width", choices=("engine", "linepyline"), default="engine")
    ap.add_argument("--dnu", type=float, default=0.1)
    ap.add_argument("--flux-adjustment", type=float)
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    run(a.case, a.recipe, iso1=a.iso1, cutoffs=L._cutoffs(a.cutoff), self_width=a.self_width,
        dnu=a.dnu, flux_adjustment=a.flux_adjustment, tag=a.tag)
