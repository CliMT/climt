"""CORK tables on SOCRATES's edges with a changed CO2 line recipe (climt-dev; Task 9).

The band comparison found CORK and line-by-line (same recipe) agreeing while
SOCRATES absorbs more in the CO2 bands of the pure-CO2 Hab2 column. Two recipe
differences would do that: Phase 3's CORK kappa (linepyline) cut lines
25 cm^-1 from their centre and held only the main CO2 isotopologue. This
script rebuilds the SOC-edged g8 table with the CO2 lines set by the variant:

- ``cut25_iso1``: cut at 25 cm^-1, main isotopologue (Phase 3's CO2 recipe);
- ``cut100``: cut at 100 cm^-1, main isotopologue;
- ``alliso``: cut at 25 cm^-1, all isotopologues;
- ``cut100_alliso``: cut at 100 cm^-1, all isotopologues (the CORK recipes'
  own CO2 setting since plan Task 8 of the unified builder).

Since that task the kappa comes from the shared line-by-line engine
(``kappa.kappa_grid``) with lines fetched from HITRANonline, so "all
isotopologues" covers the whole range, not only the ranges of the HITRAN .par
files Phase 3 spliced into linepyline's data. The other gases keep their
recipe settings. Kappa is sampled with recipe R (``build_tables.recipe``, the
_g8 CORK recipe) in one float64 piece over its union range, as this script
did before the recipes existed (``variant_recipe``). Output:
tables/<planet>_<kind>_soc_g8_<variant>.nc. Kappa is not cached.

Usage (climt-dev): python line_variants.py --planet trappist1e_hab2 --kind sw
    --variant cut25_iso1 cut100 alliso cut100_alliso
"""
from __future__ import annotations

import argparse
import dataclasses
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(HERE))
from scripts.spectral.cork import build as gen  # noqa: E402
import build_tables as bt  # noqa: E402

# variant -> (CO2 cut-off in cm^-1, CO2 isotopologues)
VARIANTS = {
    "cut25_iso1": (25.0, [1]),
    "cut100": (100.0, [1]),
    "alliso": (25.0, "all"),
    "cut100_alliso": (100.0, "all"),
}


def variant_recipe(planet, kind, variant="cut100_alliso"):
    """Recipe R sampled as the old driver's ``sample_kappa(planet, lo, hi,
    **RECIPE)`` did: one piece over the union range, kept as float64, with
    the variant's CO2 lines."""
    r = bt.recipe(planet, kind)
    cutoff, iso = VARIANTS[variant]
    lines = dict(r.lines)
    lines["CO2"] = lines["CO2"]._replace(cutoff_cm1=cutoff, isotopologues=iso)
    return dataclasses.replace(r, kappa_dtype="float64", kappa_split_cm1=None, lines=lines)


def build(planet, kind, variant):
    cutoff, iso = VARIANTS[variant]
    t0 = time.time()
    # Line files fetched (or found) and pinned; the table records them.
    r, data_attrs = gen.resolve_data(variant_recipe(planet, kind, variant))
    kappa, nu = gen.sample_kappa(r)
    edges, flux, src = bt.soc_edges(planet, kind)
    out = bt.TABLE_DIR / f"{planet}_{kind}_soc_g8_{variant}.nc"
    iso_s = "all isotopologues" if iso == "all" else "isotopologues " + ",".join(map(str, iso))
    attrs = {**data_attrs, "recipe": f"R: {bt.RECIPE_TAG}; CO2 cutoff {cutoff:g} cm^-1, {iso_s}",
             "edges_source": src, "built_by": "scripts/experiments/socrates_phase3/line_variants.py"}
    gen.write_table_from_kappa(r, kappa, nu, edges, 8, str(out),
                               solar_band_flux=flux, attrs=attrs)
    print(f"[{planet}/{kind}/{variant}] {out.name} in {time.time() - t0:.0f} s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--planet", nargs="+", required=True)
    ap.add_argument("--kind", nargs="+", default=["sw"])
    ap.add_argument("--variant", nargs="+", required=True, choices=list(VARIANTS))
    a = ap.parse_args()
    gen.set_numba_threads(None)
    for planet in a.planet:
        for kind in a.kind:
            for v in a.variant:
                build(planet, kind, v)


if __name__ == "__main__":
    main()
