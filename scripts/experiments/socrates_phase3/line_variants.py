"""CORK tables on SOCRATES's edges with a changed CO2 line recipe (linepyline env; Task 9).

The band comparison found CORK and line-by-line (same recipe) agreeing while
SOCRATES absorbs more in the CO2 bands of the pure-CO2 Hab2 column. Two recipe
differences would do that: linepyline cuts lines 25 cm^-1 from their centre,
and its CO2 line file holds only the main isotopologue (local_iso_id 1). This
script rebuilds the SOC-edged g8 table with one or both changed:

- ``cut100``: lines cut at 100 cm^-1 (linepyline's ``cutoff``);
- ``alliso``: CO2 lines inside the ranges of the HITRAN .par files given with
  ``--par`` replaced by all isotopologues (lbl_reference.splice_all_isotopologues).

linepyline's ``rtm`` is wrapped in this process only; the shared builder is
unchanged. Kappa is sampled with recipe R (``build_tables.recipe``, the _g8
CORK recipe) in one float64 piece over its union range, as this script did
before the recipes existed (``variant_recipe``). Output:
tables/<planet>_<kind>_soc_g8_<variant>.nc. Kappa is not cached.

Usage: $LPL line_variants.py --planet trappist1e_hab2 --kind sw --variant cut100 alliso cut100_alliso --par A.par B.par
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
import linepyline as lpl  # noqa: E402
from scripts.spectral.cork import build as gen  # noqa: E402
import build_tables as bt  # noqa: E402
from lbl_reference import splice_all_isotopologues  # noqa: E402

_ORIG_RTM = lpl.rtm


def patch(cutoff: float, par_paths):
    class _Rtm(_ORIG_RTM):
        def __init__(self, *a, **k):
            super().__init__(*a, **k)
            if par_paths:
                splice_all_isotopologues(self, par_paths)

        def get_kappa_hitran(self, *a, **k):
            k["cutoff"] = cutoff
            return super().get_kappa_hitran(*a, **k)

    lpl.rtm = _Rtm


def variant_recipe(planet, kind):
    """Recipe R sampled as the old driver's ``sample_kappa(planet, lo, hi,
    **RECIPE)`` did: one piece over the union range, kept as float64."""
    return dataclasses.replace(bt.recipe(planet, kind), kappa_dtype="float64",
                               kappa_split_cm1=None)


def build(planet, kind, variant, par_paths):
    cutoff = 100.0 if "cut100" in variant else 25.0
    pars = par_paths if "alliso" in variant else []
    patch(cutoff, pars)
    r = variant_recipe(planet, kind)
    t0 = time.time()
    kappa, nu = gen.sample_kappa(r)
    edges, flux, src = bt.soc_edges(planet, kind)
    out = bt.TABLE_DIR / f"{planet}_{kind}_soc_g8_{variant}.nc"
    attrs = {"recipe": f"R: {bt.RECIPE_TAG}; CO2 cutoff {cutoff:g} cm^-1"
                       + ("; all CO2 isotopologues in " + ", ".join(Path(p).name for p in pars)
                          if pars else ""),
             "edges_source": src, "built_by": "scripts/experiments/socrates_phase3/line_variants.py"}
    gen.write_table_from_kappa(r, kappa, nu, edges, 8, str(out),
                               solar_band_flux=flux, attrs=attrs)
    print(f"[{planet}/{kind}/{variant}] {out.name} in {time.time() - t0:.0f} s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--planet", nargs="+", required=True)
    ap.add_argument("--kind", nargs="+", default=["sw"])
    ap.add_argument("--variant", nargs="+", required=True,
                    choices=["cut100", "alliso", "cut100_alliso"])
    ap.add_argument("--par", nargs="*", default=[])
    a = ap.parse_args()
    gen.set_numba_threads(None)
    for planet in a.planet:
        for kind in a.kind:
            for v in a.variant:
                build(planet, kind, v, a.par)


if __name__ == "__main__":
    main()
