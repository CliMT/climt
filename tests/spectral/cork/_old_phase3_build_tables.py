"""Build the SOCRATES Phase 3 CORK tables (linepyline env).

One kappa sample per (planet, kind) over the union range (LW 10-3250,
SW 500-50000 cm^-1) with recipe R (dnu 0.1, pseudo-Voigt, unbinned, scenario
continuum), cached as float32 .npy in debug_data/socrates_phase3/kappa/. From
each sample:

- shipped-edge tables at ngpt 2, 8 -> climt/_data/cork/correlated_k/<name>_g{2,8}.nc
  (SW also ngpt 32 -> scripts/experiments/socrates_phase3/tables/<name>_g32.nc);
- SOCRATES-edge tables at ngpt 2, 8 -> tables/<planet>_<kind>_soc_g{2,8}.nc,
  SW with solar_band_flux = block-2 fraction x TOA irradiance (CORK order);
- LW candidate tables on shipped edges at ngpt 4 -> tables/<planet>_lw_g4.nc
  (Joy, 2026-12-14: is g4 a reasonable compromise between g2 and g8?).

Variants for the band-by-band comparison (Task 9, ``--variant``):

- ``soc_g32``: SW only, from the default cache -> tables/<planet>_sw_soc_g32.nc,
  the converged quadrature reference on SOCRATES's edges;
- ``nocont``: kappa sampled with the MT_CKD H2O continuum off (own cache) ->
  tables/<planet>_<kind>_soc_g8_nocont.nc. With the continuum off linepyline
  keeps each H2O line's 25 cm^-1 base ("plinth"), which MT_CKD otherwise
  counts as continuum, so this removes the continuum less the plinth.

Usage:
    $LPL build_tables.py [--planet P ...] [--kind lw|sw ...] [--ngpt N ...] [--dry-run]

``--ngpt`` keeps only the jobs at those g-point counts (others are not rewritten).
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np

# FROZEN COPY (tests only): scripts/experiments/socrates_phase3/build_tables.py
# at f6784629 (SOCRATES Phase 3, merged into develop at 32791438). Its default
# variant is the code that built the 18 Phase 3 CORK tables in
# climt/_data/cork/correlated_k/ (mars_*, trappist1e_hab{1,2}_* incl. _g2/_g8);
# that path is unchanged from be840503, the copy frozen before; f6784629 adds
# the Task 9 variants (soc_g32, nocont) on top.
# The identity test (test_cork_front_end.py) uses get_kappa and the constants.
# Changed from the original: this comment and the import block (``gen`` is the
# frozen old driver; ``spectral_text``, which only soc_edges/jobs_for/run use,
# is imported from its original directory). REPO keeps its meaning because this
# file sits as deep as the original; HERE, and so TABLE_DIR, point into
# tests/spectral/cork/ (the test never calls run(), and patches KAPPA_DIR to a
# tmp dir, so this copy never writes a table or a kappa cache). Everything else
# is verbatim.
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "scripts" / "experiments" / "socrates_phase3"))
from tests.spectral.cork import _old_driver as gen  # noqa: E402
import spectral_text as st  # noqa: E402

RECIPE = dict(dnu=0.1, line_shape="pseudovoigt", binning=False,
              include_mtckd_continuum=True)
RECIPE_TAG = "dnu0.1_pseudovoigt_unbinned_cont"
NOCONT_RECIPE = dict(RECIPE, include_mtckd_continuum=False)
NOCONT_TAG = "dnu0.1_pseudovoigt_unbinned_nocont"
VARIANTS = ("default", "soc_g32", "nocont")
RANGES = {"lw": (10.0, 3250.0), "sw": (500.0, 50000.0)}
SHIPPED_DIR = REPO / "climt" / "_data" / "cork" / "correlated_k"
TABLE_DIR = HERE / "tables"
OUT = REPO / "debug_data" / "socrates_phase3"
KAPPA_DIR = OUT / "kappa"
PLANETS = ("trappist1e_hab1", "trappist1e_hab2", "mars")
SHIPPED_NGPT = (2, 8)
SOC_NGPT = (2, 8)
REF_NGPT = 32
LW_CANDIDATE_NGPT = (4,)
SPLIT_GB = 6.0  # float64 kappa above this is sampled in two halves
SPLIT_NU = 14000.0


def socrates_path(name):
    cache = Path(os.environ.get("CLIMT_SOCRATES_CACHE",
                                Path.home() / ".cache" / "climt" / "socrates"))
    return cache / name


def soc_edges(planet, kind):
    """(edges, solar_band_flux or None) on SOCRATES's band edges, CORK order."""
    cfg = gen.SCENARIOS[planet]
    soc_name = st.PLANET_FILES[planet][kind]
    edges, perm = st.cork_edges(socrates_path(soc_name))
    flux = None
    if kind == "sw":
        fractions = st.read_solar_fractions(socrates_path(soc_name))
        flux = np.empty(len(fractions))
        flux[perm] = fractions * cfg["toa_irradiance_W_m2"]
    return edges, flux, f"socrates:{soc_name}"


def jobs_for(planet, kind, variant="default"):
    """[(path, edges, ngpt, solar_band_flux, edges_source)] for one sample."""
    shipped = gen._default_edges(gen.SCENARIOS[planet], kind)
    if variant == "soc_g32":
        if kind != "sw":
            return []
        edges, flux, src = soc_edges(planet, kind)
        return [(TABLE_DIR / f"{planet}_sw_soc_g{REF_NGPT}.nc", edges, REF_NGPT,
                 flux, src)]
    if variant == "nocont":
        edges, flux, src = soc_edges(planet, kind)
        return [(TABLE_DIR / f"{planet}_{kind}_soc_g8_nocont.nc", edges, 8,
                 flux, src)]
    out = []
    for n in SHIPPED_NGPT:
        out.append((SHIPPED_DIR / f"{planet}_{kind}_g{n}.nc", shipped, n, None,
                    "shipped"))
    if kind == "lw":
        for n in LW_CANDIDATE_NGPT:
            out.append((TABLE_DIR / f"{planet}_lw_g{n}.nc", shipped, n, None,
                        "shipped"))
    if kind == "sw":
        out.append((TABLE_DIR / f"{planet}_sw_g{REF_NGPT}.nc", shipped, REF_NGPT,
                    None, "shipped"))
    edges, flux, src = soc_edges(planet, kind)
    for n in SOC_NGPT:
        out.append((TABLE_DIR / f"{planet}_{kind}_soc_g{n}.nc", edges, n, flux,
                    src))
    return out


def kappa_shape(planet, kind):
    cfg = gen.SCENARIOS[planet]
    lo, hi = RANGES[kind]
    nnu = len(gen._nu_grid(lo, hi, RECIPE["dnu"]))
    shape = (len(cfg["T_grid"]), len(cfg["p_grid"]))
    if cfg["h2o_vmr_grid"] is not None:
        shape += (len(cfg["h2o_vmr_grid"]),)
    return shape + (nnu,)


def get_kappa(planet, kind, variant="default"):
    recipe, tag = ((NOCONT_RECIPE, NOCONT_TAG) if variant == "nocont"
                   else (RECIPE, RECIPE_TAG))
    lo, hi = RANGES[kind]
    path = KAPPA_DIR / f"{planet}_{kind}_{lo:g}-{hi:g}_{tag}.npy"
    nu_grid = gen._nu_grid(lo, hi, recipe["dnu"])
    if path.exists():
        print(f"[{planet}/{kind}] reusing {path}", flush=True)
        kappa = np.load(path, mmap_mode="r")
        assert kappa.shape == kappa_shape(planet, kind), (
            f"stale kappa cache {path}: {kappa.shape} != {kappa_shape(planet, kind)}")
        return kappa, nu_grid
    gb = np.prod(kappa_shape(planet, kind)) * 8 / 1e9
    KAPPA_DIR.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp.npy")
    if gb > SPLIT_GB:
        # Sample in two halves at SPLIT_NU on the same dnu grid, writing each
        # straight into a float32 memmap, to bound peak memory.
        dnu = recipe["dnu"]
        n_lo = int(round((SPLIT_NU - lo) / dnu))
        out = np.lib.format.open_memmap(tmp, mode="w+", dtype=np.float32,
                                        shape=kappa_shape(planet, kind))
        k, _ = gen.sample_kappa(planet, lo, lo + (n_lo - 1) * dnu, **recipe)
        assert k.shape[-1] == n_lo
        out[..., :n_lo] = k
        del k
        k, _ = gen.sample_kappa(planet, lo + n_lo * dnu, hi, **recipe)
        assert n_lo + k.shape[-1] == len(nu_grid)
        out[..., n_lo:] = k
        del k
        out.flush()
        del out
        tmp.rename(path)
        return np.load(path, mmap_mode="r"), nu_grid
    kappa, _ = gen.sample_kappa(planet, lo, hi, **recipe)
    kappa = kappa.astype(np.float32)
    np.save(tmp, kappa)
    tmp.rename(path)
    return kappa, nu_grid


def run(planet, kind, dry_run=False, ngpt=None, variant="default"):
    jobs = jobs_for(planet, kind, variant)
    if not jobs:
        return 0
    if ngpt:
        jobs = [j for j in jobs if j[2] in ngpt]
    gb = np.prod(kappa_shape(planet, kind)) * 8 / 1e9
    print(f"[{planet}/{kind}] kappa {kappa_shape(planet, kind)} = {gb:.2f} GB "
          f"(float64), {len(jobs)} tables", flush=True)
    for path, edges, n, flux, src in jobs:
        print(f"    {path.relative_to(REPO)}  ngpt={n}  nband={len(edges)-1}  "
              f"edges {edges[0]:g}-{edges[-1]:g}  {src}", flush=True)
    if dry_run:
        return len(jobs)
    t0 = time.time()
    kappa, nu_grid = get_kappa(planet, kind, variant)
    print(f"[{planet}/{kind}] kappa ready in {time.time() - t0:.0f} s", flush=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    for path, edges, n, flux, src in jobs:
        tag = NOCONT_TAG if variant == "nocont" else RECIPE_TAG
        attrs = {"recipe": f"R: {tag}", "edges_source": src,
                 "socrates_file": st.PLANET_FILES[planet][kind],
                 "built_by": "scripts/experiments/socrates_phase3/build_tables.py"}
        gen.write_table_from_kappa(planet, kind, kappa, nu_grid, edges, n,
                                   str(path), solar_band_flux=flux, attrs=attrs)
    print(f"[{planet}/{kind}] done in {time.time() - t0:.0f} s", flush=True)
    return len(jobs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--planet", nargs="*", default=list(PLANETS))
    ap.add_argument("--kind", nargs="*", default=["lw", "sw"])
    ap.add_argument("--ngpt", nargs="*", type=int, default=None)
    ap.add_argument("--variant", choices=VARIANTS, default="default")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if not args.dry_run:
        gen.set_numba_threads(None)
    total = 0
    for planet in args.planet:
        for kind in args.kind:
            total += run(planet, kind, args.dry_run, args.ngpt, args.variant)
    print(f"{total} tables")


if __name__ == "__main__":
    main()
