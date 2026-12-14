"""Build the SOCRATES Phase 3 CORK tables (linepyline env).

One kappa sample per (planet, kind) over the union range (LW 10-3250,
SW 500-50000 cm^-1) with recipe R (dnu 0.1, pseudo-Voigt, unbinned, scenario
continuum), cached as float32 .npy in debug_data/socrates_phase3/kappa/. The
settings come from the CORK recipe scripts/spectral/recipes/cork/
<planet>_<kind>_g8.toml (``kappa_range_cm1``, ``kappa_dtype``,
``kappa_split_cm1`` hold the union range, float32 and the two-piece sampling).
The shipped tables are built by their own recipes with
``python -m scripts.spectral build``; this script is kept for the SOCRATES-edge
and g4/g32 experiment tables. From each sample:

- shipped-edge tables at ngpt 2, 8 -> climt/_data/cork/correlated_k/<name>_g{2,8}.nc
  (SW also ngpt 32 -> scripts/experiments/socrates_phase3/tables/<name>_g32.nc);
- SOCRATES-edge tables at ngpt 2, 8 -> tables/<planet>_<kind>_soc_g{2,8}.nc,
  SW with solar_band_flux = block-2 fraction x TOA irradiance (CORK order);
- LW candidate tables on shipped edges at ngpt 4 -> tables/<planet>_lw_g4.nc
  (Joy, 2026-12-14: is g4 a reasonable compromise between g2 and g8?).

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

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(HERE))
from scripts.spectral.cork import build as gen  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402
import spectral_text as st  # noqa: E402

RECIPE_TAG = "dnu0.1_pseudovoigt_unbinned_cont"
RECIPES = REPO / "scripts" / "spectral" / "recipes" / "cork"
SHIPPED_DIR = REPO / "climt" / "_data" / "cork" / "correlated_k"
TABLE_DIR = HERE / "tables"
OUT = REPO / "debug_data" / "socrates_phase3"
KAPPA_DIR = OUT / "kappa"
PLANETS = ("trappist1e_hab1", "trappist1e_hab2", "mars")
SHIPPED_NGPT = (2, 8)
SOC_NGPT = (2, 8)
REF_NGPT = 32
LW_CANDIDATE_NGPT = (4,)


def recipe(planet, kind):
    """Recipe R for (planet, kind): the shipped _g8 table's CORK recipe."""
    r = load(str(RECIPES / f"{planet}_{kind}_g8.toml"))
    assert (r.dnu_cm1, r.line_shape, r.binning, r.include_mtckd_continuum) == (
        0.1, "pseudovoigt", False, True), f"{r.path} is not recipe R"
    return r


def socrates_path(name):
    cache = Path(os.environ.get("CLIMT_SOCRATES_CACHE",
                                Path.home() / ".cache" / "climt" / "socrates"))
    return cache / name


def jobs_for(planet, kind):
    """[(path, edges, ngpt, solar_band_flux, edges_source)] for one sample."""
    r = recipe(planet, kind)
    shipped = r.band_edges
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
    soc_name = st.PLANET_FILES[planet][kind]
    edges, perm = st.cork_edges(socrates_path(soc_name))
    flux = None
    if kind == "sw":
        fractions = st.read_solar_fractions(socrates_path(soc_name))
        flux = np.empty(len(fractions))
        flux[perm] = fractions * r.toa_irradiance_W_m2
    for n in SOC_NGPT:
        out.append((TABLE_DIR / f"{planet}_{kind}_soc_g{n}.nc", edges, n, flux,
                    f"socrates:{soc_name}"))
    return out


def kappa_shape(planet, kind):
    r = recipe(planet, kind)
    lo, hi = gen.sample_range(r)
    nnu = len(gen.nu_grid(lo, hi, r.dnu_cm1))
    shape = (len(r.T_grid), len(r.p_grid))
    if r.h2o_vmr_grid is not None:
        shape += (len(r.h2o_vmr_grid),)
    return shape + (nnu,)


def get_kappa(planet, kind):
    r = recipe(planet, kind)
    lo, hi = gen.sample_range(r)
    path = KAPPA_DIR / f"{planet}_{kind}_{lo:g}-{hi:g}_{RECIPE_TAG}.npy"
    nu_grid = gen.nu_grid(lo, hi, r.dnu_cm1)
    if path.exists():
        print(f"[{planet}/{kind}] reusing {path}", flush=True)
        kappa = np.load(path, mmap_mode="r")
        assert kappa.shape == kappa_shape(planet, kind), (
            f"stale kappa cache {path}: {kappa.shape} != {kappa_shape(planet, kind)}")
        return kappa, nu_grid
    KAPPA_DIR.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp.npy")
    if r.kappa_split_cm1 is not None:
        # Sample in two pieces (kappa_split_cm1) on the same dnu grid, writing
        # each straight into a float32 memmap, to bound peak memory.
        out = np.lib.format.open_memmap(tmp, mode="w+", dtype=np.float32,
                                        shape=kappa_shape(planet, kind))
        _, nu = gen.sample_kappa(r, out=out)
        assert np.array_equal(nu, nu_grid)
        out.flush()
        del out
        tmp.rename(path)
        return np.load(path, mmap_mode="r"), nu_grid
    kappa, nu = gen.sample_kappa(r)
    assert np.array_equal(nu, nu_grid)
    np.save(tmp, kappa)
    tmp.rename(path)
    return kappa, nu_grid


def run(planet, kind, dry_run=False, ngpt=None):
    jobs = jobs_for(planet, kind)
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
    kappa, nu_grid = get_kappa(planet, kind)
    print(f"[{planet}/{kind}] kappa ready in {time.time() - t0:.0f} s", flush=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    for path, edges, n, flux, src in jobs:
        attrs = {"recipe": f"R: {RECIPE_TAG}", "edges_source": src,
                 "socrates_file": st.PLANET_FILES[planet][kind],
                 "built_by": "scripts/experiments/socrates_phase3/build_tables.py"}
        gen.write_table_from_kappa(recipe(planet, kind), kappa, nu_grid, edges, n,
                                   str(path), solar_band_flux=flux, attrs=attrs)
    print(f"[{planet}/{kind}] done in {time.time() - t0:.0f} s", flush=True)
    return len(jobs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--planet", nargs="*", default=list(PLANETS))
    ap.add_argument("--kind", nargs="*", default=["lw", "sw"])
    ap.add_argument("--ngpt", nargs="*", type=int, default=None)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if not args.dry_run:
        gen.set_numba_threads(None)
    total = 0
    for planet in args.planet:
        for kind in args.kind:
            total += run(planet, kind, args.dry_run, args.ngpt)
    print(f"{total} tables")


if __name__ == "__main__":
    main()
