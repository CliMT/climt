"""Historical: this script samples kappa with scripts/spectral/cork/kappa_sampling.py
(linepyline), deleted in plan Task 8 of the unified spectral builder, when CORK moved
to the shared line-by-line engine. Check out 62715d76 (the last commit with it) in
the linepyline env to rerun it.

Is the shipped default earth_low_res_lw (linepyline:earth_hifi) race-contaminated?

The table was built 2026-06-04 with
    generate_cork_tables_linepyline.py --scenario earth_hifi --kind lw
        --ngpt 8 --dnu 0.1 --line-shape pseudovoigt --decouple-continuum
i.e. linepyline's non-binned numba kernel (heavy_lifting), multi-threaded.
Its k_coefficients are the LINE-ONLY k-distribution; the MT_CKD continuum is
stored separately (continuum_kappa, band means).

For whole CO2 slices of the table this script recomputes the line-only kappa
exactly as build_table does (sample_kappa_grid, continuum off) with
numba.set_num_threads(1) (race-free; this kernel has no edge bug) and with the
default thread count, converts both to the 14-band, 8-g-point k-distribution
and compares them with the shipped k_coefficients[0, :, :, :, :, :, iC].

Run in the linepyline env:
    conda run -n linepyline python scripts/experiments/linepyline_race/earth_node_check.py
"""
from __future__ import annotations

import os
import sys
import time

import netCDF4
import numba
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "scripts"))
sys.path.insert(0, REPO)
from spectral.cork.kappa_sampling import sample_kappa_grid  # noqa: E402
from spectral.cork.k_distribution import kappa_to_k_coeffs  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402

SHIPPED = os.path.join(REPO, "climt", "_data", "cork", "correlated_k",
                       "earth_low_res_lw.nc")
NTHREADS = numba.config.NUMBA_NUM_THREADS


def slice_k(cfg, co2, nthreads):
    numba.set_num_threads(nthreads)
    edges = cfg["lw_band_edges"]
    nu = np.arange(edges[0], edges[-1] + 0.05, 0.1)
    kap = sample_kappa_grid(
        background_gas=cfg["background_gas"], absorbers={"CO2": float(co2)},
        T_grid=cfg["T_grid"], p_grid=cfg["p_grid"], nu_grid=nu,
        h2o_vmr_grid=cfg["h2o_vmr_grid"], line_shape="pseudovoigt",
        binning=False, include_mtckd_continuum=False,
    )                                             # (nT, nP, nX, nNu)
    kc, _ = kappa_to_k_coeffs(kap, nu, edges, 8)  # (nT, nP, nX, nband, ngpt)
    return np.moveaxis(kc, (3, 4), (0, 1))        # (nband, ngpt, nT, nP, nX)


def stats(name, k, ref):
    rel = np.abs(k - ref) / np.maximum(np.abs(ref), 1e-300)
    print(f"  {name:28s} max rel {rel.max():.2e}  median {np.median(rel):.2e}  "
          f"nodes >1e-4: {(rel > 1e-4).sum()}  >1e-3: {(rel > 1e-3).sum()}  "
          f">1e-2: {(rel > 1e-2).sum()}  of {rel.size}")
    return rel


def main():
    # The old driver's SCENARIOS["earth_hifi"], now earth_low_res_lw's recipe.
    cfg = load(os.path.join(REPO, "scripts", "spectral", "recipes", "cork",
                            "earth_hifi_lw.toml")).scenario()
    with netCDF4.Dataset(SHIPPED) as d:
        ship = np.array(d["k_coefficients"][:])[0]   # (band, gpt, T, P, X, C)
        co2_grid = np.array(d["co2_vmr_grid"][:])
    assert np.allclose(co2_grid, cfg["co2_vmr_grid"])
    out = os.path.join(REPO, "debug_data", "linepyline_race")
    os.makedirs(out, exist_ok=True)
    saved = {}
    for iC in (5, 9):
        co2 = co2_grid[iC]
        t0 = time.time()
        ser = slice_k(cfg, co2, 1)
        t1 = time.time()
        par = slice_k(cfg, co2, NTHREADS)
        t2 = time.time()
        print(f"\nCO2 node {iC} = {co2 * 1e6:.0f} ppm  (serial {t1 - t0:.0f} s, "
              f"{NTHREADS}-thread {t2 - t1:.0f} s)")
        saved[f"serial_c{iC}"] = ser
        s = ship[..., iC]
        stats("shipped vs serial", s, ser)
        stats(f"{NTHREADS}-thread rerun vs serial", par, ser)
        rel = np.abs(s - ser) / np.maximum(np.abs(ser), 1e-300)
        if rel.max() > 1e-6:
            ib, ig, iT, iP, iX = np.unravel_index(rel.argmax(), rel.shape)
            print(f"    worst shipped node: band {ib} ({cfg['lw_band_edges'][ib]:.0f}-"
                  f"{cfg['lw_band_edges'][ib + 1]:.0f}) g{ig} T={cfg['T_grid'][iT]:.0f} "
                  f"p={cfg['p_grid'][iP]:.0e} X_H2O={cfg['h2o_vmr_grid'][iX]:.0e}: "
                  f"{s[ib, ig, iT, iP, iX]:.4e} vs {ser[ib, ig, iT, iP, iX]:.4e}")
            per_band = [f"{rel[b].max():.1e}" for b in range(rel.shape[0])]
            print(f"    max rel err per band: {per_band}")
    # serial (race-free) slices, (band, gpt, T, P, X), for earth_flux_check.py
    np.savez(os.path.join(out, "earth_serial_slices.npz"), **saved)


if __name__ == "__main__":
    main()
