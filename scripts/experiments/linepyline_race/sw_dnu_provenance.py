"""Historical: this script samples kappa with scripts/spectral/cork/kappa_sampling.py
(linepyline), deleted in plan Task 8 of the unified spectral builder, when CORK moved
to the shared line-by-line engine. Check out 62715d76 (the last commit with it) in
the linepyline env to rerun it.

Which flags reproduce the shipped trappist1e_hab2_sw.nc?

The table's 2026-05-12 build is not recorded beyond the generator defaults
(dnu=0.5, lorentz, binning). This rebuilds one temperature row (T=261 K, all
15 pressures) serially with several dnu / binning choices and prints the
shipped/rebuilt k ratio for the upper g-point of SW bands 0 and 1. Ratio 1.00
identifies the build; the spread shows how unconverged the binned SW k is in dnu.

    conda run -n linepyline python scripts/experiments/linepyline_race/sw_dnu_provenance.py
"""
import sys, numpy as np, netCDF4
sys.path.insert(0, ".")
from scripts.spectral.recipe import load
from scripts.spectral.cork.kappa_sampling import sample_kappa_grid
from scripts.spectral.cork.k_distribution import kappa_to_k_coeffs
import numba; numba.set_num_threads(1)
# The old driver's SCENARIOS["trappist1e_hab2"] (grids only), now its CORK recipe.
cfg = load("scripts/spectral/recipes/cork/trappist1e_hab2_sw.toml").scenario()
edges = np.array([3250., 8000., 14000., 30000.])
ship = np.array(netCDF4.Dataset("climt/_data/cork/correlated_k/trappist1e_hab2_sw.nc")["k_coefficients"][:], dtype=float)[0]
T = cfg["T_grid"][5:6]
for dnu, ls, binning in [(0.5, "lorentz", True), (0.25, "lorentz", True), (1.0, "lorentz", True), (0.1, "lorentz", True), (0.5, "lorentz", False)]:
    nu = np.arange(edges[0], edges[-1] + dnu/2, dnu)
    k = sample_kappa_grid(background_gas=None, absorbers={"CO2": 1.0}, T_grid=T, p_grid=cfg["p_grid"], nu_grid=nu, line_shape=ls, binning=binning)
    kc, _ = kappa_to_k_coeffs(k, nu, edges, 2)   # (1, nP, nband, ngpt)
    r0 = ship[0, 1, 5, :] / kc[0, :, 0, 1]; r1 = ship[1, 1, 5, :] / kc[0, :, 1, 1]
    print(f"dnu={dnu} {ls} binning={binning}: shipped/rebuild band0 g1 p=1,1e3,1e5: {r0[0]:.2f} {r0[8]:.2f} {r0[-1]:.2f}; band1 g1: {r1[0]:.2f} {r1[8]:.2f} {r1[-1]:.2f}", flush=True)
