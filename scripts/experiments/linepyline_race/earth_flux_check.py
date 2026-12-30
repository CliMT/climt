"""Flux effect of the race errors in the shipped default earth_low_res_lw.

earth_node_check.py saves race-free (serial) k-coefficients for two CO2 slices
of the table (464 ppm and 10000 ppm). This script copies the shipped table,
overwrites those two slices with the serial values, and runs CORK-LW with both
tables on a moist Earth column with CO2 set exactly on each slice (so the
runtime CO2 interpolation reads only that slice). The difference is the flux
error the race left in the shipped table at those CO2 values.

Run in the climt env, after earth_node_check.py:
    conda run -n climt python scripts/experiments/linepyline_race/earth_flux_check.py
"""
from __future__ import annotations

import os
import shutil

import netCDF4
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = os.path.join(REPO, "debug_data", "linepyline_race")
SHIPPED = os.path.join(REPO, "climt", "_data", "cork", "correlated_k",
                       "earth_low_res_lw.nc")
PATCHED = os.path.join(OUT, "earth_low_res_lw_serialpatched.nc")


def make_patched():
    sl = np.load(os.path.join(OUT, "earth_serial_slices.npz"))
    shutil.copyfile(SHIPPED, PATCHED)
    with netCDF4.Dataset(PATCHED, "a") as d:
        k = d["k_coefficients"]
        co2 = np.array(d["co2_vmr_grid"][:])
        for key in sl.files:
            iC = int(key.split("_c")[1])
            k[0, :, :, :, :, :, iC] = sl[key].astype(np.float32)
    return co2


def column(table, co2, q_sfc, nz=40):
    from climt import get_default_state, get_grid
    from climt._components.cork import CorkLongwaveRadiation
    lw = CorkLongwaveRadiation(optics="correlated_k", table=table)
    st = get_default_state([lw], grid_state=get_grid(nz=nz))
    p = st["air_pressure"].values[:, 0, 0]
    ps = st["air_pressure_on_interface_levels"].values[0, 0, 0]
    # moist-adiabat-like profile: 6.5 K/km below ~200 hPa, isothermal above
    Ts = 295.0
    T = np.maximum(Ts * (p / ps) ** (287.0 * 6.5e-3 / 9.81), 200.0)
    st["air_temperature"].values[:, 0, 0] = T
    st["surface_temperature"].values[:] = Ts
    st["specific_humidity"].values[:, 0, 0] = q_sfc * (p / ps) ** 3
    st["mole_fraction_of_carbon_dioxide_in_air"].values[:] = co2
    _, diag = lw(st)
    up = diag["upwelling_longwave_flux_in_air"].values[:, 0, 0]
    dn = diag["downwelling_longwave_flux_in_air"].values[:, 0, 0]
    hr = diag["air_temperature_tendency_from_longwave"].values[:, 0, 0]
    return up[-1], dn[0], hr.copy()


def main():
    co2_grid = make_patched()
    print("CORK-LW on a moist column (Ts=295 K, 6.5 K/km, q=q_sfc (p/ps)^3), "
          "shipped vs serial-patched table")
    for iC in (5, 9):
        for q in (0.0, 0.015):
            olr_s, dlr_s, hr_s = column(SHIPPED, co2_grid[iC], q)
            olr_p, dlr_p, hr_p = column(PATCHED, co2_grid[iC], q)
            print(f"  CO2 {co2_grid[iC] * 1e6:6.0f} ppm, q_sfc {q:.3f}: OLR {olr_p:.3f} "
                  f"(shipped - serial {olr_s - olr_p:+.2e}), DLR_sfc {dlr_p:.3f} "
                  f"({dlr_s - dlr_p:+.2e}), max|dHR| {np.abs(hr_s - hr_p).max():.2e} K/day")


if __name__ == "__main__":
    main()
