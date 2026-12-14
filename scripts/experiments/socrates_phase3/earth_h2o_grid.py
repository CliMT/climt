"""Earth LW: CORK table(s) against RRTMG on one moist column (climt-dev).

Joy's decision 2026-12-14 (SOCRATES Phase 3): rebuild earth_low_res_lw with two
H2O nodes per decade. This prints OLR, surface downward LW and the heating-rate
difference to RRTMG for each table given, on the modelling tour's sounding
(lapse-rate profile, Ts 288 and 300 K, RH 0.8, CO2 280 ppm, nz 40).

Usage:
    python earth_h2o_grid.py TABLE [TABLE ...]
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import sympl

import climt
from climt import CorkLongwaveRadiation, RRTMGLongwave, get_default_state, get_grid

REPO = Path(__file__).resolve().parents[3]
TOUR = REPO / "docs" / "modelling-tour" / "_tour"
CO2_PPM = 280.0


def _soundings():
    spec = importlib.util.spec_from_file_location("soundings", TOUR / "soundings.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def column(comp, nz=40, Ts=288.0):
    s = _soundings()
    state = get_default_state([comp], grid_state=get_grid(nx=1, ny=1, nz=nz))
    p = state["air_pressure"].values[:, 0, 0]
    ps = float(state["surface_air_pressure"].values.ravel()[0])
    T, q = s.lapse_rate_sounding(p, ps, T_surf=Ts, rh=0.8)
    s.apply_sounding(state, T, q, T_surf=Ts)
    key = "mole_fraction_of_carbon_dioxide_in_air"
    if key in state:
        state[key].values[:] = CO2_PPM * 1e-6
    tend, diag = comp(state)
    up = np.asarray(diag["upwelling_longwave_flux_in_air"].values)[:, 0, 0]
    dn = np.asarray(diag["downwelling_longwave_flux_in_air"].values)[:, 0, 0]
    q = np.asarray(tend["air_temperature"].values)[:, 0, 0]
    units = str(comp.tendency_properties["air_temperature"]["units"])
    if "day" not in units:                      # CORK: K/s; RRTMG: K/day
        q = q * 86400.0
    return up[-1], dn[0], q, p


def main(tables):
    sympl.set_backend(climt.UnytBackend())
    # RRTMG first for every Ts: after a CORK call, get_default_state sizes the
    # band-dimensioned surface emissivity for CORK's 14 bands, not RRTMG's 16.
    ref = {Ts: column(RRTMGLongwave(), Ts=Ts) for Ts in (288.0, 300.0)}
    for Ts, (olr_r, sfc_r, q_r, p) in ref.items():
        print(f"--- Ts {Ts:.0f} K, RH 0.8")
        print(f"{'RRTMG':40s} OLR {olr_r:7.2f}  sfc down {sfc_r:7.2f}")
        for t in tables:
            olr, sfc, q, _ = column(CorkLongwaveRadiation(optics="correlated_k", table=t), Ts=Ts)
            dq = q - q_r
            trop = p > 100e2
            print(f"{Path(t).name:40s} OLR {olr:7.2f} ({olr - olr_r:+6.2f})  "
                  f"sfc down {sfc:7.2f} ({sfc - sfc_r:+6.2f})  "
                  f"max|dQ| p>100hPa {np.abs(dq[trop]).max():.2f} K/day")


if __name__ == "__main__":
    main(sys.argv[1:] or ["earth_low_res_lw"])
