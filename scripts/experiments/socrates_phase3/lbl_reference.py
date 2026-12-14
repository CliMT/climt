"""LW line-by-line reference on the planet columns (linepyline env).

Usage:
    $LPL lbl_reference.py --planet P        -> debug_data/socrates_phase3/lbl_{P}.npz
    $LPL lbl_reference.py --earth-regression

Recipe: dnu 0.1 over 10-3250 cm^-1, D = 1.66 (CORK's diffusivity), pseudo-Voigt,
unbinned, continuum as the planet's scenario, rtm built with the scenario's
background_gas and absorbers. p and T are passed to linepyline exactly as
scripts/experiments/lbl_olr_tiebreak.py does: layer-mid pressures ascending
(TOA first); surface pressure p_mid[-1] for the Earth regression (as the
tiebreak) and the column's surface pressure for the planets. linepyline puts interfaces at [0, midpoints
of p, ps]; those interface pressures are saved as p_int_lbl.

Output arrays (TOA first): nu (nnu,), lw_up, lw_dn (nlev+1, nnu) in
W/m^2/cm^-1, both positive; p_int_lbl (nlev+1,); olr (W/m^2).
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr
import linepyline as lpl

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
from scripts.spectral.cork.build import set_numba_threads  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402

NU_MIN, NU_MAX, DNU = 10.0, 3250.0, 0.1
D_CORK = 1.66
OUT = REPO / "debug_data" / "socrates_phase3"


def lbl_fluxes(rtm, p_mid, ps, T_mid, Ts, q, absorbers, continuum=True):
    """Interface fluxes from linepyline's own two-stream, TOA first."""
    p_da = xr.DataArray(p_mid, dims=("p",), coords={"p": p_mid})
    T_da = xr.DataArray(T_mid, dims=("p",), coords={"p": p_mid})
    q_da = xr.DataArray(q, dims=("p",), coords={"p": p_mid})
    p_f, ps_f, T_f, Ts_f, q_f, RH_f = rtm.format_input(p_da, float(ps), T_da, float(Ts), q_da, None)
    rtm.get_optical_depth(NU_MIN, NU_MAX, DNU, p_f, ps_f, T_f, q=q_f, RH=RH_f,
                          absorbers=absorbers, line_shape="pseudovoigt",
                          binning=False, include_mtckd_continuum=continuum)
    nu = rtm.get_nu_grid(NU_MIN, NU_MAX, DNU)
    B = rtm.Planck(nu, T_f)
    Bs = rtm.Planck(nu, Ts_f)
    _, _, Fup, Fdn = rtm.two_stream(B.data, Bs.data, rtm.tau_int,
                                    np.ones_like(np.asarray(Bs.data)), D_CORK)
    p_int = np.concatenate(([0.0], (p_mid[1:] + p_mid[:-1]) / 2, [float(ps)]))
    return np.asarray(nu), np.asarray(Fup), -np.asarray(Fdn), p_int


def earth_regression():
    d = np.load(REPO / "debug_data" / "forward_profile.npz", allow_pickle=True)
    order = np.argsort(d["p_mid_Pa"])
    p = d["p_mid_Pa"][order]
    rtm = lpl.rtm(background_gas="air", use_numba=True)
    nu, up, dn, _ = lbl_fluxes(rtm, p, float(p[-1]), d["T_ref"][order],
                               float(d["T_surf"]), d["q_ref_moist"][order],
                               {"CO2": float(d["CO2"])})
    print(f"EARTH MOIST LBL OLR (10-3250 cm^-1) = {up[0].sum() * DNU:.4f} W/m^2")


def planet(name):
    # The old driver's SCENARIOS[name], now the planet's CORK recipe.
    cfg = load(str(REPO / "scripts/spectral/recipes/cork" / f"{name}_lw_g8.toml")).scenario()
    c = np.load(OUT / f"columns_{name}.npz")
    order = np.argsort(c["p_mid"])                 # TOA first
    p_mid, T_mid, q = c["p_mid"][order], c["T_mid"][order], c["q"][order]
    absorbers = {k: v for k, v in cfg["absorbers"].items() if k != "H2O"}
    rtm = lpl.rtm(background_gas=cfg["background_gas"], use_numba=True)
    t0 = time.time()
    nu, up, dn, p_int = lbl_fluxes(rtm, p_mid, float(c["ps"]), T_mid,
                                   float(c["Ts"]), q, absorbers)
    olr = float(up[0].sum() * DNU)
    np.savez(OUT / f"lbl_{name}.npz", nu=nu, lw_up=up, lw_dn=dn,
             p_int_lbl=p_int, olr=olr, dnu=DNU, D=D_CORK)
    print(f"{name}: LBL OLR {olr:.3f} W/m^2, surface down "
          f"{dn[-1].sum() * DNU:.3f} W/m^2 ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--planet", nargs="*")
    ap.add_argument("--earth-regression", action="store_true")
    a = ap.parse_args()
    set_numba_threads(None)
    if a.earth_regression:
        earth_regression()
    for name in a.planet or []:
        planet(name)
