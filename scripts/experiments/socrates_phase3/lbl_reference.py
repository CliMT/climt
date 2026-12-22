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
from scripts.spectral.recipe import load  # noqa: E402

NU_MIN, NU_MAX, DNU = 10.0, 3250.0, 0.1
D_CORK = 1.66
OUT = REPO / "debug_data" / "socrates_phase3"


def set_numba_threads(requested=None) -> int:
    """linepyline's numba line kernels lose updates on more than one thread
    unless the installed linepyline has the race fix
    (rodrigo-caballero/linepyline#1): run numba on one thread unless it does.
    (This was scripts.spectral.cork.build.set_numba_threads until CORK left
    linepyline in plan Task 8 of the unified builder.)"""
    import numba
    from linepyline import heavy_lifting_numba as hln
    if requested is None:
        requested = numba.config.NUMBA_NUM_THREADS if hasattr(hln, "lines_by_window") else 1
        if requested == 1:
            print("linepyline's numba kernels have the thread race: running numba on "
                  "one thread")
    numba.set_num_threads(int(requested))
    return numba.get_num_threads()


PAR_FIELDS = {  # HITRAN 160-character record: name -> (start, end)
    "nu_l": (3, 15), "sw": (15, 25), "a": (25, 35), "gamma_air": (35, 40),
    "gamma_self": (40, 45), "elower": (45, 55), "n_air": (55, 59),
    "delta_air": (59, 67), "gp": (146, 153), "gpp": (153, 160),
}


def read_par(path):
    """HITRAN .par lines as an xarray Dataset in linepyline's layout."""
    cols = {k: [] for k in PAR_FIELDS}
    cols["molec_id"], cols["local_iso_id"] = [], []
    with open(path) as fh:
        for line in fh:
            if len(line.rstrip("\n")) < 160:
                continue
            for k, (a, b) in PAR_FIELDS.items():
                cols[k].append(float(line[a:b]))
            cols["molec_id"].append(int(line[0:2]))
            iso = line[2]
            cols["local_iso_id"].append(10 if iso == "0" else (int(iso) if iso.isdigit() else 11 + ord(iso) - ord("A")))
    nu = np.array(cols.pop("nu_l"))
    return xr.Dataset({k: ("nu_l", np.array(v)) for k, v in cols.items()}, coords={"nu_l": nu})


def splice_all_isotopologues(rtm, par_paths):
    """Replace CO2 lines inside each .par file's range by that file's (all-isotopologue) lines.

    linepyline scales every CO2 line with the main isotopologue's partition sum
    and molar mass; for the minor isotopologues this is an approximation (the
    partition-sum ratio Q(296)/Q(T) differs by a few per cent between them).
    HITRAN line intensities already include natural abundance.
    """
    ds = rtm.line_data["CO2"]
    for path in par_paths:
        new = read_par(path)
        lo, hi = float(new.nu_l.min()), float(new.nu_l.max())
        keep = ds.where((ds.nu_l < lo) | (ds.nu_l > hi), drop=True)
        ds = xr.concat([keep, new[list(keep.data_vars)]], dim="nu_l").sortby("nu_l")
        print(f"  CO2 {lo:.0f}-{hi:.0f} cm^-1: {int(new.local_iso_id.max())} isotopologues, "
              f"{new.sizes['nu_l']} lines", flush=True)
    rtm.line_data["CO2"] = ds


def lbl_fluxes(rtm, p_mid, ps, T_mid, Ts, q, absorbers, continuum=True, cutoff=25.0):
    """Interface fluxes from linepyline's own two-stream, TOA first."""
    p_da = xr.DataArray(p_mid, dims=("p",), coords={"p": p_mid})
    T_da = xr.DataArray(T_mid, dims=("p",), coords={"p": p_mid})
    q_da = xr.DataArray(q, dims=("p",), coords={"p": p_mid})
    p_f, ps_f, T_f, Ts_f, q_f, RH_f = rtm.format_input(p_da, float(ps), T_da, float(Ts), q_da, None)
    rtm.get_optical_depth(NU_MIN, NU_MAX, DNU, p_f, ps_f, T_f, q=q_f, RH=RH_f,
                          absorbers=absorbers, line_shape="pseudovoigt",
                          binning=False, include_mtckd_continuum=continuum,
                          cutoff=cutoff)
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


def planet(name, cutoff=25.0, par_paths=()):
    """LBL fluxes for ``name``; a non-default line cut-off (cm^-1) goes to
    lbl_{name}_cut{N}.npz, all-isotopologue CO2 lines (``par_paths``) add _alliso."""
    # The old driver's SCENARIOS[name], now the planet's CORK recipe.
    cfg = load(str(REPO / "scripts/spectral/recipes/cork" / f"{name}_lw_g8.toml")).scenario()
    c = np.load(OUT / f"columns_{name}.npz")
    order = np.argsort(c["p_mid"])                 # TOA first
    p_mid, T_mid, q = c["p_mid"][order], c["T_mid"][order], c["q"][order]
    absorbers = {k: v for k, v in cfg["absorbers"].items() if k != "H2O"}
    rtm = lpl.rtm(background_gas=cfg["background_gas"], use_numba=True)
    if par_paths:
        splice_all_isotopologues(rtm, par_paths)
    t0 = time.time()
    nu, up, dn, p_int = lbl_fluxes(rtm, p_mid, float(c["ps"]), T_mid,
                                   float(c["Ts"]), q, absorbers, cutoff=cutoff)
    olr = float(up[0].sum() * DNU)
    tag = ("" if cutoff == 25.0 else f"_cut{cutoff:g}") + ("_alliso" if par_paths else "")
    np.savez(OUT / f"lbl_{name}{tag}.npz", nu=nu, lw_up=up, lw_dn=dn,
             p_int_lbl=p_int, olr=olr, dnu=DNU, D=D_CORK)
    print(f"{name}{tag}: LBL OLR {olr:.3f} W/m^2, surface down "
          f"{dn[-1].sum() * DNU:.3f} W/m^2 ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--planet", nargs="*")
    ap.add_argument("--earth-regression", action="store_true")
    ap.add_argument("--cutoff", type=float, default=25.0,
                    help="line cut-off in cm^-1 (linepyline default 25)")
    ap.add_argument("--all-iso", nargs="*", default=[], metavar="PAR",
                    help="HITRAN .par files with all CO2 isotopologues to splice in")
    a = ap.parse_args()
    set_numba_threads(None)
    if a.earth_regression:
        earth_regression()
    for name in a.planet or []:
        planet(name, a.cutoff, a.all_iso)
