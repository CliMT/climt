"""Test columns for the CORK re-validation (unified builder plan Task 10; climt-dev).

Five columns, each a 30-layer climt column on a 1x1 grid:

- ``trappist1e_hab1``, ``trappist1e_hab2``, ``mars``: Phase 3's D4 columns,
  exactly as ``scripts/experiments/socrates_phase3/columns.py`` builds them
  (imported, not copied), so SOCRATES and CORK see the same state.
- ``earth_mls``: the McClatchey mid-latitude summer sounding (SOCRATES's
  ``data/mcc_profiles/one_km/mls.{t,q}``, interpolated in ln p onto climt's
  default 30-layer grid with p_s = 1013 hPa, T_s = 294 K), 400 ppm CO2.
  Only H2O and CO2 are set: the Earth LW table has only those absorbers.
- ``titan``: Titan's profile (``load_atmospheric_properties("titan")``,
  g = 1.352 m s^-2), p_s = 1467 hPa, T_s = 93.7 K, a troposphere
  T = max(71, 93.7 (p/p_s)^0.106) K (70.4 K near 100 hPa, as Huygens/HASI)
  under a stratosphere warming linearly in ln p from 71 K at 100 hPa to
  170 K at 1 hPa and isothermal above. The CH4 (5 %) and N2 of the Titan
  tables are premixed; the column carries no runtime gas.
  CORK's own Titan test (``tests/test_cork_titan_trappist.py``) runs the
  Titan table on climt's default (Earth) column, 200-300 K and 1000 hPa,
  outside the table's 70-200 K grid; that column is kept here as
  ``titan_testcol`` for the new-vs-old comparison only.

``frozen(case)`` returns the column as plain arrays (bottom-up, climt order)
plus g, c_p and the molar mass CORK converts specific humidity with, the
inputs ``lbl_column.py`` needs.
"""
from __future__ import annotations

import contextlib
import os
import re
import sys
from pathlib import Path

import numpy as np
import sympl

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "scripts" / "experiments" / "socrates_phase3"))
import columns as p3  # noqa: E402  (Phase 3's columns.py)

from climt import (  # noqa: E402
    get_default_state, get_grid, load_atmospheric_properties,
    reset_atmospheric_properties,
)
from climt._components.cork import CorkLongwaveRadiation, CorkShortwaveRadiation  # noqa: E402
from climt._components.cork.common import MOLAR_MASS_DRY_AIR  # noqa: E402
from climt._core import initialization as _init  # noqa: E402

NZ = 30
SOCRATES_SRC = os.environ.get("SOCRATES_SRC", "/Users/joymonteiro/github/other_libs/socrates_2511")
PHASE3 = tuple(p3.CASE_SETUP)                 # trappist1e_hab1, trappist1e_hab2, mars
EXTRA = {
    # case: (profile or None, stellar irradiance, p_s or None for climt's default)
    "earth_mls": ("earth", 1361.0, 101300.0),
    "titan": ("titan", 15.0, 146700.0),
    "titan_testcol": (None, 15.0, None),
}
CASES = PHASE3 + tuple(EXTRA)


def _read_cdl(path, var):
    data = open(path).read().split("data:")[1]

    def grab(name):
        m = re.search(rf"\b{name}\s*=\s*([^;]*);", data)
        return np.array([float(x) for x in m.group(1).replace(",", " ").split()])
    return grab("plev"), grab(var)


def titan_temperature(p, ps=146700.0, ts=93.7):
    trop = np.maximum(71.0, ts * (p / ps) ** 0.106)
    w = np.clip(np.log(1.0e4 / p) / np.log(1.0e4 / 100.0), 0.0, 1.0)
    return np.where(p < 1.0e4, 71.0 + 99.0 * w, trop)


@contextlib.contextmanager
def env(case):
    """Planet constants for ``case``; restored afterwards."""
    if case in PHASE3:
        with p3.planet_env(case) as setup:
            yield setup
        return
    profile, s0, _ = EXTRA[case]
    prev_lw, prev_sw = _init._num_longwave_bands, _init._num_shortwave_bands
    orig = sympl.get_constant("stellar_irradiance", "W/m^2")
    if profile:
        load_atmospheric_properties(profile)
    try:
        sympl.set_constant("stellar_irradiance", s0, "W/m^2")
        yield {}
    finally:
        sympl.set_constant("stellar_irradiance", orig, "W/m^2")
        if profile:
            reset_atmospheric_properties()
        _init._num_longwave_bands, _init._num_shortwave_bands = prev_lw, prev_sw


def _populate_extra(case, state):
    if "zenith_angle" in state:
        state["zenith_angle"].values[:] = np.pi / 4
    if "flux_adjustment_for_earth_sun_distance" in state:
        state["flux_adjustment_for_earth_sun_distance"].values[()] = 1.0
    for k in ("surface_albedo_for_direct_shortwave", "surface_albedo_for_diffuse_shortwave",
              "surface_albedo_for_direct_near_infrared",
              "surface_albedo_for_diffuse_near_infrared"):
        if k in state:
            state[k].values[:] = 0.25
    p_mid = state["air_pressure"].values[:, 0, 0]
    if case == "earth_mls":
        d = os.path.join(SOCRATES_SRC, "data", "mcc_profiles", "one_km")
        pm, tm = _read_cdl(os.path.join(d, "mls.t"), "t")
        _, qm = _read_cdl(os.path.join(d, "mls.q"), "q")
        o = np.argsort(pm)
        lp = np.log(p_mid)
        state["air_temperature"].values[:, 0, 0] = np.interp(lp, np.log(pm[o]), tm[o])
        state["specific_humidity"].values[:, 0, 0] = np.interp(lp, np.log(pm[o]), qm[o])
        state["surface_temperature"].values[:] = 294.0
        if "mole_fraction_of_carbon_dioxide_in_air" in state:
            state["mole_fraction_of_carbon_dioxide_in_air"].values[:] = 400e-6
    elif case == "titan":
        state["air_temperature"].values[:, 0, 0] = titan_temperature(p_mid)
        state["surface_temperature"].values[:] = 93.7
        if "specific_humidity" in state:
            state["specific_humidity"].values[:] = 0.0
    elif case == "titan_testcol":
        pass  # climt's default column, as tests/test_cork_titan_trappist.py


def prepare_state(case, component):
    """``component``'s state holding ``case``'s column (call inside ``env(case)``)."""
    if case in PHASE3:
        return p3.prepare_state(case, component)
    _, _, ps = EXTRA[case]
    grid = get_grid(nx=1, ny=1, nz=NZ, p_surf_in_Pa=ps) if ps else get_grid(nx=1, ny=1, nz=NZ)
    state = get_default_state([component], grid_state=grid)
    _populate_extra(case, state)
    return state


def run_cork(case, kind, table):
    """(state, diagnostics) of CORK ``kind`` with ``table`` on ``case``'s column."""
    with env(case):
        cls = CorkLongwaveRadiation if kind == "lw" else CorkShortwaveRadiation
        kw = {}
        if kind == "sw" and case in ("titan", "titan_testcol", "earth_mls"):
            kw["stellar_spectrum"] = "sun"
        comp = cls(optics="correlated_k", table=str(table), **kw)
        state = prepare_state(case, comp)
        _, diag = comp(state)
        g = sympl.get_constant("gravitational_acceleration", "m/s^2")
        cp = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
        return state, diag, g, cp


def frozen(case) -> dict:
    """The column as plain arrays (bottom-up) plus g, c_p, dry molar mass (g/mol)."""
    with env(case):
        if case in PHASE3:
            cols = p3.column_arrays(p3.reference_state(case))
        else:
            lw = CorkLongwaveRadiation(optics="correlated_k",
                                       table="titan_lw" if "titan" in case else "earth_low_res_lw")
            st = prepare_state(case, lw)
            zero = np.zeros_like(st["air_pressure"].values)
            for k in ("specific_humidity", "mole_fraction_of_carbon_dioxide_in_air"):
                if k not in st:
                    st[k] = st["air_pressure"].copy()
                    st[k].values[:] = zero
            cols = p3.column_arrays(st)
        cols["g"] = sympl.get_constant("gravitational_acceleration", "m/s^2")
        cols["cp"] = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
        # CORK converts specific humidity to an H2O mole fraction with a fixed
        # 28.97 g/mol (cork/common.py MOLAR_MASS_DRY_AIR) on every planet; the
        # line-by-line reference uses the same conversion, so both see one X_H2O.
        cols["M_dry"] = MOLAR_MASS_DRY_AIR
    if cols.get("T_int") is None:
        cols.pop("T_int", None)
    return cols


if __name__ == "__main__":
    out = REPO / "debug_data" / "spectral" / "task10"
    out.mkdir(parents=True, exist_ok=True)
    for case in (sys.argv[1:] or CASES):
        c = frozen(case)
        np.savez(out / f"columns_{case}.npz", **c)
        print(f"{case}: ps {c['ps']:.1f} Pa, Ts {c['Ts']:.1f} K, p_top_int {c['p_int'][-1]:.3g} Pa, "
              f"T {c['T_mid'].min():.1f}-{c['T_mid'].max():.1f} K, q max {c['q'].max():.3g}, "
              f"co2 {c['co2_vmr'].max():.3g}, g {c['g']:.3f}, cp {c['cp']:.1f}, M {c['M_dry']:.2f}")
