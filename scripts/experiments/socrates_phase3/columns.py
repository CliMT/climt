"""Shared planet columns for the SOCRATES Phase 3 comparisons (climt-dev).

``CASE_SETUP`` and ``populate_case_state`` were moved verbatim from
``tests/test_socrates_vs_cork.py`` so the broadband test, the counterfactual
checks, the accuracy script and the band-by-band comparison share one column
per planet. ``run_socrates`` / ``run_cork`` run one component on that column.
"""
from __future__ import annotations

import contextlib

import numpy as np
import sympl

from climt import (
    SocratesLongwave,
    SocratesShortwave,
    get_default_state,
    get_grid,
    load_atmospheric_properties,
    reset_atmospheric_properties,
)
from climt._components.cork import CorkLongwaveRadiation, CorkShortwaveRadiation
from climt._core import initialization as _init

_MARS_ORBIT_AU = 1.523679
NZ = 30

CASE_SETUP = {
    "trappist1e_hab1": {
        "profile": "trappist1e",
        "cork_lw": "trappist1e_hab1_lw",
        "cork_sw": "trappist1e_hab1_sw",
        "soc_lw": "sp_lw_17_trappist1e",
        "soc_sw": "sp_sw_42_trappist1e",
        "stellar_irradiance": 878.0,
        "flux_adjustment": 1.0,
    },
    "trappist1e_hab2": {
        "profile": "trappist1e_hab2",
        "cork_lw": "trappist1e_hab2_lw",
        "cork_sw": "trappist1e_hab2_sw",
        "soc_lw": "sp_lw_17_dsa_mars",
        "soc_sw": "sp_sw_42_dsa_mars_trappist1",
        "stellar_irradiance": 878.0,
        "flux_adjustment": 1.0,
    },
    "mars": {
        "profile": "mars",
        "cork_lw": "mars_lw",
        "cork_sw": "mars_sw",
        "soc_lw": "sp_lw_17_dsa_mars_so2",
        "soc_sw": "sp_sw_42_dsa_mars_sun_so2",
        "stellar_irradiance": 1361.0,
        "flux_adjustment": (1.0 / _MARS_ORBIT_AU) ** 2,
    },
}


def sync_shared_state(src: dict, dst: dict) -> dict:
    """Copy atmospheric/surface fields without overwriting band-dimensioned arrays."""
    out = {k: (v.copy() if hasattr(v, "copy") else v) for k, v in dst.items()}
    for key, val in src.items():
        if key not in out:
            continue
        dims = getattr(val, "dims", ())
        if "num_longwave_bands" in dims or "num_shortwave_bands" in dims:
            continue
        out[key] = val.copy() if hasattr(val, "copy") else val
    return out


def populate_case_state(case: str, state: dict, flux_adjustment: float) -> None:
    """Populate CORK/SOCRATES test column profile and composition for ``case``."""
    state["solar_zenith_angle"].values[:] = np.pi / 4
    state["flux_adjustment_for_earth_sun_distance"].values[()] = flux_adjustment
    for albedo_key in (
        "surface_albedo_for_direct_shortwave",
        "surface_albedo_for_diffuse_shortwave",
        "surface_albedo_for_direct_near_infrared",
        "surface_albedo_for_diffuse_near_infrared",
    ):
        state[albedo_key].values[:] = 0.25

    if case == "trappist1e_hab1":
        p_mid = state["air_pressure"].values[:, 0, 0]
        state["air_temperature"].values[:, 0, 0] = np.maximum(
            180.0, 288.0 * (p_mid / 1e5) ** 0.171
        )
        state["surface_temperature"].values[:] = 288.0
        state["specific_humidity"].values[:, 0, 0] = np.maximum(
            0.01 * (p_mid / 1e5) ** 3, 3e-6
        )
        state["mole_fraction_of_carbon_dioxide_in_air"].values[:] = 400e-6
        state["mole_fraction_of_nitrogen_in_air"].values[:] = 1.0 - 400e-6
    elif case == "trappist1e_hab2":
        p_mid = state["air_pressure"].values[:, 0, 0]
        state["air_temperature"].values[:, 0, 0] = np.maximum(
            180.0, 288.0 * (p_mid / 1e5) ** (188.92 / 850.0 * 0.6)
        )
        state["surface_temperature"].values[:] = 288.0
        state["specific_humidity"].values[:] = 0.0
        state["mole_fraction_of_carbon_dioxide_in_air"].values[:] = 1.0
        state["mole_fraction_of_nitrogen_in_air"].values[:] = 0.0
        state["mole_fraction_of_argon_in_air"].values[:] = 0.0
    elif case == "mars":
        p_int = np.geomspace(610.0, 1.0, 31)
        p_mid = np.sqrt(p_int[:-1] * p_int[1:])
        state["air_pressure_on_interface_levels"].values[:, 0, 0] = p_int
        state["air_pressure"].values[:, 0, 0] = p_mid
        state["surface_air_pressure"].values[:] = 610.0
        state["air_temperature"].values[:, 0, 0] = np.maximum(
            140.0, 215.0 * (p_mid / 610.0) ** (191.8 / 735.0 * 0.5)
        )
        state["surface_temperature"].values[:] = 220.0
        state["specific_humidity"].values[:] = 1e-5
        state["mole_fraction_of_carbon_dioxide_in_air"].values[:] = 0.9532
        state["mole_fraction_of_nitrogen_in_air"].values[:] = 0.027
        state["mole_fraction_of_argon_in_air"].values[:] = 0.016
    else:
        raise ValueError(f"Unknown case {case!r}")



@contextlib.contextmanager
def planet_env(case: str):
    """Load the planet's atmospheric properties and stellar constant; restore after."""
    setup = CASE_SETUP[case]
    prev_lw = _init._num_longwave_bands
    prev_sw = _init._num_shortwave_bands
    orig = sympl.get_constant("stellar_irradiance", "W/m^2")
    load_atmospheric_properties(setup["profile"])
    try:
        sympl.set_constant("stellar_irradiance", setup["stellar_irradiance"], "W/m^2")
        yield setup
    finally:
        sympl.set_constant("stellar_irradiance", orig, "W/m^2")
        reset_atmospheric_properties()
        _init._num_longwave_bands = prev_lw
        _init._num_shortwave_bands = prev_sw


def reference_state(case: str, grid=None) -> dict:
    """Populated column state with every SOCRATES LW + SW input (as the broadband test)."""
    setup = CASE_SETUP[case]
    grid = grid or get_grid(nx=1, ny=1, nz=NZ)
    lw = SocratesLongwave(spectral_file=setup["soc_lw"], cloud_overlap_method="clear_only")
    sw = SocratesShortwave(spectral_file=setup["soc_sw"], cloud_overlap_method="clear_only")
    state = get_default_state([lw, sw], grid_state=grid)
    populate_case_state(case, state, setup["flux_adjustment"])
    return state


def prepare_state(case, component):
    """``component``'s own state holding the planet column (call inside ``planet_env``)."""
    grid = get_grid(nx=1, ny=1, nz=NZ)
    # Component state first: get_default_state reads the global band counts,
    # which building the SOCRATES reference state below resets.
    state = get_default_state([component], grid_state=grid)
    return sync_shared_state(reference_state(case, grid), state)


def _run(case, component):
    """Run ``component`` on the planet column (call inside ``planet_env``)."""
    state = prepare_state(case, component)
    _, diag = component(state)
    return state, diag


def run_socrates(case, kind, spectral_file=None, band_fluxes=False):
    """(state, diagnostics) of SOCRATES ``kind`` on the planet column."""
    with planet_env(case) as setup:
        cls = SocratesLongwave if kind == "lw" else SocratesShortwave
        comp = cls(spectral_file=str(spectral_file or setup[f"soc_{kind}"]),
                   cloud_overlap_method="clear_only", band_fluxes=band_fluxes)
        return _run(case, comp)


def run_cork(case, kind, table=None):
    """(state, diagnostics) of CORK ``kind`` on the planet column."""
    with planet_env(case) as setup:
        cls = CorkLongwaveRadiation if kind == "lw" else CorkShortwaveRadiation
        comp = cls(optics="correlated_k", table=str(table or setup[f"cork_{kind}"]))
        return _run(case, comp)


def column_arrays(state) -> dict:
    """Column profiles as plain arrays (bottom-up, as climt stores them)."""
    g = lambda k: np.asarray(state[k].values).reshape(state[k].values.shape[0], -1)[:, 0]  # noqa: E731
    return {
        "p_int": g("air_pressure_on_interface_levels"),
        "p_mid": g("air_pressure"),
        "T_mid": g("air_temperature"),
        "T_int": g("air_temperature_on_interface_levels")
        if "air_temperature_on_interface_levels" in state else None,
        "Ts": float(np.asarray(state["surface_temperature"].values).reshape(-1)[0]),
        "q": g("specific_humidity"),
        "co2_vmr": g("mole_fraction_of_carbon_dioxide_in_air"),
        "ps": float(np.asarray(state["surface_air_pressure"].values).reshape(-1)[0]),
    }
