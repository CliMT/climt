"""Broadband comparison of SOCRATES planetary spectral sets against CORK.

Compares ``SocratesLongwave`` / ``SocratesShortwave`` against
``CorkLongwaveRadiation`` / ``CorkShortwaveRadiation`` across the three
planetary cases (``trappist1e_hab1``, ``trappist1e_hab2``, and ``mars``) using
each planet's atmospheric profile, stellar irradiance, and composition, plus a
check that SOCRATES's TRAPPIST-1 SW file includes the ~11-14% stellar flux
below 3250 cm^-1 that CORK's SW band grid omits.

Disagreements recorded in ``CASES`` reflect genuine differences / limitations
in CORK's coarse planetary k-tables (documented in each case's ``reason``).
Tests skip cleanly when the downloadable spectral-file sets are unavailable
(e.g. offline with an empty ``CLIMT_SOCRATES_DATA_DIR``).
"""
from __future__ import annotations

import numpy as np
import pytest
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

CASES = {
    "trappist1e_hab1": {
        "profile": "trappist1e",
        "cork_lw": "trappist1e_hab1_lw",
        "cork_sw": "trappist1e_hab1_sw",
        "soc_lw": "sp_lw_17_trappist1e",
        "soc_sw": "sp_sw_42_trappist1e",
        "stellar_irradiance": 878.0,
        "flux_adjustment": 1.0,
        # Measured: OLR 190.29 vs 254.94 W/m^2 (|dOLR|=64.66), SW_atm_abs 167.03 vs
        # 262.34 W/m^2 (|d|=95.31), SW_tot_abs 276.78 vs 540.29 W/m^2 (|d|=263.51),
        # col Q_lw -1.24 vs -1.41 K/day (|d|=0.17), col Q_sw 1.29 vs 2.03 K/day (|d|=0.74),
        # max|dQ_lw|=28.56 K/day, max|dQ_sw|=49.31 K/day.
        "olr_tol_wm2": 75.0,
        "sw_abs_atm_tol_wm2": 110.0,
        "sw_abs_tot_tol_wm2": 290.0,
        "col_lw_q_tol_k_day": 0.5,
        "col_sw_q_tol_k_day": 1.5,
        "max_lw_q_tol_k_day": 35.0,
        "max_sw_q_tol_k_day": 60.0,
        "reason": (
            "CORK 4-band/2-gpt Gauss-Legendre smears 15um CO2/H2O into the IR window "
            "(-64.7 W/m^2 OLR, +51 K/day top SW), solar_source/ngpt halves TOA SW "
            "(310.4 vs 620.8 W/m^2), and CORK omits <3250 cm^-1 stellar flux."
        ),
    },
    "trappist1e_hab2": {
        "profile": "trappist1e_hab2",
        "cork_lw": "trappist1e_hab2_lw",
        "cork_sw": "trappist1e_hab2_sw",
        "soc_lw": "sp_lw_17_dsa_mars",
        "soc_sw": "sp_sw_42_dsa_mars_trappist1",
        "stellar_irradiance": 878.0,
        "flux_adjustment": 1.0,
        # Measured: OLR 249.12 vs 224.05 W/m^2 (|dOLR|=25.07), SW_atm_abs 103.07 vs
        # 202.75 W/m^2 (|d|=99.68), SW_tot_abs 257.47 vs 522.14 W/m^2 (|d|=264.68),
        # col Q_lw -0.46 vs -0.90 K/day (|d|=0.44), col Q_sw 0.94 vs 1.86 K/day (|d|=0.91),
        # max|dQ_lw|=11.41 K/day, max|dQ_sw|=145.81 K/day.
        "olr_tol_wm2": 35.0,
        "sw_abs_atm_tol_wm2": 115.0,
        "sw_abs_tot_tol_wm2": 290.0,
        "col_lw_q_tol_k_day": 1.0,
        "col_sw_q_tol_k_day": 1.5,
        "max_lw_q_tol_k_day": 18.0,
        "max_sw_q_tol_k_day": 170.0,
        "reason": (
            "CORK Hab2 omits CO2-CO2 CIA and uses 2-gpt quadrature (+25.1 W/m^2 OLR, "
            "+176.6 vs +30.7 K/day top SW), solar_source/ngpt halves TOA SW "
            "(310.4 vs 620.8 W/m^2), and CORK omits <3250 cm^-1 stellar flux."
        ),
    },
    "mars": {
        "profile": "mars",
        "cork_lw": "mars_lw",
        "cork_sw": "mars_sw",
        "soc_lw": "sp_lw_17_dsa_mars_so2",
        "soc_sw": "sp_sw_42_dsa_mars_sun_so2",
        "stellar_irradiance": 1361.0,
        "flux_adjustment": (1.0 / _MARS_ORBIT_AU) ** 2,
        # Measured: OLR 132.82 vs 120.56 W/m^2 (|dOLR|=12.26), SW_atm_abs 0.000 vs
        # 4.63 W/m^2 (|d|=4.63), SW_tot_abs 310.73 vs 311.78 W/m^2 (|d|=1.05),
        # col Q_lw -0.007 vs -4.48 K/day (|d|=4.48), col Q_sw 0.000 vs +3.33 K/day (|d|=3.33),
        # max|dQ_lw|=42.31 K/day, max|dQ_sw|=128.27 K/day.
        "olr_tol_wm2": 20.0,
        "sw_abs_atm_tol_wm2": 10.0,
        "sw_abs_tot_tol_wm2": 5.0,
        "col_lw_q_tol_k_day": 6.0,
        "col_sw_q_tol_k_day": 5.0,
        "max_lw_q_tol_k_day": 55.0,
        "max_sw_q_tol_k_day": 150.0,
        "reason": (
            "CORK mars_lw/mars_sw mislabel Chaverot X_CO2 as h2o_vmr_grid, evaluating "
            "~10 ppm CO2 at Mars q=1e-5 (nearly transparent: OLR=sigma*Ts^4=132.82 "
            "W/m^2, SW atm abs=0.000 W/m^2)."
        ),
    },
}


def _sync_shared_state(src: dict, dst: dict) -> dict:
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


def _populate_case_state(case: str, state: dict, flux_adjustment: float) -> None:
    """Populate CORK/SOCRATES test column profile and composition for ``case``."""
    state["zenith_angle"].values[:] = np.pi / 4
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


@pytest.mark.parametrize("case", ["trappist1e_hab1", "trappist1e_hab2", "mars"])
def test_broadband_against_cork(case):
    cfg = CASES[case]
    prev_lw_bands = _init._num_longwave_bands
    prev_sw_bands = _init._num_shortwave_bands
    orig_stellar = sympl.get_constant("stellar_irradiance", "W/m^2")
    load_atmospheric_properties(cfg["profile"])
    try:
        sympl.set_constant("stellar_irradiance", cfg["stellar_irradiance"], "W/m^2")
        grid = get_grid(nx=1, ny=1, nz=30)

        lw_c = CorkLongwaveRadiation(optics="correlated_k", table=cfg["cork_lw"])
        sw_c = CorkShortwaveRadiation(optics="correlated_k", table=cfg["cork_sw"])
        state_c = get_default_state([lw_c, sw_c], grid_state=grid)

        try:
            lw_s = SocratesLongwave(
                spectral_file=cfg["soc_lw"], cloud_overlap_method="clear_only"
            )
            sw_s = SocratesShortwave(
                spectral_file=cfg["soc_sw"], cloud_overlap_method="clear_only"
            )
        except FileNotFoundError as exc:
            pytest.skip(f"SOCRATES spectral set unavailable for {case}: {exc}")

        state_s = get_default_state([lw_s, sw_s], grid_state=grid)
        _populate_case_state(case, state_s, cfg["flux_adjustment"])
        state_c = _sync_shared_state(state_s, state_c)

        _, d_lw_s = lw_s(state_s)
        _, d_sw_s = sw_s(state_s)
        _, d_lw_c = lw_c(state_c)
        _, d_sw_c = sw_c(state_c)

        olr_c = float(d_lw_c["upwelling_longwave_flux_in_air"].values[-1, 0, 0])
        olr_s = float(d_lw_s["upwelling_longwave_flux_in_air"].values[-1, 0, 0])

        def _sw_absorption(diag):
            net = (
                diag["downwelling_shortwave_flux_in_air"].values[:, 0, 0]
                - diag["upwelling_shortwave_flux_in_air"].values[:, 0, 0]
            )
            return float(net[-1] - net[0]), float(net[-1])

        sw_atm_c, sw_tot_c = _sw_absorption(d_sw_c)
        sw_atm_s, sw_tot_s = _sw_absorption(d_sw_s)

        p_int = state_s["air_pressure_on_interface_levels"].values[:, 0, 0]
        dp = np.abs(np.diff(p_int))
        weights = dp / dp.sum()

        q_lw_c = d_lw_c["air_temperature_tendency_from_longwave"].values[:, 0, 0]
        q_lw_s = d_lw_s["air_temperature_tendency_from_longwave"].values[:, 0, 0]
        q_sw_c = d_sw_c["air_temperature_tendency_from_shortwave"].values[:, 0, 0]
        q_sw_s = d_sw_s["air_temperature_tendency_from_shortwave"].values[:, 0, 0]

        for arr in (q_lw_c, q_lw_s, q_sw_c, q_sw_s):
            assert np.all(np.isfinite(arr))
        assert olr_s > 0.0 and olr_c > 0.0
        assert sw_atm_s > 0.0 and sw_tot_s > 0.0

        assert abs(olr_c - olr_s) <= cfg["olr_tol_wm2"], cfg["reason"]
        assert abs(sw_atm_c - sw_atm_s) <= cfg["sw_abs_atm_tol_wm2"], cfg["reason"]
        assert abs(sw_tot_c - sw_tot_s) <= cfg["sw_abs_tot_tol_wm2"], cfg["reason"]
        assert (
            abs(float(np.sum(weights * (q_lw_c - q_lw_s))))
            <= cfg["col_lw_q_tol_k_day"]
        ), cfg["reason"]
        assert (
            abs(float(np.sum(weights * (q_sw_c - q_sw_s))))
            <= cfg["col_sw_q_tol_k_day"]
        ), cfg["reason"]
        assert (
            float(np.max(np.abs(q_lw_c - q_lw_s))) <= cfg["max_lw_q_tol_k_day"]
        ), cfg["reason"]
        assert (
            float(np.max(np.abs(q_sw_c - q_sw_s))) <= cfg["max_sw_q_tol_k_day"]
        ), cfg["reason"]
    finally:
        sympl.set_constant("stellar_irradiance", orig_stellar, "W/m^2")
        reset_atmospheric_properties()
        _init._num_longwave_bands = prev_lw_bands
        _init._num_shortwave_bands = prev_sw_bands


def test_cork_sw_misses_flux_below_3250_cm():
    """TRAPPIST-1 SW TOA down below 3250 cm^-1 is ~11-13% (CORK blackbody ~14.7%).

    In ``sp_sw_42_trappist1e`` (BT-Settl TRAPPIST-1 SED), bands 36-42
    (wavelength >= 3.2 um, wholly below 3250 cm^-1) carry 10.96% of TOA
    shortwave flux; including straddling band 35 (3125-3448 cm^-1) gives 13.11%.
    CORK SW tables start at 3250 cm^-1 and omit this long-wavelength stellar tail.
    """
    prev_sw_bands = _init._num_shortwave_bands
    load_atmospheric_properties("trappist1e")
    try:
        try:
            sw = SocratesShortwave(
                spectral_file="sp_sw_42_trappist1e",
                cloud_overlap_method="clear_only",
                band_fluxes=True,
            )
        except FileNotFoundError as exc:
            pytest.skip(f"SOCRATES TRAPPIST-1e SW spectral set unavailable: {exc}")

        state = get_default_state([sw], grid_state=get_grid(nx=1, ny=1, nz=10))
        state["zenith_angle"].values[:] = np.pi / 4
        _, diag = sw(state)

        toa_dn_band = diag["downwelling_shortwave_flux_in_air_per_band"].values[
            -1, 0, 0, :
        ]
        wn_short = 1.0 / (sw._wavelength_long * 100.0)
        wn_long = 1.0 / (sw._wavelength_short * 100.0)
        band_center_wn = 0.5 * (wn_short + wn_long)

        frac_below_3250 = float(
            toa_dn_band[band_center_wn < 3250.0].sum() / toa_dn_band.sum()
        )
        assert 0.10 < frac_below_3250 < 0.18
    finally:
        reset_atmospheric_properties()
        _init._num_shortwave_bands = prev_sw_bands


def test_mars_dsa_mcica_runs_when_cached():
    """Verify mars_dsa maps to mcica_data_mars_dsa and runs with mcica=True."""
    prev_lw_bands = _init._num_longwave_bands
    prev_sw_bands = _init._num_shortwave_bands
    load_atmospheric_properties("mars")
    try:
        try:
            lw = SocratesLongwave(
                spectral_file="sp_lw_17_dsa_mars_so2", mcica=True, seed=42
            )
            sw = SocratesShortwave(
                spectral_file="sp_sw_42_dsa_mars_sun_so2", mcica=True, seed=42
            )
        except FileNotFoundError as exc:
            pytest.skip(f"SOCRATES Mars spectral set unavailable: {exc}")

        state = get_default_state([lw, sw], grid_state=get_grid(nx=1, ny=1, nz=20))
        p_int = np.geomspace(610.0, 1.0, 21)
        p_mid = np.sqrt(p_int[:-1] * p_int[1:])
        state["air_pressure_on_interface_levels"].values[:, 0, 0] = p_int
        state["air_pressure"].values[:, 0, 0] = p_mid
        state["air_temperature"].values[:, 0, 0] = 190.0
        state["surface_temperature"].values[:] = 210.0
        state["zenith_angle"].values[:] = np.pi / 4
        state["mole_fraction_of_carbon_dioxide_in_air"].values[:] = 0.9532
        state["mole_fraction_of_nitrogen_in_air"].values[:] = 0.027
        state["mole_fraction_of_argon_in_air"].values[:] = 0.016
        state["cloud_area_fraction_in_atmosphere_layer"].values[5:8] = 0.3
        state["mass_content_of_cloud_ice_in_atmosphere_layer"].values[5:8] = 0.005

        _, d_lw = lw(state)
        _, d_sw = sw(state)
        assert np.all(np.isfinite(d_lw["upwelling_longwave_flux_in_air"].values))
        assert np.all(np.isfinite(d_sw["downwelling_shortwave_flux_in_air"].values))
    finally:
        reset_atmospheric_properties()
        _init._num_longwave_bands = prev_lw_bands
        _init._num_shortwave_bands = prev_sw_bands
