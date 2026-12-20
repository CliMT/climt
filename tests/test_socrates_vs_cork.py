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

import os
import sys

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

sys.path.insert(
    0, os.path.join(os.path.dirname(__file__), "..", "scripts", "experiments", "socrates_phase3")
)
from columns import CASE_SETUP  # noqa: E402
from columns import populate_case_state as _populate_case_state  # noqa: E402
from columns import sync_shared_state as _sync_shared_state  # noqa: E402

# Task 8 (2026-12-14): shipped defaults are g8 for LW and SW (DEFAULT_VARIANT in
# tests/test_cork_table_variants.py). Each tolerance is the difference measured
# with those tables (scripts/experiments/socrates_phase3/broadband_measure.py)
# plus 10 %, rounded up. CORK g8 vs line-by-line and vs g32 is in
# debug_data/socrates_phase3/REPORT.md ("g-point accuracy").
CASES = {
    "trappist1e_hab1": {
        # Measured: OLR 260.33 vs 254.94 (|d| 5.39), SW_atm 255.83 vs 262.34 (|d| 6.50),
        # SW_tot 533.55 vs 540.29 (|d| 6.74) W/m^2; col Q_lw |d| 0.133, col Q_sw |d| 0.050,
        # max|dQ_lw| 2.12 (surface layer), max|dQ_sw| 1.69 (240 Pa) K/day.
        "olr_tol_wm2": 6.0,
        "sw_abs_atm_tol_wm2": 7.2,
        "sw_abs_tot_tol_wm2": 7.5,
        "col_lw_q_tol_k_day": 0.15,
        "col_sw_q_tol_k_day": 0.06,
        "max_lw_q_tol_k_day": 2.4,
        "max_sw_q_tol_k_day": 1.9,
        "reason": (
            "OLR: CORK g8 is +3.0 and SOCRATES -2.4 W/m^2 from line-by-line (257.3). "
            "SW: CORK has no stellar flux below 3250 cm^-1 (its 878 W/m^2 is spread over "
            "its own bands), SOCRATES has 11-14 % there."
        ),
    },
    "trappist1e_hab2": {
        # Measured: OLR 266.56 vs 224.05 (|d| 42.51), SW_atm 157.04 vs 202.75 (|d| 45.71),
        # SW_tot 504.79 vs 522.14 (|d| 17.35) W/m^2; col Q_lw |d| 0.262, col Q_sw |d| 0.418,
        # max|dQ_lw| 4.86 (237 Pa), max|dQ_sw| 7.18 (1010 Pa) K/day.
        # With g2 the SW_atm gap was 8.2: g2's +38.5 W/m^2 quadrature error (vs g32) hid it.
        "olr_tol_wm2": 47.0,
        "sw_abs_atm_tol_wm2": 51.0,
        "sw_abs_tot_tol_wm2": 19.5,
        "col_lw_q_tol_k_day": 0.3,
        "col_sw_q_tol_k_day": 0.47,
        "max_lw_q_tol_k_day": 5.4,
        "max_sw_q_tol_k_day": 8.0,
        "reason": (
            "OLR: CORK g8 is +0.6 W/m^2 from line-by-line. SOCRATES's CO2-CO2 continuum, "
            "which CORK lacks, explains its continuum bands (no_continuum copy: OLR 239.15). "
            "In the CO2 line bands CORK agrees with line-by-line, so the gap lies between "
            "SOCRATES and line-by-line; linepyline's 25 cm^-1 CO2 line cut-off accounts for "
            "part of it (line-by-line OLR 266 -> 258 W/m^2 with a 100 cm^-1 cut-off). The rest "
            "is open and passes to stage 3 of the unified spectral builder. SW: CORK has no "
            "stellar flux below 3250 cm^-1, and the cut-off plus all CO2 isotopologues remove "
            "part of the SW gap. See debug_data/socrates_phase3/REPORT.md, 'Band by band'."
        ),
    },
    "mars": {
        # Measured: OLR 122.25 vs 120.56 (|d| 1.69), SW_atm 9.30 vs 4.63 (|d| 4.67),
        # SW_tot 313.21 vs 311.78 (|d| 1.43) W/m^2; col Q_lw |d| 1.29, col Q_sw |d| 3.35,
        # max|dQ_lw| 41.2 and max|dQ_sw| 127.8 K/day, both in the top layer (1.1 Pa).
        "olr_tol_wm2": 1.9,
        "sw_abs_atm_tol_wm2": 5.2,
        "sw_abs_tot_tol_wm2": 1.6,
        "col_lw_q_tol_k_day": 1.45,
        "col_sw_q_tol_k_day": 3.7,
        "max_lw_q_tol_k_day": 46.0,
        "max_sw_q_tol_k_day": 141.0,
        "reason": (
            "Broadband fluxes agree within 2 W/m^2 except SW atmospheric absorption "
            "(CORK 2x SOCRATES); band by band every SW band agrees within 0.7 W/m^2. The main "
            "LW gap is band 7 (570-750 cm^-1); a 100 cm^-1 CO2 cut-off plus all isotopologues "
            "remove about half of it (53 %, a marginal attribution); see "
            "debug_data/socrates_phase3/REPORT.md, 'Band by band'. The maxima sit in the 1.1 Pa top layer, "
            "where a few mW/m^2 of flux divergence is tens of K/day; CORK SW g8 itself is "
            "31 K/day from g32 there."
        ),
    },
}


def _measure(case):
    """CORK and SOCRATES broadband numbers for one case (default tables).

    Skips when the SOCRATES spectral set is unavailable.
    """
    cfg = CASE_SETUP[case]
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

        return {
            "olr": (olr_c, olr_s),
            "sw_abs_atm": (sw_atm_c, sw_atm_s),
            "sw_abs_tot": (sw_tot_c, sw_tot_s),
            "col_lw_q": abs(float(np.sum(weights * (q_lw_c - q_lw_s)))),
            "col_sw_q": abs(float(np.sum(weights * (q_sw_c - q_sw_s)))),
            "max_lw_q": float(np.max(np.abs(q_lw_c - q_lw_s))),
            "max_sw_q": float(np.max(np.abs(q_sw_c - q_sw_s))),
            "p_max_lw_q": float(state_s["air_pressure"].values[np.argmax(np.abs(q_lw_c - q_lw_s)), 0, 0]),
            "p_max_sw_q": float(state_s["air_pressure"].values[np.argmax(np.abs(q_sw_c - q_sw_s)), 0, 0]),
        }
    finally:
        sympl.set_constant("stellar_irradiance", orig_stellar, "W/m^2")
        reset_atmospheric_properties()
        _init._num_longwave_bands = prev_lw_bands
        _init._num_shortwave_bands = prev_sw_bands

@pytest.mark.parametrize("case", ["trappist1e_hab1", "trappist1e_hab2", "mars"])
def test_broadband_against_cork(case):
    cfg = CASES[case]
    m = _measure(case)
    for key in ("olr", "sw_abs_atm", "sw_abs_tot"):
        c, s = m[key]
        assert abs(c - s) <= cfg[f"{key}_tol_wm2"], f"{key}: {c:.2f} vs {s:.2f}; {cfg['reason']}"
    for key in ("col_lw_q", "col_sw_q", "max_lw_q", "max_sw_q"):
        assert m[key] <= cfg[f"{key}_tol_k_day"], f"{key}: {m[key]:.3f}; {cfg['reason']}"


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
        state["solar_zenith_angle"].values[:] = np.pi / 4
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
        state["solar_zenith_angle"].values[:] = np.pi / 4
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
