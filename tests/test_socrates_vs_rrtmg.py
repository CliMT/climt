"""Compare SOCRATES (ga9) against RRTMG on a standard Earth mid-latitude column.

Both radiation schemes are evaluated on the same atmospheric profile (28-level
default hybrid-sigma grid, US Standard Atmosphere / mid-latitude 6.5 K km^-1
troposphere capped at a 216.65 K stratosphere, 80% tropospheric RH with a
3e-6 kg kg^-1 stratospheric floor, climt's default ozone profile, and Earth
CH4/N2O abundances) with ``mcica=False``, ``cloud_overlap_method="maximum_random"``,
``solar_zenith_angle = pi / 4``, and ``ignore_day_of_year=True`` on ``RRTMGShortwave``
so both schemes receive identical unadjusted TOA solar irradiance.

Because ``SocratesLongwave`` and ``SocratesShortwave`` update climt's global
default band counts (9 LW / 6 SW vs RRTMG's 16 LW / 14 SW), the RRTMG state is
constructed first and all shared atmospheric and surface fields are copied onto
the SOCRATES state (keeping ``surface_longwave_emissivity = 1.0`` at each
scheme's own band count).

For cloudy comparisons with ``mcica=False``, overcast layers (``cloud_area_fraction
= 1.0``) are used because ``RRTMGShortwave(mcica=False)`` terminates with
Fortran ``STOP 'PARTIAL CLOUD NOT ALLOWED'`` for ``0 < cf < 1``.
"""
from __future__ import annotations

import numpy as np

from climt import (
    RRTMGLongwave,
    RRTMGShortwave,
    SocratesLongwave,
    SocratesShortwave,
    get_default_state,
)
from climt._core import initialization as _init


def _copy_state(state):
    return {
        k: (v.copy() if hasattr(v, "copy") else v)
        for k, v in state.items()
    }


def _sync_socrates_state(state_r, base_s):
    state_s = _copy_state(base_s)
    for key, val in state_r.items():
        if key in state_s and key != "surface_longwave_emissivity":
            state_s[key] = val.copy() if hasattr(val, "copy") else val
    return state_s


def _populate_midlatitude_profile(state):
    """Apply US Standard / mid-latitude T(p), 80% RH q(p), and trace-gas profile."""
    state["solar_zenith_angle"].values[:] = np.pi / 4

    p_pa = state["air_pressure"].values[:, 0, 0]
    p_surf = float(state["surface_air_pressure"].values[0, 0])
    r_dry = 287.05
    g = 9.80665
    t_surf = 288.15
    t_strat = 216.65
    t_mid = np.maximum(t_strat, t_surf * (p_pa / p_surf) ** (r_dry * 6.5e-3 / g))
    t_c = t_mid - 273.15
    e_sat = 611.2 * np.exp(17.67 * t_c / (t_c + 243.5))
    vapour_p = np.minimum(0.8 * e_sat, 0.5 * p_pa)
    q_mid = np.maximum(0.622 * vapour_p / (p_pa - 0.378 * vapour_p), 3.0e-6)

    state["air_temperature"].values[:, 0, 0] = t_mid
    state["surface_temperature"].values[:] = t_surf
    state["specific_humidity"].values[:, 0, 0] = q_mid
    state["mole_fraction_of_methane_in_air"].values[:] = 1.8e-6
    state["mole_fraction_of_nitrous_oxide_in_air"].values[:] = 3.2e-7


def _make_midlatitude_setup():
    """Instantiate RRTMG and SOCRATES components and matching mid-latitude states."""
    _init._num_longwave_bands = None
    _init._num_shortwave_bands = None

    lw_r = RRTMGLongwave(mcica=False, cloud_overlap_method="maximum_random")
    sw_r = RRTMGShortwave(
        mcica=False,
        cloud_overlap_method="maximum_random",
        ignore_day_of_year=True,
    )
    state_r = get_default_state([lw_r, sw_r])
    _populate_midlatitude_profile(state_r)

    lw_s = SocratesLongwave(mcica=False, cloud_overlap_method="maximum_random")
    sw_s = SocratesShortwave(mcica=False, cloud_overlap_method="maximum_random")
    base_s = get_default_state([lw_s, sw_s])
    state_s = _sync_socrates_state(state_r, base_s)
    return lw_r, sw_r, state_r, lw_s, sw_s, state_s


def _make_socrates_midlatitude_setup():
    """Instantiate SOCRATES LW/SW components and mid-latitude state directly."""
    lw_s = SocratesLongwave(mcica=False, cloud_overlap_method="maximum_random")
    sw_s = SocratesShortwave(mcica=False, cloud_overlap_method="maximum_random")
    state_s = get_default_state([lw_s, sw_s])
    _populate_midlatitude_profile(state_s)
    return lw_s, sw_s, state_s


def _cre_toa_and_sfc(diag, up_key, down_key, up_clear_key, down_clear_key):
    """Return (CRE_TOA, CRE_surface) in W m^-2 (downward-positive net flux)."""
    net_all = diag[down_key].values[:, 0, 0] - diag[up_key].values[:, 0, 0]
    net_clr = diag[down_clear_key].values[:, 0, 0] - diag[up_clear_key].values[:, 0, 0]
    cre = net_all - net_clr
    return float(cre[-1]), float(cre[0])


def _run_cre_comparison(layer_slice, *, lwp=0.0, iwp=0.0, r_liq=10.0, r_ice=25.0):
    """Run overcast cloud comparison and return (lw_cre_r, lw_cre_s, sw_cre_r, sw_cre_s)."""
    lw_r, sw_r, state_r, lw_s, sw_s, base_s = _make_midlatitude_setup()
    sr = _copy_state(state_r)
    sr["cloud_area_fraction_in_atmosphere_layer"].values[layer_slice, 0, 0] = 1.0
    sr["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values[
        layer_slice, 0, 0
    ] = lwp
    sr["mass_content_of_cloud_ice_in_atmosphere_layer"].values[layer_slice, 0, 0] = iwp
    sr["cloud_water_droplet_radius"].values[:] = r_liq
    sr["cloud_ice_particle_size"].values[:] = r_ice
    ss = _sync_socrates_state(sr, base_s)

    _, d_lr = lw_r(sr)
    _, d_sr = sw_r(sr)
    _, d_ls = lw_s(ss)
    _, d_ss = sw_s(ss)

    lw_cre_r = _cre_toa_and_sfc(
        d_lr,
        "upwelling_longwave_flux_in_air",
        "downwelling_longwave_flux_in_air",
        "upwelling_longwave_flux_in_air_assuming_clear_sky",
        "downwelling_longwave_flux_in_air_assuming_clear_sky",
    )
    lw_cre_s = _cre_toa_and_sfc(
        d_ls,
        "upwelling_longwave_flux_in_air",
        "downwelling_longwave_flux_in_air",
        "upwelling_longwave_flux_in_air_assuming_clear_sky",
        "downwelling_longwave_flux_in_air_assuming_clear_sky",
    )
    sw_cre_r = _cre_toa_and_sfc(
        d_sr,
        "upwelling_shortwave_flux_in_air",
        "downwelling_shortwave_flux_in_air",
        "upwelling_shortwave_flux_in_air_assuming_clear_sky",
        "downwelling_shortwave_flux_in_air_assuming_clear_sky",
    )
    sw_cre_s = _cre_toa_and_sfc(
        d_ss,
        "upwelling_shortwave_flux_in_air",
        "downwelling_shortwave_flux_in_air",
        "upwelling_shortwave_flux_in_air_assuming_clear_sky",
        "downwelling_shortwave_flux_in_air_assuming_clear_sky",
    )
    return lw_cre_r, lw_cre_s, sw_cre_r, sw_cre_s


def _assert_cre_within(cre_r, cre_s, rel_tol, label):
    for loc, val_r, val_s in zip(("TOA", "surface"), cre_r, cre_s):
        rel = abs(val_s - val_r) / abs(val_r)
        assert rel < rel_tol, (
            f"{label} {loc} CRE rel diff {rel:.2%} >= {rel_tol:.0%} "
            f"(RRTMG={val_r:.2f}, SOCRATES={val_s:.2f} W m^-2)"
        )


def test_clear_sky_olr_within_5():
    """Clear-sky OLR matches RRTMG within 5 W m^-2 (measured |dOLR| = 0.36 W m^-2)."""
    lw_r, _, state_r, lw_s, _, state_s = _make_midlatitude_setup()
    _, d_lr = lw_r(state_r)
    _, d_ls = lw_s(state_s)

    olr_r = float(d_lr["upwelling_longwave_flux_in_air"].values[-1, 0, 0])
    olr_s = float(d_ls["upwelling_longwave_flux_in_air"].values[-1, 0, 0])
    assert abs(olr_s - olr_r) < 5.0


def test_clear_sky_absorbed_sw_within_5():
    """Clear-sky atmospheric SW absorption matches RRTMG within 5 W m^-2 (measured 1.10 W m^-2)."""
    _, sw_r, state_r, _, sw_s, state_s = _make_midlatitude_setup()
    _, d_sr = sw_r(state_r)
    _, d_ss = sw_s(state_s)

    def _atm_absorbed_sw(diag):
        net = (
            diag["downwelling_shortwave_flux_in_air"].values[:, 0, 0]
            - diag["upwelling_shortwave_flux_in_air"].values[:, 0, 0]
        )
        return float(net[-1] - net[0])

    abs_r = _atm_absorbed_sw(d_sr)
    abs_s = _atm_absorbed_sw(d_ss)
    assert abs(abs_s - abs_r) < 5.0


def test_clear_sky_heating_rates_close_in_troposphere():
    """Clear-sky tropospheric (p > 200 hPa) LW, SW, and net heating rates match within 0.3 K day^-1.

    Measured max |dQ| (p > 200 hPa): LW = 0.083 K/day, SW = 0.086 K/day, net = 0.157 K/day.
    """
    lw_r, sw_r, state_r, lw_s, sw_s, state_s = _make_midlatitude_setup()
    _, d_lr = lw_r(state_r)
    _, d_sr = sw_r(state_r)
    _, d_ls = lw_s(state_s)
    _, d_ss = sw_s(state_s)

    trop = state_r["air_pressure"].values[:, 0, 0] / 100.0 > 200.0
    qlw_r = d_lr["air_temperature_tendency_from_longwave"].values[trop, 0, 0]
    qlw_s = d_ls["air_temperature_tendency_from_longwave"].values[trop, 0, 0]
    qsw_r = d_sr["air_temperature_tendency_from_shortwave"].values[trop, 0, 0]
    qsw_s = d_ss["air_temperature_tendency_from_shortwave"].values[trop, 0, 0]

    assert np.max(np.abs(qlw_s - qlw_r)) < 0.3
    assert np.max(np.abs(qsw_s - qsw_r)) < 0.3
    assert np.max(np.abs((qlw_s + qsw_s) - (qlw_r + qsw_r))) < 0.3


def test_co2_doubling_forcing_within_10_percent():
    """Instantaneous CO2 doubling (280 -> 560 ppm) net forcing near 200 hPa matches within 10%.

    Evaluated at the interface level nearest 200 hPa (198.4 hPa).
    Measured forcing: LW = 4.82 (RRTMG) vs 4.73 W m^-2 (SOCRATES, 2.00% diff);
    total LW+SW = 4.22 vs 3.92 W m^-2 (7.15% diff).
    """
    lw_r, sw_r, state_r, lw_s, sw_s, base_s = _make_midlatitude_setup()
    p_int_hpa = state_r["air_pressure_on_interface_levels"].values[:, 0, 0] / 100.0
    idx_200 = int(np.argmin(np.abs(p_int_hpa - 200.0)))

    def _net_at_200(co2_ppm):
        sr = _copy_state(state_r)
        sr["mole_fraction_of_carbon_dioxide_in_air"].values[:] = co2_ppm * 1e-6
        ss = _sync_socrates_state(sr, base_s)
        _, d_lr = lw_r(sr)
        _, d_sr = sw_r(sr)
        _, d_ls = lw_s(ss)
        _, d_ss = sw_s(ss)
        net_lw_r = float(
            d_lr["downwelling_longwave_flux_in_air"].values[idx_200, 0, 0]
            - d_lr["upwelling_longwave_flux_in_air"].values[idx_200, 0, 0]
        )
        net_lw_s = float(
            d_ls["downwelling_longwave_flux_in_air"].values[idx_200, 0, 0]
            - d_ls["upwelling_longwave_flux_in_air"].values[idx_200, 0, 0]
        )
        net_sw_r = float(
            d_sr["downwelling_shortwave_flux_in_air"].values[idx_200, 0, 0]
            - d_sr["upwelling_shortwave_flux_in_air"].values[idx_200, 0, 0]
        )
        net_sw_s = float(
            d_ss["downwelling_shortwave_flux_in_air"].values[idx_200, 0, 0]
            - d_ss["upwelling_shortwave_flux_in_air"].values[idx_200, 0, 0]
        )
        return net_lw_r, net_lw_s, net_lw_r + net_sw_r, net_lw_s + net_sw_s

    lw280_r, lw280_s, tot280_r, tot280_s = _net_at_200(280.0)
    lw560_r, lw560_s, tot560_r, tot560_s = _net_at_200(560.0)

    df_lw_r = lw560_r - lw280_r
    df_lw_s = lw560_s - lw280_s
    df_tot_r = tot560_r - tot280_r
    df_tot_s = tot560_s - tot280_s

    assert abs(df_lw_s - df_lw_r) / abs(df_lw_r) < 0.10
    assert abs(df_tot_s - df_tot_r) / abs(df_tot_r) < 0.10


def test_liquid_cloud_cre_close():
    """Low liquid cloud (695-792 hPa, LWP=0.08 kg m^-2, r_e=10 um) LW/SW CRE within 10%.

    Measured relative differences: LW TOA 7.58%, LW surface 0.99%, SW TOA 1.54%,
    SW surface 0.17%. Uses cf=1.0 because RRTMGShortwave(mcica=False) forbids partial cloud.
    """
    lw_r, lw_s, sw_r, sw_s = _run_cre_comparison(slice(8, 11), lwp=0.08, r_liq=10.0)
    _assert_cre_within(lw_r, lw_s, 0.10, "Liquid LW")
    _assert_cre_within(sw_r, sw_s, 0.10, "Liquid SW")


def test_ice_cloud_cre_close():
    """High ice cloud (268-370 hPa, IWP=0.04 kg m^-2, r_ec=25 um) LW/SW CRE within 15%.

    Measured relative differences: LW TOA 4.32%, LW surface 2.65%, SW TOA 3.90%,
    SW surface 4.39%.
    """
    lw_r, lw_s, sw_r, sw_s = _run_cre_comparison(slice(16, 19), iwp=0.04, r_ice=25.0)
    _assert_cre_within(lw_r, lw_s, 0.15, "Ice LW")
    _assert_cre_within(sw_r, sw_s, 0.15, "Ice SW")


def test_mixed_phase_cre_documented():
    """Mixed-phase cloud (534-643 hPa, LWP=IWP=0.05 kg m^-2) LW/SW CRE within 25%.

    SOCRATES uses ``ip_cloud_combine_ice_water`` and partitions each mixed-phase
    layer into separate liquid and ice sub-parts weighted by condensate path
    (``liq_frac``, ``ice_frac``), whereas RRTMG mixes liquid and ice optics
    within a single cloudy region. Measured relative differences: LW TOA 5.29%,
    LW surface 1.20%, SW TOA 1.55%, SW surface 1.18%.
    """
    lw_r, lw_s, sw_r, sw_s = _run_cre_comparison(
        slice(11, 14), lwp=0.05, iwp=0.05, r_liq=10.0, r_ice=25.0
    )
    _assert_cre_within(lw_r, lw_s, 0.25, "Mixed-phase LW")
    _assert_cre_within(sw_r, sw_s, 0.25, "Mixed-phase SW")


def test_cre_scales_with_fraction_not_square():
    """At fixed in-cloud water path, SOCRATES TOA CRE scales linearly with cloud fraction.

    Because SOCRATES takes gridbox-mean mass mixing ratios (``cf * LWP / mass``)
    and divides internally by ``cf``, in-cloud optical depth remains fixed and
    CRE scales as ``cf`` rather than ``cf^2`` (LW exact; SW within ~2% due to
    Rayleigh multiple scattering between clear and cloudy columns).
    """
    lw_s, sw_s, state_s = _make_socrates_midlatitude_setup()

    lw_cre = {}
    sw_cre = {}
    for cf in (0.25, 0.5, 1.0):
        ss = _copy_state(state_s)
        ss["cloud_area_fraction_in_atmosphere_layer"].values[8:11, 0, 0] = cf
        ss["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values[
            8:11, 0, 0
        ] = 0.08
        ss["cloud_water_droplet_radius"].values[:] = 10.0
        _, d_ls = lw_s(ss)
        _, d_ss = sw_s(ss)
        lw_cre[cf], _ = _cre_toa_and_sfc(
            d_ls,
            "upwelling_longwave_flux_in_air",
            "downwelling_longwave_flux_in_air",
            "upwelling_longwave_flux_in_air_assuming_clear_sky",
            "downwelling_longwave_flux_in_air_assuming_clear_sky",
        )
        sw_cre[cf], _ = _cre_toa_and_sfc(
            d_ss,
            "upwelling_shortwave_flux_in_air",
            "downwelling_shortwave_flux_in_air",
            "upwelling_shortwave_flux_in_air_assuming_clear_sky",
            "downwelling_shortwave_flux_in_air_assuming_clear_sky",
        )

    np.testing.assert_allclose(lw_cre[0.5] / lw_cre[1.0], 0.5, rtol=1e-4)
    np.testing.assert_allclose(lw_cre[0.25] / lw_cre[1.0], 0.25, rtol=1e-4)
    np.testing.assert_allclose(sw_cre[0.5] / sw_cre[1.0], 0.5, rtol=0.05)
    np.testing.assert_allclose(sw_cre[0.25] / sw_cre[1.0], 0.25, rtol=0.05)


def test_mcica_mean_matches_homogeneous():
    """50-seed McICA TOA LW mean matches homogeneous maximum_random within 1 W m^-2.

    Evaluated on a single partially cloudy layer (layer 12, cf=0.5, LWP=0.08 kg m^-2;
    measured 50-seed mean - homogeneous = -0.18 W m^-2). Upstream SOCRATES 25.11
    ``socrates_cloud_gen.F90`` (``case (0)``, ``ip_max_rand``) unconditionally
    overwrites ``x(il)`` before the clear-above check, so multi-layer McICA with
    ``maximum_random`` falls back to random overlap across contiguous layers.
    """
    lw_hom, _, state_s = _make_socrates_midlatitude_setup()
    ss = _copy_state(state_s)
    ss["cloud_area_fraction_in_atmosphere_layer"].values[12, 0, 0] = 0.5
    ss["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values[12, 0, 0] = 0.08
    ss["cloud_water_droplet_radius"].values[:] = 10.0

    _, d_hom = lw_hom(ss)
    olr_hom = float(d_hom["upwelling_longwave_flux_in_air"].values[-1, 0, 0])

    olrs = []
    for seed_idx in range(1, 51):
        lw_mcica = SocratesLongwave(
            mcica=True,
            cloud_overlap_method="maximum_random",
            seed=seed_idx * 17 + 3,
        )
        _, d_m = lw_mcica(ss)
        olrs.append(float(d_m["upwelling_longwave_flux_in_air"].values[-1, 0, 0]))

    assert len(set(olrs)) > 10
    assert abs(float(np.mean(olrs)) - olr_hom) < 1.0
