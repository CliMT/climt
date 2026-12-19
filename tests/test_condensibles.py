import pytest


def test_condensible_params_h2o_defaults():
    """get_condensible_params() returns sympl's water values without loading any
    profile (Emanuel's own 2500 J/kg/K is its constructor's default, not water's)."""
    from climt._core.condensibles import get_condensible_params, SPECIES_ID

    cond = get_condensible_params()
    assert cond.species_id == SPECIES_ID["water"]  # 0
    assert abs(cond.RV - 461.5) < 0.1
    assert cond.CPV == 1846.0
    assert cond.CL == 4185.5
    assert cond.LV0 == 2.5e6
    assert abs(cond.ROWL - 1000.0) < 0.1
    assert abs(cond.T_freeze - 273.15) < 0.01


def test_species_id_mapping():
    from climt._core.condensibles import SPECIES_ID

    assert SPECIES_ID["water"] == 0
    assert SPECIES_ID["methane"] == 1
    assert SPECIES_ID["carbon_dioxide"] == 2


def _cond_for(profile):
    """CondensibleParams of a built-in profile (None: the water defaults)."""
    import climt
    from climt._core.condensibles import get_condensible_params

    if profile is None:
        return get_condensible_params()
    climt.load_atmospheric_properties(profile)
    try:
        return get_condensible_params()
    finally:
        climt.reset_atmospheric_properties()


def test_sat_vap_pressure_h2o_above_freezing():
    """H2O saturation pressure at 273.15 K (0°C) is ~6.112 hPa."""
    from climt._core.condensibles import _sat_vap_pressure

    es = _sat_vap_pressure(273.15, _cond_for(None))
    assert abs(es - 6.112) < 0.01


def test_sat_vap_pressure_h2o_below_freezing():
    """H2O ice saturation formula is active below 273.15 K."""
    from climt._core.condensibles import _sat_vap_pressure

    # At -20°C (253.15 K), ice saturation should be ~1.03 hPa
    es = _sat_vap_pressure(253.15, _cond_for(None))
    assert 0.9 < es < 1.2


def test_sat_vap_pressure_ch4_at_boiling():
    """Anchored at the triple point, CH4's ideal-gas curve is 6.5% low at 1 atm.

    The vapour is no longer ideal near 1 atm; in Titan's range (70-94 K) the
    triple-point anchor is the accurate one.
    """
    from climt._core.condensibles import _sat_vap_pressure

    es = _sat_vap_pressure(111.65, _cond_for("titan"))
    assert 0.92 * 1013.25 < es < 0.95 * 1013.25


def test_sat_vap_pressure_co2_at_sublimation():
    """CO2 saturation pressure at 194.7 K equals 1 atm by construction."""
    from climt._core.condensibles import _sat_vap_pressure

    es = _sat_vap_pressure(194.7, _cond_for("mars"))
    assert abs(es - 1013.25) < 1.0


def test_lv_at_its_reference_temperature():
    """_lv at the temperature the latent heat is stated at returns LV0."""
    from climt._core.condensibles import _lv, get_condensible_params

    cond = get_condensible_params()
    lv = _lv(cond.T_lv_ref, cond)
    assert abs(lv - cond.LV0) < 1.0


def test_lcl_pressure_saturated():
    """_lcl_pressure with RH=1.0 returns P unchanged (both H2O and CC formula)."""
    from climt._core.condensibles import _lcl_pressure, get_condensible_params

    cond = get_condensible_params()
    P, T = 1000.0, 300.0
    plcl = _lcl_pressure(P, 1.0, T, cond)
    assert abs(plcl - P) < 0.1


def test_lcl_pressure_subsaturated():
    """_lcl_pressure with RH < 1.0 returns PLCL < P."""
    from climt._core.condensibles import _lcl_pressure, get_condensible_params

    cond = get_condensible_params()
    plcl = _lcl_pressure(1000.0, 0.7, 300.0, cond)
    assert plcl < 1000.0
    assert plcl > 500.0  # sanity bound


def test_emanuel_convects_on_titan_with_methane():
    """A moist-unstable ~94 K methane column on Titan convects in EmanuelConvectionPython."""
    import numpy as np
    from datetime import timedelta
    from climt import load_atmospheric_properties, reset_atmospheric_properties
    from climt._components.emanuel.pure_python_v3 import EmanuelConvectionPython
    from climt._core.condensibles import compute_qs, get_condensible_params

    load_atmospheric_properties("titan")
    try:
        nlev, ncol = 30, 1
        # Titan surface pressure ~1467 hPa
        p = np.linspace(1467.0, 10.0, nlev).reshape(nlev, ncol)
        ph = np.linspace(1500.0, 5.0, nlev + 1).reshape(nlev + 1, ncol)
        # Dry adiabat from 94 K at the surface, floored at a 70 K tropopause
        T = np.maximum(94.0 * (p / 1467.0) ** (303.4 / 1040.0), 70.0)
        # Near-saturated methane in the lowest five levels, dry above
        q = np.full((nlev, ncol), 1e-6)
        q[:5] = 0.9 * compute_qs(T, p, get_condensible_params(), 303.4)[:5]
        state = {
            "air_temperature": T,
            "specific_humidity": q,
            "eastward_wind": np.zeros((nlev, ncol)),
            "northward_wind": np.zeros((nlev, ncol)),
            "air_pressure": p,
            "air_pressure_on_interface_levels": ph,
            "cloud_base_mass_flux": np.zeros(ncol),
        }
        tendencies, diagnostics = EmanuelConvectionPython().array_call(
            state, timedelta(minutes=15))
        assert np.all(diagnostics["cloud_base_mass_flux"] > 0)
        assert np.any(tendencies["air_temperature"] != 0)
        for out in (*tendencies.values(), *diagnostics.values()):
            assert np.all(np.isfinite(out))
    finally:
        reset_atmospheric_properties()


def test_compute_qs_matches_bolton_h2o():
    """compute_qs must match bolton_q_sat for H2O above freezing to within rtol=1e-5."""
    import numpy as np
    from climt._core.condensibles import compute_qs, get_condensible_params
    from climt._core.util import bolton_q_sat

    cond = get_condensible_params()
    # All temperatures above 273.15 K so both formulas use the same (liquid) branch
    T = np.array([[280.0], [290.0], [300.0], [310.0]])   # (4, 1)
    P_hpa = np.array([[950.0], [900.0], [850.0], [800.0]])

    qs_new = compute_qs(T, P_hpa, cond, 287.04)
    qs_ref = bolton_q_sat(T, P_hpa * 100.0, 287.04, 461.5)
    np.testing.assert_allclose(qs_new, qs_ref, rtol=1e-5)


def test_minimum_convective_vapour_pressure_is_water_at_250K():
    from climt._core.condensibles import MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA, _sat_vap_pressure
    assert MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA == _sat_vap_pressure(250.0, _cond_for(None))
    assert abs(MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA - 0.75884) < 1e-4


@pytest.mark.parametrize("T, expected", [(249.9, True), (250.0, False), (250.1, False)])
def test_parcel_too_cold_water_is_the_old_250K_test(T, expected):
    from climt._core.condensibles import _parcel_too_cold
    assert _parcel_too_cold(T, _cond_for(None)) is expected


@pytest.mark.parametrize("T, expected", [(63.5, True), (63.6, False), (94.0, False)])
def test_parcel_too_cold_methane_cut_off_near_63_6K(T, expected):
    from climt._core.condensibles import _parcel_too_cold
    assert _parcel_too_cold(T, _cond_for("titan")) is expected


@pytest.mark.parametrize("T, profile, expected",
                         [(249.9, None, True), (250.0, None, False),
                          (63.5, "titan", True), (94.0, "titan", False)])
def test_parcel_too_cold_jax_matches_numpy(T, profile, expected):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from climt._components.emanuel.kernel_jax import _parcel_too_cold_jax
    assert bool(_parcel_too_cold_jax(jnp.float64(T), _cond_for(profile))) is expected


def test_fortran_emanuel_refuses_methane():
    import climt
    from climt._components.emanuel import component
    if not component._FORTRAN_AVAILABLE:
        pytest.skip("Fortran extension not built")
    climt.load_atmospheric_properties("titan")
    try:
        with pytest.raises(ValueError, match="EmanuelConvectionPython"):
            climt.EmanuelConvection()
    finally:
        climt.reset_atmospheric_properties()
