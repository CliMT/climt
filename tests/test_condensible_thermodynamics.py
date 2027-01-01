"""Condensible thermodynamics derived from a few measured properties, for any planet.

A profile states measured values (a point on the saturation curve, a latent heat
at a stated temperature, heat capacities, molar mass); the loader derives the
rest. Water keeps its empirical fits so Earth results do not move.
"""
import os
import textwrap

import numpy as np
import pytest
from sympl import get_constant

from climt import load_atmospheric_properties, reset_atmospheric_properties
from climt._core.condensibles import (
    RANKINE_KIRCHHOFF,
    WATER_EMPIRICAL,
    _lv,
    _sat_vap_pressure,
    get_condensible_params,
)
from tests.profile_text import complete


@pytest.fixture
def profile():
    loaded = []

    def _load(name):
        load_atmospheric_properties(name)
        loaded.append(name)
        return get_condensible_params()

    yield _load
    for _ in loaded:
        reset_atmospheric_properties()


def _write_profile(tmp_path, body):
    path = os.path.join(tmp_path, "custom.toml")
    with open(path, "w") as f:
        f.write(complete(textwrap.dedent(body)))
    return path


# ------------------------------------------------------------------ Earth stays put
def test_default_water_uses_empirical_fits_and_old_reference_temperatures():
    cond = get_condensible_params()
    assert cond.svp_formula == WATER_EMPIRICAL
    assert cond.T_lv_ref == 273.15
    assert cond.T_freeze == 273.15
    assert cond.T_homogeneous_freeze == 233.15
    assert cond.LF == 333550.0
    assert _sat_vap_pressure(273.15, cond) == 6.112


def test_earth_profile_matches_water_defaults(profile):
    default = get_condensible_params()
    earth = profile("earth")
    for field in ("svp_formula", "RV", "CPV", "CL", "LV0", "ROWL", "T_freeze",
                  "T_lv_ref", "T_homogeneous_freeze", "LF"):
        assert getattr(earth, field) == getattr(default, field), field


# ------------------------------------------------------------------ Rankine-Kirchhoff
@pytest.mark.parametrize("name", ["titan", "mars"])
def test_rk_passes_through_its_reference_point(profile, name):
    cond = profile(name)
    assert cond.svp_formula == RANKINE_KIRCHHOFF
    es = _sat_vap_pressure(cond.T_sat_ref, cond)
    assert es == pytest.approx(cond.p_sat_ref, rel=1e-12)


@pytest.mark.parametrize("name, T", [("titan", 80.0), ("titan", 94.0), ("mars", 150.0)])
def test_rk_obeys_clausius_clapeyron_with_kirchhoff_latent_heat(profile, name, T):
    """d ln e_s / dT = L(T) / (R_v T²) with L(T) linear in T (Kirchhoff)."""
    cond = profile(name)
    dT = 1e-3
    dlne = (np.log(_sat_vap_pressure(T + dT, cond))
            - np.log(_sat_vap_pressure(T - dT, cond))) / (2 * dT)
    assert dlne == pytest.approx(_lv(T, cond) / (cond.RV * T * T), rel=1e-6)


def test_titan_methane_at_its_triple_point(profile):
    """Measured triple point: 90.694 K, 116.96 hPa. The old constant-L fit gave 132 hPa."""
    cond = profile("titan")
    assert _sat_vap_pressure(90.694, cond) == pytest.approx(116.96, rel=1e-3)
    # latent heat is stated at the boiling point and carried to 90.7 K by Kirchhoff
    assert _lv(111.65, cond) == pytest.approx(5.1e5)
    assert _lv(90.694, cond) == pytest.approx(5.36e5, rel=2e-3)


def test_titan_condensate_freezes_below_the_pure_methane_triple_point(profile):
    """Dissolved N2 lowers the freezing point of Titan's CH4-N2 drops."""
    cond = profile("titan")
    assert cond.T_freeze < 90.0
    assert cond.LF == pytest.approx(5.87e4, rel=0.02)  # methane, not water's 333550


# ------------------------------------------------------------------ derived TOML fields
def test_gas_constant_derived_from_molar_mass(tmp_path, profile):
    path = _write_profile(tmp_path, """
        [condensible]
        species = "ammonia"
        saturation_vapor_pressure = "rankine_kirchhoff"
        [condensible_properties]
        molar_mass_of_ammonia = { value = 17.031, units = "g/mol" }
        heat_capacity_of_ammonia_vapor_at_constant_pressure = { value = 2060.0, units = "J/kg/K" }
        heat_capacity_of_liquid_ammonia = { value = 4700.0, units = "J/kg/K" }
        latent_heat_of_vaporization_of_ammonia = { value = 1.37e6, units = "J/kg" }
        latent_heat_of_fusion_of_ammonia = { value = 3.32e5, units = "J/kg" }
        latent_heat_reference_temperature_of_ammonia = { value = 239.8, units = "degK" }
        saturation_reference_temperature_of_ammonia = { value = 239.8, units = "degK" }
        saturation_reference_pressure_of_ammonia = { value = 101325.0, units = "Pa" }
        triple_point_pressure_of_ammonia = { value = 6060.0, units = "Pa" }
        density_of_liquid_ammonia = { value = 682.0, units = "kg/m^3" }
        surface_tension_of_liquid_ammonia = { value = 0.034, units = "N/m" }
        freezing_temperature_of_liquid_ammonia = { value = 195.4, units = "degK" }
    """)
    cond = profile(path)
    assert cond.RV == pytest.approx(8.314462618 / 0.017031)
    # derived defaults
    assert cond.T_homogeneous_freeze == pytest.approx(195.4 - 40.0)
    assert _sat_vap_pressure(239.8, cond) == pytest.approx(1013.25)


def test_inconsistent_gas_constant_and_molar_mass_is_refused(tmp_path):
    path = _write_profile(tmp_path, """
        [condensible]
        species = "water"
        [condensible_properties]
        molar_mass_of_water_vapor = { value = 18.015, units = "g/mol" }
        gas_constant_of_water_vapor = { value = 400.0, units = "J/kg/K" }
    """)
    with pytest.raises(ValueError, match="molar mass"):
        load_atmospheric_properties(path)


def test_rankine_kirchhoff_needs_a_saturation_reference_point(tmp_path):
    path = _write_profile(tmp_path, """
        [condensible]
        species = "methane"
        saturation_vapor_pressure = "rankine_kirchhoff"
        [condensible_properties]
        latent_heat_of_vaporization_of_methane = { value = 5.1e5, units = "J/kg" }
    """)
    with pytest.raises(ValueError, match="saturation_reference"):
        load_atmospheric_properties(path)


def test_derived_constants_are_restored_on_reset():
    load_atmospheric_properties("titan")
    reset_atmospheric_properties()
    cond = get_condensible_params()
    assert cond.svp_formula == WATER_EMPIRICAL
    assert cond.T_lv_ref == 273.15
    assert cond.LF == 333550.0
    assert get_constant("homogeneous_freezing_temperature_of_water", "degK") == 233.15


# ------------------------------------------------------------------ Emanuel roles
def test_emanuel_fall_speeds_keep_emanuels_earth_values(profile):
    from climt._components.emanuel.pure_python_v3 import EmanuelConvectionPython

    for setup in (lambda: None, lambda: profile("earth")):
        setup()
        comp = EmanuelConvectionPython()
        assert comp.OMTRAIN == 50.0
        assert comp.OMTSNOW == 5.5
        assert comp._t_max == 268.15 and comp._t_min == 233.15
        assert comp._lf == 333550.0


def test_emanuel_rain_falls_at_titans_drop_speed(profile):
    """ω = ρ_a g w scales as g^(5/4) ρ_a^(1/2) (σ Δρ)^(1/4) for drops at the breakup size."""
    from climt._components.emanuel.pure_python_v3 import EmanuelConvectionPython

    profile("titan")
    comp = EmanuelConvectionPython()
    assert 4.0 < comp.OMTRAIN < 7.0          # Pa/s; drop physics gives 5-9
    assert comp.OMTSNOW < comp.OMTRAIN
    assert EmanuelConvectionPython(OMTRAIN=12.0).OMTRAIN == 12.0  # keyword still wins
    assert comp._lf == pytest.approx(5.87e4, rel=0.02)
    c = comp._cond
    assert c.T_homogeneous_freeze < comp._t_max < c.T_freeze
    assert comp._t_max == pytest.approx(c.T_freeze - (c.T_freeze - c.T_homogeneous_freeze) / 8)


def test_titan_jax_kernel_matches_numpy(profile):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from datetime import timedelta
    from climt._components.emanuel.pure_python_v3 import EmanuelConvectionPython
    from climt._core.condensibles import compute_qs

    cond = profile("titan")
    nlev, ncol = 30, 2
    p = np.linspace(1467.0, 10.0, nlev)[:, None] * np.ones(ncol)
    ph = np.linspace(1500.0, 5.0, nlev + 1)[:, None] * np.ones(ncol)
    T = np.maximum(94.0 * (p / 1467.0) ** (303.4 / 1040.0), 70.0) + np.array([0.0, 0.5])
    q = 0.6 * compute_qs(T, p, cond, 303.4)
    q[:5] = 0.9 * compute_qs(T, p, cond, 303.4)[:5]
    base = dict(eastward_wind=np.zeros_like(T), northward_wind=np.zeros_like(T),
                air_pressure=p, air_pressure_on_interface_levels=ph,
                cloud_base_mass_flux=np.full(ncol, 0.01))
    out_np, diag_np = EmanuelConvectionPython().array_call(
        dict(base, air_temperature=T, specific_humidity=q), timedelta(minutes=15))
    jstate = {k: jnp.asarray(v) for k, v in
              dict(base, air_temperature=T, specific_humidity=q).items()}
    out_jx, diag_jx = EmanuelConvectionPython().array_call(jstate, timedelta(minutes=15))
    assert np.any(out_np["air_temperature"] != 0)
    for key in out_np:
        np.testing.assert_allclose(np.asarray(out_jx[key]), out_np[key], rtol=1e-8, atol=1e-14)


def test_saturation_specific_humidity_is_one_where_vapour_pressure_exceeds_air_pressure(profile):
    """Titan's stratosphere is warmer than methane's 90.7 K triple point at pressures
    below its 117 hPa vapour pressure, so e_s > p there. q_s = eps e_s / (p - (1 - eps) e_s)
    then has a negative denominator (q_s = -13 at 91 K, 44 hPa), and a saturated parcel
    there would be pure vapour: q_s is 1, and it reaches 1 continuously at e_s = p."""
    pytest.importorskip("jax")
    from climt._components.emanuel.kernel_jax import compute_qs_jax
    from climt._core.condensibles import compute_qs

    cond = profile("titan")
    T = np.array([[91.0], [91.0], [80.0]])
    p = np.array([[44.0], [_sat_vap_pressure(91.0, cond) * (1 + 1e-9)], [44.0]])
    qs = compute_qs(T, p, cond, 303.4)
    assert qs[0, 0] == 1.0
    assert qs[1, 0] == pytest.approx(1.0, rel=1e-8)
    assert 0.0 < qs[2, 0] < 1.0
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    np.testing.assert_allclose(np.asarray(compute_qs_jax(T, p, cond, 303.4)), qs, rtol=1e-12)
