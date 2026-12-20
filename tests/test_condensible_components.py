"""Components without their own condensible physics follow the active condensible.

On Earth each keeps its own water formula (Bolton, Huang, Buck) and sympl's
water constants, so Earth results are unchanged. For any other condensible
they use its Rankine-Kirchhoff saturation curve and its latent heats, liquid
density and gas constant, as EmanuelConvectionPython does. Titan's methane is
the test case.
"""
from datetime import timedelta

import numpy as np
import pytest
from sympl import get_constant

import climt
from climt import load_atmospheric_properties, reset_atmospheric_properties
from climt._components.grid_scale_condensation import _gsc_kernel_np
from climt._components.simcloud.component import _romps_lcl, huang_q_sat
from climt._components.simcloud.condensation import _huang_q_sat_and_slope
from climt._core.condensibles import (
    _lv,
    _rk_es_and_dlnes_dT,
    _sat_vap_pressure,
    compute_qs,
    get_condensible_constants,
)
from climt._core.surface_fluxes import bulk_fluxes

_es_hpa = getattr(_sat_vap_pressure, "py_func", _sat_vap_pressure)
_lv_py = getattr(_lv, "py_func", _lv)
_rk_py = getattr(_rk_es_and_dlnes_dT, "py_func", _rk_es_and_dlnes_dT)
_slope_py = getattr(_huang_q_sat_and_slope, "py_func", _huang_q_sat_and_slope)
_lcl_py = getattr(_romps_lcl, "py_func", _romps_lcl)


@pytest.fixture
def titan():
    load_atmospheric_properties("titan")
    yield get_condensible_constants()
    reset_atmospheric_properties()


def _epsilon(cc):
    return get_constant("gas_constant_of_dry_air", "J/kg/K") / cc.Rv


def _q_sat(T, p, cc):
    """Saturation specific humidity from the condensible's own curve."""
    es = 100.0 * _es_hpa(T, cc.cond)
    eps = _epsilon(cc)
    return eps * es / (p - (1.0 - eps) * es)


def test_scalar_curve_is_the_condensible_curve(titan):
    for T in (70.0, 85.0, 90.694, 100.0):
        es, dlnes = _rk_py(T, titan.sat_T_ref, titan.sat_p_ref, titan.sat_a, titan.sat_b)
        assert es == pytest.approx(100.0 * _es_hpa(T, titan.cond), rel=1e-12)
        # d ln e_s / dT = L(T) / (R_v T^2): Clausius-Clapeyron with Kirchhoff's L
        assert dlnes == pytest.approx(_lv_py(T, titan.cond) / (titan.Rv * T * T), rel=1e-12)


def test_earth_components_keep_water_constants():
    cc = get_condensible_constants()
    assert cc.is_water
    assert (cc.Lv, cc.Lf, cc.Rv, cc.rho_l) == (2.5e6, 333550.0, 461.5, 1000.0)
    assert (cc.T_min, cc.T_max) == (233.15, 268.15)
    P = climt.SimCloud().params
    assert P.is_water and (P.T_min, P.T_max) == (233.15, 268.15)
    assert (P.c_vv, P.c_vl, P.c_pv, P.E0v, P.T_trip) == (1418.0, 4119.0, 1879.0, 2.374e6, 273.16)
    sp = climt.SimplePhysics()
    assert sp._flags.water_surface_saturation
    assert sp._params.saturation_reference_temperature == 273.16
    assert sp._params.saturation_reference_pressure == 610.78


def test_constants_follow_methane(titan):
    assert not titan.is_water
    # L at the saturation reference point (Titan: the methane triple point)
    assert titan.Lv == pytest.approx(_lv_py(90.694, titan.cond))
    assert (titan.Lf, titan.rho_l) == (58600.0, 451.0)
    assert titan.Rv == pytest.approx(8.314462618 / 0.016043)
    assert titan.T_min == 78.0 and titan.T_max == pytest.approx(80.0 - 2.0 / 8.0)

    assert climt.SimpleBoundaryLayer()._Lv == titan.Lv
    gsc = climt.GridScaleCondensation()
    assert not gsc._params.is_water and gsc._rho_water == 451.0
    s = climt.SundqvistCondensation()._params
    assert (s.Lv, s.Lf, s.rho_w, s.T_min, s.T_max) == (
        titan.Lv, titan.Lf, 451.0, titan.T_min, titan.T_max)
    assert s.epsilon == pytest.approx(_epsilon(titan))
    P = climt.SimCloud().params
    assert (P.T_min, P.T_max, P.L) == (titan.T_min, titan.T_max, titan.Lv)
    h = climt.HuangCondensation()._params
    assert (h.Lv, h.Lf) == (titan.Lv, titan.Lf)


def test_grid_scale_condensation_condenses_methane_to_saturation(titan):
    gsc = climt.GridScaleCondensation()
    p = np.array([[1.4e5]])
    p_int = np.array([[1.45e5], [1.35e5]])
    T = np.array([[88.0]])
    q = 1.05 * _q_sat(88.0, 1.4e5, titan) * np.ones((1, 1))
    T_new, q_new, precip = _gsc_kernel_np(T, q, p, p_int, gsc._params)
    dq = q[0, 0] - q_new[0, 0]
    assert dq > 0.0
    # one linearised step lands on the methane saturation curve (its error
    # is second order in the supersaturation)
    assert q_new[0, 0] == pytest.approx(_q_sat(T_new[0, 0], 1.4e5, titan), rel=2e-3)
    # the layer warms by L(T) dq / c_p
    cpd = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
    assert T_new[0, 0] - 88.0 == pytest.approx(_lv_py(88.0, titan.cond) * dq / cpd, rel=1e-12)
    g = get_constant("gravitational_acceleration", "m/s^2")
    assert precip[0] == pytest.approx(dq * 1e4 / g, rel=1e-12)


def test_simcloud_saturation_and_surface_humidity_follow_methane(titan):
    P = climt.SimCloud().params
    T = np.array([75.0, 85.0, 93.65])
    p = np.array([0.6e5, 1.0e5, 1.467e5])
    assert huang_q_sat(T, p, P) == pytest.approx(_q_sat(T, p, titan), rel=1e-12)
    ssh = climt.SurfaceSpecificHumidity()
    out = ssh.array_call({"surface_temperature": T, "surface_air_pressure": p})
    assert out["surface_specific_humidity"] == pytest.approx(_q_sat(T, p, titan), rel=1e-12)


def test_condensation_slope_is_the_derivative_of_q_sat(titan):
    params = climt.HuangCondensation()._params
    T, p, h = 85.0, 1.2e5, 1e-3
    qs, slope = _slope_py(T, p, params)
    assert qs == pytest.approx(_q_sat(T, p, titan), rel=1e-12)
    fd = (_slope_py(T + h, p, params)[0] - _slope_py(T - h, p, params)[0]) / (2 * h)
    assert slope == pytest.approx(fd, rel=1e-6)


def test_romps_lcl_is_exact_for_methane(titan):
    """At the LCL Romps (2017) returns, the lifted parcel is saturated on the
    methane curve: the LCL formula and the saturation curve agree."""
    P = climt.SimCloud().params
    t_s, ps = 93.65, 1.467e5
    q = 0.6 * _q_sat(t_s, ps, titan)
    Rm = (1.0 - q) * P.Rd + q * P.Rv
    rh = ps * q * P.Rv / Rm / (100.0 * _es_hpa(t_s, titan.cond))
    tlcl, zlcl, plcl = _lcl_py(t_s, rh, q, ps, P)
    assert tlcl < t_s and zlcl > 0.0
    e_parcel = plcl * q * P.Rv / Rm
    assert e_parcel == pytest.approx(100.0 * _es_hpa(tlcl, titan.cond), rel=1e-8)
    tsat, zsat, _ = _lcl_py(t_s, 1.0, _q_sat(t_s, ps, titan), ps, P)
    assert tsat == pytest.approx(t_s, rel=1e-6)


def test_simple_physics_follows_methane(titan):
    sp = climt.SimplePhysics()
    assert not sp._flags.water_surface_saturation
    assert sp._params.saturation_reference_temperature == 90.694
    assert sp._params.saturation_reference_pressure == pytest.approx(11696.0)
    assert sp._params.latent_heat_of_condensation == titan.Lv
    assert sp._params.gas_constant_of_vapor_phase == titan.Rv
    assert sp._params.density_of_liquid_water == 451.0

    state = climt.get_default_state([sp], grid_state=climt.get_grid(nx=1, ny=1, nz=10))
    p = state["air_pressure"].values
    state["air_temperature"].values[:] = 90.0
    state["specific_humidity"].values[:] = 0.5 * _q_sat(90.0, p, titan)
    state["surface_temperature"].values[:] = 93.65
    state["eastward_wind"].values[:] = 1.0
    diagnostics, new_state = sp(state, __import__("datetime").timedelta(minutes=10))
    # a surface warmer than the air and wetter than its saturation evaporates
    assert float(diagnostics["surface_upward_latent_heat_flux"].values.max()) > 0.0
    assert np.all(np.isfinite(new_state["specific_humidity"].values))


def test_legacy_python_emanuel_refuses_methane(titan):
    from climt._components.emanuel.pure_python_component import (
        EmanuelConvectionPythonComponent,
    )
    with pytest.raises(ValueError, match="EmanuelConvectionPython"):
        EmanuelConvectionPythonComponent()


def test_simcloud_jax_follows_or_refuses_methane(titan):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    sc = climt.SimCloud(use_omega=False)
    nz = 10
    ps = np.array([1.467e5])
    sigma = np.linspace(1.0, 0.1, nz + 1)[:, None]
    p_int = sigma * ps[None, :]
    p = 0.5 * (p_int[:-1] + p_int[1:])
    T = np.linspace(93.0, 75.0, nz)[:, None]
    q = 0.98 * _q_sat(T, p, titan)
    area_type = np.array(["sea"])

    np_state = {
        "air_pressure": p,
        "air_pressure_on_interface_levels": p_int,
        "air_temperature": T,
        "specific_humidity": q,
        "surface_air_pressure": ps,
        "area_type": area_type,
    }
    np_out = sc.array_call(np_state)
    assert np.any(np_out["cloud_area_fraction_in_atmosphere_layer"] > 0.0)

    jax_state = {
        k: (jnp.asarray(v, dtype=jnp.float64) if k != "area_type" else v)
        for k, v in np_state.items()
    }
    try:
        jax_out = sc.array_call(jax_state)
    except NotImplementedError as exc:
        assert "methane" in str(exc).lower()
    else:
        for key in (
            "cloud_area_fraction_in_atmosphere_layer",
            "mass_content_of_cloud_liquid_water_in_atmosphere_layer",
            "mass_content_of_cloud_ice_in_atmosphere_layer",
        ):
            np.testing.assert_allclose(
                np.asarray(jax_out[key]), np_out[key], rtol=1e-8
            )


def test_bulk_latent_heat_flux_is_methanes_under_titan(titan):
    T_s = 92.0
    p_s = 1.467e5
    rd = get_constant("gas_constant_of_dry_air", "J/kg/K")
    q_s = _q_sat(T_s, p_s, titan)
    rho_a = p_s / (rd * T_s)
    out = bulk_fluxes(
        wind_speed=np.array([2.0]),
        surface_temperature=np.array([T_s]),
        air_temperature=np.array([91.0]),
        surface_specific_humidity=np.array([q_s]),
        air_specific_humidity=np.array([0.5 * q_s]),
        air_density=np.array([rho_a]),
        latent_heat=None,
    )
    L_eff = float(out["latent_heat_flux"][0]) / (float(out["evaporation_rate"][0]) * 451.0)
    assert L_eff == pytest.approx(_lv_py(T_s, titan.cond), rel=2e-2)
    assert float(out["evaporation_rate"][0]) == pytest.approx(
        float(out["evaporative_mass_flux"][0]) / 451.0, rel=1e-12
    )


def _coupled_ocean_state(grid, ocean):
    state = climt.get_default_state([ocean], grid_state=grid)
    fluxes = climt.get_default_state([climt.SlabSurface()], grid_state=grid)
    for name in (
        "downwelling_shortwave_flux_in_air",
        "upwelling_shortwave_flux_in_air",
        "downwelling_longwave_flux_in_air",
        "upwelling_longwave_flux_in_air",
        "surface_upward_sensible_heat_flux",
        "surface_upward_latent_heat_flux",
    ):
        state[name] = fluxes[name]
    return state


def test_coupled_surface_humidity_is_methane_saturation(titan):
    grid = climt.get_grid(nx=1, ny=1, nz=5, p_surf_in_Pa=1.467e5)
    ocean = climt.CodronOcean(
        ekman=False,
        gent_mcwilliams=False,
        diffusion=False,
        convective_adjustment=False,
        minimum_temperature=80.0,
    )
    surface = climt.CoupledSurface(
        [climt.Surface(ocean, where="sea", fluxes="state", interval=timedelta(hours=1))]
    )
    state = _coupled_ocean_state(grid, ocean)
    state["area_type"].values[:] = "sea"
    state["surface_temperature"].values[:] = 92.0
    state["deep_ocean_temperature"].values[:] = 92.0
    state["surface_air_pressure"].values[:] = 1.467e5
    state.update(surface.prime(state, recompute=True))
    state["time"] += timedelta(hours=1)
    out = surface(state)

    rd = get_constant("gas_constant_of_dry_air", "J/kg/K")
    expected = float(
        compute_qs(np.array([[92.0]]), np.array([[1467.0]]), titan.cond, rd)[0, 0]
    )
    assert float(out["surface_specific_humidity"].values.ravel()[0]) == pytest.approx(
        expected, rel=1e-6
    )


def test_methane_slab_steps_with_methane_heat_capacity(titan):
    grid = climt.get_grid(nx=1, ny=1, nz=5, p_surf_in_Pa=1.467e5)
    ocean = climt.CodronOcean(
        mixed_layer_depth=50.0,
        ekman=False,
        gent_mcwilliams=False,
        diffusion=False,
        convective_adjustment=False,
        minimum_temperature=80.0,
    )
    surface = climt.CoupledSurface(
        [climt.Surface(ocean, where="sea", fluxes="state", interval=timedelta(hours=1))]
    )
    state = _coupled_ocean_state(grid, ocean)
    state["area_type"].values[:] = "sea"
    t0 = 92.0
    state["surface_temperature"].values[:] = t0
    state["deep_ocean_temperature"].values[:] = t0
    state["surface_air_pressure"].values[:] = 1.467e5
    # 1 W m^-2 net downward heat flux via downwelling shortwave at every interface
    for name in (
        "downwelling_shortwave_flux_in_air",
        "upwelling_shortwave_flux_in_air",
        "downwelling_longwave_flux_in_air",
        "upwelling_longwave_flux_in_air",
    ):
        state[name].values[:] = 1.0 if name == "downwelling_shortwave_flux_in_air" else 0.0
    state["surface_upward_sensible_heat_flux"].values[:] = 0.0
    state["surface_upward_latent_heat_flux"].values[:] = 0.0
    state.update(surface.prime(state, recompute=True))

    for _ in range(24):
        state["time"] += timedelta(hours=1)
        state.update(surface(state))

    dT = float(state["surface_temperature"].values.ravel()[0]) - t0
    expected_dT = 86400.0 / (451.0 * 3469.0 * 50.0)
    assert dT == pytest.approx(expected_dT, rel=1e-6)
    assert float(state["ocean_freezing_floor_heat_flux"].values.ravel()[0]) == 0.0


def test_codron_ocean_jax_matches_numpy_on_methane(titan):
    """The JAX path follows Titan's methane sea: Huang's saturation falls back to
    the condensible's Rankine-Kirchhoff curve, and the layer heat capacity is
    liquid methane's, as on NumPy."""
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    grid = climt.get_grid(nx=2, ny=2, nz=5, p_surf_in_Pa=1.467e5)
    ocean = climt.CodronOcean(
        mixed_layer_depth=50.0,
        ekman=False,
        gent_mcwilliams=False,
        diffusion=False,
        convective_adjustment=False,
        minimum_temperature=80.0,
    )
    state = climt.get_default_state([ocean], grid_state=grid)
    host = ("latitude", "longitude", "area_type")
    np_state = {
        k: (np.asarray(v.values, dtype=float) if k not in host else v.values)
        for k, v in state.items()
        if k != "time"
    }
    np_state["surface_temperature"] = np.full_like(np_state["surface_temperature"], 92.0)
    np_state["deep_ocean_temperature"] = np.full_like(np_state["deep_ocean_temperature"], 92.0)
    np_state["surface_net_downward_heat_flux"] = np.full_like(
        np_state["surface_net_downward_heat_flux"], 1.0)
    jax_state = {
        k: (jnp.asarray(v, dtype=jnp.float64) if k not in host else v)
        for k, v in np_state.items()
    }

    diag_np, out_np = ocean.array_call(np_state, timedelta(hours=1))
    diag_jx, out_jx = ocean.array_call(jax_state, timedelta(hours=1))
    for name in ("surface_temperature", "deep_ocean_temperature"):
        np.testing.assert_allclose(np.asarray(out_jx[name]), out_np[name],
                                   rtol=1e-12, atol=0.0)
    np.testing.assert_allclose(np.asarray(diag_jx["surface_specific_humidity"]),
                               diag_np["surface_specific_humidity"],
                               rtol=1e-12, atol=0.0)
