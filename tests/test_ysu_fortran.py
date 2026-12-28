"""``climt.YSUBoundaryLayerFortran``: the recorded June columns through the
component, its budgets, and what it refuses.

``fortran/tests/test_ysu.py`` tests the compiled scheme by itself.
"""
import gc
from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import sympl
from sympl import DataArray, get_constant, register_tracer, set_constant

import climt
from climt import FortranUnavailableError
from climt._components.ysu_boundary_layer import fortran as ysu_module
from climt._components.ysu_boundary_layer.interface import (
    EASTWARD_FLUX,
    NORTHWARD_FLUX,
    SENSIBLE_FLUX,
    SMALLEST_FRICTION_VELOCITY,
    VAPOUR_FLUX,
)
from climt._core.fortran import load_extension
from tests.jax_cases import PLANETS, planet, planet_column

FIXTURES = np.load(
    Path(__file__).resolve().parents[1] / "fortran" / "tests" / "fixtures" / "ysu.npz")
CASES = ("unstable", "stable", "cloudy", "ocean", "multitracer")
STEP = timedelta(minutes=10)
LIQUID, ICE = CLOUD = ("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio")
LONGWAVE = "air_temperature_tendency_from_longwave"
SHORTWAVE = "air_temperature_tendency_from_shortwave"
SENSIBLE = "surface_upward_sensible_heat_flux"
LATENT = "surface_upward_latent_heat_flux"
C_M = "surface_drag_coefficient_for_momentum_in_air"
C_H = "surface_drag_coefficient_for_heat_in_air"
#: Flux between layers, what it carries, and the sign of "upward".
FLUXES = ((SENSIBLE_FLUX, "air_temperature", 1.0), (VAPOUR_FLUX, "specific_humidity", 1.0),
          (EASTWARD_FLUX, "eastward_wind", -1.0), (NORTHWARD_FLUX, "northward_wind", -1.0))

pytestmark = pytest.mark.usefixtures("empty_tracer_registry")


def _constants():
    cond = climt._core.condensibles.get_condensible_constants()
    Rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
    return (get_constant("gravitational_acceleration", "m s^-2"), Rd,
            get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1"),
            cond.Lv, cond.Rv / Rd - 1.0)


# ------------------------------------------------------------ the June columns

def _given(case, name):
    return np.ascontiguousarray(FIXTURES["%s/in/%s" % (case, name)].T)


def _expected(case, name):
    return FIXTURES["%s/out/%s" % (case, name)].T


def _june_component_and_state(case):
    """The component and state that give the Fortran a June column's inputs,
    all but the geopotential, which the component takes from T, q and p.

    The June driver chose the stress, the wind of the drag, Ri and the profile
    functions by hand. The gustiness, the two drag coefficients and the surface
    temperature are solved for here so that the component arrives at them.
    """
    for name, key, units in (
            ("gravitational_acceleration", "g", "m s^-2"),
            ("gas_constant_of_dry_air", "rd", "J kg^-1 K^-1"),
            ("heat_capacity_of_dry_air_at_constant_pressure", "cp", "J kg^-1 K^-1"),
            ("gas_constant_of_water_vapor", "rv", "J kg^-1 K^-1"),
            ("latent_heat_of_vaporization_of_water", "xlv", "J kg^-1"),
            ("von_karman_constant", "karman", "dimensionless")):
        set_constant(name, float(FIXTURES["%s/in/%s" % (case, key)][0]), units)
    set_constant("reference_air_pressure", 1e5, "Pa")
    g, Rd, cp, Lv, eps_v = _constants()
    karman = get_constant("von_karman_constant", "dimensionless")

    T, u, v, p, p_int = (_given(case, name) for name in ("tx", "ux", "vx", "p2d", "p2di"))
    q, liquid, ice = _given(case, "qx")
    ps, stress, wspd, br = (_given(case, name) for name in ("psfcpa", "stress", "wspd", "br"))
    speed = np.sqrt(u[0] ** 2 + v[0] ** 2)
    wind = wspd ** 2 * p[0] / (ps * (speed + 1e-9))      # wspd^2 = |u_1| wind ps / p_1
    gustiness = np.sqrt(wind ** 2 - speed ** 2)
    np.testing.assert_allclose(gustiness, gustiness[0], rtol=1e-14)
    c_m = stress / wind ** 2
    # The scheme uses psim and psih as br psim^2 / psih only, which it bounds by
    # -1e-8 where br < 0. In June that product was positive there, so at the bound.
    profile = np.where(br < 0.0, 1e-20, _given(case, "psim") ** 2 / _given(case, "psih"))
    c_h = profile * c_m ** 1.5 / karman
    kappa = Rd / cp
    height = Rd * (1.0 + eps_v * q[0]) * T[0] / g * np.log(ps / p[0])
    theta_v = T[0] * (1e5 / p[0]) ** kappa * (1.0 + eps_v * q[0])
    surface = theta_v / (1.0 + br * wind ** 2 / (g * height)) * (ps / 1e5) ** kappa
    rho = ps / (Rd * T[0] * (1.0 + eps_v * q[0]))

    levels, columns = ("mid_levels", "column"), ("column",)
    state = {name: DataArray(values, dims=dims, attrs={"units": units}) for name, values, dims, units in (
        ("air_temperature", T, levels, "degK"), ("specific_humidity", q, levels, "kg/kg"),
        ("eastward_wind", u, levels, "m s^-1"), ("northward_wind", v, levels, "m s^-1"),
        ("air_pressure", p, levels, "Pa"),
        ("air_pressure_on_interface_levels", p_int, ("interface_levels", "column"), "Pa"),
        (LIQUID, liquid, levels, "kg/kg"), (ICE, ice, levels, "kg/kg"),
        (LONGWAVE, _given(case, "hlw") * 86400.0, levels, "degK day^-1"),
        (SHORTWAVE, _given(case, "swh") * 86400.0, levels, "degK day^-1"),
        ("surface_air_pressure", ps, columns, "Pa"), ("surface_temperature", surface, columns, "degK"),
        ("surface_specific_humidity", np.zeros_like(ps), columns, "kg/kg"),
        (C_M, c_m, columns, "dimensionless"), (C_H, c_h, columns, "dimensionless"),
        (SENSIBLE, _given(case, "heat") * rho * cp, columns, "W m^-2"),
        (LATENT, _given(case, "evap") * rho * Lv, columns, "W m^-2"))}
    state["time"] = datetime(2000, 1, 1)
    for name in CLOUD:
        register_tracer(name, "kg/kg")
    component = climt.YSUBoundaryLayerFortran(
        surface_fluxes="external", diagnostics=[], gustiness=float(gustiness[0]), cloud_top_mixing=True)
    return component, state


def _assert_steps(new, state, tendencies):
    """``tendencies`` per second, after a climt step of 600 s = 2 x the Fortran's 300 s."""
    for name, tendency, atol in zip(
            ("air_temperature", "eastward_wind", "northward_wind", "specific_humidity", LIQUID, ICE),
            tendencies, (1e-12, 1e-12, 1e-12, 1e-15, 1e-15, 1e-15)):
        np.testing.assert_allclose(new[name].values - state[name].values, 600.0 * tendency,
                                   rtol=1e-9, atol=atol, err_msg=name)


@pytest.mark.parametrize("case", CASES)
def test_june_fixtures_through_the_component(case, monkeypatch):
    # The June heights go with a scale height of 8 km, not with the columns' own
    # temperature, so they cannot come out of a state: they replace air_column.
    # test_heights_are_hypsometric covers what that leaves out.
    component, state = _june_component_and_state(case)
    g = _constants()[0]
    monkeypatch.setattr(ysu_module, "air_column", lambda *args: SimpleNamespace(
        z=_given(case, "phil") / g, z_interface=_given(case, "phii") / g))
    diagnostics, new = component(state, STEP)
    _assert_steps(new, state, [_expected(case, name) for name in ("ten_t", "ten_u", "ten_v")]
                  + list(_expected(case, "ten_q")))
    np.testing.assert_allclose(
        diagnostics["boundary_layer_height"].values, _expected(case, "hpbl"), rtol=1e-9)


@pytest.mark.parametrize("case", CASES)
def test_heights_are_hypsometric(case):
    """The same columns with nothing replaced, against the scheme called with
    the June inputs and heights computed here."""
    component, state = _june_component_and_state(case)
    g, Rd, cp, Lv, eps_v = _constants()
    T, p, p_int, ps = (_given(case, name) for name in ("tx", "p2d", "p2di", "psfcpa"))
    q = _given(case, "qx")[0]
    z, z_int = np.zeros_like(p), np.zeros_like(p_int)
    z[0] = Rd * (1.0 + eps_v * q[0]) * T[0] / g * np.log(ps / p[0])
    for k in range(1, p.shape[0]):
        T_mean, q_mean = (T[k - 1] + T[k]) / 2, (q[k - 1] + q[k]) / 2
        z[k] = z[k - 1] + Rd * (1.0 + eps_v * q_mean) * T_mean / g * np.log(p[k - 1] / p[k])
        z_int[k] = z[k - 1] + (z[k] - z[k - 1]) * np.log(p[k - 1] / p_int[k]) / np.log(p[k - 1] / p[k])
    z_int[-1] = 2 * z[-1] - z_int[-2]
    result = load_extension("_ysu").run_ysu(
        *(_given(case, name) for name in ("ux", "vx", "tx", "qx", "p2d", "p2di", "pi2d")), g * z, g * z_int,
        *(_given(case, name) for name in ("swh", "hlw", "psfcpa", "stress", "zorl", "psim", "psih",
                                          "heat", "evap", "wspd", "br")),
        g=g, rd=Rd, cp=cp, rv=461.5, latent_heat=Lv, karman=0.4, dt=300.0, cloud_top_mixing=True)
    diagnostics, new = component(state, STEP)
    _assert_steps(new, state, (result.dT, result.du, result.dv, *result.dtracers))
    np.testing.assert_allclose(diagnostics["boundary_layer_height"].values, result.height, rtol=1e-9)


# -------------------------------------------------------- budgets and the drag

def _columns(planet_name="earth", wind=1.0):
    """Raw arrays of three columns whose surface is as warm as the air, colder
    and warmer; the lowest layer moves both ways. Call inside ``planet``."""
    state = planet_column(planet_name)
    state["eastward_wind"] = wind * state["eastward_wind"]
    state["northward_wind"] = wind * (state["northward_wind"] - 1.5)
    state["surface_roughness_length"] = np.full(3, 1e-3)
    return state


def _mass(state):
    p_int = state["air_pressure_on_interface_levels"]
    return (p_int[:-1] - p_int[1:]) / _constants()[0]


@pytest.mark.parametrize("planet_name", PLANETS)
@pytest.mark.parametrize("gustiness", (1.0, 4.0))
@pytest.mark.parametrize("wind", (0.0, 1.0, 5.0))
def test_drag_is_the_surface_stress_of_louis_drag(planet_name, gustiness, wind):
    with planet(planet_name):
        state = _columns(planet_name, wind)
        diagnostics, new = climt.YSUBoundaryLayerFortran(gustiness=gustiness).array_call(state, STEP)
        c_m = climt.LouisDrag(gustiness=gustiness).array_call(state)[C_M]
        _, Rd, _, _, eps_v = _constants()
        T, q, u, v = (state[name][0] for name in
                      ("air_temperature", "specific_humidity", "eastward_wind", "northward_wind"))
        rho = state["air_pressure"][0] / (Rd * T * (1.0 + eps_v * q))
        conductance = rho * c_m * np.sqrt(u ** 2 + v ** 2 + gustiness ** 2)
    np.testing.assert_array_equal(diagnostics[C_M], c_m)
    for direction in ("eastward", "northward"):
        np.testing.assert_allclose(
            diagnostics["surface_downward_%s_stress" % direction],
            conductance * new[direction + "_wind"][0], rtol=1e-10, atol=1e-15)


@pytest.mark.parametrize("c_m", (5e-5, 5e-6))
def test_drag_is_exact_where_the_floor_on_the_friction_velocity_acts(c_m):
    # Light wind, so that round-off in the column's momentum stays far below the stress.
    state = _columns()
    state["eastward_wind"] = 0.1 * state["eastward_wind"]
    state["northward_wind"] = np.zeros_like(state["northward_wind"])
    state[C_M], state[C_H] = np.full(3, c_m), np.full(3, 1e-3)
    diagnostics, new = climt.YSUBoundaryLayerFortran(diagnostics=[]).array_call(state, timedelta(hours=1))
    _, Rd, _, _, eps_v = _constants()
    T, q, u = (state[name][0] for name in ("air_temperature", "specific_humidity", "eastward_wind"))
    wind = np.sqrt(u ** 2 + 1.0)
    assert np.all(c_m * wind ** 2 < SMALLEST_FRICTION_VELOCITY ** 2)
    rho = state["air_pressure"][0] / (Rd * T * (1.0 + eps_v * q))
    np.testing.assert_allclose(diagnostics["surface_downward_eastward_stress"],
                               rho * c_m * wind * new["eastward_wind"][0], rtol=1e-10)


@pytest.mark.parametrize("planet_name", PLANETS)
@pytest.mark.parametrize("seconds", (90, 900))
def test_vapour_and_momentum_budgets_close(planet_name, seconds):
    with planet(planet_name):
        state = _columns(planet_name)
        diagnostics, new = climt.YSUBoundaryLayerFortran().array_call(state, timedelta(seconds=seconds))
        mass, Lv = _mass(state), _constants()[3]
    supplied = {"specific_humidity": diagnostics[LATENT] / Lv,
                "eastward_wind": -diagnostics["surface_downward_eastward_stress"],
                "northward_wind": -diagnostics["surface_downward_northward_stress"]}
    for name, flux in supplied.items():
        gained = np.sum(mass * (new[name] - state[name]), axis=0) / seconds
        np.testing.assert_allclose(gained, flux, rtol=0, atol=1e-10 * np.abs(flux).max(), err_msg=name)
    np.testing.assert_allclose(diagnostics[VAPOUR_FLUX][0], supplied["specific_humidity"],
                               rtol=0, atol=1e-10 * np.abs(supplied["specific_humidity"]).max())


def test_bulk_fluxes_are_those_at_the_start_of_the_step():
    state = _columns()
    diagnostics, new = climt.YSUBoundaryLayerFortran().array_call(state, STEP)
    given = dict(state, **{name: diagnostics[name] for name in (SENSIBLE, LATENT)})
    _, again = climt.YSUBoundaryLayerFortran(surface_fluxes="external").array_call(given, STEP)
    for name in new:
        np.testing.assert_array_equal(again[name], new[name], err_msg=name)
    # As the step goes to zero, the implicit fluxes of StableBoundaryLayer.
    louis, _ = climt.StableBoundaryLayer().array_call(state, timedelta(seconds=1e-3))
    for name in (SENSIBLE, LATENT):
        assert np.abs(diagnostics[name]).max() > 1.0
        np.testing.assert_allclose(diagnostics[name], louis[name], rtol=1e-5, err_msg=name)


def _dry_land(component, sensible, depth=2000.0, nz=60, surface_pressure=101325.0, gradient=-1e-6):
    """A neutral dry layer ``depth`` metres deep under an inversion. ``gradient`` is that of
    its potential temperature (K/m): with 0, round-off decides the first step."""
    state = climt.get_default_state(
        [component], grid_state=climt.get_grid(nx=1, ny=1, nz=nz, p_surf_in_Pa=surface_pressure))
    g, Rd, cp, _, _ = _constants()
    exner = (state["air_pressure"].values / state["surface_air_pressure"].values) ** (Rd / cp)
    height = (1.0 - exner) * cp * 300.0 / g
    state["air_temperature"].values[:] = (
        300.0 + gradient * np.minimum(height, depth) + 5e-3 * np.maximum(height - depth, 0.0)) * exner
    state["eastward_wind"].values[:] = 5.0
    state["surface_temperature"].values[:] = 310.0
    if SENSIBLE in state:
        state[SENSIBLE].values[:] = sensible
    return state


@pytest.mark.parametrize("surface_pressure, expected", (
    (600e2, 0.0257), (1013e2, 0.0242), (1500e2, 0.0232), (1e6, 0.0220)))
def test_heat_loss_over_dry_land_is_pinned(surface_pressure, expected):
    # The scheme mixes potential temperature, which does not conserve c_p T + g z.
    component = climt.YSUBoundaryLayerFortran(surface_fluxes="external")
    state = _dry_land(component, sensible=200.0, surface_pressure=surface_pressure)
    diagnostics, new = component(state, STEP)
    assert diagnostics["boundary_layer_height"].item() == pytest.approx(2000.0, abs=100.0)
    g, _, cp, _, _ = _constants()
    p_int = state["air_pressure_on_interface_levels"].values
    warming = new["air_temperature"].values - state["air_temperature"].values
    gained = cp * np.sum(warming * (p_int[:-1] - p_int[1:])) / g / 600.0
    loss = 200.0 - gained
    assert loss / 200.0 == pytest.approx(expected, abs=0.002)
    assert 200.0 - diagnostics[SENSIBLE_FLUX].values[0].item() == pytest.approx(loss, rel=1e-8)


@pytest.mark.parametrize("planet_name", PLANETS)
@pytest.mark.parametrize("mode", ("bulk", None))
def test_flux_differences_reproduce_the_tendencies(planet_name, mode):
    with planet(planet_name):
        state = _columns(planet_name)
        diagnostics, new = climt.YSUBoundaryLayerFortran(surface_fluxes=mode).array_call(state, STEP)
        mass, cp = _mass(state), _constants()[2]
    for flux_name, name, sign in FLUXES:
        flux = sign * diagnostics[flux_name] / (cp if name == "air_temperature" else 1.0)
        np.testing.assert_array_equal(flux[-1], 0.0)
        change = new[name] - state[name]
        assert np.abs(change).max() > 0.0
        np.testing.assert_allclose(600.0 * (flux[:-1] - flux[1:]) / mass, change, rtol=0,
                                   atol=1e-10 * np.abs(change).max(), err_msg=name)


@pytest.mark.parametrize("planet_name", PLANETS)
def test_no_surface_flux_mode_changes_no_column_total(planet_name):
    with planet(planet_name):
        component = climt.YSUBoundaryLayerFortran(surface_fluxes=None)
        state = _columns(planet_name)
        diagnostics, new = component.array_call(state, timedelta(seconds=900))
        mass = _mass(state)
    assert SENSIBLE not in component.input_properties and SENSIBLE not in diagnostics
    for name in ("specific_humidity", "eastward_wind", "northward_wind"):
        assert np.abs(new[name] - state[name]).max() > 0.0
        total = np.sum(mass * np.abs(state[name]), axis=0)
        change = np.sum(mass * (new[name] - state[name]), axis=0)
        assert np.all(np.abs(change) < 1e-9 * total), name


def test_no_surface_flux_mode_still_mixes():
    """``None`` takes the surface's fluxes away, not the mixing its friction drives."""
    component = climt.YSUBoundaryLayerFortran(surface_fluxes=None)
    state = _dry_land(component, sensible=0.0, depth=1000.0)
    g, _, _, _, _ = _constants()
    sigma = state["air_pressure"].values / state["surface_air_pressure"].values[None]
    state["eastward_wind"].values[:] = 5.0 + 40.0 * (1.0 - sigma)
    state["specific_humidity"].values[:] = 1e-2 * sigma ** 6
    diagnostics, new = component(state, STEP)
    lowest = {name: abs(new[name].values[0] - state[name].values[0]).item()
              for name in ("eastward_wind", "specific_humidity")}
    # With the background K alone (0.1 m^2 s^-1) the wind would change by 0.01 m/s.
    assert lowest["eastward_wind"] > 0.1 and lowest["specific_humidity"] > 1e-4
    assert abs(diagnostics["surface_downward_eastward_stress"].item()) < 1e-9


@pytest.mark.parametrize("surface", (None, "no drag"))
def test_cloud_top_cooling_without_a_surface(surface):
    # The momentum counter-gradient of the cloud-top term grows as 1 / u*^2.
    options = {"surface_fluxes": None} if surface is None else {"diagnostics": []}
    component = climt.YSUBoundaryLayerFortran(cloud_top_mixing=True, **options)
    state = _dry_land(component, sensible=0.0, depth=500.0, nz=40)
    g, Rd, cp, _, _ = _constants()
    exner = (state["air_pressure"].values / state["surface_air_pressure"].values) ** (Rd / cp)
    height = (1.0 - exner) * cp * 300.0 / g
    state["surface_temperature"].values[:] = 303.0
    state["eastward_wind"].values[:] = 5.0 + 1e-3 * height
    state["specific_humidity"].values[:] = 8e-3
    state[LIQUID].values[(height > 500.0) & (height < 1500.0)] = 2e-3
    state[LONGWAVE].values[(height > 1300.0) & (height < 1500.0)] = -40.0
    if surface is not None:
        state[C_M].values[:] = state[C_H].values[:] = 0.0
    diagnostics, new = component(state, STEP)
    assert diagnostics["boundary_layer_height"].item() > 500.0
    assert np.abs(new["eastward_wind"].values - state["eastward_wind"].values).max() < 1.0
    for direction in ("eastward", "northward"):
        assert np.abs(diagnostics["surface_downward_%s_stress" % direction].values).max() <= 1e-9


@pytest.mark.parametrize("cloud_top_mixing", (False, True))
def test_the_reference_pressure_changes_nothing(cloud_top_mixing):
    def step():
        component = climt.YSUBoundaryLayerFortran(cloud_top_mixing=cloud_top_mixing)
        state = _dry_land(component, sensible=0.0, depth=1000.0, nz=40)
        state["specific_humidity"].values[:] = 8e-3
        if cloud_top_mixing:
            state[LIQUID].values[4:9] = 1e-3
            state[LONGWAVE].values[7:9] = -40.0
        diagnostics, new = component(state, STEP)
        return {**diagnostics, **{"new " + name: value for name, value in new.items()}}

    before = step()
    set_constant("reference_air_pressure", 1.467e5, "Pa")
    after = step()
    for name in before:
        scale = np.abs(before[name].values).max()
        np.testing.assert_allclose(after[name].values, before[name].values, rtol=0,
                                   atol=1e-10 * scale, err_msg=name)


def test_a_surface_without_drag_or_exchange():
    """FriersonDrag gives zero coefficients over a very stable surface."""
    component = climt.YSUBoundaryLayerFortran(diagnostics=[])
    state = _columns()
    state[C_M] = state[C_H] = np.zeros(3)
    with np.errstate(all="raise", under="ignore"):
        diagnostics, new = component.array_call(state, STEP)
    assert all(np.isfinite(values).all() for values in (*new.values(), *diagnostics.values()))
    assert np.abs(diagnostics["surface_downward_eastward_stress"]).max() < 1e-11
    np.testing.assert_array_equal(diagnostics[LATENT], 0.0)


# --------------------------------------------------------- what it refuses

def test_ysu_without_its_extension_names_the_fix(monkeypatch):
    monkeypatch.setattr(ysu_module, "_ysu", None)
    with pytest.raises(FortranUnavailableError, match="climt-fortran"):
        climt.YSUBoundaryLayerFortran()


def test_air_response_is_refused():
    with pytest.raises(ValueError, match=r"YSUBoundaryLayer\."):
        climt.YSUBoundaryLayerFortran(surface_fluxes="external", report_air_response=True)


def test_bad_keywords_are_refused():
    with pytest.raises(ValueError, match="surface_fluxes"):
        climt.YSUBoundaryLayerFortran(surface_fluxes="coupled")
    with pytest.raises(ValueError, match="gustiness"):
        climt.YSUBoundaryLayerFortran(gustiness=0.0)


def test_two_writers_are_refused_by_name():
    with pytest.raises(ValueError, match="YSUBoundaryLayerFortran"):
        climt.YSUBoundaryLayerFortran(diagnostics=[climt.SurfaceSpecificHumidity()])


def test_jax_arrays_are_refused():
    jnp = pytest.importorskip("jax.numpy")
    state = {name: jnp.asarray(values) for name, values in _columns().items()}
    with pytest.raises(TypeError, match=r"use YSUBoundaryLayer\."):
        climt.YSUBoundaryLayerFortran().array_call(state, STEP)


def test_the_jax_column_model_refuses_it():
    jax = pytest.importorskip("jax")
    x64 = jax.config.jax_enable_x64
    jax.config.update("jax_enable_x64", True)
    try:
        component = climt.YSUBoundaryLayerFortran()
        state = climt.get_default_state([component], grid_state=climt.get_grid(nx=1, ny=1, nz=10))
        with pytest.raises(TypeError, match=r"use YSUBoundaryLayer\."):
            climt.build_column_model(
                dict(state), timestep=STEP, steppers=[component], backend="jax").run(
                    1, outputs=["air_temperature"])
    finally:
        jax.config.update("jax_enable_x64", x64)


# ------------------------------------------------------------------- cloud

def test_cloud_top_mixing_is_water_only():
    with planet("titan"):
        climt.YSUBoundaryLayerFortran()
        with pytest.raises(ValueError, match="methane"):
            climt.YSUBoundaryLayerFortran(cloud_top_mixing=True)


def test_cloud_top_mixing_reads_cloud_and_radiation():
    read = {*CLOUD, LONGWAVE, SHORTWAVE}
    off, on = (climt.YSUBoundaryLayerFortran(cloud_top_mixing=switch) for switch in (False, True))
    assert not read & set(off.input_properties)
    assert set(on.input_properties) == set(off.input_properties) | read
    assert on.output_properties == off.output_properties
    off, on = (climt.YSUBoundaryLayerFortran(surface_fluxes="external", cloud_top_mixing=switch)
               for switch in (False, True))
    state = _dry_land(on, sensible=50.0, depth=1000.0, nz=30)
    assert state[LONGWAVE].attrs["units"] == "degK day^-1"

    def sensible_flux(component):
        diagnostics, new = component(state, STEP)
        assert LIQUID not in new      # not a registered tracer: its mixing is discarded
        return diagnostics[SENSIBLE_FLUX].values

    clear = sensible_flux(off)
    state[LIQUID].values[:12] = 1e-3
    cloudy = sensible_flux(on)
    state[LONGWAVE].values[2:12] = -40.0
    cooled = sensible_flux(on)
    assert not np.array_equal(cloudy, clear) and not np.array_equal(cooled, cloudy)
    np.testing.assert_array_equal(sensible_flux(off), clear)


def test_cloud_registered_after_building_is_an_error():
    # It is an input then, but the component would not mix it.
    component = climt.YSUBoundaryLayerFortran(cloud_top_mixing=True)
    state = climt.get_default_state([component], grid_state=climt.get_grid(nx=1, ny=1, nz=10))
    register_tracer(LIQUID, "kg/kg")
    with pytest.raises(RuntimeError, match=LIQUID + ".*before"):
        component(state, STEP)


# ----------------------------------------------------------------- tracers

def _sheared_state(component):
    """Wind shear over a warm sea, with a well-mixed lowest 30% of the air."""
    state = climt.get_default_state([component], grid_state=climt.get_grid(nx=4, ny=3, nz=20))
    sigma = state["air_pressure"].values / state["surface_air_pressure"].values[None]
    state["air_temperature"].values[:] = 290.0 * np.maximum(sigma, 0.7) ** 0.28
    state["eastward_wind"].values[:] = 5.0 + 20.0 * (1.0 - sigma)
    state["surface_temperature"].values[:] = 294.0
    state["specific_humidity"].values[:] = 8e-3 * sigma ** 6
    return state


@pytest.mark.parametrize("cloud_top_mixing", (False, True))
def test_registered_tracers_are_mixed(cloud_top_mixing):
    units = {"dye_mixing_ratio": "kg/kg", LIQUID: "g/kg", "dust_mixing_ratio": "g/kg"}
    for name, unit in units.items():
        register_tracer(name, unit)
    component = climt.YSUBoundaryLayerFortran(cloud_top_mixing=cloud_top_mixing)
    assert set(component.output_properties) == set(units) | {
        "air_temperature", "specific_humidity", "eastward_wind", "northward_wind"}
    state = _sheared_state(component)
    for i, (name, unit) in enumerate(units.items()):
        layer = np.zeros(state["air_pressure"].shape)
        layer[i] = 1e-3 * (1.0 + i)     # each tracer in one layer of its own
        state[name] = DataArray(layer, dims=state["air_pressure"].dims, attrs={"units": unit})
    p_int = state["air_pressure_on_interface_levels"].values
    mass = p_int[:-1] - p_int[1:]
    _, new = component(state, STEP)
    for i, (name, unit) in enumerate(units.items()):
        before, after = state[name].values, new[name].to_units(unit).transpose(*state[name].dims).values
        assert np.all(after[i] < 0.9 * before[i]), name
        np.testing.assert_allclose(np.sum(mass * after, axis=0), np.sum(mass * before, axis=0), rtol=1e-12)


def test_tracers_do_not_change_the_other_outputs():
    # Cloud that is only a tracer included: the scheme reads it with the switch on.
    alone = climt.YSUBoundaryLayerFortran()
    state = _sheared_state(alone)
    diagnostics, new = alone(state, STEP)
    for name in (LIQUID, "dye_mixing_ratio"):
        register_tracer(name, "kg/kg")
        state[name] = state["specific_humidity"].copy()
    diagnostics_with, new_with = climt.YSUBoundaryLayerFortran()(state, STEP)
    assert set(new_with) == set(new) | {LIQUID, "dye_mixing_ratio"}
    for before, after in ((new, new_with), (diagnostics, diagnostics_with)):
        for name in before:
            np.testing.assert_array_equal(after[name].values, before[name].values, err_msg=name)


# ----------------------- in a larger model, where one can replace the other

def _port(**keywords):
    return climt.YSUBoundaryLayer(**keywords)


BOTH = pytest.mark.parametrize("ysu", (climt.YSUBoundaryLayerFortran, _port), ids=("fortran", "port"))


@BOTH
def test_a_uniform_layer_makes_the_first_step_arbitrary(ysu):
    """Where the potential temperature is uniform, its sign of change decides how strong the thermals
    of the first step are. With none it is round-off's, so the result lies anywhere between the two."""
    def warming_of_the_lowest_layer(gradient):
        component = ysu(surface_fluxes="external")
        state = _dry_land(component, sensible=200.0, depth=1000.0, gradient=gradient)
        start, warming = state["air_temperature"].values[0].item(), []
        for _ in range(6):
            _, new = component(state, timedelta(minutes=10))
            state.update(new)
            warming.append(state["air_temperature"].values[0].item() - start)
        return warming

    falling, uniform, rising = (warming_of_the_lowest_layer(gradient) for gradient in (-1e-6, 0.0, 1e-6))
    assert rising[0] - falling[0] > 0.4
    assert falling[0] - 0.01 < uniform[0] < rising[0] + 0.01
    assert max(falling[5], uniform[5], rising[5]) - min(falling[5], uniform[5], rising[5]) < 0.03


@BOTH
def test_a_column_under_coupled_surface(ysu):
    """The air takes the flux the surface applied in the step before."""
    ocean = climt.CodronOcean(mixed_layer_depth=1.0, ekman=False, gent_mcwilliams=False, diffusion=False)
    surface = climt.CoupledSurface([climt.Surface(ocean, "sea", fluxes="bulk")])
    component = ysu(surface_fluxes="external")
    state = climt.get_default_state([component, ocean], grid_state=climt.get_grid(nx=1, ny=1, nz=20))
    state["time"] = datetime(2000, 1, 1)
    interfaces = state["air_pressure_on_interface_levels"]
    for name, value in (("downwelling_longwave", 300.0), ("upwelling_longwave", 400.0),
                        ("downwelling_shortwave", 200.0), ("upwelling_shortwave", 20.0)):
        state[name + "_flux_in_air"] = DataArray(
            np.full(interfaces.shape, value), dims=interfaces.dims, attrs={"units": "W m^-2"})
    state["air_temperature"].values[:] = 285.0
    state["surface_temperature"].values[:] = 290.0
    state["eastward_wind"].values[:] = 6.0
    state.update(surface.prime(state, recompute=True))
    Lv = _constants()[3]
    for _ in range(5):
        applied = state[LATENT].values.copy()
        assert applied.item() > 1.0
        diagnostics, new = component(state, STEP)
        np.testing.assert_allclose(diagnostics[VAPOUR_FLUX].values[0], applied / Lv, rtol=1e-10)
        state.update(new)
        state.update(diagnostics)
        state["time"] += STEP
        state.update(surface(state))


@pytest.fixture
def no_other_gfs_core():
    """All cores share one Fortran memory, and deleting one frees it. A core left to the
    garbage collector would be deleted while the next one runs, which then crashes."""
    gc.collect()
    yield
    gc.collect()


@BOTH
def test_ten_steps_in_the_gfs_core(ysu, no_other_gfs_core):
    gfs = pytest.importorskip("gfs_dynamical_core")
    dycore = gfs.GFSDynamicalCore([sympl.TimeDifferencingWrapper(ysu())])
    state = climt.get_default_state([dycore], grid_state=climt.get_grid(nx=32, ny=16, nz=20))
    sigma = state["air_pressure"].values / state["surface_air_pressure"].values[None]
    cos_lat = np.cos(np.deg2rad(state["latitude"].values))[None]
    state["eastward_wind"].values[:] = 25.0 * cos_lat * (1.2 - sigma)
    state["air_temperature"].values[:] = 280.0
    state["surface_temperature"].values[:] = 270.0 + 20.0 * cos_lat[0]
    state["surface_specific_humidity"].values[:] = 8e-3
    for _ in range(10):
        diagnostics, new = dycore(state, STEP)
        state.update(new)
        state.update(diagnostics)
    for name in ("air_temperature", "specific_humidity", "eastward_wind", "northward_wind",
                 "boundary_layer_height", *(flux for flux, _, _ in FLUXES)):
        assert np.isfinite(state[name].values).all(), name
    assert state["specific_humidity"].values[0].mean() > 1e-4
    assert 200.0 < state["air_temperature"].values.min() < state["air_temperature"].values.max() < 320.0
