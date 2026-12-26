"""``climt.YSUBoundaryLayer``: its budgets, the fluxes it returns, and the
columns where it must be ``StableBoundaryLayer``.

``tests/test_ysu_closure.py`` tests the closure by itself, and
``tests/test_ysu_climt_fv_budget.py`` hands the fluxes to climt-fv's dycore.
"""
import subprocess
import sys
import types
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta

import numpy as np
import pytest
from sympl import AdamsBashforth, TendencyComponent, get_constant, register_tracer, set_constant

import climt
from climt._components.ysu_boundary_layer import closure as closure_module
from climt._components.ysu_boundary_layer import component as component_module
from climt._components.ysu_boundary_layer import mixing
from climt._components.ysu_boundary_layer.interface import (
    EASTWARD_FLUX,
    NORTHWARD_FLUX,
    SENSIBLE_FLUX,
    VAPOUR_FLUX,
)
from tests.jax_cases import PLANETS, planet, planet_column

pytest.importorskip("climt_fv.diffusion")

SENSIBLE = "surface_upward_sensible_heat_flux"
LATENT = "surface_upward_latent_heat_flux"
EAST_STRESS = "surface_downward_eastward_stress"
NORTH_STRESS = "surface_downward_northward_stress"
C_M = "surface_drag_coefficient_for_momentum_in_air"
C_H = "surface_drag_coefficient_for_heat_in_air"
WINDS = (("eastward_wind", EAST_STRESS), ("northward_wind", NORTH_STRESS))
#: Flux between layers, what it carries, and the sign of "upward".
FLUXES = ((SENSIBLE_FLUX, "air_temperature", 1.0), (VAPOUR_FLUX, "specific_humidity", 1.0),
          (EASTWARD_FLUX, "eastward_wind", -1.0), (NORTHWARD_FLUX, "northward_wind", -1.0))
#: Surface temperature (K) and humidity (kg/kg) of the test columns.
SURFACES = {"earth": (290.0, 8e-3), "trappist1e": (265.0, 2e-3), "titan": (93.5, 0.03)}
STEP = timedelta(minutes=15)

pytestmark = pytest.mark.usefixtures("empty_tracer_registry")


class Constants(types.SimpleNamespace):
    @classmethod
    def read(cls):
        condensible = climt._core.condensibles.get_condensible_constants()
        Rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
        return cls(g=get_constant("gravitational_acceleration", "m s^-2"), Rd=Rd,
                   cp=get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1"),
                   Lv=condensible.Lv, eps_v=condensible.Rv / Rd - 1.0)


def _columns(planet_name="earth", wind=5.0, depth=1000.0, nlev=40, top=0.2, sensible=100.0, latent=50.0, jump=0.01):
    """Raw arrays of four columns with a layer ``depth`` metres deep, theta
    falling by 0.02% to its top, under an inversion of ``jump`` times theta.
    (In exactly neutral air round-off decides where a parcel stops.) The surface is warm, warmer, as warm as the air, and
    colder. Call inside ``planet``."""
    c = Constants.read()
    T0, q0 = SURFACES[planet_name]
    ps = np.full(4, 1e5)
    # layers that thicken upwards from about 40 m
    p_int = 1e5 * (1.0 - (1.0 - top) * np.linspace(0.0, 1.0, nlev + 1) ** 1.6)[:, None] * np.ones(4)
    p = 0.5 * (p_int[:-1] + p_int[1:])
    exner = (p / 1e5) ** (c.Rd / c.cp)
    height = (1.0 - exner) * c.cp * T0 / c.g
    lapse = 0.35 * c.g / c.cp               # of theta, above the layer
    inversion = np.where(height > depth, jump * T0 + lapse * (height - depth), -2e-4 * T0 * height / depth)
    above = height > depth
    offset = 0.01 * T0 * np.array([1.0, 2.0, 0.0, -2.0])
    state = {
        "air_temperature": (T0 + inversion) * exner,
        "specific_humidity": q0 * np.where(above, 0.3 * np.exp(-height / 4000.0), 0.8),
        "air_pressure": p, "air_pressure_on_interface_levels": p_int, "surface_air_pressure": ps,
        "surface_temperature": T0 + offset,
        "surface_specific_humidity": q0 * np.array([1.2, 1.5, 1.0, 0.6]),
        "eastward_wind": wind * np.minimum(1.0, 0.6 + 0.4 * height / depth),
        "northward_wind": 0.2 * wind * np.where(above, 1.0, 0.3),
        "surface_roughness_length": np.full(4, 1e-3),
        SENSIBLE: np.full(4, sensible), LATENT: np.full(4, latent),
    }
    return state


def _stable_columns(planet_name="earth"):
    """Raw arrays of three columns over a surface 1, 3 and 9% colder than the air."""
    state = planet_column(planet_name)
    T0 = state["air_temperature"][0]
    x = state["air_pressure"] / state["surface_air_pressure"]
    state["air_temperature"] = T0 * x ** 0.05
    state["surface_temperature"] = T0 * np.array([0.99, 0.97, 0.91])
    state["surface_roughness_length"] = np.full(3, 1e-3)
    state[SENSIBLE], state[LATENT] = np.full(3, -20.0), np.full(3, -5.0)
    return state


def _mass(state):
    p_int = state["air_pressure_on_interface_levels"]
    return (p_int[:-1] - p_int[1:]) / Constants.read().g


def _kinetic_gain(state, new):
    return sum(0.5 * np.sum(_mass(state) * (new[name] ** 2 - state[name] ** 2), axis=0) for name, _ in WINDS)


def _budget_errors(state, diagnostics, new, dt, mode):
    """``(energy W m^-2, vapour kg m^-2 s^-1, momentum N m^-2)``: gain per second
    of c_p T + g z + L q + u^2/2 (z held), q and u, less what the ground gave."""
    c, mass = Constants.read(), _mass(state)

    def gain(name):
        return np.sum(mass * (new[name] - state[name]), axis=0)

    fluxes = {None: {}, "bulk": diagnostics, "external": state}[mode]
    sensible, latent = (fluxes[name] if mode else 0.0 for name in (SENSIBLE, LATENT))
    energy = c.cp * gain("air_temperature") + c.Lv * gain("specific_humidity") + _kinetic_gain(state, new)
    return (energy / dt - sensible - latent,
            gain("specific_humidity") / dt - latent / c.Lv,
            np.array([gain(name) / dt + diagnostics[stress] for name, stress in WINDS]))


def _assert_budgets_close(*args):
    energy, vapour, momentum = _budget_errors(*args)
    assert np.abs(energy).max() < 1e-7
    assert np.abs(vapour).max() < 1e-13
    assert np.abs(momentum).max() < 1e-12


def _assert_finite(*dicts):
    for values in dicts:
        for name, value in values.items():
            assert np.isfinite(value).all(), name


# ----------------------------------------------------------------- budgets

@pytest.mark.parametrize("dt", (90, 900))
@pytest.mark.parametrize("mode", ("bulk", "external", None))
@pytest.mark.parametrize("wind", (5.0, 20.0))
def test_budgets_close(dt, mode, wind):
    component = climt.YSUBoundaryLayer(surface_fluxes=mode)
    for sensible, latent in ((15.0, 100.0), (200.0, 15.0)):
        state = _columns(wind=wind, sensible=sensible, latent=latent)
        diagnostics, new = component.array_call(state, timedelta(seconds=dt))
        assert np.abs(new["air_temperature"] - state["air_temperature"]).max() > 1e-3
        _assert_budgets_close(state, diagnostics, new, dt, mode)
    if mode == "bulk":
        assert diagnostics[SENSIBLE][1] > 15.0 and diagnostics[LATENT][1] > 15.0


def test_without_friction_heat_the_loss_is_the_friction_work():
    losses = []
    for wind in (5.0, 20.0):
        state = _columns(wind=wind)
        results = {heat: climt.YSUBoundaryLayer(friction_heating=heat).array_call(state, STEP)
                   for heat in (False, True)}
        diagnostics, new = results[False]
        energy, _, _ = _budget_errors(state, diagnostics, new, 900.0, "bulk")
        work = _kinetic_gain(state, new) / 900.0
        np.testing.assert_allclose(energy, work, rtol=0, atol=1e-7)
        # The warmer air takes less heat from the ground, or gives it more.
        warming = results[True][1]["air_temperature"] - new["air_temperature"]
        answer = results[True][0][SENSIBLE] - diagnostics[SENSIBLE]
        assert np.all(answer < 0.0)
        np.testing.assert_allclose(Constants.read().cp * np.sum(_mass(state) * warming, axis=0) / 900.0,
                                   -work + answer, rtol=0, atol=1e-7)
        for name in ("specific_humidity", "eastward_wind"):
            np.testing.assert_array_equal(results[True][1][name], new[name])
        losses.append(energy)
    assert np.all(losses[0] < 0.0) and np.all(losses[1] < losses[0])


def _friction_heat(state, diagnostics, new):
    """W m^-2 of the two winds, ``(nlev, ncol)``, by the function of the component."""
    return sum(mixing._friction_heat(state[name], new[name], -diagnostics[flux], np)
               for name, flux in (("eastward_wind", EASTWARD_FLUX), ("northward_wind", NORTHWARD_FLUX)))


def test_friction_heat_is_where_the_kinetic_energy_is_lost():
    # Two layers that exchange momentum share the heat of it; the drag's goes to the lowest.
    state = _columns(wind=10.0)
    diagnostics, new = climt.YSUBoundaryLayer().array_call(state, STEP)
    heat = _friction_heat(state, diagnostics, new)
    expected = np.zeros_like(heat)
    for name, flux_name in (("eastward_wind", EASTWARD_FLUX), ("northward_wind", NORTHWARD_FLUX)):
        mean, down = 0.5 * (state[name] + new[name]), diagnostics[flux_name]
        expected[0] += down[0] * mean[0]
        for i in range(len(mean) - 1):
            work = down[i + 1] * (mean[i + 1] - mean[i])
            expected[i] += 0.5 * work
            expected[i + 1] += 0.5 * work
    np.testing.assert_allclose(heat, expected, rtol=0, atol=1e-13 * np.abs(expected).max())
    np.testing.assert_allclose(heat.sum(axis=0), -_kinetic_gain(state, new) / 900.0, rtol=1e-10)
    assert np.all(heat.sum(axis=0) > 0.1)


@pytest.mark.parametrize("counter_gradient, bound", ((False, 0.2), (True, 0.3)))
def test_friction_heat_is_hardly_ever_negative(counter_gradient, bound):
    """W m^-2 at an interface, in columns whose wind turns with height and
    jumps by up to 5 m/s at the top of the layer. Over four seeds
    the least is -0.04 to -0.09 without the counter-gradient flux and -0.07 to -0.16 with it,
    and the most 36 to 47."""
    rng = np.random.default_rng(1)
    state = _random_columns(rng, 4000)
    height = np.log(state["surface_air_pressure"] / state["air_pressure"]) * 8000.0
    above = state["specific_humidity"] < state["specific_humidity"][0]
    height = height / np.where(above, 0.0, height).max(axis=0)       # as a part of the layer's
    turning = rng.uniform(-1.0, 1.0, 4000) * np.minimum(height, 2.0)
    speed = state["eastward_wind"] * np.minimum(1.0, 0.6 + 0.4 * height) + above * rng.uniform(-5.0, 5.0, 4000)
    state["eastward_wind"], state["northward_wind"] = speed * np.cos(turning), speed * np.sin(turning)
    diagnostics, new = climt.YSUBoundaryLayer(
        surface_fluxes="external", counter_gradient=counter_gradient).array_call(state, STEP)
    heat = sum(diagnostics[flux][1:-1] * np.diff(0.5 * (state[name] + new[name]), axis=0)
               for name, flux in (("eastward_wind", EASTWARD_FLUX), ("northward_wind", NORTHWARD_FLUX)))
    assert heat.max() > 10.0
    assert heat.min() > -bound
    assert np.all(_friction_heat(state, diagnostics, new).sum(axis=0) > 0.0)


@pytest.mark.parametrize("mode", ("bulk", "external", None))
def test_friction_heat_enters_the_mixing(mode):
    """Each layer warms by its own friction heat and by the flux of heat, which carries
    the drag's heat out of the lowest layer within the step."""
    state = _columns(wind=20.0)
    cp, mass = Constants.read().cp, _mass(state)
    diagnostics, new = climt.YSUBoundaryLayer(surface_fluxes=mode).array_call(state, STEP)
    flux = diagnostics[SENSIBLE_FLUX]
    gain = cp * mass * (new["air_temperature"] - state["air_temperature"]) / 900.0
    np.testing.assert_allclose(gain, flux[:-1] - flux[1:] + _friction_heat(state, diagnostics, new),
                               rtol=0, atol=1e-6)
    if mode == "external":
        _, cold = climt.YSUBoundaryLayer(surface_fluxes=mode, friction_heating=False).array_call(state, STEP)
        kept = cp * mass[0] * (new["air_temperature"] - cold["air_temperature"])[0] / 900.0
        assert np.all(kept[:2] < 0.2 * _friction_heat(state, diagnostics, new)[0, :2])


def test_friction_heat_does_not_pile_up_with_the_step():
    """A day at 30 m/s over a warm surface, with a lowest layer of 12 kg m^-2. In a longer
    step the drag leaves more heat there: it must be mixed upwards in the same step."""
    def lowest_temperature(step, **options):
        component = climt.YSUBoundaryLayer(**options)
        state = {name: values[..., :1] for name, values in _columns(wind=30.0, nlev=60).items()}
        assert _mass(state)[0] < 12.0
        keep = np.exp(-step / 21600.0)
        for _ in range(86400 // step):
            state["eastward_wind"] = 30.0 + (state["eastward_wind"] - 30.0) * keep
            state["northward_wind"] = state["northward_wind"] * keep
            state.update(component.array_call(state, timedelta(seconds=step))[1])
        return state["air_temperature"][0, 0]

    def drift(**options):
        return abs(lowest_temperature(3600, **options) - lowest_temperature(300, **options))

    assert drift(friction_heating=False) < 0.05
    assert drift() < 0.05       # 2.5 K when the heat is added after the solve


@pytest.mark.parametrize("planet_name", PLANETS)
@pytest.mark.parametrize("mode", ("bulk", "external", None))
def test_returned_fluxes_reproduce_the_new_state(planet_name, mode):
    with planet(planet_name):
        state = _columns(planet_name)
        diagnostics, new = climt.YSUBoundaryLayer(
            surface_fluxes=mode, friction_heating=False).array_call(state, STEP)
        mass, cp = _mass(state), Constants.read().cp
    for flux_name, name, sign in FLUXES:
        flux = sign * diagnostics[flux_name] / (cp if name == "air_temperature" else 1.0)
        np.testing.assert_array_equal(flux[-1], 0.0)
        rebuilt = state[name] + 900.0 * (flux[:-1] - flux[1:]) / mass
        assert np.abs(new[name] - state[name]).max() > 0.0
        np.testing.assert_allclose(rebuilt, new[name], rtol=0, atol=1e-12 * np.abs(new[name]).max(), err_msg=name)


@pytest.mark.parametrize("planet_name", PLANETS)
def test_fluxes_at_the_ground_are_the_surface_fluxes(planet_name):
    def compare(diagnostics, fluxes):
        for name, expected in ((SENSIBLE_FLUX, fluxes[SENSIBLE]), (VAPOUR_FLUX, fluxes[LATENT] / Lv),
                               (EASTWARD_FLUX, diagnostics[EAST_STRESS]),
                               (NORTHWARD_FLUX, diagnostics[NORTH_STRESS])):
            np.testing.assert_allclose(diagnostics[name][0], expected, rtol=0,
                                       atol=1e-14 * np.abs(expected).max(), err_msg=name)

    with planet(planet_name):
        c = Constants.read()
        Lv, state = c.Lv, _columns(planet_name)
        diagnostics, new = climt.YSUBoundaryLayer(friction_heating=False).array_call(state, STEP)
        compare(diagnostics, diagnostics)
        given, _ = climt.YSUBoundaryLayer(surface_fluxes="external").array_call(state, STEP)
        compare(given, state)
        none, _ = climt.YSUBoundaryLayer(surface_fluxes=None).array_call(state, STEP)
        for name, _, _ in FLUXES:
            np.testing.assert_array_equal(none[name][0], 0.0, err_msg=name)

    # 'bulk' is implicit: the bulk formulas with the new air, and the drag at the start of the step.
    T, q, u, v = (state[name][0] for name in
                  ("air_temperature", "specific_humidity", "eastward_wind", "northward_wind"))
    virtual = c.Rd * (1.0 + c.eps_v * q) * T
    rho = state["air_pressure"][0] / virtual
    height = virtual / c.g * np.log(state["surface_air_pressure"] / state["air_pressure"][0])
    exchange = rho * diagnostics[C_H] * np.sqrt(u ** 2 + v ** 2 + 1.0)
    warmer = state["surface_temperature"] - (new["air_temperature"][0] + c.g * height / c.cp)
    moister = state["surface_specific_humidity"] - new["specific_humidity"][0]
    np.testing.assert_allclose(diagnostics[SENSIBLE], c.cp * exchange * warmer, rtol=0, atol=1e-8)
    np.testing.assert_allclose(diagnostics[LATENT], c.Lv * exchange * moister, rtol=1e-10)


# ------------------------------------------------- against the other schemes

@pytest.mark.parametrize("planet_name", PLANETS)
@pytest.mark.parametrize("mode", ("bulk", "external", None))
def test_stable_column_is_stable_boundary_layer(planet_name, mode):
    with planet(planet_name):
        state = _stable_columns(planet_name)
        louis, louis_new = climt.StableBoundaryLayer(surface_fluxes=mode).array_call(state, STEP)
        ysu, ysu_new = climt.YSUBoundaryLayer(
            surface_fluxes=mode, friction_heating=False).array_call(state, STEP)
    np.testing.assert_allclose(ysu_new["air_temperature"], louis_new["air_temperature"], rtol=1e-12)
    assert np.abs(ysu_new["air_temperature"] - state["air_temperature"]).max() > 1e-4
    for name in ("specific_humidity", "eastward_wind", "northward_wind"):
        np.testing.assert_allclose(ysu_new[name], louis_new[name], rtol=0,
                                   atol=1e-12 * np.abs(louis_new[name]).max(), err_msg=name)
    if mode == "bulk":
        scale = Constants.read().cp * 1e-12 * np.abs(state["surface_temperature"]).max()
        for name in (SENSIBLE, LATENT):
            np.testing.assert_allclose(ysu[name], louis[name], rtol=1e-11, atol=scale, err_msg=name)
    if mode is not None:        # with None StableBoundaryLayer reports a stress that it does not apply
        for _, name in WINDS:
            np.testing.assert_allclose(ysu[name], louis[name], rtol=1e-11, atol=1e-13, err_msg=name)


def test_without_surface_fluxes_unstable_air_is_mixed_as_louis_too():
    """K of heat and of momentum differ only in unstable air."""
    state = _columns(wind=2.0)
    state["air_temperature"][:3] += np.array([1.5, 0.6, 0.2])[:, None]
    _, louis = climt.StableBoundaryLayer(surface_fluxes=None).array_call(state, STEP)
    _, ysu = climt.YSUBoundaryLayer(surface_fluxes=None, friction_heating=False).array_call(state, STEP)
    for name in ysu:
        assert np.abs(ysu[name] - state[name]).max() > 0.0
        np.testing.assert_allclose(ysu[name], louis[name], rtol=0, atol=1e-12 * np.abs(louis[name]).max(), err_msg=name)


def test_a_convective_step_is_close_to_the_fortrans():
    """They mix different heat and have another K above the layer: 0.01 K, 6e-7 kg/kg and
    3e-4 m/s, against changes of 0.6 K, 2e-4 kg/kg and 0.5 m/s."""
    state = {name: value[..., :2] for name, value in _columns(wind=8.0, sensible=150.0).items()}
    _, fortran = climt.YSUBoundaryLayerFortran(surface_fluxes="external").array_call(state, STEP)
    _, port = climt.YSUBoundaryLayer(surface_fluxes="external", friction_heating=False).array_call(state, STEP)
    for name, bound in (("air_temperature", 0.02), ("specific_humidity", 1.2e-6),
                        ("eastward_wind", 6e-4), ("northward_wind", 2e-4)):
        np.testing.assert_allclose(port[name], fortran[name], rtol=0, atol=bound, err_msg=name)


@pytest.mark.parametrize("mode", ("bulk", "external"))
@pytest.mark.parametrize("planet_name", PLANETS)
def test_the_depth_is_the_fortrans(planet_name, mode):
    """Both components hand the scheme the same surface layer and profiles."""
    with planet(planet_name):
        state = _columns(planet_name, wind=3.0)
        fortran, _ = climt.YSUBoundaryLayerFortran(surface_fluxes=mode).array_call(state, STEP)
        port, _ = climt.YSUBoundaryLayer(surface_fluxes=mode).array_call(state, STEP)
    heights = port["boundary_layer_height"][:2]
    assert np.all(heights > 500.0)
    np.testing.assert_allclose(heights, fortran["boundary_layer_height"][:2], rtol=1e-11)


def test_what_the_closure_is_given(monkeypatch):
    """Heat is dry static energy over c_p and theta is potential temperature;
    the mass, density and step are those of the mixing."""
    given = {}

    def spy(heat, theta, theta_v, q, u, v, z, z_interface, surface, K_heat, K_momentum, mass, rho, dt, *args, **kwargs):
        given.update(heat=heat, theta=theta, theta_v=theta_v, z=z, surface=surface, mass=mass, rho=rho, dt=dt)
        return closure_module.ysu_closure(
            heat, theta, theta_v, q, u, v, z, z_interface, surface, K_heat, K_momentum, mass, rho, dt, *args, **kwargs)

    monkeypatch.setattr(component_module, "ysu_closure", spy)
    state = _columns(sensible=150.0, latent=80.0)
    state["surface_air_pressure"] = state["surface_air_pressure"] + 100.0    # not the reference pressure
    diagnostics, _ = climt.YSUBoundaryLayer(surface_fluxes="external", gustiness=2.0).array_call(state, STEP)
    c = Constants.read()
    T, p, q = (state[name] for name in ("air_temperature", "air_pressure", "specific_humidity"))
    ps = state["surface_air_pressure"]
    theta = T * (ps / p) ** (c.Rd / c.cp)
    np.testing.assert_allclose(given["heat"], T + c.g * given["z"] / c.cp, rtol=1e-14)
    np.testing.assert_allclose(given["theta"], theta, rtol=1e-13)
    np.testing.assert_allclose(given["theta_v"], theta * (1.0 + c.eps_v * q), rtol=1e-13)
    np.testing.assert_allclose(given["mass"], _mass(state), rtol=1e-15)
    T_mean, q_mean = 0.5 * (T[1:] + T[:-1]), 0.5 * (q[1:] + q[:-1])
    np.testing.assert_allclose(given["rho"], state["air_pressure_on_interface_levels"][1:-1]
                               / (c.Rd * T_mean * (1.0 + c.eps_v * q_mean)), rtol=1e-13)
    assert given["dt"] == 900.0
    surface, karman = given["surface"], get_constant("von_karman_constant", "dimensionless")
    speed = np.sqrt(state["eastward_wind"][0] ** 2 + state["northward_wind"][0] ** 2 + 4.0)
    np.testing.assert_allclose(surface.wind, speed, rtol=1e-14)
    np.testing.assert_allclose(surface.ustar, np.sqrt(diagnostics[C_M]) * speed, rtol=1e-13)
    np.testing.assert_allclose(surface.psim, karman / np.sqrt(diagnostics[C_M]), rtol=1e-13)
    np.testing.assert_allclose(surface.psih, karman * np.sqrt(diagnostics[C_M]) / diagnostics[C_H], rtol=1e-13)
    np.testing.assert_allclose(surface.heat_flux * surface.rho * c.cp, 150.0, rtol=1e-13)
    np.testing.assert_allclose(surface.moisture_flux * surface.rho * c.Lv, 80.0, rtol=1e-13)


def test_the_nonlocal_terms_can_be_switched_off():
    state = _columns(wind=8.0)

    def heated(**switches):
        diagnostics, _ = climt.YSUBoundaryLayer(friction_heating=False, **switches).array_call(state, STEP)
        return diagnostics[SENSIBLE_FLUX][:, 1], diagnostics["boundary_layer_height"]

    both, height = heated()
    z_top = np.argmin(both)
    assert both[z_top] < -1.0                 # entrainment brings heat down at the top
    no_entrainment, _ = heated(entrainment=False)
    assert no_entrainment.min() > both.min() + 1.0
    local, same_height = heated(counter_gradient=False)
    assert np.abs(local - both).max() > 1.0
    np.testing.assert_array_equal(same_height, height)


def test_a_tracer_is_mixed_as_vapour_without_entrainment():
    """tests/test_boundary_layer_tracers.py has the columns without convection."""
    register_tracer("dye_mixing_ratio", "kg/kg")
    state = _columns(latent=0.0)
    state["dye_mixing_ratio"] = state["specific_humidity"].copy()
    _, new = climt.YSUBoundaryLayer(surface_fluxes="external", entrainment=False).array_call(state, STEP)
    assert np.abs(new["specific_humidity"] - state["specific_humidity"]).max() > 1e-6
    np.testing.assert_array_equal(new["dye_mixing_ratio"], new["specific_humidity"])
    _, entrained = climt.YSUBoundaryLayer(surface_fluxes="external").array_call(state, STEP)
    assert np.abs(entrained["dye_mixing_ratio"] - entrained["specific_humidity"]).max() > 1e-6


# --------------------------------------------------------- awkward columns

@pytest.mark.parametrize("sensible, column", ((50.0, 3), (-20.0, 1)))
def test_flux_and_surface_that_disagree(sensible, column, monkeypatch):
    """Heat from a surface that is colder than the air, and into one that is
    warmer: the last surface's flux, over a surface that has changed since."""
    seen = []

    def spy(*args, **kwargs):
        seen.append(closure_module.ysu_closure(*args, **kwargs))
        return seen[-1]

    monkeypatch.setattr(component_module, "ysu_closure", spy)
    state = _columns(sensible=sensible, latent=0.0)
    difference = state["surface_temperature"][column] - state["air_temperature"][0, column]
    assert difference * sensible < 0.0
    diagnostics, new = climt.YSUBoundaryLayer(surface_fluxes="external").array_call(state, STEP)
    _assert_finite(diagnostics, new)
    _assert_budgets_close(state, diagnostics, new, 900.0, "external")
    nonlocal_part = seen[0]
    assert not nonlocal_part.convective[column]
    for name in ("heat", "vapour", "momentum_u", "momentum_v"):
        np.testing.assert_array_equal(getattr(nonlocal_part, name)[:, column], 0.0, err_msg=name)


def test_dew_on_a_heated_surface():
    state = _columns(sensible=100.0, latent=-30.0)
    diagnostics, new = climt.YSUBoundaryLayer(surface_fluxes="external").array_call(state, STEP)
    _assert_finite(diagnostics, new)
    _assert_budgets_close(state, diagnostics, new, 900.0, "external")
    assert np.all(diagnostics["boundary_layer_height"][:2] > 500.0)
    assert np.all(diagnostics[VAPOUR_FLUX][0] < 0.0)
    assert np.all(new["specific_humidity"] >= 0.0)


def test_a_column_of_one_layer_is_refused():
    with pytest.raises(ValueError, match="at least two layers"):
        climt.YSUBoundaryLayer().array_call(_columns(nlev=1), STEP)


@pytest.mark.parametrize("nlev, depth", ((40, 1000.0), (12, 100.0), (2, 1000.0)))
def test_layer_top_inside_the_lowest_layer_and_zero_top_pressure(nlev, depth):
    # With 12 layers up to p = 0 the lowest is about 190 m thick.
    state = _columns(nlev=nlev, depth=depth, top=0.0)
    np.testing.assert_array_equal(state["air_pressure_on_interface_levels"][-1], 0.0)
    for mode in ("bulk", "external", None):
        with np.errstate(all="raise", under="ignore"):
            diagnostics, new = climt.YSUBoundaryLayer(surface_fluxes=mode).array_call(state, STEP)
        _assert_finite(diagnostics, new)
        _assert_budgets_close(state, diagnostics, new, 900.0, mode)


def test_a_surface_without_drag_or_exchange():
    """FriersonDrag gives zero coefficients over a very stable surface."""
    state = _columns()
    state[C_M] = state[C_H] = np.zeros(4)
    with np.errstate(all="raise", under="ignore"):
        diagnostics, new = climt.YSUBoundaryLayer(diagnostics=[]).array_call(state, STEP)
    _assert_finite(diagnostics, new)
    _assert_budgets_close(state, diagnostics, new, 900.0, "bulk")
    for name in (EAST_STRESS, NORTH_STRESS, SENSIBLE, LATENT):
        np.testing.assert_array_equal(diagnostics[name], 0.0)


@pytest.mark.parametrize("c_m", (5e-5, 5e-6))
def test_the_floor_on_the_friction_velocity_leaves_the_drag_alone(c_m, monkeypatch):
    def spy(*args, **kwargs):
        surface, = (value for value in args if isinstance(value, closure_module.SurfaceLayer))
        np.testing.assert_allclose(surface.ustar, 0.01, rtol=1e-12)
        return closure_module.ysu_closure(*args, **kwargs)

    monkeypatch.setattr(component_module, "ysu_closure", spy)
    state = _columns(wind=0.5)
    state[C_M], state[C_H] = np.full(4, c_m), np.full(4, 1e-3)
    diagnostics, new = climt.YSUBoundaryLayer(diagnostics=[]).array_call(state, STEP)
    c = Constants.read()
    T, q, u, v = (state[name][0] for name in
                  ("air_temperature", "specific_humidity", "eastward_wind", "northward_wind"))
    speed = np.sqrt(u ** 2 + v ** 2 + 1.0)
    assert np.all(c_m * speed ** 2 < 0.01 ** 2)
    rho = state["air_pressure"][0] / (c.Rd * T * (1.0 + c.eps_v * q))
    np.testing.assert_allclose(diagnostics[EAST_STRESS], rho * c_m * speed * new["eastward_wind"][0], rtol=1e-13)


@pytest.mark.parametrize("planet_name", ("titan", "hydrogen"))
def test_other_condensibles_run_and_close(planet_name):
    """Methane in nitrogen, and water in hydrogen, where vapour is heavy."""
    column = "titan" if planet_name == "titan" else "earth"
    with planet(column):
        if planet_name == "hydrogen":
            set_constant("gas_constant_of_dry_air", 4124.0, "J kg^-1 K^-1")
            set_constant("heat_capacity_of_dry_air_at_constant_pressure", 14300.0, "J kg^-1 K^-1")
            assert Constants.read().eps_v < -0.8
        component = climt.YSUBoundaryLayer(surface_fluxes="external")
        local = climt.YSUBoundaryLayer(surface_fluxes="external", counter_gradient=False, entrainment=False)
        heights = []
        for latent in (0.0, 2.0, 60.0):
            state = _columns(column, wind=3.0, depth=200.0, sensible=15.0, latent=latent, jump=0.0)
            diagnostics, new = component.array_call(state, STEP)
            _assert_finite(diagnostics, new)
            _assert_budgets_close(state, diagnostics, new, 900.0, "external")
            heights.append(diagnostics["boundary_layer_height"][0])
        _, new_local = local.array_call(state, STEP)
    if planet_name == "titan":
        assert heights[0] < heights[1] < heights[2]
    else:       # evaporation makes the air at the ground heavier, and in the end stops convection
        assert heights[1] < heights[0]
        np.testing.assert_array_equal(new["air_temperature"][:, 0], new_local["air_temperature"][:, 0])


def test_evaporation_deepens_the_layer():
    heights = [climt.YSUBoundaryLayer(surface_fluxes="external").array_call(
        _columns(wind=3.0, depth=200.0, sensible=15.0, latent=latent, jump=0.0), STEP)[0]["boundary_layer_height"][:2]
        for latent in (0.0, 100.0)]
    assert np.all(heights[1] > heights[0] + 1.0)


def _random_columns(rng, count):
    """Heated moist layers 300 m to 2.5 km deep under drier air, on 50 levels."""
    c = Constants.read()

    def spread(low, high):
        return rng.uniform(low, high, count)

    p_int = 1e5 * np.linspace(1.0, 0.02, 51)[:, None] ** 1.4 * np.ones(count)
    p = 0.5 * (p_int[1:] + p_int[:-1])
    exner, theta, depth, wind = (p / 1e5) ** (c.Rd / c.cp), spread(270, 310), spread(300, 2500), spread(1, 25)
    height = (1.0 - exner) * c.cp * theta / c.g
    above = height > depth
    humidity = spread(5e-4, 2e-2)
    return {
        "air_temperature": exner * (theta + above * (spread(0.2, 8) + spread(1e-3, 6e-3) * (height - depth))),
        "specific_humidity": humidity * np.where(above, spread(0.0, 0.3), 1.0),
        "air_pressure": p, "air_pressure_on_interface_levels": p_int, "surface_air_pressure": p_int[0],
        "surface_temperature": theta + 5.0, "surface_specific_humidity": humidity,
        "eastward_wind": wind * np.ones_like(p), "northward_wind": np.zeros_like(p),
        "surface_roughness_length": np.full(count, 1e-3),
        SENSIBLE: 10.0 ** spread(0, 2.8), LATENT: 10.0 ** spread(0, 2.6)}


def test_entrainment_leaves_no_negative_humidity(monkeypatch):
    # In a few of these columns entrainment would take more than there is in an hour's step,
    # were it not for the limit of the closure.
    state = _random_columns(np.random.default_rng(0), 5000)

    def driest():
        component = climt.YSUBoundaryLayer(surface_fluxes="external")
        return component.array_call(state, timedelta(hours=1))[1]["specific_humidity"].min()

    assert driest() >= -1e-15
    monkeypatch.setattr(closure_module, "_limited_by_vapour", lambda rate, *args: rate)
    assert driest() < -1e-4


# ------------------------------------------------------------ construction

@pytest.mark.parametrize("mode", ("bulk", "external", None))
@pytest.mark.parametrize("diagnostics", (None, []))
def test_inputs_are_kept_and_outputs_own_their_memory(mode, diagnostics):
    register_tracer("dye_mixing_ratio", "kg/kg")
    state = _columns()
    state["dye_mixing_ratio"] = state["specific_humidity"].copy()
    state[C_M], state[C_H] = np.full(4, 1e-3), np.full(4, 1e-3)
    before = {name: values.copy() for name, values in state.items()}
    outputs = {}
    for part in climt.YSUBoundaryLayer(surface_fluxes=mode, diagnostics=diagnostics).array_call(state, STEP):
        outputs.update(part)
    for name in state:
        np.testing.assert_array_equal(state[name], before[name], err_msg=name)
    for name, values in outputs.items():
        for others in (state, outputs):
            for other, array in others.items():
                assert array is values and others is outputs or not np.shares_memory(values, array), (name, other)


def test_same_state_and_diagnostics_as_the_fortran_component():
    for mode in ("bulk", "external", None):
        port, fortran = (cls(surface_fluxes=mode) for cls in (climt.YSUBoundaryLayer, climt.YSUBoundaryLayerFortran))
        for kind in ("input_properties", "output_properties", "diagnostic_properties"):
            assert getattr(port, kind) == getattr(fortran, kind)


@pytest.mark.parametrize("keywords, error, message", (
    ({"surface_fluxes": "coupled"}, ValueError, "surface_fluxes"),
    ({"gustiness": 0.0}, ValueError, "gustiness"),
    ({"diagnostics": [climt.SurfaceSpecificHumidity()]}, ValueError, "YSUBoundaryLayer"),
    ({"cloud_buoyancy": True}, NotImplementedError, "cloud_buoyancy"),
    ({"surface_fluxes": "external", "report_air_response": True}, NotImplementedError, "report_air_response")))
def test_bad_keywords_are_refused(keywords, error, message):
    with pytest.raises(error, match=message):
        climt.YSUBoundaryLayer(**keywords)


def test_jax_arrays_are_refused():
    jnp = pytest.importorskip("jax.numpy")
    state = {name: jnp.asarray(values) for name, values in _columns().items()}
    with pytest.raises(NotImplementedError, match="JAX"):
        climt.YSUBoundaryLayer().array_call(state, STEP)


@pytest.mark.parametrize("installed", (None, types.ModuleType("climt_fv")), ids=("missing", "too old"))
def test_missing_climt_fv_gives_the_install_command(monkeypatch, installed):
    monkeypatch.setitem(sys.modules, "climt_fv", installed)
    with pytest.raises(ImportError, match=r"0\.3\.0.*git\+https://github.com/CliMT/climt-fv"):
        climt.YSUBoundaryLayer()


def test_import_climt_does_not_import_climt_fv():
    code = "import sys, climt; assert 'climt_fv' not in sys.modules and 'jax' not in sys.modules"
    subprocess.run([sys.executable, "-c", code], check=True)


# -------------------------------------------------------------- night side

class _FromTheDaySide(TendencyComponent):
    """What the circulation brings to the night side: heat aloft (T relaxed to
    250 K above 700 hPa in 5 days) and wind (relaxed to 2 m/s in a day)."""

    input_properties = {
        "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
        "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
        "eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
    }
    tendency_properties = {
        "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK s^-1"},
        "eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-2"},
    }
    diagnostic_properties = {}

    def array_call(self, state):
        heating = (250.0 - state["air_temperature"]) / (5 * 86400.0)
        return {"air_temperature": np.where(state["air_pressure"] < 7e4, heating, 0.0),
                "eastward_wind": (2.0 - state["eastward_wind"]) / 86400.0}, {}


_NIGHT_SCHEMES = {
    "Louis": (climt.StableBoundaryLayer, {}),
    "YSU": (climt.YSUBoundaryLayer, {"friction_heating": False}),
    "YSU with friction heat": (climt.YSUBoundaryLayer, {}),
}


def _night(scheme):
    """``(surface temperature, lowest air temperature)`` of a dark, dry land column
    after 50 days, K. The land owns the flux, and the air takes what it applied."""
    boundary_layer, options = _NIGHT_SCHEMES[scheme]
    boundary_layer = boundary_layer(surface_fluxes="external", **options)
    land, radiation, circulation = climt.SecondBEST(), climt.GrayLongwaveRadiation(), _FromTheDaySide()
    surface = climt.CoupledSurface([climt.Surface(land, "land", fluxes="model")])
    state = climt.get_default_state(
        [boundary_layer, radiation, circulation, land],
        grid_state=climt.get_grid(nx=1, ny=1, nz=30, n_soil_interface_levels=4))
    for name, value in (("area_type", "land"), ("soil_liquid_water_content", 0.0), ("soil_ice_content", 0.0),
                        ("soil_temperature", 250.0), ("surface_temperature", 250.0), ("air_temperature", 250.0),
                        ("specific_humidity", 0.0), ("eastward_wind", 2.0),
                        ("downwelling_shortwave_flux_in_air", 0.0), ("upwelling_shortwave_flux_in_air", 0.0)):
        state[name].values[...] = value
    state["time"] = datetime(2000, 1, 1)
    state.update(surface.prime(state, recompute=True))
    tendencies = AdamsBashforth([radiation, circulation])
    for _ in range(50 * 96):
        for stepper in (tendencies, boundary_layer):
            diagnostics, new = stepper(state, STEP)
            state.update(new)
            state.update(diagnostics)
        state["time"] += STEP
        state.update(surface(state))
    return state["surface_temperature"].values.item(), state["air_temperature"].values[0].item()


@pytest.mark.slow
def test_night_side_does_not_decouple():
    """The surface and the air next to it are as cold as under ``StableBoundaryLayer``.

    A scheme that decouples shows first in the air: with YSU's own stable mixing
    (``YSUBoundaryLayerFortran``) the lowest layer ends 1.7 K colder than Louis's,
    and with Louis's 1979 tail 3.7 K, but the ground only 0.04 and 0.07 K.
    """
    with ProcessPoolExecutor(max_workers=3) as pool:
        (Ts_louis, T1_louis), *runs = pool.map(_night, _NIGHT_SCHEMES)
    assert T1_louis - Ts_louis > 3.0
    for Ts, T1 in runs:
        assert abs(Ts - Ts_louis) < 0.1
        assert abs(T1 - T1_louis) < 0.1
        assert abs((T1 - Ts) - (T1_louis - Ts_louis)) < 0.1
