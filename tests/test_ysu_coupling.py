"""``climt.YSUBoundaryLayer`` under an implicit surface: the air's response it
reports, and real surfaces in one column on a 1 x 1 grid.

The columns and their budgets are those of ``tests/test_implicit_coupling_column.py``,
which runs them with ``StableBoundaryLayer``.
"""
import pickle

import numpy as np
import pytest
import sympl
from sympl import get_constant

pytest.importorskip("climt_fv.diffusion")

import climt  # noqa: E402
import tests.test_implicit_coupling_column as column_module  # noqa: E402
from climt._components.ysu_boundary_layer import component as component_module  # noqa: E402
from climt._components.ysu_boundary_layer.interface import SENSIBLE_FLUX, VAPOUR_FLUX  # noqa: E402
from climt._core.condensibles import get_condensible_constants  # noqa: E402
from tests.jax_cases import PLANETS, planet  # noqa: E402
from tests.test_implicit_coupling_column import (  # noqa: E402
    DQ1,
    DT1,
    HALF_HOUR,
    LATENT,
    RESPONSE,
    SENSIBLE,
    _assert_same_fixed_point,
    _assert_states_identical,
    _constants,
    _ice_column,
    _land_column,
    _step,
    _value,
    _value_at,
)
from tests.test_ysu_boundary_layer import STEP, _columns, _stable_columns  # noqa: E402

pytestmark = pytest.mark.usefixtures("empty_tracer_registry")

RESPONSES = {RESPONSE, DT1, DQ1}


@pytest.fixture(autouse=True)
def dataarray_backend():
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    yield
    sympl.set_backend(previous)


def _boundary_layer(**keywords):
    return climt.YSUBoundaryLayer(surface_fluxes="external", report_air_response=True, **keywords)


@pytest.fixture
def convective(monkeypatch):
    """Whether the column convects, one entry per call of a component."""
    calls, original = [], component_module.ysu_closure

    def spy(*args, **kwargs):
        closure = original(*args, **kwargs)
        calls.append(bool(closure.convective[0]))
        return closure

    monkeypatch.setattr(component_module, "ysu_closure", spy)
    return calls


# ------------------------------------------------------ the response itself

@pytest.mark.parametrize("planet_name", PLANETS)
def test_the_response_of_a_stable_column_is_stable_boundary_layers(planet_name):
    with planet(planet_name):
        state = _stable_columns(planet_name)
        expected, _ = climt.StableBoundaryLayer(
            surface_fluxes="external", report_air_response=True).array_call(state, STEP)
        found, _ = _boundary_layer().array_call(state, STEP)
    for name in RESPONSES:
        assert np.all(np.abs(expected[name]) > 0.0)
        np.testing.assert_allclose(found[name], expected[name], rtol=1e-12, err_msg=name)


@pytest.mark.parametrize("friction_heating", (True, False))
def test_the_response_is_what_the_flux_adds_at_the_same_diffusivity(friction_heating, monkeypatch):
    """The two increments are those of the flux applied, and R is exact for any other flux
    as long as the closure is held. In a convective layer the vapour's K is smaller than
    that of heat: more of it stays in the lowest layer, here 25%, than the increment says."""
    cp = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    Lv = get_condensible_constants().Lv
    state = _columns(wind=15.0, sensible=150.0, latent=80.0)
    component = _boundary_layer(friction_heating=friction_heating)
    closures, original = [], component_module.ysu_closure

    def held(*args, **kwargs):
        closures.append(closures[0] if closures else original(*args, **kwargs))
        return closures[-1]

    monkeypatch.setattr(component_module, "ysu_closure", held)
    diagnostics, new = component.array_call(state, STEP)
    assert closures[0].convective.tolist() == [True, True, True, False]
    R = diagnostics[RESPONSE]
    np.testing.assert_allclose(diagnostics[DT1], R * 150.0 / cp, rtol=1e-14)
    np.testing.assert_allclose(diagnostics[DQ1], R * 80.0 / Lv, rtol=1e-14)
    _, without = component.array_call({**state, SENSIBLE: np.zeros(4), LATENT: np.zeros(4)}, STEP)
    np.testing.assert_allclose((new["air_temperature"] - without["air_temperature"])[0], diagnostics[DT1], rtol=1e-10)
    moistening = (new["specific_humidity"] - without["specific_humidity"])[0]
    np.testing.assert_allclose(moistening[3:], diagnostics[DQ1][3:], rtol=1e-10)
    assert np.all(moistening[:3] > diagnostics[DQ1][:3])
    np.testing.assert_allclose(moistening[:3], diagnostics[DQ1][:3], rtol=0.3)


def test_reporting_the_response_changes_nothing_else():
    reporting, silent = _boundary_layer(), climt.YSUBoundaryLayer(surface_fluxes="external")
    assert set(reporting.diagnostic_properties) - set(silent.diagnostic_properties) == RESPONSES
    assert reporting.input_properties == silent.input_properties
    state = _columns()
    for found, expected in zip(reporting.array_call(state, STEP), silent.array_call(state, STEP)):
        assert set(found) - set(expected) in (set(), RESPONSES)
        for name in expected:
            np.testing.assert_array_equal(found[name], expected[name], err_msg=name)


@pytest.mark.parametrize("mode", ("bulk", None))
def test_the_response_needs_external_fluxes(mode):
    with pytest.raises(ValueError, match="external"):
        climt.YSUBoundaryLayer(surface_fluxes=mode, report_air_response=True)


# ----------------------------------------------------- under real surfaces

def _heated_ice_column(boundary_layer):
    """Ice warmer than the air, so that its flux drives a convective layer."""
    return _ice_column(boundary_layer, air_temperature=245.0)


SURFACES = {"sea ice": _heated_ice_column, "land": _land_column}


def _air(state):
    """Copies of the column's temperature, humidity and winds."""
    return [state[name].values.reshape(-1).copy()
            for name in ("air_temperature", "specific_humidity", "eastward_wind", "northward_wind")]


def _gains(state, before):
    """What the air gained since ``before``: enthalpy plus kinetic energy (J m^-2) and water
    (kg m^-2). Summed from the changes of the layers: the difference of two column totals near
    3e9 J m^-2 would have a round-off close to the bound of the test."""
    g, cp, Lv = _constants()
    pressure = state["air_pressure_on_interface_levels"].values.reshape(-1)
    mass = (pressure[:-1] - pressure[1:]) / g
    after = _air(state)
    dT, dq, du, dv = (new - old for new, old in zip(after, before))
    kinetic = 0.5 * (du * (after[2] + before[2]) + dv * (after[3] + before[3]))
    return float(np.sum(mass * (cp * dT + Lv * dq + kinetic))), float(np.sum(mass * dq))


@pytest.mark.parametrize("surface", SURFACES)
def test_air_takes_the_flux_the_surface_applied(surface, convective):
    """48 steps of 30 min. In each, the air's enthalpy and kinetic energy change by the net
    radiation it absorbs and the flux that the surface reported in the step before, and the
    boundary layer returns that flux as the one through the ground."""
    boundary_layer = _boundary_layer()
    state, radiation, coupled = SURFACES[surface](boundary_layer)
    Lv, seconds = get_condensible_constants().Lv, HALF_HOUR.total_seconds()
    energy, water, change = [], [], []
    for _ in range(48):
        before = _air(state)
        sensible, latent = _value(state, SENSIBLE), _value(state, LATENT)
        top, bottom = _step(state, radiation, boundary_layer, coupled)
        assert abs(_value_at(state, SENSIBLE_FLUX, 0) - sensible) < 1e-9
        assert abs(Lv * _value_at(state, VAPOUR_FLUX, 0) - latent) < 1e-9
        assert _value(state, RESPONSE) > 0.0
        energy_gain, water_gain = _gains(state, before)
        energy.append(energy_gain / seconds - (top - bottom) - sensible - latent)
        water.append(Lv * water_gain / seconds - latent)
        change.append(_value(state, SENSIBLE) + _value(state, LATENT) - sensible - latent)
    assert sum(convective) > 5                      # the nonlocal terms act
    assert np.max(np.abs(energy)) < 1e-9
    assert np.max(np.abs(water)) < 1e-9
    assert np.max(np.abs(change)) > 0.1             # the flux of another step would not close


@pytest.mark.parametrize("surface", SURFACES)
def test_interface_residual_is_round_off(surface):
    boundary_layer = _boundary_layer()
    state, radiation, coupled = SURFACES[surface](boundary_layer)
    for _ in range(12):
        _step(state, radiation, boundary_layer, coupled)
        assert abs(coupled.interface_residual) < 1e-9


@pytest.mark.parametrize("surface", ("sea ice", "land"))
def test_fixed_point_does_not_depend_on_the_air_response(surface, monkeypatch, convective):
    """R changes the way to the steady state, not the steady state: there the increments
    the component reports are those of the flux that the surface applies. That holds
    whatever R is, so it does not matter that R leaves out the nonlocal terms. They act in
    the steady state over land; over the ice, colder than its air, they do not."""
    monkeypatch.setattr(column_module, "_boundary_layer", _boundary_layer)
    if surface == "land":
        # past the cache of the StableBoundaryLayer runs
        runs = [column_module._relaxed_land_run.__wrapped__(response, 400, column_module.DEFAULT_ORDER, 1)[0]
                for response in (True, False)]
    else:
        runs = [column_module._relaxed_ice_column(response) for response in (True, False)]
    assert convective[-1] == (surface == "land")
    assert abs(runs[1][-1, 1]) > 5.0
    _assert_same_fixed_point(*runs)


def test_restart_under_an_implicit_surface_is_bit_for_bit():
    """What the surface and the air tell each other is in the state."""
    def run(steps, state=None):
        boundary_layer = _boundary_layer()
        fresh, radiation, coupled = _land_column(boundary_layer)
        if state is None:
            state = fresh
        else:
            state.update(coupled.prime(state))
        for _ in range(steps):
            _step(state, radiation, boundary_layer, coupled)
        return state

    unbroken, first = run(12), run(6)
    assert abs(_value(first, SENSIBLE)) > 1e-6
    _assert_states_identical(run(6, pickle.loads(pickle.dumps(first))), unbroken)
