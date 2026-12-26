"""The boundary layers mix every tracer registered with ``sympl.register_tracer``."""
from datetime import timedelta

import numpy as np
import pytest
import sympl
from sympl import DataArray, get_constant, register_tracer

import climt

DT = timedelta(minutes=20)


def ysu_boundary_layer(**keywords):
    pytest.importorskip("climt_fv.diffusion")
    return climt.YSUBoundaryLayer(**keywords)


BOUNDARY_LAYERS = (climt.StableBoundaryLayer, climt.SimpleBoundaryLayer, ysu_boundary_layer)
CLOUD = ("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio")
#: One tracer climt knows and two it does not, one of them in other units.
UNITS = {CLOUD[0]: "kg/kg", "dye_mixing_ratio": "kg/kg", "dust_mixing_ratio": "g/kg"}

pytestmark = pytest.mark.usefixtures("empty_tracer_registry")


def _register(names):
    for name in names:
        register_tracer(name, UNITS.get(name, "kg/kg"))


def _state(component, nx=4, ny=3, nz=20):
    """Wind shear over a warm sea, columns that differ, humidity and tracers largest near the ground."""
    state = climt.get_default_state([component], grid_state=climt.get_grid(nx=nx, ny=ny, nz=nz))
    sigma = state["air_pressure"].values / state["surface_air_pressure"].values[None]
    columns = 1.0 + 0.1 * np.arange(ny * nx).reshape(ny, nx)
    state["air_temperature"].values[:] = 290.0 * sigma ** 0.19
    state["eastward_wind"].values[:] = (5.0 + 20.0 * (1.0 - sigma)) * columns
    state["surface_temperature"].values[:] = 292.0
    state["specific_humidity"].values[:] = 8e-3 * sigma ** 6 * columns
    return state


def _set_tracer(state, name, values):
    state[name] = DataArray(values, dims=state["air_pressure"].dims, attrs={"units": UNITS.get(name, "kg/kg")})


def _column_mass(values, state):
    p = state["air_pressure_on_interface_levels"].values
    return np.sum(values * (p[:-1] - p[1:]), axis=0) / get_constant("gravitational_acceleration", "m s^-2")


@pytest.mark.parametrize("boundary_layer", BOUNDARY_LAYERS)
@pytest.mark.parametrize("count", (1, 3))
def test_every_registered_tracer_is_mixed_and_conserved(boundary_layer, count):
    names = tuple(UNITS)[:count]
    _register(names)
    component = boundary_layer(surface_fluxes="bulk")
    state = _state(component)
    for i, name in enumerate(names):
        layer = np.zeros(state["air_pressure"].shape)
        layer[i] = 1.0 + i     # each tracer in one layer of its own
        _set_tracer(state, name, layer)
    _, new = component(state, DT)
    for i, name in enumerate(names):
        assert new[name].attrs["units"] == UNITS[name]
        out = new[name].transpose(*state[name].dims).values
        assert np.all(out[i] < 0.999 * state[name].values[i]), name
        np.testing.assert_allclose(_column_mass(out, state), _column_mass(state[name].values, state), rtol=1e-12)


@pytest.mark.parametrize("boundary_layer", BOUNDARY_LAYERS)
def test_a_tracer_is_mixed_as_the_humidity_is(boundary_layer):
    # With no surface flux, a tracer with the humidity's profile must stay equal to it,
    # in every column of a grid.
    _register(UNITS)
    component = boundary_layer(surface_fluxes=None)
    state = _state(component)
    _set_tracer(state, "dye_mixing_ratio", state["specific_humidity"].values.copy())
    _, new = component(state, DT)
    assert np.abs(new["specific_humidity"].values - state["specific_humidity"].values).max() > 1e-5
    np.testing.assert_array_equal(new["dye_mixing_ratio"].values, new["specific_humidity"].values)


@pytest.mark.parametrize("boundary_layer", BOUNDARY_LAYERS)
def test_tracers_do_not_change_the_other_outputs(boundary_layer):
    without = boundary_layer()
    state = _state(without)
    diagnostics, new = without(state, DT)
    assert set(new) == {"air_temperature", "specific_humidity", "northward_wind", "eastward_wind"}
    _register(UNITS)
    component = boundary_layer()
    for name in UNITS:
        _set_tracer(state, name, state["specific_humidity"].values.copy())
    diagnostics_with, new_with = component(state, DT)
    assert set(new_with) == set(new) | set(UNITS)
    for before, after in ((new, new_with), (diagnostics, diagnostics_with)):
        for name in before:
            np.testing.assert_array_equal(after[name].values, before[name].values, err_msg=name)


@pytest.mark.parametrize("boundary_layer", BOUNDARY_LAYERS)
def test_the_time_differencing_wrapper_passes_the_tracer_tendency_on(boundary_layer):
    # GFSDynamicalCore runs the boundary layer in this wrapper, which drops every
    # output that is not in output_properties.
    _register(CLOUD)
    component = boundary_layer(surface_fluxes=None)
    state = _state(component)
    for name in CLOUD:
        _set_tracer(state, name, state["specific_humidity"].values.copy())
    _, new = component(state, DT)
    tendencies, _ = sympl.TimeDifferencingWrapper(component)(state, DT)
    for name in CLOUD:
        expected = (new[name].values - state[name].values) / DT.total_seconds()
        assert np.abs(expected).max() > 0.0
        np.testing.assert_allclose(tendencies[name].values, expected, rtol=1e-12, atol=1e-25)


@pytest.mark.parametrize("boundary_layer", BOUNDARY_LAYERS)
def test_a_tracer_registered_too_late_is_an_error(boundary_layer):
    # The dynamics would carry it and the boundary layer would leave it unmixed.
    component = boundary_layer()
    state = _state(component)
    _register(["dye_mixing_ratio"])
    with pytest.raises(RuntimeError, match="dye_mixing_ratio.*before"):
        component(state, DT)


@pytest.mark.parametrize("boundary_layer", BOUNDARY_LAYERS)
def test_humidity_registered_as_a_tracer_is_mixed_once(boundary_layer):
    # GFSDynamicalCore allows it: specific humidity is always its first tracer.
    reference = boundary_layer()
    state = _state(reference)
    _, expected = reference(state, DT)
    register_tracer("specific_humidity", "kg/kg")
    _, new = boundary_layer()(state, DT)
    np.testing.assert_array_equal(new["specific_humidity"].values, expected["specific_humidity"].values)


def test_a_registered_tracer_starts_at_zero():
    _register(["dust_mixing_ratio"])
    state = climt.get_default_state([climt.StableBoundaryLayer()], grid_state=climt.get_grid(nx=2, ny=2, nz=10))
    assert state["dust_mixing_ratio"].shape == state["air_pressure"].shape
    assert state["dust_mixing_ratio"].attrs["units"] == "g/kg"
    assert not state["dust_mixing_ratio"].values.any()


def test_the_dynamics_and_the_boundary_layer_both_act_on_a_tracer():
    gfs = pytest.importorskip("gfs_dynamical_core")
    _register(["dye_mixing_ratio"])

    def change(components):
        dycore = gfs.GFSDynamicalCore(components)
        state = climt.get_default_state([dycore], grid_state=climt.get_grid(nx=32, ny=16, nz=20))
        sigma = state["air_pressure"].values / state["surface_air_pressure"].values[None]
        state["eastward_wind"].values[:] = 25.0 * np.cos(np.deg2rad(state["latitude"].values))[None] * (1.2 - sigma)
        state["surface_temperature" if components else "air_temperature"].values[:] = 290.0
        state["air_temperature"].values[:] = 290.0
        dye = np.zeros(state["air_pressure"].shape)
        dye[0] = 1e-3
        _set_tracer(state, "dye_mixing_ratio", dye)
        _, new = dycore(state, DT)
        return new["dye_mixing_ratio"].values, state

    advected, _ = change([])
    mixed, state = change([sympl.TimeDifferencingWrapper(climt.StableBoundaryLayer(surface_fluxes=None))])
    assert mixed[1].mean() > 10 * abs(advected[1].mean())
    area = np.cos(np.deg2rad(state["latitude"].values))
    before, after = (np.sum(_column_mass(q, state) * area) for q in (state["dye_mixing_ratio"].values, mixed))
    assert after == pytest.approx(before, rel=1e-2)   # the bound of test_gfs_cloud_tracer_advection.py


@pytest.mark.parametrize("boundary_layer", (climt.StableBoundaryLayer, ysu_boundary_layer))
def test_a_compiled_column_mixes_tracers(boundary_layer):
    pytest.importorskip("numba")
    _register(["dye_mixing_ratio"])
    component = boundary_layer(surface_fluxes=None)
    state = _state(component, nx=1, ny=1)
    _set_tracer(state, "dye_mixing_ratio", state["specific_humidity"].values.copy())
    _, new = component(state, DT)
    model = climt.build_column_model(dict(state), timestep=DT, steppers=[boundary_layer(surface_fluxes=None)])
    model.run(1)
    np.testing.assert_allclose(np.asarray(model.state["dye_mixing_ratio"]).ravel(),
                               new["dye_mixing_ratio"].values.ravel(), rtol=1e-12)
