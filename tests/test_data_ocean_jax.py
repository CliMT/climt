"""JAX path of ``DataOcean`` and of the model time the compiled coupler gives a surface."""
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

import climt
from climt import CoupledSurface, Surface
from climt._components.data_ocean._sst_interpolation import _day_of_year
from climt._core.planet_time import day_of_year, seconds_since_epoch
from tests.jax_cases import planet as planet_context
from tests.test_surface_coupler import (
    _DT, _SEA, _add_air, _add_land, _bucket, _grid_state)

jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)
jnp = jax.numpy
pytestmark = pytest.mark.jax

_NCOL = 12


def _sst_dataset():
    xr = pytest.importorskip("xarray")
    lat = np.linspace(-90.0, 90.0, 7)
    lon = np.linspace(0.0, 360.0, 9)
    month = np.array([0.0, 3.0, 4.0, 9.0, 7.0, 12.0, 11.0, 14.0, 8.0, 6.0, 5.0, 2.0])
    tos = (290.0 + month[:, None, None] + 0.01 * lat[None, :, None]
           + 0.003 * lon[None, None, :])
    tos[:, 3, 4] = np.nan          # a land point of the source, to be filled
    return xr.Dataset(
        {"tos": (("time", "lat", "lon"), tos, {"units": "K"})},
        coords={"lat": lat, "lon": lon})


def _column_inputs():
    rng = np.random.default_rng(0)
    area = np.array(["sea", "land"] * (_NCOL // 2))
    return {
        "latitude": rng.uniform(-60.0, 60.0, _NCOL),
        "longitude": rng.uniform(-180.0, 360.0, _NCOL),
        "area_type": area,
        "surface_temperature": rng.uniform(270.0, 300.0, _NCOL),
    }


def _jax_inputs(inputs, time):
    out = {name: value if name != "surface_temperature" else jnp.asarray(value)
           for name, value in inputs.items()}
    out["time"] = time
    return out


def _times(start, end):
    time = start
    while time <= end:
        yield time
        time += timedelta(hours=6)


def test_day_of_year_matches_datetime():
    times = list(_times(datetime(1996, 1, 1), datetime(2008, 12, 31, 18)))
    seconds = np.array([seconds_since_epoch(t) for t in times])
    expected = np.array([_day_of_year(t) for t in times])
    np.testing.assert_allclose(day_of_year(seconds), expected, rtol=0, atol=1e-9)
    traced = jax.jit(lambda s: day_of_year(s, xp=jnp))(jnp.asarray(seconds))
    np.testing.assert_allclose(np.asarray(traced), expected, rtol=0, atol=1e-9)


@pytest.mark.parametrize("start,end", [
    (datetime(2004, 2, 27), datetime(2004, 3, 2, 18)),
    (datetime(2004, 12, 30), datetime(2005, 1, 2, 18))])
def test_sst_jax_matches_numpy_through_a_leap_year(start, end):
    ocean = climt.DataOcean(_sst_dataset())
    assert ocean.has_jax_kernel
    inputs = _column_inputs()

    @jax.jit
    def run(temperature, seconds):
        state = dict(inputs, surface_temperature=temperature, time=seconds)
        return ocean.array_call(state)

    for time in _times(start, end):
        expected = ocean.array_call(dict(inputs, time=time))
        got = run(jnp.asarray(inputs["surface_temperature"]), seconds_since_epoch(time))
        for name, value in expected.items():
            np.testing.assert_allclose(np.asarray(got[name]), value, rtol=1e-12,
                                       err_msg="{} at {}".format(name, time))


def test_fields_on_grid_is_built_once():
    ocean = climt.DataOcean(_sst_dataset())
    inputs = _column_inputs()
    first = ocean.fields_on_grid(inputs["latitude"], inputs["longitude"])
    assert first.shape == (12, _NCOL)
    assert np.all(np.isfinite(first))
    assert ocean.fields_on_grid(inputs["latitude"], inputs["longitude"]) is first
    assert ocean.fields_on_grid(inputs["latitude"][:4], inputs["longitude"][:4]).shape == (12, 4)


def test_sst_is_continuous_over_new_year():
    ocean = climt.DataOcean(_sst_dataset())
    inputs = _column_inputs()
    step = timedelta(hours=6)
    times = [datetime(2001, 12, 31, 12) + i * step for i in range(5)]
    sst = [np.asarray(ocean.array_call(_jax_inputs(inputs, seconds_since_epoch(t)))[
        "sea_surface_temperature"]) for t in times]
    before, across, after = sst[1] - sst[0], sst[2] - sst[1], sst[3] - sst[2]
    assert np.all(before != 0.0) and np.all(after != 0.0)
    assert np.all(np.abs(across) <= 2.0 * np.minimum(np.abs(before), np.abs(after)))


def test_land_cells_keep_their_surface_temperature():
    ocean = climt.DataOcean(_sst_dataset())
    inputs = _column_inputs()
    out = ocean.array_call(_jax_inputs(inputs, seconds_since_epoch(datetime(2001, 4, 3))))
    temperature = np.asarray(out["surface_temperature"])
    sea = inputs["area_type"] == "sea"
    np.testing.assert_array_equal(temperature[~sea], inputs["surface_temperature"][~sea])
    np.testing.assert_array_equal(temperature[sea],
                                  np.asarray(out["sea_surface_temperature"])[sea])


@pytest.mark.parametrize("option,name", [
    ({"time_interpolation": "constant"}, "time_interpolation"),
    ({"compute_fluxes": True}, "compute_fluxes")])
def test_unsupported_options_raise_under_jax(option, name):
    ocean = climt.DataOcean(_sst_dataset(), **option)
    with pytest.raises(NotImplementedError, match=name):
        ocean.array_call(_jax_inputs(_column_inputs(), 0.0))


class _Clock(sympl.Stepper):
    """A surface Stepper that writes the time it was given into the skin temperature."""

    input_properties = {"surface_temperature": {"dims": ["*"], "units": "degK"}}
    diagnostic_properties = {}
    output_properties = {"surface_temperature": {"dims": ["*"], "units": "degK"}}
    has_jax_kernel = True

    def array_call(self, state, timestep):
        time = state["time"]
        if hasattr(time, "year"):
            time = seconds_since_epoch(time)
        return {}, {"surface_temperature": state["surface_temperature"] * 0.0 + time * 1e-6}


def _surfaces(sea_interval=None, land=None):
    return CoupledSurface([
        Surface(climt.DataOcean(_sst_dataset()), where="sea", fluxes="bulk",
                interval=sea_interval, name="sea"),
        Surface(land or _bucket(), where="land",
                fluxes="model" if land is None else "state", name="land"),
    ])


def _state(start):
    area = np.where(_SEA, "sea", "land")
    state = _add_land(_add_air(_grid_state(area, dtype="<U8"), 284.0))
    state["time"] = start
    return state


def _sympl_run(surfaces, state, n_steps):
    state.update(surfaces.prime(state))
    for _ in range(n_steps):
        state["time"] += _DT
        state.update(surfaces(state))
    return state


def _column(surfaces, start):
    return climt.build_column_model(
        _state(start), timestep=_DT, surface=surfaces, backend="jax")


def _assert_matches(model, expected):
    spec = model.state["surface_temperature"]
    np.testing.assert_allclose(
        np.asarray(spec), expected["surface_temperature"].values, rtol=1e-10)
    for name in ("sea_surface_temperature", "surface_upward_latent_heat_flux",
                 "lwe_thickness_of_soil_moisture_content"):
        np.testing.assert_allclose(np.asarray(model.state[name]), expected[name].values,
                                   rtol=1e-10, atol=1e-12, err_msg=name)


def test_coupler_gives_data_ocean_the_end_of_step_time():
    start = datetime(2001, 1, 31, 23, 55)
    with planet_context("earth"):
        expected = _sympl_run(_surfaces(), _state(start), 1)
        model = _column(_surfaces(), start)
        model.run(1, outputs=["surface_temperature"])
        _assert_matches(model, expected)
        sst = climt.DataOcean(_sst_dataset())
        at = _state(start)
        at["time"] = start + _DT
        np.testing.assert_allclose(
            np.asarray(model.state["sea_surface_temperature"])[_SEA],
            sst(at)["sea_surface_temperature"].values[_SEA], rtol=1e-12)
        at["time"] = start
        assert np.all(np.asarray(model.state["sea_surface_temperature"])[_SEA]
                      != sst(at)["sea_surface_temperature"].values[_SEA])


def test_coupler_gives_a_stepper_the_start_of_step_time():
    start = datetime(2001, 1, 31, 23, 55)
    with planet_context("earth"):
        model = _column(_surfaces(land=_Clock()), start)
        model.run(3, outputs=["surface_temperature"])
        np.testing.assert_allclose(
            np.asarray(model.state["surface_temperature"])[~_SEA],
            seconds_since_epoch(start + 2 * _DT) * 1e-6, rtol=1e-12)


@pytest.mark.parametrize("sea_interval", [None, timedelta(hours=1)])
def test_column_with_data_ocean_and_bucket_over_a_month_boundary(sea_interval):
    start = datetime(2001, 1, 31, 22, 0)
    with planet_context("earth"):
        expected = _sympl_run(_surfaces(sea_interval), _state(start), 26)
        out = ["surface_temperature"]
        whole, first, second = [_column(_surfaces(sea_interval), start) for _ in range(3)]
        whole.run(26, outputs=out)
        first.run(9, outputs=out)
        second.restore(first.checkpoint())
        second.run(17, outputs=out)
        _assert_matches(whole, expected)
        for name, value in whole.state.items():
            if np.asarray(value).dtype.kind not in "US":
                np.testing.assert_array_equal(
                    np.asarray(second.state[name]), np.asarray(value), err_msg=name)


def _cftime_start(kind):
    cftime = pytest.importorskip("cftime")
    return getattr(cftime, kind)(2001, 3, 1)


def _build(entry, start):
    """A JAX model with a DataOcean as a surface or as an atmosphere diagnostic."""
    if entry == "surface":
        return _column(_surfaces(), start)
    return climt.build_column_model(
        _state(start), timestep=_DT, backend="jax",
        diagnostic_components=[climt.DataOcean(_sst_dataset())])


@pytest.mark.parametrize("entry", ["surface", "diagnostic"])
@pytest.mark.parametrize("kind,calendar", [
    ("DatetimeNoLeap", "noleap"), ("DatetimeAllLeap", "all_leap"),
    ("Datetime360Day", "360_day"), ("DatetimeJulian", "julian")])
def test_non_gregorian_calendars_are_refused_at_build(kind, calendar, entry):
    with planet_context("earth"):
        with pytest.raises(ValueError, match="DataOcean.*'{}'".format(calendar)):
            _build(entry, _cftime_start(kind))


@pytest.mark.parametrize("kind", [None, "DatetimeProlepticGregorian", "DatetimeGregorian"])
def test_gregorian_calendars_build(kind):
    start = datetime(2001, 3, 1) if kind is None else _cftime_start(kind)
    with planet_context("earth"):
        for entry in ("surface", "diagnostic"):
            _build(entry, start).run(1, outputs=["surface_temperature"])


def test_gcm_builder_refuses_a_non_gregorian_calendar():
    from tests.test_build_gcm_jax import _gcm_state
    with planet_context("earth"):
        ocean = climt.DataOcean(_sst_dataset())
        state = _gcm_state("earth", {}, nx=31, ny=16, nz=10,
                           start_time=_cftime_start("DatetimeNoLeap"))
        for name, value in climt.get_default_state(
                [ocean], grid_state=climt.get_grid(nx=31, ny=16, nz=10)).items():
            state.setdefault(name, value)
        with pytest.raises(ValueError, match="DataOcean.*'noleap'"):
            climt.build_gcm(state, timestep=_DT, diagnostic_components=[ocean],
                            backend="jax")


def test_a_direct_jax_call_refuses_a_non_gregorian_calendar():
    ocean = climt.DataOcean(_sst_dataset())
    with pytest.raises(ValueError, match="DataOcean.*'360_day'"):
        ocean.array_call(_jax_inputs(_column_inputs(), _cftime_start("Datetime360Day")))


def test_numpy_takes_a_noleap_calendar():
    ocean = climt.DataOcean(_sst_dataset())
    out = ocean.array_call(dict(_column_inputs(), time=_cftime_start("DatetimeNoLeap")))
    assert np.all(np.isfinite(out["sea_surface_temperature"]))
