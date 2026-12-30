"""OutputPlan driven by the numba ColumnModel and by the sympl Monitor adapter.

The column is the dry column of tests/test_column_model.py (gray longwave and
dry convective adjustment) with a 10-minute step: it is cheap, and its
temperature changes every step, so a time mean differs from any snapshot.
"""
import copy
import json
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

pd = pytest.importorskip("pandas")
pytest.importorskip("pyarrow")
pytest.importorskip("zarr")
pytest.importorskip("xarray")

import climt  # noqa: E402
from climt._core.column_model import RunResult  # noqa: E402
from climt.io import (  # noqa: E402
    Derived, Every, GlobalMean, HostStep, Mean, Output, OutputPlan, PlanMonitor,
    PressureLevels, Sample, open_run)

DT = timedelta(minutes=10)


@pytest.fixture(autouse=True)
def restore_backend():
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    try:
        yield
    finally:
        sympl.set_backend(previous)


def dry_column(start=None, timestep=DT):
    radiation = climt.GrayLongwaveRadiation()
    stepper = climt.DryConvectiveAdjustment()
    state = climt.get_default_state([radiation, stepper])
    state["air_temperature"].values[:] = 300.
    state["surface_temperature"].values[:] = 300.
    if start is not None:
        state["time"] = start
    kwargs = dict(timestep=timestep, tendency_components=[radiation], steppers=[stepper],
                  time_stepping="euler")
    return state, kwargs


def dry_model(start=None):
    state, kwargs = dry_column(start)
    return climt.build_column_model(state, **kwargs)


def sympl_loop(state, kwargs, n_steps, monitor):
    """The sympl loop of tests/test_column_model.py, calling ``monitor`` after each step."""
    state = copy.deepcopy(state)
    stepper = sympl.AdamsBashforth(*kwargs["tendency_components"], order=1)
    timestep = kwargs["timestep"]
    for _ in range(n_steps):
        diagnostics, state = stepper(state, timestep)
        state.update(diagnostics)
        for s in kwargs["steppers"]:
            diagnostics, new_state = s(state, timestep)
            state.update(diagnostics)
            state.update(new_state)
        state["time"] += timestep
        monitor.store(state)
    return state


def test_time_mean_equals_mean_of_snapshots(tmp_path):
    model = dry_model()
    plan = OutputPlan(tmp_path, [Output("time_mean_6h", ["air_temperature"],
                                        [Mean(Every(hours=6))]),
                                 Output("snapshot_10min", ["air_temperature"],
                                        [Sample(Every(minutes=10))])])
    assert model.run(72, outputs=plan) is None
    plan.close()
    out = open_run(tmp_path)
    snaps = out["snapshot_10min"]["air_temperature"].values.reshape(2, 36, -1)
    assert np.ptp(snaps[:, :, 0]) > 0.1    # the state evolves, so the test can fail
    means = out["time_mean_6h"]["air_temperature"].values.reshape(2, -1)
    np.testing.assert_allclose(means, snaps.mean(1), rtol=1e-13)
    assert not np.allclose(means, snaps[:, -1], rtol=1e-6)
    tm = out["time_mean_6h"]
    np.testing.assert_array_equal(tm["n_samples"].values, [36, 36])
    assert tm["air_temperature"].attrs["cell_methods"] == "time: mean"
    assert tm["air_temperature"].attrs["units"] == "degK"
    t0 = datetime(2000, 1, 1)
    bounds = tm["time_bnds"].values
    assert pd.Timestamp(bounds[0, 0]) == t0
    assert pd.Timestamp(bounds[0, 1]) == t0 + timedelta(hours=6)
    assert pd.Timestamp(bounds[1, 0]) == t0 + timedelta(hours=6)
    assert pd.Timestamp(tm["time"].values[1]) == t0 + timedelta(hours=12)
    np.testing.assert_array_equal(out["snapshot_10min"]["air_temperature"].values[-1],
                                  model.state["air_temperature"])
    assert "cell_methods" not in out["snapshot_10min"]["air_temperature"].attrs
    # CF: instantaneous values have no bounds.
    assert "time_bnds" not in out["snapshot_10min"].variables
    assert "bounds" not in out["snapshot_10min"]["time"].attrs


def _plan(root):
    return OutputPlan(root, [Output("time_mean_12h", ["air_temperature"], [Mean(Every(hours=12))]),
                             Output("snapshot_1h", ["surface_temperature"],
                                    [Sample(Every(hours=1))])])


def test_one_plan_across_two_runs_equals_one_run(tmp_path):
    split, whole = dry_model(), dry_model()
    plan_a, plan_b = _plan(tmp_path / "a"), _plan(tmp_path / "b")
    split.run(36, outputs=plan_a)
    split.run(36, outputs=plan_a)
    plan_a.close()
    whole.run(72, outputs=plan_b)
    plan_b.close()
    a, b = open_run(tmp_path / "a"), open_run(tmp_path / "b")
    assert set(a) == set(b) == {"time_mean_12h", "snapshot_1h"}
    for group in a:
        for name in a[group].variables:
            np.testing.assert_array_equal(a[group][name].values, b[group][name].values,
                                          err_msg=f"{group}/{name}")
    assert int(a["time_mean_12h"]["n_samples"].values[0]) == 72


def test_second_run_must_continue_the_first(tmp_path):
    plan = _plan(tmp_path)
    dry_model().run(6, outputs=plan)
    with pytest.raises(ValueError, match="continue"):
        dry_model().run(6, outputs=plan)


def test_mid_period_start_is_partial(tmp_path):
    start = datetime(2000, 1, 1, 3)
    model = dry_model(start)
    plan = OutputPlan(tmp_path, [Output("time_mean_1d", ["air_temperature"],
                                        [Mean(Every(days=1))])])
    model.run(144, outputs=plan)
    plan.close()
    tm = open_run(tmp_path)["time_mean_1d"]
    assert tm.sizes["time"] == 1          # the period still open at close is not emitted
    assert pd.Timestamp(tm["time_bnds"].values[0, 0]) == start
    assert pd.Timestamp(tm["time_bnds"].values[0, 1]) == datetime(2000, 1, 2)
    assert pd.Timestamp(tm["time"].values[0]) == datetime(2000, 1, 2)
    assert int(tm["n_samples"].values[0]) == 126


def test_close_emit_partial_emits_the_open_period(tmp_path):
    start = datetime(2000, 1, 1, 3)
    model = dry_model(start)
    plan = OutputPlan(tmp_path, [Output("time_mean_1d", ["air_temperature"],
                                        [Mean(Every(days=1))])])
    model.run(144, outputs=plan)
    plan.close(emit_partial=True)
    tm = open_run(tmp_path)["time_mean_1d"]
    assert tm.sizes["time"] == 2
    assert pd.Timestamp(tm["time_bnds"].values[1, 0]) == datetime(2000, 1, 2)
    assert pd.Timestamp(tm["time_bnds"].values[1, 1]) == datetime(2000, 1, 2, 3)
    assert int(tm["n_samples"].values[1]) == 18


def test_missing_field_raises_keyerror_naming_both(tmp_path):
    model = dry_model()
    plan = OutputPlan(tmp_path, [Output("snapshot_1h", ["air_temperature", "eastward_wind"],
                                        [Sample(Every(hours=1))])])
    with pytest.raises(KeyError, match="snapshot_1h: eastward_wind is not in the model"):
        model.run(6, outputs=plan)
    assert model.step_index == 0


def test_missing_derived_input_raises_keyerror(tmp_path):
    speed = Derived("wind_speed", "m s^-1", ("mid_levels", "lat", "lon"),
                    ["eastward_wind", "northward_wind"],
                    lambda xp, eastward_wind, northward_wind: xp.hypot(eastward_wind,
                                                                       northward_wind))
    plan = OutputPlan(tmp_path, [Output("speed", [speed], [Sample(Every(hours=1))])])
    with pytest.raises(KeyError, match="speed: eastward_wind is not in the model"):
        dry_model().run(6, outputs=plan)


def test_schedule_not_a_multiple_of_the_step(tmp_path):
    plan = OutputPlan(tmp_path, [Output("snapshot_25min", ["air_temperature"],
                                        [Sample(Every(minutes=25))])])
    with pytest.raises(ValueError, match="25 min.*dt = 10 min"):
        dry_model().run(6, outputs=plan)


def test_output_every_is_refused_with_a_plan(tmp_path):
    plan = _plan(tmp_path)
    with pytest.raises(ValueError, match="output_every"):
        dry_model().run(6, output_every=2, outputs=plan)


def test_list_outputs_still_return_runresult():
    model = dry_model()
    result = model.run(10, output_every=5, outputs=["air_temperature"])
    assert isinstance(result, RunResult)
    assert len(result.times) == 2
    assert result.times[-1] == model.time
    np.testing.assert_array_equal(result.arrays["air_temperature"][-1],
                                  model.state["air_temperature"])


def test_sample_schedule_gates_updates(tmp_path):
    model = dry_model()
    plan = OutputPlan(tmp_path, [
        Output("time_mean_6h", ["air_temperature"],
               [Sample(Every(minutes=30)), Mean(Every(hours=6))]),
        Output("snapshot_30min", ["air_temperature"], [Sample(Every(minutes=30))]),
    ])
    model.run(36, outputs=plan)
    plan.close()
    out = open_run(tmp_path)
    snaps = out["snapshot_30min"]["air_temperature"].values
    tm = out["time_mean_6h"]
    assert int(tm["n_samples"].values[0]) == 12
    np.testing.assert_allclose(tm["air_temperature"].values[0], snaps.mean(0), rtol=1e-13)


def test_pressure_levels_write_plev_and_n_valid(tmp_path):
    model = dry_model()
    levels = PressureLevels([85000, 50000])
    plan = OutputPlan(tmp_path, [Output("time_mean_1h_plev850_500", ["air_temperature"],
                                        [levels, Mean(Every(hours=1))])])
    model.run(6, outputs=plan)
    plan.close()
    tm = open_run(tmp_path)["time_mean_1h_plev850_500"]
    np.testing.assert_array_equal(tm["plev"].values, [85000., 50000.])
    assert tm["air_temperature"].dims == ("time", "plev", "lat", "lon")
    np.testing.assert_array_equal(tm["n_valid_air_temperature"].values, 6.)
    assert np.all(np.isfinite(tm["air_temperature"].values))


class CountSamples(HostStep):
    def init(self, specs):
        return 0

    def update(self, carry, fields, time):
        assert fields["air_temperature"].shape == (28, 1, 1)
        return carry + 1

    def emit(self, carry, time):
        return pd.DataFrame({"n": [carry]}), 0


def test_in_memory_plan_keeps_results():
    model = dry_model()
    plan = OutputPlan(None, [Output("time_mean_1h", ["air_temperature"], [Mean(Every(hours=1))]),
                             Output("count_samples_1h", ["air_temperature"],
                                    [Sample(Every(minutes=20)), CountSamples(Every(hours=1))])])
    model.run(12, outputs=plan)
    plan.close()
    means = plan.results["time_mean_1h"]
    assert [t for t, _, _ in means] == [datetime(2000, 1, 1, 1), datetime(2000, 1, 1, 2)]
    assert means[1][1] == (datetime(2000, 1, 1, 1), datetime(2000, 1, 1, 2))
    assert int(means[0][2]["n_samples"]) == 6
    counts = plan.results["count_samples_1h"]
    assert [int(df["n"][0]) for _, _, df in counts] == [3, 3]


class FailsAfterAnHour(HostStep):
    def __init__(self, start):
        super().__init__(Every(hours=1))
        self.limit = start + timedelta(hours=1)

    def init(self, specs):
        return 0

    def update(self, carry, fields, time):
        if time > self.limit:
            raise RuntimeError("tracker failed")
        return carry + 1

    def emit(self, carry, time):
        return pd.DataFrame({"n": [carry]}), 0


def test_host_step_error_raises_in_run_at_next_cut(tmp_path):
    model = dry_model()
    plan = OutputPlan(tmp_path, [Output("fails_after_an_hour_1h", ["air_temperature"],
                                        [FailsAfterAnHour(model.time)]),
                                 Output("snapshot_1h", ["air_temperature"],
                                        [Sample(Every(hours=1))])])
    with pytest.raises(RuntimeError, match="tracker failed"):
        model.run(12, outputs=plan)
    groups = json.loads((tmp_path / "run.json").read_text())["groups"]
    assert groups["fails_after_an_hour_1h"]["emits"] == 1
    assert groups["snapshot_1h"]["emits"] == 1
    out = open_run(tmp_path)
    assert list(out["fails_after_an_hour_1h"]["n"]) == [6]
    assert out["snapshot_1h"].sizes["time"] == 1


def test_close_does_not_raise_the_worker_error_again(tmp_path):
    model = dry_model()
    plan = OutputPlan(tmp_path, [Output("fails_after_an_hour_1h", ["air_temperature"],
                                        [FailsAfterAnHour(model.time)]),
                                 Output("snapshot_1h", ["air_temperature"],
                                        [Sample(Every(hours=1))])])
    with pytest.raises(RuntimeError, match="tracker failed"):
        model.run(12, outputs=plan)
    before = (tmp_path / "run.json").read_text()
    plan.close()
    # Nothing of the failed cut is committed by close.
    assert (tmp_path / "run.json").read_text() == before


class HourlyMeanOnHost(HostStep):
    """Emits the mean of its samples under its input's name, with no output_specs."""

    def init(self, specs):
        return []

    def update(self, carry, fields, time):
        return carry + [fields["air_temperature"]]

    def emit(self, carry, time):
        return {"air_temperature": np.mean(carry, axis=0)}, []


def test_host_grid_output_named_as_an_input_takes_its_spec(tmp_path):
    model = dry_model()
    host = Output("hourly_mean_on_host_1h_plev500", ["air_temperature"],
                  [PressureLevels([50000]), HourlyMeanOnHost(Every(hours=1))])
    plan = OutputPlan(tmp_path, [host])
    model.run(6, outputs=plan)
    plan.close()
    g = open_run(tmp_path)[host.name]
    assert g["air_temperature"].dims == ("time", "plev", "lat", "lon")
    assert g["air_temperature"].attrs["units"] == "degK"
    np.testing.assert_array_equal(g["plev"].values, [50000.])


class EmitsAHistogram(HourlyMeanOnHost):
    def emit(self, carry, time):
        return {"histogram": np.zeros(5)}, []


def test_host_grid_output_without_a_spec_raises(tmp_path):
    model = dry_model()
    plan = OutputPlan(tmp_path, [Output("emits_a_histogram_1h", ["air_temperature"],
                                        [EmitsAHistogram(Every(hours=1))])])
    with pytest.raises(ValueError, match="emits_a_histogram_1h.*histogram.*output_specs"):
        model.run(6, outputs=plan)


def test_monitor_matches_built_model(tmp_path):
    def outputs():
        return [Output("time_mean_6h", ["air_temperature", "upwelling_longwave_flux_in_air"],
                       [Mean(Every(hours=6))]),
                Output("snapshot_2h", ["surface_temperature"], [Sample(Every(hours=2))])]

    model = dry_model()
    built = OutputPlan(tmp_path / "built", outputs())
    model.run(144, outputs=built)
    built.close()

    state, kwargs = dry_column()
    looped = OutputPlan(tmp_path / "loop", outputs())
    monitor = looped.monitor(DT)
    assert isinstance(monitor, PlanMonitor)
    assert isinstance(monitor, sympl.Monitor)
    sympl_loop(state, kwargs, 144, monitor)
    looped.close()

    a, b = open_run(tmp_path / "built"), open_run(tmp_path / "loop")
    assert a["time_mean_6h"].sizes["time"] == 4
    for group in a:
        for name in set(a[group].data_vars) - {"time_bnds"}:
            np.testing.assert_allclose(b[group][name].values, a[group][name].values,
                                       rtol=1e-12, atol=0, err_msg=f"{group}/{name}")
        if group.startswith("time_mean"):
            np.testing.assert_array_equal(b[group]["time_bnds"].values,
                                          a[group]["time_bnds"].values)
        else:
            assert "time_bnds" not in a[group].variables
            assert "time_bnds" not in b[group].variables
    assert (json.loads((tmp_path / "built" / "run.json").read_text())["groups"]
            == json.loads((tmp_path / "loop" / "run.json").read_text())["groups"])


def test_monitor_refuses_a_skipped_step(tmp_path):
    state, kwargs = dry_column()
    monitor = OutputPlan(tmp_path, [Output("snapshot_1h", ["air_temperature"],
                                           [Sample(Every(hours=1))])]).monitor(DT)
    state["time"] += DT
    monitor.store(state)
    state["time"] += 2 * DT
    with pytest.raises(ValueError, match="time step"):
        monitor.store(state)


def test_monitor_with_unyt_backend(tmp_path):
    sympl.set_backend(climt.UnytBackend())
    state, kwargs = dry_column(timestep=climt.UnytTimeDelta(seconds=600))
    assert isinstance(state["air_temperature"], climt.UnytStateContainer)
    plan = OutputPlan(tmp_path, [
        Output("snapshot_10min", ["air_temperature", "air_pressure"], [Sample(Every(minutes=10))]),
        Output("time_mean_1h", ["air_temperature"], [Mean(Every(hours=1))]),
    ])
    final = sympl_loop(state, kwargs, 6, plan.monitor(kwargs["timestep"]))
    plan.close()
    out = open_run(tmp_path)
    snap = out["snapshot_10min"]
    for name in ("air_temperature", "air_pressure"):
        value = final[name]
        assert snap[name].attrs["units"] == str(value.data.units)
        assert snap[name].dims == ("time",) + tuple(value.dims)
        np.testing.assert_array_equal(snap[name].values[-1], np.asarray(value.data))
    assert snap.sizes["time"] == 6
    np.testing.assert_allclose(out["time_mean_1h"]["air_temperature"].values[0],
                               snap["air_temperature"].values.mean(0), rtol=1e-13)

    # The same loop under the DataArray backend stores the same values.
    sympl.set_backend(sympl.DataArrayBackend())
    state, kwargs = dry_column()
    plan = OutputPlan(tmp_path / "dataarray", [Output("snapshot_10min", ["air_temperature"],
                                                      [Sample(Every(minutes=10))])])
    sympl_loop(state, kwargs, 6, plan.monitor(DT))
    plan.close()
    np.testing.assert_allclose(
        open_run(tmp_path / "dataarray")["snapshot_10min"]["air_temperature"].values,
        snap["air_temperature"].values, rtol=1e-12)


def test_signature_lists_the_outputs(tmp_path):
    outputs = [Output("time_mean_6h", ["air_temperature"], [Mean(Every(hours=6))]),
               Output("snapshot_1h", ["air_temperature"], [Sample(Every(hours=1))])]
    plan = OutputPlan(tmp_path, outputs)
    assert plan.signature() == tuple(o.signature() for o in outputs)


def test_duplicate_names_raise_at_construction(tmp_path):
    with pytest.raises(ValueError, match="time_mean_6h"):
        OutputPlan(tmp_path, [Output("time_mean_6h", ["air_temperature"], [Mean(Every(hours=6))]),
                              Output("time_mean_6h", ["surface_temperature"],
                                     [Mean(Every(hours=6))])])


class LevelSlices(HostStep):
    def init(self, specs):
        self.seen_spec = specs["air_temperature"]
        return []

    def update(self, carry, fields, time):
        return carry + [fields["air_temperature"]]

    def emit(self, carry, time):
        return pd.DataFrame({"t500": [float(a[0, 0, 0]) for a in carry]}), []


def test_host_step_after_pressure_levels_receives_interpolated_copies():
    model = dry_model()
    host = Output("level_slices_1h_plev500", ["air_temperature"],
                  [PressureLevels([50000]), LevelSlices(Every(hours=1))])
    snap = Output("snapshot_10min_plev500", ["air_temperature"],
                  [PressureLevels([50000]), Sample(Every(minutes=10))])
    plan = OutputPlan(None, [host, snap])
    model.run(6, outputs=plan)
    plan.close()
    assert host.host.seen_spec.dims == ("plev", "lat", "lon")
    assert host.host.seen_spec.shape == (1, 1, 1)
    (_, _, df), = plan.results[host.name]
    expected = [float(arrays["air_temperature"][0, 0, 0])
                for _, _, arrays in plan.results[snap.name]]
    assert list(df["t500"]) == expected
    assert len(set(expected)) == 6


def test_global_mean_on_a_built_column(tmp_path):
    """latitude is read by no component of the dry column, so it is not in
    model.state; the plan still gets it, from the build state's static fields."""
    model = dry_model()
    assert "latitude" not in model.state
    plan = OutputPlan(tmp_path, [
        Output("time_mean_1h_global_mean", ["air_temperature"],
               [GlobalMean(), Mean(Every(hours=1))]),
        Output("time_mean_1h", ["air_temperature"], [Mean(Every(hours=1))]),
    ])
    model.run(6, outputs=plan)
    plan.close()
    out = open_run(tmp_path)
    gm = out["time_mean_1h_global_mean"]["air_temperature"]
    assert gm.dims == ("time", "mid_levels")
    assert gm.attrs["cell_methods"] == "area: mean time: mean"
    # one column: the area mean is the column's value
    np.testing.assert_allclose(gm.values[0],
                               out["time_mean_1h"]["air_temperature"].values[0, :, 0, 0],
                               rtol=1e-14)


def test_static_fields_are_kept_but_not_in_the_state():
    state, kwargs = dry_column()
    model = climt.build_column_model(state, **kwargs)
    assert {"latitude", "longitude"} <= set(model.static_fields)
    assert not set(model.static_fields) & set(model.state)
    assert model.static_specs["latitude"].units == "degrees_north"
    assert model.static_specs["latitude"].dims == ("lat", "lon")
    np.testing.assert_array_equal(model.static_fields["latitude"],
                                  state["latitude"].values)
    assert "atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels" not in \
        model.static_fields
