"""OutputPlan driven by the JAX column and GCM builders.

The JAX path runs one jitted ``lax.scan`` per stretch (climt/io/_jax.py): the
model steps, each output's time steps advance under ``lax.cond``,
host steps get preallocated buffers, and the stretch's emits
are computed inside the same function.  These tests check it against the numba
builder, against the plan's own bookkeeping, and under ``jax.grad``.
"""
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

pd = pytest.importorskip("pandas")
pytest.importorskip("pyarrow")
pytest.importorskip("zarr")
pytest.importorskip("xarray")
jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402

import climt  # noqa: E402
from climt.io import (  # noqa: E402
    Checkpoint, Every, GlobalMean, HostStep, Mean, Output, OutputPlan, PressureLevels, Sample,
    ZonalMean, open_run)
from tests.column_demo_cases import demo_components, demo_state  # noqa: E402
from tests.jax_cases import planet as planet_context  # noqa: E402
from tests.test_column_model_jax import (  # noqa: E402
    _CLOSURE_FIELDS, _CORK_SW_PER_BAND, _assert_models_match, _make_surface, _ocean_state)

DT = timedelta(minutes=10)


@pytest.fixture(autouse=True)
def restore_backend():
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    try:
        yield
    finally:
        sympl.set_backend(previous)


def demo_column(backend, surface=True):
    """The wrapped Earth demo column (CORK, Huang, Emanuel, SimCloud, SBL), with
    the slab ocean as in tests/test_column_model_jax.py."""
    components = demo_components("earth", cork=True)
    if surface:
        state = _ocean_state("earth", components)
        return climt.build_column_model(state, timestep=DT, surface=_make_surface("earth"),
                                        backend=backend, **components)
    state = demo_state("earth", components)
    state["time"] = datetime(2000, 1, 1)
    return climt.build_column_model(state, timestep=DT, backend=backend, **components)


def jax_column():
    """The demo column without CORK and without the slab (Huang, Emanuel,
    SimCloud, SBL): it compiles quickly, its temperature changes every step, and
    no component reads ``latitude``, so ``latitude`` is a static field."""
    with planet_context("earth"):
        components = demo_components("earth", cork=False)
        state = demo_state("earth", components)
        state["time"] = datetime(2000, 1, 1)
        return climt.build_column_model(state, timestep=DT, backend="jax", **components)


def _matching_plan(root):
    return OutputPlan(root, [
        Output("time_mean_1d", ["air_temperature", "surface_temperature"], [Mean(Every(days=1))]),
        Output("hourly_sampled_mean", ["air_temperature"],
               [Sample(Every(hours=1)), Mean(Every(days=1))]),
        Output("snapshot_6h", ["air_temperature", "specific_humidity"], [Sample(Every(hours=6))]),
        Output("time_mean_1d_global_mean", ["air_temperature"],
               [GlobalMean(), Mean(Every(days=1))]),
    ])


@pytest.mark.jax
def test_jax_matches_numba_for_the_same_plan(tmp_path):
    with planet_context("earth"):
        numba_model = demo_column("numba")
        jax_model = demo_column("jax")
        numba_plan = _matching_plan(tmp_path / "numba")
        jax_plan = _matching_plan(tmp_path / "jax")
        assert numba_model.run(288, outputs=numba_plan) is None
        assert jax_model.run(288, params=None, outputs=jax_plan) is None
        numba_plan.close()
        jax_plan.close()

        # The model advanced exactly as a list-output run would, and its state
        # matches numba as in test_jax_column_matches_numba_with_cork.
        assert jax_model.step_index == 288
        assert jax_model.time == datetime(2000, 1, 3)
        field_atols = {name: 1e-9 for name in _CLOSURE_FIELDS + _CORK_SW_PER_BAND}
        _assert_models_match(jax_model, numba_model, rtol=1e-5, atol=1e-12,
                             field_atols=field_atols)

    numba_out = open_run(tmp_path / "numba")
    jax_out = open_run(tmp_path / "jax")
    assert set(jax_out) == set(numba_out) == {
        "time_mean_1d", "hourly_sampled_mean", "snapshot_6h", "time_mean_1d_global_mean"}
    for group, ds in numba_out.items():
        got = jax_out[group]
        assert set(got.data_vars) == set(ds.data_vars), group
        np.testing.assert_array_equal(got["time"].values, ds["time"].values)
        if "time_bnds" in ds:
            np.testing.assert_array_equal(got["time_bnds"].values, ds["time_bnds"].values)
        for name in ds.data_vars:
            if name == "time_bnds":
                continue
            assert got[name].dims == ds[name].dims, (group, name)
            assert got[name].attrs.get("cell_methods") == ds[name].attrs.get("cell_methods")
            np.testing.assert_allclose(got[name].values, ds[name].values, rtol=1e-5,
                                       atol=1e-12, err_msg=f"{group}/{name}")

    daily = jax_out["time_mean_1d"]
    assert daily.sizes["time"] == 2
    np.testing.assert_array_equal(daily["n_samples"].values, [144, 144])
    np.testing.assert_array_equal(jax_out["hourly_sampled_mean"]["n_samples"].values, [24, 24])
    assert jax_out["snapshot_6h"].sizes["time"] == 8
    # The hourly-sampled mean is a different average from the every-step one.
    assert not np.allclose(jax_out["hourly_sampled_mean"]["air_temperature"].values,
                           daily["air_temperature"].values, rtol=1e-9, atol=0)
    # On a 1x1 column the area mean is the column itself.
    np.testing.assert_allclose(
        jax_out["time_mean_1d_global_mean"]["air_temperature"].values,
        daily["air_temperature"].values[:, :, 0, 0], rtol=1e-13)


@pytest.mark.jax
def test_static_field_is_available(tmp_path):
    model = jax_column()
    assert "latitude" not in model.state
    assert "latitude" in model.static_fields
    assert model.static_specs["latitude"].dims == ("lat", "lon")
    assert model.static_specs["latitude"].units == "degrees_north"
    plan = OutputPlan(None, [
        Output("time_mean_6h", ["air_temperature"], [Mean(Every(hours=6))]),
        Output("time_mean_6h_global_mean", ["air_temperature"],
               [GlobalMean(), Mean(Every(hours=6))]),
        Output("snapshot_6h", ["latitude"], [Sample(Every(hours=6))]),
    ])
    model.run(72, outputs=plan)
    plan.close()
    plain = plan.results["time_mean_6h"]
    area = plan.results["time_mean_6h_global_mean"]
    assert [t for t, _, _ in area] == [datetime(2000, 1, 1, 6), datetime(2000, 1, 1, 12)]
    for (_, _, a), (_, _, p) in zip(area, plain):
        assert a["air_temperature"].shape == (25,)
        np.testing.assert_allclose(a["air_temperature"], p["air_temperature"][:, 0, 0],
                                   rtol=1e-14)
    _, _, lat = plan.results["snapshot_6h"][-1]
    np.testing.assert_array_equal(lat["latitude"], model.static_fields["latitude"])


@pytest.mark.jax
def test_missing_field_raises_before_any_step():
    model = jax_column()
    plan = OutputPlan(None, [Output("snapshot_1h", ["sea_ice_thickness"],
                                    [Sample(Every(hours=1))])])
    with pytest.raises(KeyError, match="snapshot_1h: sea_ice_thickness is not in the model"):
        model.run(6, outputs=plan)
    assert model.step_index == 0


class SixHourly(HostStep):
    """Records every sample of its first field it is given."""

    def init(self, specs):
        self.name, self.spec = next(iter(specs.items()))
        self.seen = []
        return 0

    def update(self, carry, fields, time):
        self.seen.append((time, np.array(fields[self.name])))
        return carry + 1

    def emit(self, carry, time):
        return pd.DataFrame({"n": [carry]}), 0


@pytest.mark.jax
def test_only_emitted_arrays_cross():
    from climt.io._jax import make_stretch_kernel

    model = jax_column()
    tracker = Output("six_hourly_1d", ["air_temperature"],
                     [Sample(Every(hours=6)), SixHourly(Every(days=1))])
    plan = OutputPlan(None, [Output("time_mean_1d", ["air_temperature"],
                                    [Mean(Every(days=1))]), tracker])
    statics = {**model.static_fields, **model._static_raw}
    plan.bind({**model.static_specs, **model.specs}, model.time, DT, 0, jnp,
              fields={**statics, **model.state})
    stretch, = plan.stretches(model.time, 0, 144)
    assert stretch.emits == ("time_mean_1d", tracker.name)
    assert stretch.host_samples == {tracker.name: 4}
    kernel = make_stretch_kernel(model._step, plan, 144, stretch.host_samples, statics,
                                 emits=stretch.emits)
    closed = jax.make_jaxpr(kernel)(model.state, model.params, model._carry, plan.carries,
                                    jnp.asarray(0))
    outs = [tuple(v.shape) for v in closed.out_avals]

    carried = jax.tree_util.tree_leaves((model.state, model._carry, plan.carries))
    host_buffer = (4, 25, 1, 1)
    emitted = sorted([(25, 1, 1), ()])          # the mean and n_samples
    assert len(outs) == len(carried) + 1 + len(emitted)
    assert outs[:len(carried)] == [tuple(np.shape(x)) for x in carried]
    assert outs[len(carried)] == host_buffer
    assert sorted(outs[len(carried) + 1:]) == emitted
    # No per-step record of the state leaves the kernel.
    assert not any(s[:1] == (144,) for s in outs)

    # Through run, the state stays on the device.
    model.run(144, outputs=plan)
    plan.close()
    assert all(isinstance(v, jax.Array) for v in model.state.values())


@pytest.mark.jax
def test_compiled_kernels_are_reused_across_stretches():
    model = jax_column()
    plan = OutputPlan(None, [Output("time_mean_1d", ["air_temperature"], [Mean(Every(days=1))])])
    model.run(3 * 144, outputs=plan)
    plan.close()
    assert len(plan.results["time_mean_1d"]) == 3
    assert len(model._plan_kernels) == 1


@pytest.mark.jax
def test_two_runs_with_one_plan_equal_one_run():
    a, b = jax_column(), jax_column()
    plans = [OutputPlan(None, [Output("time_mean_12h", ["air_temperature"],
                                      [Sample(Every(minutes=30)), Mean(Every(hours=12))]),
                               Output("snapshot_2h", ["surface_temperature"],
                                      [Sample(Every(hours=2))])])
             for _ in range(2)]
    a.run(36, outputs=plans[0])          # 6 h: half of the first 12 h mean
    a.run(108, outputs=plans[0])
    b.run(144, outputs=plans[1])
    for p in plans:
        p.close()
    assert a.step_index == b.step_index == 144 and a.time == b.time
    for name in a.state:
        np.testing.assert_array_equal(np.asarray(a.state[name]), np.asarray(b.state[name]))
    for name in plans[0].results:
        ra, rb = plans[0].results[name], plans[1].results[name]
        assert [(t, bnd) for t, bnd, _ in ra] == [(t, bnd) for t, bnd, _ in rb]
        for (_, _, x), (_, _, y) in zip(ra, rb):
            for k in x:
                np.testing.assert_array_equal(x[k], y[k])
    assert [int(x["n_samples"]) for _, _, x in plans[0].results["time_mean_12h"]] == [24, 24]


@pytest.mark.jax
def test_grad_through_a_monthly_mean():
    """The mean of a two-day time mean of surface temperature, differentiated with
    respect to the slab's mixed-layer depth, through run_function."""
    with planet_context("earth"):
        model = demo_column("jax")
        plan = OutputPlan(None, [Output("time_mean_2d", ["surface_temperature"],
                                        [Mean(Every(days=2))])])
        f = model.run_function(288, plan)
        assert f.emit_times == {"time_mean_2d": [datetime(2000, 1, 3)]}
        p0 = model.params["CodronOcean"]["mixed_layer_depth"]

        def params_with(p):
            params = {label: dict(v) for label, v in model.params.items()}
            params["CodronOcean"]["mixed_layer_depth"] = p
            return params

        def loss(p):
            _, carry, emitted = f(model.state, params_with(p), None)
            mean = emitted["time_mean_2d"]["surface_temperature"]
            assert mean.shape == (1, 1, 1)
            return jnp.mean(mean)

        value = float(loss(p0))
        assert 270. < value < 310.
        grad = float(jax.grad(loss)(p0))
        h = 1e-4 * p0
        fd = (float(loss(p0 + h)) - float(loss(p0 - h))) / (2 * h)
        assert grad != 0.0
        print(f"d(mean Ts)/d(mixed_layer_depth): grad={grad:.10e} fd={fd:.10e}")
        np.testing.assert_allclose(grad, fd, rtol=1e-4)

        # The pure function did not advance the model.
        assert model.step_index == 0


@pytest.mark.jax
def test_run_function_carries_and_emits(tmp_path):
    model = jax_column()
    plan = OutputPlan(None, [Output("time_mean_6h", ["air_temperature"], [Mean(Every(hours=6))]),
                             Output("snapshot_2h", ["surface_temperature"],
                                    [Sample(Every(hours=2))])])
    f = model.run_function(72, plan)
    state, carry, emitted = f(model.state, model.params, None)
    assert set(carry) == {"model", "outputs"}
    assert emitted["time_mean_6h"]["air_temperature"].shape == (2, 25, 1, 1)
    np.testing.assert_array_equal(emitted["time_mean_6h"]["n_samples"], [36, 36])
    assert emitted["snapshot_2h"]["surface_temperature"].shape == (6, 1, 1)
    assert f.emit_times["snapshot_2h"][-1] == datetime(2000, 1, 1, 12)

    # Same numbers as run() with the same plan.
    other = jax_column()
    ref = OutputPlan(None, [Output("time_mean_6h", ["air_temperature"], [Mean(Every(hours=6))]),
                            Output("snapshot_2h", ["surface_temperature"],
                                   [Sample(Every(hours=2))])])
    other.run(72, outputs=ref)
    ref.close()
    stacked = np.stack([x["air_temperature"] for _, _, x in ref.results["time_mean_6h"]])
    np.testing.assert_array_equal(np.asarray(emitted["time_mean_6h"]["air_temperature"]),
                                  stacked)
    for name in state:
        np.testing.assert_array_equal(np.asarray(state[name]), np.asarray(other.state[name]))


@pytest.mark.jax
def test_run_function_refuses_what_it_cannot_return(tmp_path):
    model = jax_column()
    host = Output("six_hourly_1d", ["air_temperature"], [SixHourly(Every(days=1))])
    with pytest.raises(ValueError, match="host step"):
        model.run_function(6, OutputPlan(None, [host]))
    with pytest.raises(ValueError, match="in-memory"):
        model.run_function(6, OutputPlan(tmp_path, [Output("time_mean_1h", ["air_temperature"],
                                                           [Mean(Every(hours=1))])]))
    plan = OutputPlan(None, [Output("time_mean_1h", ["air_temperature"], [Mean(Every(hours=1))])])
    plan.entries = plan.entries + (Checkpoint(Every(hours=1)),)
    with pytest.raises(ValueError, match="Checkpoint"):
        model.run_function(6, plan)
    # A list keeps the old behaviour.
    _, _, record = model.run_function(6, ["air_temperature"])(model.state, model.params)
    assert record["air_temperature"].shape == (6, 25, 1, 1)


@pytest.mark.jax
def test_host_tracker_receives_pressure_level_slices(tmp_path):
    with planet_context("earth"):
        model = demo_column("jax", surface=False)
        tracker = Output("six_hourly_1d_plev300", ["northward_wind"],
                         [Sample(Every(hours=6)), PressureLevels([30000.0]),
                          SixHourly(Every(days=1))])
        snap = Output("snapshot_6h_plev300", ["northward_wind"],
                      [PressureLevels([30000.0]), Sample(Every(hours=6))])
        plan = OutputPlan(tmp_path, [tracker, snap])
        model.run(144, outputs=plan)
        plan.close()
    assert tracker.host.spec.dims == ("plev", "lat", "lon")
    assert [t for t, _ in tracker.host.seen] == [datetime(2000, 1, 1, h) for h in (6, 12, 18)] + [
        datetime(2000, 1, 2)]
    assert all(a.shape == (1, 1, 1) for _, a in tracker.host.seen)
    out = open_run(tmp_path)
    assert list(out[tracker.name]["n"]) == [4]
    np.testing.assert_allclose(np.stack([a for _, a in tracker.host.seen]),
                               out["snapshot_6h_plev300"]["northward_wind"].values,
                               rtol=1e-14)
    assert np.all(np.isfinite(out["snapshot_6h_plev300"]["northward_wind"].values))


@pytest.mark.jax
def test_gcm_daily_zonal_mean_is_finite(tmp_path):
    pytest.importorskip("gfs_dynamical_core.jax.pure_step",
                        reason="build_gcm(backend='jax') needs gfs_dynamical_core's pure step")
    from tests.test_build_gcm_jax import _gcm_state

    with planet_context("earth"):
        components = demo_components("earth", cork=True)
        state = _gcm_state("earth", components, nx=79, ny=40, nz=25)
        gcm = climt.build_gcm(state, timestep=timedelta(minutes=30),
                              tendency_components=components["tendency_components"],
                              backend="jax")
        tracker = Output("six_hourly_1d_plev300", ["northward_wind"],
                         [Sample(Every(hours=6)), PressureLevels([30000.0]),
                          SixHourly(Every(days=1))])
        plan = OutputPlan(tmp_path, [
            Output("time_mean_1d_zonal_mean", ["air_temperature"],
                   [ZonalMean(), Mean(Every(days=1))]),
            tracker])
        assert gcm.run(48, outputs=plan) is None
        plan.close()
    assert gcm.step_index == 48
    assert gcm.time == datetime(2000, 1, 2)
    out = open_run(tmp_path)
    zonal = out["time_mean_1d_zonal_mean"]["air_temperature"]
    assert zonal.shape == (1, 25, 40)
    assert zonal.dims == ("time", "mid_levels", "lat")
    assert zonal.attrs["cell_methods"] == "longitude: mean time: mean"
    assert np.all(np.isfinite(zonal.values))
    assert 150. < float(zonal.min()) and float(zonal.max()) < 330.
    np.testing.assert_array_equal(out["time_mean_1d_zonal_mean"]["n_samples"].values, [48])
    assert [t for t, _ in tracker.host.seen] == [datetime(2000, 1, 1, h) for h in (6, 12, 18)] + [
        datetime(2000, 1, 2)]
    assert all(a.shape == (1, 40, 79) for _, a in tracker.host.seen)


@pytest.mark.jax
def test_run_function_without_carry_on_an_advanced_model_is_refused():
    model = jax_column()
    model.run(6, outputs=["air_temperature"])
    f = model.run_function(6, OutputPlan(None, [Output("time_mean_1h", ["air_temperature"],
                                                       [Mean(Every(hours=1))])]))
    with pytest.raises(ValueError, match="carry"):
        f(model.state, model.params, None)


@pytest.mark.jax
def test_clear_plan_cache_recompiles_with_the_same_result():
    def run_once(model):
        plan = OutputPlan(None, [Output("time_mean_1h", ["air_temperature"],
                                        [Mean(Every(hours=1))])])
        model.run(6, outputs=plan)
        plan.close()
        return plan.results["time_mean_1h"][0][2]["air_temperature"]

    a, b = jax_column(), jax_column()
    first = run_once(a)
    run_once(b)
    assert b._plan_kernels
    b.clear_plan_cache()
    assert b._plan_kernels == {}
    # b is now one hour ahead of a; compare with a run from the same point.
    again_b = run_once(b)
    assert len(b._plan_kernels) == 1
    np.testing.assert_array_equal(again_b, run_once(a))
    assert first.shape == again_b.shape
