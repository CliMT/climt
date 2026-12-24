"""The steps of an ``Output``: transforms, time steps, host steps, and chains of
them.

The first half checks them on made-up fields; the second runs chains through the
builders, the sympl monitor and restarts, on the dry column of
tests/test_io_plan_numba.py (10-minute step).
"""
import pickle
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

import climt

pd = pytest.importorskip("pandas")
pytest.importorskip("pyarrow")
pytest.importorskip("zarr")

from climt._core.compile import ArraySpec  # noqa: E402
from climt.io import (  # noqa: E402
    Checkpoint, Derived, Every, GlobalMean, HostStep, Max, Mean, Min, Monthly, Output,
    OutputPlan, PressureLevels, Sample, TimeStep, Transform, ZonalMean, open_run)
from climt.io.output import BoundOutput  # noqa: E402
from tests.test_io_plan_numba import dry_column, dry_model, sympl_loop  # noqa: E402
from tests.test_io_restart import (  # noqa: E402
    BACKENDS, assert_stores_equal, cheap_column, load_checkpoint)

DIMS = ("mid_levels", "lat", "lon")
SHAPE = (6, 3, 4)
SPECS = {
    "northward_wind": ArraySpec("m s^-1", DIMS, SHAPE),
    "surface_temperature": ArraySpec("degK", DIMS[1:], SHAPE[1:]),
    "air_pressure": ArraySpec("Pa", DIMS, SHAPE),
    "latitude": ArraySpec("degrees_north", DIMS[1:], SHAPE[1:]),
}
LAT = np.repeat(np.array([[-60.0], [0.0], [60.0]]), 4, 1)
V = "northward_wind"
XPS = [np, pytest.param("jnp", marks=pytest.mark.jax)]


def _resolve(xp):
    if xp == "jnp":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
        import jax.numpy as jnp
        return jnp
    return xp


def _states(n):
    """``n`` states whose wind and pressure both change in time and space."""
    out = []
    for i in range(n):
        rng = np.random.default_rng(i)
        ps = 1e5 * (1 + 0.03 * rng.uniform(-1, 1, SHAPE[1:]))
        p = np.linspace(1.0, 0.1, SHAPE[0])[:, None, None] * ps
        out.append({V: rng.normal(0, 10, SHAPE), "air_pressure": p,
                    "surface_temperature": rng.normal(290, 5, SHAPE[1:]), "latitude": LAT})
    return out


def _at(v, p, target):
    """Reference: linear in log p, one column at a time."""
    out = np.empty(v.shape[1:])
    for j in np.ndindex(out.shape):
        column = (slice(None),) + j
        out[j] = np.interp(np.log(target), np.log(p[column])[::-1], v[column][::-1])
    return out


def _run(fields, steps, states, every=(), specs=SPECS, xp=np):
    """What an output writes at the end of ``states``, one model step each.
    ``every[j]`` is the period of time step ``j``, in model steps, for all but
    the last, which ends with the run."""
    bound = BoundOutput(Output("out", fields, steps), specs)
    carries = bound.init(xp)
    for i, state in enumerate(states):
        now = {k: xp.asarray(v) for k, v in state.items()}
        carries = bound.advance(carries, now, [(i + 1) % n == 0 for n in every] + [False], xp)
    out, _ = bound.emit(carries, now, xp)
    expected = bound.output_specs()
    assert {n: tuple(np.shape(v)) for n, v in out.items()} == {
        n: tuple(s.shape) for n, s in expected.items()}
    return {k: np.asarray(v) for k, v in out.items()}


HOUR, DAY = Every(hours=1), Every(days=1)


# -- time steps ---------------------------------------------------------------------
@pytest.mark.parametrize("xp", XPS)
@pytest.mark.parametrize("step, reference", [
    (Mean(DAY), np.mean), (Min(DAY), np.min), (Max(DAY), np.max)])
def test_time_steps(xp, step, reference):
    states = _states(5)
    out = _run([V], [step], states, xp=_resolve(xp))
    np.testing.assert_allclose(out[V], reference([s[V] for s in states], 0), rtol=1e-12)
    assert set(out) == {V, "n_samples"} and out["n_samples"] == 5


def test_sample_is_the_last_state():
    states = _states(3)
    out = _run([V], [Sample(DAY)], states)
    assert set(out) == {V}
    np.testing.assert_array_equal(out[V], states[-1][V])
    assert out[V] is not states[-1][V] and not np.shares_memory(out[V], states[-1][V])


@pytest.mark.parametrize("xp", XPS)
@pytest.mark.parametrize("cls", [Mean, Min, Max])
def test_nan_propagates_and_the_next_period_starts_clean(xp, cls):
    """A NaN sample makes the period NaN: a blow-up stays visible."""
    xp = _resolve(xp)
    bound = BoundOutput(Output("out", ["x"], [cls(DAY)]), {"x": ArraySpec("K", ("lat",), (2,))})
    carries = bound.init(xp)
    for v in ([280.0, 280.0], [np.nan, 281.0], [282.0, 282.0]):
        carries = bound.advance(carries, {"x": xp.asarray(v)}, [False], xp)
    out, carries = bound.emit(carries, None, xp)
    assert np.isnan(out["x"][0]) and np.isfinite(out["x"][1])
    assert int(out["n_samples"]) == 3 and "n_valid_x" not in out
    carries = bound.advance(carries, {"x": xp.asarray([279.0, 278.0])}, [False], xp)
    out, _ = bound.emit(carries, None, xp)
    np.testing.assert_array_equal(np.asarray(out["x"]), [279.0, 278.0])
    assert int(out["n_samples"]) == 1


@pytest.mark.parametrize("xp", XPS)
def test_a_constant_field_keeps_its_value(xp):
    """A tracker's coordinates must be the same bits after every period, short
    or full: xarray treats 87.159 and 87.159 + 1e-14 as two latitudes."""
    lat = np.random.default_rng(3).uniform(-90, 90, SHAPE[1:])
    states = [{**s, "latitude": lat} for s in _states(18)]
    for n in (18, 7):
        out = _run([V, "latitude"], [PressureLevels([50000]), Mean(DAY)], states[:n],
                   xp=_resolve(xp))
        np.testing.assert_array_equal(out["latitude"], lat)


# -- chains --------------------------------------------------------------------------
@pytest.mark.parametrize("xp", XPS)
def test_steps_run_in_the_order_written(xp):
    """[PressureLevels, Mean] averages on the pressure surface; [Mean,
    PressureLevels] averages on model levels and uses the mean pressure."""
    xp, states = _resolve(xp), _states(3)
    levels = PressureLevels([50000])
    first = _run([V], [levels, Mean(DAY)], states, xp=xp)
    second = _run([V], [Mean(DAY), levels], states, xp=xp)
    on_p = np.mean([_at(s[V], s["air_pressure"], 50000) for s in states], 0)
    on_model = _at(np.mean([s[V] for s in states], 0),
                   np.mean([s["air_pressure"] for s in states], 0), 50000)
    np.testing.assert_allclose(first[V][0], on_p, rtol=1e-11)
    np.testing.assert_allclose(second[V][0], on_model, rtol=1e-11)
    assert np.abs(on_p - on_model).max() > 1e-3    # the order matters here
    assert "n_valid_" + V in first and "n_valid_" + V not in second


@pytest.mark.parametrize("xp", XPS)
def test_periods_chain(xp):
    xp, states = _resolve(xp), _states(12)
    x = np.stack([s[V] for s in states])
    three = x.reshape((4, 3) + SHAPE)
    out = _run([V], [Mean(HOUR), Max(DAY)], states, every=(3,), xp=xp)
    np.testing.assert_allclose(out[V], three.mean(1).max(0), rtol=1e-12)
    assert out["n_samples"] == 4
    out = _run([V], [Max(HOUR), Mean(DAY)], states, every=(3,), xp=xp)
    np.testing.assert_allclose(out[V], three.max(1).mean(0), rtol=1e-12)
    out = _run([V], [Mean(HOUR), Sample(Every(hours=2)), Min(DAY)], states, every=(3, 6), xp=xp)
    np.testing.assert_allclose(out[V], three.mean(1)[1::2].min(0), rtol=1e-12)
    out = _run([V], [Sample(HOUR), Mean(DAY)], states, every=(3,), xp=xp)
    np.testing.assert_allclose(out[V], x[2::3].mean(0), rtol=1e-12)
    out = _run([V], [Mean(HOUR), Mean(Every(hours=2)), Mean(DAY)], states, every=(3, 6), xp=xp)
    np.testing.assert_allclose(out[V], x.mean(0), rtol=1e-11, atol=1e-13)


def test_max_before_pressure_levels_uses_the_mean_pressure():
    states = _states(4)
    out = _run([V], [Max(DAY), PressureLevels([50000])], states)
    expected = _at(np.max([s[V] for s in states], 0),
                   np.mean([s["air_pressure"] for s in states], 0), 50000)
    np.testing.assert_allclose(out[V][0], expected, rtol=1e-12)


def test_needed_fields_go_through_a_mean_over_longitude():
    """After a zonal mean the interpolation uses the zonal-mean pressure."""
    s, = _states(1)
    out = _run([V], [ZonalMean(), PressureLevels([50000]), Sample(DAY)], [s])
    expected = _at(s[V].mean(-1), s["air_pressure"].mean(-1), 50000)
    np.testing.assert_allclose(out[V][0], expected, rtol=1e-12)


class ZonalAnomaly(Transform):
    def apply(self, field, xp):
        return field - field.mean(axis=-1, keepdims=True)


@pytest.mark.parametrize("xp", XPS)
def test_needed_fields_skip_a_step_that_keeps_the_dimensions(xp):
    """An anomaly is of the field, not of the pressure or the latitude that a
    later step reads."""
    s, = _states(1)
    anomaly = s[V] - s[V].mean(-1, keepdims=True)
    out = _run([V], [ZonalAnomaly(), PressureLevels([50000]), Sample(DAY)], [s],
               xp=_resolve(xp))
    np.testing.assert_allclose(out[V][0], _at(anomaly, s["air_pressure"], 50000), rtol=1e-10)

    class Squared(Transform):
        def apply(self, field, xp):
            return field ** 2

    out = _run([V], [Squared(), GlobalMean(), Sample(DAY)], [s], xp=_resolve(xp))
    np.testing.assert_allclose(out[V], np.average((s[V] ** 2).mean(-1), axis=1,
                                                  weights=np.cos(np.deg2rad(LAT[:, 0]))),
                               rtol=1e-12)


def test_an_output_field_and_a_needed_field_of_one_name():
    s, = _states(1)
    out = _run(["air_pressure"], [ZonalAnomaly(), PressureLevels([50000]), Sample(DAY)], [s])
    p = s["air_pressure"]
    np.testing.assert_allclose(out["air_pressure"][0],
                               _at(p - p.mean(-1, keepdims=True), p, 50000), atol=1e-8)


def test_derived_field_is_averaged_after_it_is_computed():
    eddy = Derived("eddy", "m2 s^-2", DIMS, [V], lambda xp, northward_wind: northward_wind ** 2)
    states = _states(3)
    out = _run([eddy], [Mean(DAY)], states)
    np.testing.assert_allclose(out["eddy"], np.mean([s[V] ** 2 for s in states], 0), rtol=1e-13)


@pytest.mark.parametrize("xp", XPS)
def test_below_the_surface(xp):
    """A pressure a column reaches in two samples of three: their mean, and a
    count of 2.  Never: NaN and 0.  Each field has its own count."""
    xp, states = _resolve(xp), _states(3)
    for i, s in enumerate(states):
        s["air_pressure"] = np.broadcast_to(
            np.linspace(100000, 10000, 6)[:, None, None], SHAPE).copy()
        s["air_pressure"][:, 1, 1] *= 0.7                  # never reaches 850 hPa
    states[1]["air_pressure"][:, 0, 0] *= 0.8              # not in this sample
    states[2]["surface_temperature"][0, 0] = np.nan
    out = _run([V, "surface_temperature"], [PressureLevels([85000]), Mean(DAY)], states, xp=xp)
    expected = np.mean([_at(states[i][V], states[i]["air_pressure"], 85000)[0, 0]
                        for i in (0, 2)])
    np.testing.assert_allclose(out[V][0, 0, 0], expected, rtol=1e-12)
    n = out["n_valid_" + V][0]
    assert n[0, 0] == 2 and n[1, 1] == 0 and np.isnan(out[V][0, 1, 1])
    assert np.isnan(out[V]).sum() == 1 and out["n_samples"] == 3
    assert out["n_valid_surface_temperature"][0, 0] == 2
    # The next period of a chain ignores that NaN too, and its count is of means.
    out = _run([V], [PressureLevels([85000]), Mean(HOUR), Max(DAY)], states, every=(3,), xp=xp)
    np.testing.assert_allclose(out[V][0, 0, 0], expected, rtol=1e-12)
    assert out["n_valid_" + V][0, 0, 0] == 1 and out["n_valid_" + V][0, 1, 1] == 0


@pytest.mark.parametrize("cls", [Min, Max])
def test_extremes_on_pressure_levels_count_valid_samples(cls):
    states = _states(3)
    states[2][V][:, 1, 2] = np.nan
    out = _run([V], [PressureLevels([50000.0]), cls(DAY)], states)
    n = out["n_valid_" + V]
    assert n[0, 1, 2] == 2 and n[0, 0, 0] == 3
    two = [_at(s[V], s["air_pressure"], 50000)[1, 2] for s in states[:2]]
    np.testing.assert_allclose(out[V][0, 1, 2], (min if cls is Min else max)(two), rtol=1e-12)


def test_one_nan_column_makes_the_global_mean_nan():
    s, = _states(1)
    s[V][:, 1, 2] = np.nan
    assert np.isnan(_run([V], [GlobalMean(), Mean(DAY)], [s])[V]).all()


# -- your own steps --------------------------------------------------------------------
class Variance(TimeStep):
    """The variance over each period (Welford)."""

    def init(self, specs, xp):
        return {k + n: xp.zeros(s.shape) for n, s in specs.items() for k in ("mean:", "m2:")} | {
            "count": xp.zeros(())}

    def update(self, carry, fields, xp):
        n = carry["count"] + 1
        new = {"count": n}
        for name, v in fields.items():
            d = v - carry["mean:" + name]
            new["mean:" + name] = carry["mean:" + name] + d / n
            new["m2:" + name] = carry["m2:" + name] + d * (v - new["mean:" + name])
        return new

    def output_specs(self, specs):
        return {n + "_variance": ArraySpec(f"({s.units})^2", s.dims, s.shape)
                for n, s in specs.items()}

    def value(self, carry, xp):
        return {k[3:] + "_variance": v / carry["count"] for k, v in carry.items()
                if k.startswith("m2:")}


@pytest.mark.parametrize("xp", XPS)
def test_your_own_time_step(xp):
    xp, states = _resolve(xp), _states(12)
    x = np.stack([s[V] for s in states])
    out = _run([V], [Variance(DAY)], states, xp=xp)
    np.testing.assert_allclose(out[V + "_variance"], x.var(0), rtol=1e-11)
    # Inside a chain, before a step that needs the pressure.
    out = _run([V], [Variance(HOUR), Mean(DAY), PressureLevels([50000])], states, every=(4,),
               xp=xp)
    p = np.stack([s["air_pressure"] for s in states])
    np.testing.assert_allclose(out[V + "_variance"][0],
                               _at(x.reshape((3, 4) + SHAPE).var(1).mean(0), p.mean(0), 50000),
                               rtol=1e-11)


def test_a_time_step_that_changes_the_shape_must_say_so():
    class Total(Mean):
        def value(self, carry, xp):
            return {n: v.sum() for n, v in super().value(carry, xp).items()}

    with pytest.raises(ValueError, match="Total.*output_specs"):
        _run([V], [Total(DAY)], _states(2))


class Tropics(Transform):
    """Mean over the latitudes within ``width`` degrees of the equator."""

    requires = ("latitude",)

    def __init__(self, width):
        self.width = width

    def spec(self, spec):
        return ArraySpec(spec.units, spec.dims[:-2] + spec.dims[-1:],
                         spec.shape[:-2] + spec.shape[-1:])

    def apply(self, field, xp, latitude):
        weight = xp.where(xp.abs(latitude) < self.width, 1.0, 0.0)
        return (field * weight).sum(-2) / weight.sum(-2)


def test_your_own_transform_that_needs_a_field_and_drops_a_dimension():
    s, = _states(1)
    out = _run([V], [Tropics(30.0), Sample(DAY)], [s])
    np.testing.assert_allclose(out[V], s[V][:, 1], rtol=1e-14)
    assert Tropics(30.0).signature() != Tropics(20.0).signature()


# -- declaration ------------------------------------------------------------------------
class Tracker(HostStep):
    pass


def test_signatures():
    levels, mean = PressureLevels([30000]), Mean(Every(hours=3))
    chains = [[levels, mean, Tracker(Monthly())], [mean, levels, Tracker(Monthly())],
              [levels, Mean(HOUR), Tracker(Monthly())], [Tracker(Monthly())],
              [PressureLevels([25000]), mean, Tracker(Monthly())], [levels, mean]]
    outs = [Output("o", [V], c) for c in chains]
    assert len({o.signature() for o in outs}) == len(outs)
    again = Output("o", [V], [PressureLevels([30000]), Mean(Every(hours=3)), Tracker(Monthly())])
    assert again.signature() == outs[0].signature()
    # What a step remembers in private attributes is not a setting.
    step = ZonalAnomaly()
    before = step.signature()
    step._cache = 3
    assert step.signature() == before


def test_cell_methods_follow_the_order():
    o = Output("o", ["surface_temperature"], [Mean(DAY), GlobalMean(), Max(Monthly())])
    assert o.cell_methods() == "time: mean (comment: over 1d) area: mean time: maximum"
    assert Output("o", [V], [ZonalMean(), Sample(HOUR)]).cell_methods() == "longitude: mean"


@pytest.mark.parametrize("steps, match", [
    ([PressureLevels([50000])], "when to write"),
    ([], "when to write"),
    ([Mean(Every(hours=3)), Mean(Every(hours=4))], r"Mean\(Every\(4h\)\) cannot follow.*multiple"),
    ([Mean(Every(days=5)), Max(Monthly())], "divide a day"),
    ([Mean(Monthly()), Max(DAY)], "last period"),
    ([Mean(Monthly()), Tracker(Monthly())], "last period"),
    ([Mean(Every(hours=3)), Tracker(HOUR)], "multiple"),
    ([Tracker(Monthly()), ZonalMean()], "must be the last step"),
    ([PressureLevels([50000]), PressureLevels([30000]), Mean(DAY)], "one PressureLevels"),
])
def test_refused_chains(steps, match):
    with pytest.raises(ValueError, match="bad.*" + match):
        Output("bad", [V], steps)


def test_refused_declarations():
    class NoPeriod(Mean):
        def __init__(self):
            pass

    for args, match in [
            (("o", "air_temperature", [Mean(DAY)]), "fields must be a list"),
            (("o", [V], Mean(DAY)), "steps must be a list"),
            (("o", [V], [ZonalMean, Mean(DAY)]), r"write ZonalMean\(...\)"),
            (("o", [V], [Mean(DAY), DAY]), "not a step"),
            (("o", [V, 3], [Mean(DAY)]), "a name or a Derived"),
            (("o", [V], [NoPeriod()]), r"super\(\).__init__")]:
        with pytest.raises(TypeError, match=match):
            Output(*args)
    for args, match in [(("a/b", [V], [Mean(DAY)]), "separator"), (("", [V], [Mean(DAY)]), "name"),
                        (("o", [], [Mean(DAY)]), "no fields"),
                        (("o", [V, V], [Mean(DAY)]), "twice")]:
        with pytest.raises(ValueError, match=match):
            Output(*args)
    with pytest.raises(TypeError, match="Mean needs a period"):
        Mean(timedelta(hours=3))
    with pytest.raises(TypeError, match=r"Output\(name, fields, steps\)"):
        OutputPlan(None, [Mean(DAY)])


def test_a_step_that_does_not_fit_names_output_and_field():
    with pytest.raises(ValueError, match="bad.*surface_temperature.*lon"):
        BoundOutput(Output("bad", ["surface_temperature"], [ZonalMean(), GlobalMean(), Mean(DAY)]),
                    SPECS)


# -- through the builders ------------------------------------------------------------
START = datetime(2000, 1, 1)
DT = timedelta(minutes=10)
T = "air_temperature"


@pytest.fixture(autouse=True)
def restore_backend():
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    try:
        yield
    finally:
        sympl.set_backend(previous)


class Records(HostStep):
    """Emits the times and values of the samples it was given."""

    def init(self, specs):
        self.specs = specs
        return []

    def update(self, carry, fields, time):
        return carry + [(time, np.array(fields[T]))]

    def emit(self, carry, time):
        return pd.DataFrame({"at": [t for t, _ in carry],
                             "t": [a.ravel().tolist() for _, a in carry]}), []


def _records(plan, name="rec"):
    """``(times, values)`` of every sample a ``Records`` emitted."""
    df = pd.concat([df for _, _, df in plan.results[name]], ignore_index=True)
    return [t.to_pydatetime() for t in df["at"]], np.array(df["t"].tolist())


def _every_step(*before):
    return Output("steps", [T], [*before, Sample(Every(minutes=10))])


def _steps(plan):
    return np.stack([a[T].ravel() for _, _, a in plan.results["steps"]])


def _hours(*hours):
    return [START + timedelta(hours=h) for h in hours]


def test_a_host_step_gets_the_three_hourly_means():
    """The request: a tracker fed the 3-hourly mean at one pressure."""
    model = dry_model()
    levels, records = PressureLevels([50000]), Records(Every(hours=12))
    plan = OutputPlan(None, [Output("rec", [T], [levels, Mean(Every(hours=3)), records]),
                             _every_step(levels)],
                      max_stretch=timedelta(hours=2))     # cuts inside every period
    model.run(144, outputs=plan)
    plan.close()
    times, got = _records(plan)
    assert times == _hours(*range(3, 25, 3))
    assert set(records.specs) == {T} and records.specs[T].dims == ("plev", "lat", "lon")
    steps = _steps(plan)
    np.testing.assert_allclose(got, steps.reshape(8, 18, -1).mean(1), rtol=1e-13)
    assert not np.allclose(got, steps[17::18], rtol=1e-7)   # not the sampled values


def test_chains_in_the_store(tmp_path):
    model = dry_model()
    plan = OutputPlan(tmp_path, [
        Output("max_of_means", [T], [Mean(Every(hours=3)), Max(Every(hours=12))]),
        Output("mean_then_levels", [T], [Mean(Every(hours=12)), PressureLevels([50000])]),
        _every_step()])
    model.run(144, outputs=plan)
    plan.close()
    out = open_run(tmp_path)
    steps = out["steps"][T].values.reshape(2, 4, 18, -1)
    got = out["max_of_means"]
    np.testing.assert_allclose(got[T].values.reshape(2, -1), steps.mean(2).max(1), rtol=1e-13)
    np.testing.assert_array_equal(got["n_samples"].values, [4, 4])
    assert got[T].attrs["cell_methods"] == "time: mean (comment: over 3h) time: maximum"
    assert pd.Timestamp(got["time_bnds"].values[1, 0]) == START + timedelta(hours=12)
    levels = out["mean_then_levels"]
    assert levels[T].dims == ("time", "plev", "lat", "lon")
    np.testing.assert_array_equal(levels["plev"].values, [50000.0])
    np.testing.assert_array_equal(levels["n_samples"].values, [72, 72])


def test_a_run_that_starts_inside_a_period():
    """From 01:00, 3-hour periods: the first has the 2 hours to 03:00."""
    model = dry_model(START + timedelta(hours=1))
    plan = OutputPlan(None, [
        Output("rec", [T], [Mean(Every(hours=3)), Records(Every(hours=6))]), _every_step()])
    model.run(30, outputs=plan)
    plan.close()
    times, got = _records(plan)
    assert times == _hours(3, 6)
    steps = _steps(plan)
    np.testing.assert_allclose(got, [steps[:12].mean(0), steps[12:].mean(0)], rtol=1e-13)


def test_two_runs_with_one_plan_equal_one_run():
    results = []
    for pieces in ((36,), (5, 20, 11)):
        model = dry_model()
        plan = OutputPlan(None, [
            Output("rec", [T], [Mean(Every(hours=3)), Records(Every(hours=6))]),
            Output("max", [T], [Mean(Every(hours=3)), Max(Every(hours=6))])])
        for n in pieces:
            model.run(n, outputs=plan)
        plan.close()
        results.append((_records(plan)[1], plan.results["max"][0][2][T]))
    for a, b in zip(*results):
        np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("before", [
    [Mean(Every(hours=3))], [Mean(Every(minutes=30)), Mean(Every(hours=3))]])
def test_emit_partial_ends_the_open_periods(before):
    """Stopped at 04:00: the open period (03:00 to 04:00) reaches the output."""
    model = dry_model()
    plan = OutputPlan(None, [
        Output("rec", [T], [*before, Records(Every(hours=6))]),
        Output("mean", [T], [*before, Mean(Every(hours=6))]), _every_step()])
    model.run(24, outputs=plan)
    plan.close(emit_partial=True)
    times, got = _records(plan)
    assert times == _hours(3, 4)
    steps = _steps(plan)
    periods = [steps[:18].mean(0), steps[18:].mean(0)]
    np.testing.assert_allclose(got, periods, rtol=1e-13)
    (_, bounds, mean), = plan.results["mean"]
    assert bounds == (START, START + timedelta(hours=4))
    assert int(mean["n_samples"]) == 2
    np.testing.assert_allclose(mean[T].ravel(), np.mean(periods, 0), rtol=1e-13)
    assert len(plan.results["steps"]) == 24         # a Sample adds nothing at close


def test_emit_partial_writes_nothing_without_a_sample():
    """Stopped at 07:00, after the 06:00 output and before the next sample: the
    values of the period that ended at 06:00 must not be written again."""
    model = dry_model()
    plan = OutputPlan(None, [
        Output("mean", [T], [Sample(Every(hours=2)), Mean(Every(hours=6))])])
    model.run(42, outputs=plan)
    plan.close(emit_partial=True)
    (t, _, _), = plan.results["mean"]
    assert t == START + timedelta(hours=6)


class Needs(ZonalMean):
    requires = ("sea_ice_thickness",)


def test_missing_field_of_a_step_names_the_output():
    plan = OutputPlan(None, [Output("needy", [T], [Needs(), Mean(HOUR)])])
    with pytest.raises(KeyError, match="needy: sea_ice_thickness is not in the model"):
        dry_model().run(6, outputs=plan)


def _loop_plan():
    return OutputPlan(None, [
        Output("rec", [T], [PressureLevels([50000]), Mean(Every(hours=3)),
                            Records(Every(hours=6))]),
        Output("max", [T], [Mean(HOUR), Max(Every(hours=6))])])


def test_monitor_matches_the_built_model():
    built, looped = _loop_plan(), _loop_plan()
    dry_model().run(80, outputs=built)
    state, kwargs = dry_column()
    sympl_loop(state, kwargs, 80, looped.monitor(DT))
    for plan in (built, looped):
        plan.close(emit_partial=True)
    (ta, a), (tb, b) = _records(built), _records(looped)
    assert ta == tb and len(ta) == 5
    np.testing.assert_allclose(a, b, rtol=1e-12)
    assert len(built.results["max"]) == len(looped.results["max"]) == 3
    for (t, bnd, x), (u, bnd2, y) in zip(built.results["max"], looped.results["max"]):
        assert (t, bnd) == (u, bnd2)
        np.testing.assert_allclose(x[T], y[T], rtol=1e-12)


def test_monitor_store_that_raises_leaves_the_carries_alone():
    """The carries must not run ahead of the plan's step count."""
    plan = _loop_plan()
    monitor = plan.monitor(DT)
    state, kwargs = dry_column()
    sympl_loop(state, kwargs, 7, monitor)
    before = pickle.dumps(plan.carries)

    def fails(*args, **kwargs):
        raise RuntimeError("host")

    plan.host_step = fails
    state["time"] = START + 8 * DT
    with pytest.raises(RuntimeError, match="host"):
        monitor.store(state)
    assert pickle.dumps(plan.carries) == before and plan.steps_since_cut == 7


# -- restarts and JAX: the moist column of tests/test_io_restart.py (30-minute step) ------
def _moist_entries():
    return [
        Output("rec", [T], [PressureLevels([50000]), Mean(Every(hours=3)),
                            Records(Every(hours=12))]),
        Output("max", [T], [Mean(Every(hours=3)), PressureLevels([85000, 50000]),
                            Max(Every(hours=12))]),
        Output("nested", ["specific_humidity"],
               [Sample(HOUR), Mean(Every(hours=2)), Mean(Every(hours=6)), ZonalMean(),
                Mean(Every(hours=12))]),
        Output("variance", [T], [Variance(Every(hours=6)), Max(Every(hours=12)),
                                 PressureLevels([50000])])]


def _moist_plan(root, resume=None):
    return OutputPlan(root, _moist_entries() + [Checkpoint(Every(hours=4))], resume=resume)


@pytest.mark.parametrize("backend", BACKENDS)
def test_resume_inside_a_period_equals_uninterrupted(tmp_path, backend):
    end = START + timedelta(days=1)
    model = cheap_column(backend)
    plan = _moist_plan(tmp_path / "a")
    model.run_until(end, outputs=plan)
    plan.close()

    # Killed at 10:00: the newest checkpoint is at 08:00, two hours into the
    # period that ends at 09:00.
    model = cheap_column(backend)
    model.run_until(START + timedelta(hours=10), outputs=_moist_plan(tmp_path / "b"))
    saved = load_checkpoint(tmp_path / "b", "ckpt-2000-01-01T08:00:00")["device"]
    assert int(saved["rec/0"]["n"]) == 4 and int(saved["rec/0"]["closed"]) == 0
    model = cheap_column(backend)
    plan = _moist_plan(tmp_path / "b", resume="latest")
    model.run_until(end, outputs=plan)
    plan.close()
    assert_stores_equal(tmp_path / "a", tmp_path / "b")
    out = open_run(tmp_path / "a")
    assert len(out["rec"]) == 8 and out["max"].sizes["time"] == 2
    np.testing.assert_array_equal(out["nested"]["n_samples"].values, [2, 2])


def test_a_checkpoint_of_the_old_format_says_what_to_do(tmp_path):
    model = cheap_column("numba")
    plan = _moist_plan(tmp_path)
    model.run_until(START + timedelta(hours=4), outputs=plan)
    path = tmp_path / "checkpoints" / "ckpt-2000-01-01T04:00:00" / "checkpoint.pkl"
    saved = pickle.loads(path.read_bytes())
    path.write_bytes(pickle.dumps({**saved, "format": 1}))
    model = cheap_column("numba")
    with pytest.raises(ValueError, match="format 1.*the climt that started it"):
        model.run(1, outputs=_moist_plan(tmp_path, resume="latest"))
    assert model.step_index == 0


@pytest.mark.jax
def test_jax_matches_numba():
    pytest.importorskip("jax")
    plans = []
    for backend in ("numba", "jax"):
        plan = OutputPlan(None, _moist_entries())
        cheap_column(backend).run(41, outputs=plan)
        plan.close(emit_partial=True)
        plans.append(plan)
    (ta, a), (tb, b) = (_records(p) for p in plans)
    assert ta == tb == _hours(3, 6, 9, 12, 15, 18, 20.5)
    np.testing.assert_allclose(a, b, rtol=1e-8)
    for name in ("max", "nested", "variance"):
        x, y = (p.results[name] for p in plans)
        assert [r[:2] for r in x] == [r[:2] for r in y] and len(x) == 2
        for (_, _, u), (_, _, v) in zip(x, y):
            assert set(u) == set(v)
            for k in u:
                np.testing.assert_allclose(u[k], v[k], rtol=1e-6, atol=1e-12, err_msg=k)


@pytest.mark.jax
def test_only_the_means_cross_to_the_host():
    jax = pytest.importorskip("jax")
    from climt.io._jax import bind_plan, make_stretch_kernel
    model = cheap_column("jax")
    plan = OutputPlan(None, _moist_entries()[:1])
    statics = bind_plan(model, plan)
    stretch, = plan.stretches(model.time, 0, 24)
    assert stretch.host_samples == {"rec": 4}
    kernel = make_stretch_kernel(model._step, plan, 24, stretch.host_samples, statics,
                                 emits=stretch.emits)
    *_, buffers, _ = jax.eval_shape(kernel, model.state, model.params, model._carry,
                                    plan.carries, 0)
    assert {k: v.shape for k, v in buffers["rec"].items()} == {T: (4, 1, 1, 1)}


@pytest.mark.jax
def test_gradient_through_a_chain():
    """Equal periods: the mean of the means is the mean, and so is its gradient."""
    jax = pytest.importorskip("jax")
    model = cheap_column("jax")
    plan = OutputPlan(None, [
        Output("plain", [T], [Mean(Every(hours=4))]),
        Output("chain", [T], [Mean(HOUR), Mean(Every(hours=4))])])
    f = model.run_function(8, plan)

    def loss(t, name):
        _, _, emitted = f({**model.state, T: t}, model.params, None)
        return (emitted[name][T] ** 2).sum()

    a, b = (np.asarray(jax.grad(loss)(model.state[T], n)) for n in ("plain", "chain"))
    assert np.abs(a).max() > 1.0 and np.isfinite(a).all()
    np.testing.assert_allclose(b, a, rtol=1e-10, atol=1e-9)


class WindTracker(HostStep):
    def init(self, specs):
        return []

    def update(self, carry, fields, time):
        return carry + [(time, fields)]

    def emit(self, carry, time):
        self.seen = carry
        return None, []


@pytest.mark.jax
def test_gcm_tracker_gets_three_hourly_mean_wind_at_300_hpa():
    pytest.importorskip("jax")
    pytest.importorskip("gfs_dynamical_core.jax.pure_step",
                        reason="build_gcm(backend='jax') needs gfs_dynamical_core's pure step")
    from tests.column_demo_cases import demo_components
    from tests.jax_cases import planet
    from tests.test_build_gcm_jax import _gcm_state

    with planet("earth"):
        components = demo_components("earth", cork=False)
        state = _gcm_state("earth", components, nx=79, ny=40, nz=25)
        latitude = np.array(state["latitude"].values)
        gcm = climt.build_gcm(state, timestep=timedelta(minutes=30),
                              tendency_components=components["tendency_components"],
                              backend="jax")
        levels, tracker = PressureLevels([30000]), WindTracker(Every(hours=6))
        plan = OutputPlan(None, [
            Output("rwp", [V, "latitude"], [levels, Mean(Every(hours=3)), tracker]),
            Output("steps", [V], [levels, Sample(Every(minutes=30))])])
        gcm.run(12, outputs=plan)
        plan.close()
    steps = np.stack([a[V] for _, _, a in plan.results["steps"]])
    assert steps.shape == (12, 1, 40, 79) and np.ptp(steps) > 1e-3
    assert len(tracker.seen) == 2
    for w, (_, fields) in enumerate(tracker.seen):
        np.testing.assert_allclose(fields[V], steps[6 * w:6 * w + 6].mean(0),
                                   rtol=1e-12, atol=1e-13)
        np.testing.assert_array_equal(fields["latitude"], latitude)
