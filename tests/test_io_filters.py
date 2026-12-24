"""``filters=``: transforms and window means chained in front of an analysis.

The first half checks the chain on made-up fields; the second runs it through
the builders, the sympl monitor and restarts, on the dry column of
tests/test_io_plan_numba.py (10-minute step).
"""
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
    Checkpoint, Derived, Every, GlobalMean, HostAnalysis, Mean, Monthly, OutputPlan,
    PressureLevels, Snapshot, TimeMax, TimeMean, ZonalMean, open_run)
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
XPS = [np, pytest.param("jnp", marks=pytest.mark.jax)]


def _resolve(xp):
    if xp == "jnp":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
        import jax.numpy as jnp
        return jnp
    return xp


def _samples(n, bottom=100000.0):
    """``n`` states whose wind and pressure both change in time and space."""
    out = []
    for i in range(n):
        rng = np.random.default_rng(i)
        ps = bottom * (1 + 0.03 * rng.uniform(-1, 1, SHAPE[1:]))
        p = np.linspace(1.0, 0.1, SHAPE[0])[:, None, None] * ps
        out.append({"northward_wind": rng.normal(0, 10, SHAPE), "air_pressure": p,
                    "surface_temperature": rng.normal(290, 5, SHAPE[1:]),
                    "latitude": np.repeat(np.array([[-60.0], [0.0], [60.0]]), 4, 1)})
    return out


def _at(v, p, target):
    """Reference: linear in log p, one column at a time."""
    out = np.empty(v.shape[1:])
    for j in np.ndindex(out.shape):
        column = (slice(None),) + j
        out[j] = np.interp(np.log(target), np.log(p[column])[::-1], v[column][::-1])
    return out


def _windows(analysis, states, per_window, xp):
    """The output of every window of a chain with one ``Mean``, as the plan
    would compute it: ``[fields the analysis sees]``."""
    chain = analysis.bind_filters(SPECS)
    end = len(analysis.filters)
    at, = analysis.chain.windows
    carry, out = chain.window_init(0, xp), []
    for i, s in enumerate(states):
        fields = {k: xp.asarray(v) for k, v in s.items()}
        values = chain.run(chain.source(analysis.raw_values(fields, xp), fields), 0, at, xp)
        closes = (i + 1) % per_window == 0
        carry = chain.window_add(0, carry, values, closes, xp)
        if closes:
            seen = chain.run(chain.window_mean(0, carry, xp), at + 1, end, xp)
            out.append({k: np.asarray(v) for k, v in seen.items()})
    return out


# -- the chain ------------------------------------------------------------------
@pytest.mark.parametrize("xp", XPS)
def test_filters_run_in_the_order_written(xp):
    """[PressureLevels, Mean] averages on the pressure surface; [Mean,
    PressureLevels] averages on model levels and uses the mean pressure."""
    xp = _resolve(xp)
    states = _samples(6)
    levels, mean = PressureLevels([50000]), Mean(Every(hours=3))
    first = _windows(TimeMean(["northward_wind"], emit=Every(days=1),
                              filters=[levels, mean]), states, 3, xp)
    second = _windows(TimeMean(["northward_wind"], emit=Every(days=1),
                               filters=[mean, levels]), states, 3, xp)
    assert len(first) == len(second) == 2
    for w in range(2):
        part = states[3 * w:3 * w + 3]
        on_p = np.mean([_at(s["northward_wind"], s["air_pressure"], 50000) for s in part], 0)
        on_model = _at(np.mean([s["northward_wind"] for s in part], 0),
                       np.mean([s["air_pressure"] for s in part], 0), 50000)
        assert set(first[w]) == {"northward_wind"}
        np.testing.assert_allclose(first[w]["northward_wind"][0], on_p, rtol=1e-11)
        np.testing.assert_allclose(second[w]["northward_wind"][0], on_model, rtol=1e-11)
        assert np.abs(on_p - on_model).max() > 1e-3    # the order matters here


@pytest.mark.parametrize("cls", [TimeMean, TimeMax])
def test_levels_and_reduce_are_a_chain(cls):
    levels, zonal = PressureLevels([85000, 50000]), ZonalMean()
    fields = ["northward_wind", "surface_temperature"]
    old = cls(fields, emit=Monthly(), levels=levels, reduce=zonal)
    new = cls(fields, emit=Monthly(), filters=[levels, zonal])
    assert old.output_specs(SPECS) == new.output_specs(SPECS)
    a, b = old.init(SPECS, np), new.init(SPECS, np)
    for s in _samples(4):
        a, b = old.update(a, s, np), new.update(b, s, np)
    a, b = old.emit(a, {}, np)[0], new.emit(b, {}, np)[0]
    assert set(a) == set(b)
    for k in a:
        np.testing.assert_array_equal(a[k], b[k], err_msg=k)


def test_support_fields_go_through_the_chain():
    """After a zonal mean the interpolation uses the zonal-mean pressure."""
    s, = _samples(1)
    a = Snapshot(["northward_wind"], emit=Every(hours=1),
                 filters=[ZonalMean(), PressureLevels([50000])])
    assert a.output_specs(SPECS)["northward_wind"].dims == ("plev", "lat")
    out, _ = a.emit(a.init(SPECS, np), s, np)
    expected = _at(s["northward_wind"].mean(-1), s["air_pressure"].mean(-1), 50000)
    np.testing.assert_allclose(out["northward_wind"][0], expected, rtol=1e-12)


def test_derived_field_is_averaged_after_it_is_computed():
    flux = Derived("eddy", "m2 s^-2", DIMS, ["northward_wind"],
                   lambda xp, northward_wind: northward_wind ** 2)
    states = _samples(3)
    out, = _windows(TimeMean([flux], emit=Every(days=1), filters=[Mean(Every(hours=3))]),
                    states, 3, np)
    np.testing.assert_allclose(out["eddy"],
                               np.mean([s["northward_wind"] ** 2 for s in states], 0),
                               rtol=1e-13)


@pytest.mark.parametrize("xp", XPS)
def test_window_mean_on_levels_uses_the_valid_samples(xp):
    """A target below the surface in one sample of three: the mean of the other
    two.  Never valid: NaN.  Without PressureLevels NaN propagates."""
    xp = _resolve(xp)
    states = _samples(3)
    for i, s in enumerate(states):
        s["air_pressure"] = np.broadcast_to(
            np.linspace(100000, 10000, 6)[:, None, None], SHAPE).copy()
        s["air_pressure"][:, 1, 1] *= 0.7                  # never reaches 850 hPa
        if i == 1:
            s["air_pressure"][:, 0, 0] *= 0.8              # not in this sample
    a = TimeMean(["northward_wind"], emit=Every(days=1),
                 filters=[PressureLevels([85000]), Mean(Every(hours=3))])
    v = _windows(a, states, 3, xp)[0]["northward_wind"][0]
    expected = np.mean([_at(states[i]["northward_wind"], states[i]["air_pressure"], 85000)[0, 0]
                        for i in (0, 2)])
    np.testing.assert_allclose(v[0, 0], expected, rtol=1e-12)
    assert np.isnan(v[1, 1]) and np.isfinite(np.delete(v.ravel(), 5)).all()

    states[1]["northward_wind"][2, 0, 0] = np.nan
    b = TimeMean(["northward_wind"], emit=Every(days=1), filters=[Mean(Every(hours=3))])
    v = _windows(b, states, 3, xp)[0]["northward_wind"]
    assert np.isnan(v[2, 0, 0]) and np.isnan(v).sum() == 1


@pytest.mark.parametrize("xp", XPS)
def test_a_window_starts_clean(xp):
    xp = _resolve(xp)
    states = _samples(6)
    states[0]["northward_wind"][:] = np.nan
    a = TimeMean(["northward_wind"], emit=Every(days=1), filters=[Mean(Every(hours=3))])
    first, second = _windows(a, states, 3, xp)
    assert np.isnan(first["northward_wind"]).all()
    np.testing.assert_allclose(second["northward_wind"],
                               np.mean([s["northward_wind"] for s in states[3:]], 0),
                               rtol=1e-13, atol=1e-13)


@pytest.mark.parametrize("xp", XPS)
def test_a_constant_field_keeps_its_value(xp):
    """A tracker's coordinates must be the same bits after every window, short
    or full: xarray treats 87.159 and 87.159 + 1e-14 as two latitudes."""
    xp = _resolve(xp)
    lat = np.random.default_rng(3).uniform(-90, 90, SHAPE[1:])
    states = [{**s, "latitude": lat} for s in _samples(18)]
    a = Tracker(["northward_wind", "latitude"], emit=Every(days=1),
                filters=[PressureLevels([50000]), Mean(Every(hours=3))])
    for per_window in (18, 7):
        for out in _windows(a, states, per_window, xp):
            np.testing.assert_array_equal(out["latitude"], lat)


# -- declaration ------------------------------------------------------------------
def test_names_and_signatures_without_filters_are_unchanged():
    """Stores and checkpoints already written must still resume."""
    a = TimeMean(["x"], emit=Monthly(), sample=Every(hours=1),
                 levels=PressureLevels([85000, 30000]), reduce=ZonalMean())
    assert a.name == "time_mean_monthly_zonal_mean_plev850_300"
    assert a.signature() == ("TimeMean", ("x",), "1h", "monthly", ("ZonalMean",),
                             ("PressureLevels", (85000.0, 30000.0)))
    assert a.cell_methods() == "time: mean longitude: mean"
    assert Snapshot(["x"], emit=Every(hours=6)).signature() == (
        "Snapshot", ("x",), None, "6h", None, None)


class Tracker(HostAnalysis):
    pass


def test_names_signatures_and_cell_methods_with_filters():
    levels, mean = PressureLevels([30000]), Mean(Every(hours=3))
    t = Tracker(["northward_wind"], emit=Monthly(), filters=[levels, mean])
    assert t.name == "tracker_monthly_plev300_mean3h"
    assert t.filters == (levels, mean)
    swapped = Tracker(["northward_wind"], emit=Monthly(), filters=[mean, levels])
    hourly = Tracker(["northward_wind"], emit=Monthly(),
                     filters=[levels, Mean(Every(hours=1))])
    plain = Tracker(["northward_wind"], emit=Monthly())
    assert len({t.signature(), swapped.signature(), hourly.signature(),
                plain.signature()}) == 4
    again = Tracker(["northward_wind"], emit=Monthly(),
                    filters=[PressureLevels([30000]), Mean(Every(hours=3))])
    assert again.signature() == t.signature()
    daily_max = TimeMax(["surface_temperature"], emit=Monthly(),
                        filters=[Mean(Every(days=1)), GlobalMean()])
    assert daily_max.cell_methods() == "time: mean (comment: over 1d) area: mean time: maximum"


@pytest.mark.parametrize("kwargs, match", [
    (dict(emit=Every(hours=4), filters=[Mean(Every(hours=3))]), "3h.*4h"),
    (dict(emit=Monthly(), filters=[Mean(Every(days=5))]), "5d.*monthly"),
    (dict(emit=Every(days=1), filters=[Mean(Every(hours=2)), Mean(Every(hours=3))]),
     "3h.*multiple of the 2h"),
    (dict(emit=Every(days=1), sample=Every(hours=2), filters=[Mean(Every(hours=3))]),
     "3h.*multiple of the 2h"),
    (dict(emit=Every(days=1), filters=[ZonalMean()], reduce=GlobalMean()), "filters="),
    (dict(emit=Every(days=1), filters=[ZonalMean()], levels=PressureLevels([50000])),
     "filters="),
    (dict(emit=Every(days=1), filters=[PressureLevels([50000]), PressureLevels([30000])]),
     "one PressureLevels"),
])
def test_refused_chains(kwargs, match):
    with pytest.raises(ValueError, match=match):
        TimeMean(["northward_wind"], **kwargs)


def test_refused_filters():
    with pytest.raises(ValueError, match="TimeMean"):
        Snapshot(["northward_wind"], emit=Every(hours=3), filters=[Mean(Every(hours=3))])
    with pytest.raises(TypeError, match="Every"):
        Mean(Monthly())
    with pytest.raises(TypeError, match="Every"):
        Mean(timedelta(hours=3))
    with pytest.raises(TypeError, match="filter"):
        TimeMean(["x"], emit=Monthly(), filters=[TimeMean(["x"], emit=Every(days=1))])
    with pytest.raises(TypeError, match="list"):
        TimeMean(["x"], emit=Monthly(), filters=Mean(Every(days=1)))


def test_a_filter_that_does_not_fit_names_analysis_and_field():
    a = TimeMean(["surface_temperature"], emit=Every(days=1),
                 filters=[ZonalMean(), GlobalMean()], name="bad")
    with pytest.raises(ValueError, match="bad.*surface_temperature.*lon"):
        a.output_specs(SPECS)


# -- through the builders ------------------------------------------------------------
START = datetime(2000, 1, 1)
DT = timedelta(minutes=10)


@pytest.fixture(autouse=True)
def restore_backend():
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    try:
        yield
    finally:
        sympl.set_backend(previous)


class Records(HostAnalysis):
    """Emits the times and level means of the samples it was given."""

    def init(self, specs):
        self.specs = specs
        return []

    def update(self, carry, fields, time):
        return carry + [(time, np.array(fields["air_temperature"]))]

    def emit(self, carry, time):
        return pd.DataFrame({"at": [t for t, _ in carry],
                             "t": [a.ravel().tolist() for _, a in carry]}), []


def _records(plan, name):
    """``(times, values)`` of every sample a ``Records`` emitted."""
    frames = [df for _, _, df in plan.results[name]]
    df = pd.concat(frames, ignore_index=True)
    return [t.to_pydatetime() for t in df["at"]], np.array(df["t"].tolist())


def _every_step(**kwargs):
    return Snapshot(["air_temperature"], emit=Every(minutes=10), name="steps", **kwargs)


def _steps(plan):
    """``(steps, values)`` of the per-step snapshot."""
    return np.stack([a["air_temperature"].ravel() for _, _, a in plan.results["steps"]])


def test_host_analysis_gets_the_window_means():
    """The request: a tracker fed the 3-hourly mean at one pressure."""
    model = dry_model()
    levels = PressureLevels([50000])
    host = Records(["air_temperature"], emit=Every(hours=12),
                   filters=[levels, Mean(Every(hours=3))])
    plan = OutputPlan(None, [host, _every_step(levels=PressureLevels([50000]))],
                      max_stretch=timedelta(hours=2))     # cuts inside every window
    model.run(144, outputs=plan)
    plan.close()
    times, got = _records(plan, "records_12h_plev500_mean3h")
    assert times == [START + timedelta(hours=h) for h in range(3, 25, 3)]
    assert host.specs["air_temperature"].dims == ("plev", "lat", "lon")
    steps = _steps(plan)
    expected = steps.reshape(8, 18, -1).mean(1)
    np.testing.assert_allclose(got, expected, rtol=1e-13)
    assert not np.allclose(got, steps[17::18], rtol=1e-7)   # not the sampled values


def test_time_max_of_window_means_and_chained_windows(tmp_path):
    model = dry_model()
    plan = OutputPlan(tmp_path, [
        TimeMax(["air_temperature"], emit=Every(hours=12), filters=[Mean(Every(hours=3))],
                name="max_of_means"),
        TimeMean(["air_temperature"], emit=Every(hours=12),
                 filters=[Mean(Every(hours=1)), Mean(Every(hours=6))], name="nested"),
        TimeMean(["air_temperature"], emit=Every(hours=12), name="plain"),
        _every_step()])
    model.run(144, outputs=plan)
    plan.close()
    out = open_run(tmp_path)
    steps = out["steps"]["air_temperature"].values.reshape(2, 4, 18, -1)
    got = out["max_of_means"]
    np.testing.assert_allclose(got["air_temperature"].values.reshape(2, -1),
                               steps.mean(2).max(1), rtol=1e-13)
    np.testing.assert_array_equal(got["n_samples"].values, [4, 4])
    assert got["air_temperature"].attrs["cell_methods"] == (
        "time: mean (comment: over 3h) time: maximum")
    np.testing.assert_allclose(out["nested"]["air_temperature"].values,
                               out["plain"]["air_temperature"].values, rtol=1e-13)
    np.testing.assert_array_equal(out["nested"]["n_samples"].values, [2, 2])


def test_sample_feeds_the_first_window():
    model = dry_model()
    plan = OutputPlan(None, [
        Records(["air_temperature"], emit=Every(hours=6), sample=Every(minutes=30),
                filters=[Mean(Every(hours=3))], name="rec"),
        _every_step()])
    model.run(36, outputs=plan)
    plan.close()
    _, got = _records(plan, "rec")
    np.testing.assert_allclose(got, _steps(plan)[2::3].reshape(2, 6, -1).mean(1), rtol=1e-13)


def test_run_that_starts_inside_a_window():
    """From 01:00, 3-hour windows: the first has the 2 hours to 03:00."""
    model = dry_model(START + timedelta(hours=1))
    plan = OutputPlan(None, [
        Records(["air_temperature"], emit=Every(hours=6), filters=[Mean(Every(hours=3))],
                name="rec"),
        _every_step()])
    model.run(30, outputs=plan)
    plan.close()
    times, got = _records(plan, "rec")
    assert times == [START + timedelta(hours=3), START + timedelta(hours=6)]
    steps = _steps(plan)
    np.testing.assert_allclose(got, [steps[:12].mean(0), steps[12:].mean(0)], rtol=1e-13)


def test_two_runs_with_one_plan_equal_one_run():
    results = []
    for pieces in ((36,), (5, 20, 11)):
        model = dry_model()
        plan = OutputPlan(None, [
            Records(["air_temperature"], emit=Every(hours=6), filters=[Mean(Every(hours=3))],
                    name="rec"),
            TimeMax(["air_temperature"], emit=Every(hours=6),
                    filters=[Mean(Every(hours=3))], name="max")])
        for n in pieces:
            model.run(n, outputs=plan)
        plan.close()
        results.append((_records(plan, "rec")[1], plan.results["max"][0][2]["air_temperature"]))
    for a, b in zip(*results):
        np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("filters", [
    [Mean(Every(hours=3))], [Mean(Every(minutes=30)), Mean(Every(hours=3))]])
def test_emit_partial_counts_the_open_windows(filters):
    """Stopped at 04:00: the open window (03:00 to 04:00) reaches the output."""
    model = dry_model()
    plan = OutputPlan(None, [
        Records(["air_temperature"], emit=Every(hours=6), filters=filters, name="rec"),
        TimeMean(["air_temperature"], emit=Every(hours=6), filters=filters, name="mean"),
        _every_step()])
    model.run(24, outputs=plan)
    plan.close(emit_partial=True)
    times, got = _records(plan, "rec")
    assert times == [START + timedelta(hours=3), START + timedelta(hours=4)]
    steps = _steps(plan)
    windows = [steps[:18].mean(0), steps[18:].mean(0)]
    np.testing.assert_allclose(got, windows, rtol=1e-13)
    (_, bounds, mean), = plan.results["mean"]
    assert bounds == (START, START + timedelta(hours=4))
    assert int(mean["n_samples"]) == 2
    np.testing.assert_allclose(mean["air_temperature"].ravel(), np.mean(windows, 0), rtol=1e-13)


def test_missing_field_of_a_filter_names_the_analysis():
    model = dry_model()
    plan = OutputPlan(None, [TimeMean(["air_temperature"], emit=Every(hours=1),
                                      filters=[Needs()], name="needy")])
    with pytest.raises(KeyError, match="needy: sea_ice_thickness is not in the model"):
        model.run(6, outputs=plan)


class Needs(ZonalMean):
    requires = ("sea_ice_thickness",)


def _loop_plan():
    return OutputPlan(None, [
        Records(["air_temperature"], emit=Every(hours=6),
                filters=[PressureLevels([50000]), Mean(Every(hours=3))], name="rec"),
        TimeMax(["air_temperature"], emit=Every(hours=6), filters=[Mean(Every(hours=1))],
                name="max")])


def test_monitor_matches_the_built_model():
    built, looped = _loop_plan(), _loop_plan()
    dry_model().run(80, outputs=built)
    state, kwargs = dry_column()
    sympl_loop(state, kwargs, 80, looped.monitor(DT))
    for plan in (built, looped):
        plan.close(emit_partial=True)
    (ta, a), (tb, b) = _records(built, "rec"), _records(looped, "rec")
    assert ta == tb and len(ta) == 5
    np.testing.assert_allclose(a, b, rtol=1e-12)
    for (t, bnd, x), (u, bnd2, y) in zip(built.results["max"], looped.results["max"]):
        assert (t, bnd) == (u, bnd2)
        np.testing.assert_allclose(x["air_temperature"], y["air_temperature"], rtol=1e-12)


def test_monitor_store_that_raises_leaves_the_windows_alone():
    """The windows must not run ahead of the plan's step count."""
    plan = _loop_plan()
    monitor = plan.monitor(DT)
    state, kwargs = dry_column()
    sympl_loop(state, kwargs, 7, monitor)
    before = {k: {n: np.array(v) for n, v in c.items()} for k, c in plan.carries.items()}

    def fails(*args, **kwargs):
        raise RuntimeError("host")

    plan.host_step = fails
    state["time"] = START + 8 * DT
    with pytest.raises(RuntimeError, match="host"):
        monitor.store(state)
    for k, c in before.items():
        for n, v in c.items():
            np.testing.assert_array_equal(plan.carries[k][n], v, err_msg=f"{k}/{n}")


# -- restarts and JAX: the moist column of tests/test_io_restart.py (30-minute step) ------
def _moist_plan(root, resume=None):
    return OutputPlan(root, [
        Records(["air_temperature"], emit=Every(hours=12),
                filters=[PressureLevels([50000]), Mean(Every(hours=3))], name="rec"),
        TimeMax(["air_temperature"], emit=Every(hours=12),
                filters=[Mean(Every(hours=3)), PressureLevels([85000, 50000])], name="max"),
        TimeMean(["specific_humidity"], emit=Every(hours=12), sample=Every(hours=1),
                 filters=[Mean(Every(hours=2)), Mean(Every(hours=6)), ZonalMean()],
                 name="nested"),
        Checkpoint(Every(hours=4)),
    ], resume=resume)


@pytest.mark.parametrize("backend", BACKENDS)
def test_resume_inside_a_window_equals_uninterrupted(tmp_path, backend):
    end = START + timedelta(days=1)
    model = cheap_column(backend)
    plan = _moist_plan(tmp_path / "a")
    model.run_until(end, outputs=plan)
    plan.close()

    # Killed at 10:00: the newest checkpoint is at 08:00, two hours into the
    # window that closes at 09:00.
    model = cheap_column(backend)
    model.run_until(START + timedelta(hours=10), outputs=_moist_plan(tmp_path / "b"))
    saved = load_checkpoint(tmp_path / "b", "ckpt-2000-01-01T08:00:00")["device"]
    assert int(saved["rec/0"]["n_samples"]) == 4 and int(saved["rec/0"]["closed"]) == 0
    model = cheap_column(backend)
    plan = _moist_plan(tmp_path / "b", resume="latest")
    model.run_until(end, outputs=plan)
    plan.close()
    assert_stores_equal(tmp_path / "a", tmp_path / "b")
    out = open_run(tmp_path / "a")
    assert len(out["rec"]) == 8 and out["max"].sizes["time"] == 2
    np.testing.assert_array_equal(out["nested"]["n_samples"].values, [2, 2])


@pytest.mark.jax
def test_jax_matches_numba():
    pytest.importorskip("jax")
    plans = []
    for backend in ("numba", "jax"):
        plan = OutputPlan(None, _moist_plan("unused").analyses[:-1])
        cheap_column(backend).run(41, outputs=plan)
        plan.close(emit_partial=True)
        plans.append(plan)
    (ta, a), (tb, b) = (_records(p, "rec") for p in plans)
    assert ta == tb == [START + timedelta(hours=h) for h in (3, 6, 9, 12, 15, 18, 20.5)]
    np.testing.assert_allclose(a, b, rtol=1e-8)
    for name in ("max", "nested"):
        x, y = (p.results[name] for p in plans)
        assert [r[:2] for r in x] == [r[:2] for r in y] and len(x) == 2
        for (_, _, u), (_, _, v) in zip(x, y):
            assert set(u) == set(v)
            for k in u:
                np.testing.assert_allclose(u[k], v[k], rtol=1e-6, atol=1e-12, err_msg=k)


@pytest.mark.jax
def test_only_window_means_cross_to_the_host():
    jax = pytest.importorskip("jax")
    from climt.io._jax import bind_plan, make_stretch_kernel
    model = cheap_column("jax")
    plan = OutputPlan(None, [Records(["air_temperature"], emit=Every(hours=12), name="rec",
                                     filters=[PressureLevels([50000]), Mean(Every(hours=3))])])
    statics = bind_plan(model, plan)
    stretch, = plan.stretches(model.time, 0, 24)
    assert stretch.host_samples == {"rec": 4}
    kernel = make_stretch_kernel(model._step, plan, 24, stretch.host_samples, statics,
                                 emits=stretch.emits)
    *_, buffers, _ = jax.eval_shape(kernel, model.state, model.params, model._carry,
                                    plan.carries, 0)
    assert {k: v.shape for k, v in buffers["rec"].items()} == {"air_temperature": (4, 1, 1, 1)}


@pytest.mark.jax
def test_gradient_through_a_window_mean():
    """Equal windows: the mean of the means is the mean, and so is its gradient."""
    jax = pytest.importorskip("jax")
    model = cheap_column("jax")
    plan = OutputPlan(None, [
        TimeMean(["air_temperature"], emit=Every(hours=4), name="plain"),
        TimeMean(["air_temperature"], emit=Every(hours=4), filters=[Mean(Every(hours=1))],
                 name="windows")])
    f = model.run_function(8, plan)

    def loss(t, name):
        _, _, emitted = f({**model.state, "air_temperature": t}, model.params, None)
        return (emitted[name]["air_temperature"] ** 2).sum()

    t0 = model.state["air_temperature"]
    a, b = (np.asarray(jax.grad(loss)(t0, n)) for n in ("plain", "windows"))
    assert np.abs(a).max() > 1.0 and np.isfinite(a).all()
    np.testing.assert_allclose(b, a, rtol=1e-10, atol=1e-9)


class WindTracker(HostAnalysis):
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
        tracker = WindTracker(["northward_wind", "latitude"], emit=Every(hours=6),
                              filters=[PressureLevels([30000]), Mean(Every(hours=3))])
        plan = OutputPlan(None, [tracker, Snapshot(
            ["northward_wind"], emit=Every(minutes=30), name="steps",
            levels=PressureLevels([30000]))])
        gcm.run(12, outputs=plan)
        plan.close()
    steps = np.stack([a["northward_wind"] for _, _, a in plan.results["steps"]])
    assert steps.shape == (12, 1, 40, 79) and np.ptp(steps) > 1e-3
    assert len(tracker.seen) == 2
    for w, (_, fields) in enumerate(tracker.seen):
        np.testing.assert_allclose(fields["northward_wind"], steps[6 * w:6 * w + 6].mean(0),
                                   rtol=1e-12, atol=1e-13)
        np.testing.assert_array_equal(fields["latitude"], latitude)
