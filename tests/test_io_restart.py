"""Checkpoints, resume, ``run_until`` and SIGTERM for ``OutputPlan``.

A run checkpointed and resumed must write the same store as a run that was
never interrupted, bit for bit for the column builders.  The month-long tests
use a cheap moist column (Huang condensation, Emanuel convection every 2 h,
SimCloud, the stable boundary layer; Adams-Bashforth 3) with a 30-min step:
its temperature changes every step, the Adams-Bashforth history and the
scheduled-component cache are both live at every checkpoint, and a month costs
a few seconds on either backend.  The model-level round trips use the demo
column with the slab ocean, so the surface carry is covered too.
"""
import copy
import json
import os
import pickle
import signal
import subprocess
import sys
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pytest
import sympl

pd = pytest.importorskip("pandas")
pytest.importorskip("pyarrow")
pytest.importorskip("zarr")
xr = pytest.importorskip("xarray")

try:
    import jax
    jax.config.update("jax_enable_x64", True)
except ImportError:  # the numba cases still run
    jax = None

import climt  # noqa: E402
from climt.io import (  # noqa: E402
    Checkpoint, Derived, Every, HostStep, Mean, Monthly, Output, OutputPlan, RunInterrupted,
    RunStore, Sample, open_run)

START = datetime(2000, 1, 1)
DT = timedelta(minutes=30)
BACKENDS = ["numba", pytest.param("jax", marks=pytest.mark.jax)]


@pytest.fixture(autouse=True)
def restore_backend():
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    try:
        yield
    finally:
        sympl.set_backend(previous)


def _need_jax(backend):
    if backend == "jax":
        pytest.importorskip("jax")


def cheap_column(backend, boundary_layer=climt.StableBoundaryLayer):
    """The moist column described in the module docstring, at 2000-01-01."""
    from tests.column_demo_cases import demo_state
    _need_jax(backend)
    components = {"tendency_components": [
        sympl.TimeDifferencingWrapper(climt.HuangCondensation()),
        sympl.UpdateFrequencyWrapper(climt.EmanuelConvectionPython(), timedelta(hours=2)),
        climt.DiagnosticAsTendency(climt.SimCloud(use_omega=False)),
        sympl.TimeDifferencingWrapper(boundary_layer()),
    ]}
    state = demo_state("earth", components)
    state["time"] = START
    return climt.build_column_model(state, timestep=DT, backend=backend, **components)


def surface_column(backend):
    """The demo column without CORK, with the slab ocean coupled every hour and
    fixed radiative fluxes (tests/test_column_model_jax.py), at a 10-min step;
    Emanuel convection runs every hour, so its cached output is live between."""
    from tests.column_demo_cases import demo_components
    from tests.test_column_model_jax import _make_surface, _ocean_state
    _need_jax(backend)
    components = demo_components("earth", cork=False)
    components["tendency_components"] = [
        sympl.UpdateFrequencyWrapper(c, timedelta(hours=1))
        if isinstance(c, climt.EmanuelConvectionPython) else c
        for c in components["tendency_components"]]
    state = _ocean_state("earth", components, with_rad=True)
    return climt.build_column_model(state, timestep=timedelta(minutes=10),
                                    surface=_make_surface("earth"), backend=backend,
                                    **components)


def _np(value):
    return np.asarray(value)


def assert_states_equal(a, b):
    assert set(a) == set(b)
    for name in a:
        np.testing.assert_array_equal(_np(a[name]), _np(b[name]), err_msg=name)


def assert_stores_equal(root_a, root_b):
    a, b = open_run(root_a), open_run(root_b)
    assert set(a) == set(b)
    for group, ds in a.items():
        other = b[group]
        if isinstance(ds, pd.DataFrame):
            pd.testing.assert_frame_equal(ds, other)
            continue
        assert dict(ds.sizes) == dict(other.sizes), group
        assert set(ds.variables) == set(other.variables), group
        for name in ds.variables:
            np.testing.assert_array_equal(ds[name].values, other[name].values,
                                          err_msg=f"{group}/{name}")


def checkpoint_names(root):
    return sorted(p.name for p in (Path(root) / "checkpoints").iterdir())


def load_checkpoint(root, name):
    with open(Path(root) / "checkpoints" / name / "checkpoint.pkl", "rb") as f:
        return pickle.load(f)


def _leaves(tree):
    if isinstance(tree, dict):
        for v in tree.values():
            yield from _leaves(v)
    elif isinstance(tree, (list, tuple)):
        for v in tree:
            yield from _leaves(v)
    else:
        yield tree


_PLAIN = (np.ndarray, np.generic, int, float, bool, str, datetime, timedelta, type(None))


# -- the month ------------------------------------------------------------------
def month_plan(root, resume=None):
    return OutputPlan(root, [
        Output("time_mean_monthly", ["air_temperature", "specific_humidity"], [Mean(Monthly())]),
        Output("time_mean_1d", ["air_temperature"], [Mean(Every(days=1))]),
        Output("snapshot_12h", ["air_temperature"], [Sample(Every(hours=12))]),
        Checkpoint(Every(days=5)),
    ], resume=resume)


@pytest.mark.parametrize("backend", BACKENDS)
def test_resume_mid_month_equals_uninterrupted(tmp_path, backend):
    end = datetime(2000, 2, 1)
    # A: in one go.
    model_a = cheap_column(backend)
    plan_a = month_plan(tmp_path / "a")
    assert model_a.run_until(end, outputs=plan_a) is None
    plan_a.close()
    assert model_a.time == end
    # Checkpoints every 5 days from 00:00 of Jan 1, and one at close; the newest 2 kept.
    assert checkpoint_names(tmp_path / "a") == ["ckpt-2000-01-31T00:00:00",
                                                "ckpt-2000-02-01T00:00:00"]

    # B: stopped on Jan 12 without close (as if killed), after a commit on Jan 12
    # that is later than the last checkpoint (Jan 11).
    model_b = cheap_column(backend)
    plan_b = month_plan(tmp_path / "b")
    model_b.run_until(datetime(2000, 1, 12), outputs=plan_b)
    assert checkpoint_names(tmp_path / "b") == ["ckpt-2000-01-06T00:00:00",
                                                "ckpt-2000-01-11T00:00:00"]
    committed = json.loads((tmp_path / "b" / "run.json").read_text())["groups"]
    assert committed["time_mean_1d"]["emits"] == 11
    del model_b, plan_b

    # B, resubmitted: a model rebuilt from the initial state, the same plan with
    # resume="latest", the same run_until.
    model_b = cheap_column(backend)
    assert model_b.time == START
    plan_b = month_plan(tmp_path / "b", resume="latest")
    model_b.run_until(end, outputs=plan_b)
    plan_b.close()

    assert model_b.time == end and model_b.step_index == model_a.step_index == 1488
    assert_states_equal(model_a.state, model_b.state)
    january_a = open_run(tmp_path / "a")["time_mean_monthly"]
    january_b = open_run(tmp_path / "b")["time_mean_monthly"]
    assert january_a.sizes["time"] == 1
    np.testing.assert_array_equal(january_a["n_samples"].values, [1488])
    for name in ("air_temperature", "specific_humidity"):
        np.testing.assert_array_equal(january_b[name].values, january_a[name].values)
    assert open_run(tmp_path / "b")["time_mean_1d"].sizes["time"] == 31
    assert_stores_equal(tmp_path / "a", tmp_path / "b")


@pytest.mark.parametrize("backend", BACKENDS)
def test_resume_with_the_ysu_boundary_layer(tmp_path, backend):
    """Two days in one go equal a day, a checkpoint, a new model and the second day."""
    pytest.importorskip("climt_fv.diffusion")

    def run(root, end, resume=None):
        model = cheap_column(backend, climt.YSUBoundaryLayer)
        plan = OutputPlan(root, [Output("snapshot_12h", ["air_temperature", "boundary_layer_height"],
                                        [Sample(Every(hours=12))]),
                                 Checkpoint(Every(days=1))], resume=resume)
        model.run_until(end, outputs=plan)
        plan.close()
        return model

    end = START + timedelta(days=2)
    unbroken = run(tmp_path / "a", end)
    run(tmp_path / "b", START + timedelta(days=1))
    resumed = run(tmp_path / "b", end, resume="latest")
    assert resumed.time == unbroken.time == end
    assert _np(unbroken.state["boundary_layer_height"]).max() > 100.0
    assert_states_equal(unbroken.state, resumed.state)
    assert_stores_equal(tmp_path / "a", tmp_path / "b")


def test_resume_truncates_uncommitted(tmp_path):
    def plan(root, resume=None):
        return OutputPlan(root, [Output("time_mean_1d", ["air_temperature"],
                                        [Mean(Every(days=1))]),
                                 Checkpoint(Every(days=1))], resume=resume)

    root = tmp_path / "run"
    model = cheap_column("numba")
    model.run_until(START + timedelta(days=2), outputs=plan(root))
    del model
    # A crash between a zarr append and run.json: one emit beyond the commit point.
    from climt._core.compile import ArraySpec
    store = RunStore.open(root)
    t_mean = open_run(root)["time_mean_1d"]["air_temperature"]
    spec = ArraySpec("degK", t_mean.dims[1:], t_mean.shape[1:])
    store.append_grids("time_mean_1d", START + timedelta(days=3),
                       (START + timedelta(days=2), START + timedelta(days=3)),
                       {"air_temperature": np.full(spec.shape, -1.0), "n_samples": np.int64(1)},
                       {"air_temperature": spec, "n_samples": ArraySpec("1", (), ())}, {})
    raw = xr.open_zarr(str(root / "output.zarr"), group="time_mean_1d", consolidated=False)
    assert raw.sizes["time"] == 3

    # Resume from the older of the two checkpoints, by path: the newer one
    # describes output the truncation removes, so it goes too.
    assert checkpoint_names(root) == ["ckpt-2000-01-02T00:00:00", "ckpt-2000-01-03T00:00:00"]
    model = cheap_column("numba")
    resumed = plan(root, resume=root / "checkpoints" / "ckpt-2000-01-02T00:00:00")
    model.run_until(START + timedelta(days=1), outputs=resumed)   # restores, steps none
    assert model.time == START + timedelta(days=1)
    raw = xr.open_zarr(str(root / "output.zarr"), group="time_mean_1d", consolidated=False)
    assert raw.sizes["time"] == 1
    assert json.loads((root / "run.json").read_text())["groups"]["time_mean_1d"]["emits"] == 1
    assert checkpoint_names(root) == ["ckpt-2000-01-02T00:00:00"]
    model.run_until(START + timedelta(days=3), outputs=resumed)
    resumed.close()

    reference = cheap_column("numba")
    ref_plan = plan(tmp_path / "ref")
    reference.run_until(START + timedelta(days=3), outputs=ref_plan)
    ref_plan.close()
    got = open_run(root)["time_mean_1d"]
    assert got.sizes["time"] == 3
    assert np.all(got["air_temperature"].values > 0)
    assert_stores_equal(root, tmp_path / "ref")


def test_resume_with_different_plan_refused(tmp_path):
    first = OutputPlan(tmp_path, [Output("time_mean_6h", ["air_temperature"],
                                         [Mean(Every(hours=6))]),
                                  Checkpoint(Every(hours=6))])
    model = cheap_column("numba")
    model.run_until(START + timedelta(hours=12), outputs=first)
    first.close()
    run_json = (tmp_path / "run.json").read_text()

    model = cheap_column("numba")
    changed = OutputPlan(tmp_path, [Output("time_mean_6h", ["air_temperature"],
                                           [Mean(Every(hours=6))]),
                                    Output("snapshot_6h", ["air_temperature"],
                                           [Sample(Every(hours=6))]),
                                    Checkpoint(Every(hours=6))], resume="latest")
    with pytest.raises(ValueError) as info:
        model.run_until(START + timedelta(days=1), outputs=changed)
    message = str(info.value)
    assert repr(first.signature()) in message
    assert repr(changed.signature()) in message
    # Nothing was restored, stepped or truncated.
    assert model.time == START and model.step_index == 0
    assert (tmp_path / "run.json").read_text() == run_json


def test_one_checkpoint_per_plan(tmp_path):
    with pytest.raises(ValueError, match="one Checkpoint"):
        OutputPlan(tmp_path, [Checkpoint(Every(days=1)),
                              Checkpoint(Every(days=2), name="other")])


@pytest.mark.parametrize("backend", BACKENDS)
def test_run_until_twice_is_a_noop_the_second_time(tmp_path, backend):
    model = cheap_column(backend)
    plan = OutputPlan(tmp_path, [Output("time_mean_6h", ["air_temperature"],
                                        [Mean(Every(hours=6))])])
    t = START + timedelta(hours=12)
    model.run_until(t, outputs=plan)
    assert model.time == t and model.step_index == 24
    state = {k: np.array(v) for k, v in model.state.items()}
    groups = json.loads((tmp_path / "run.json").read_text())["groups"]

    model.run_until(t, outputs=plan)
    model.run_until(t - timedelta(hours=1), outputs=plan)
    assert model.time == t and model.step_index == 24
    assert_states_equal(state, model.state)
    with pytest.raises(ValueError, match="whole"):
        model.run_until(t + timedelta(minutes=10), outputs=plan)
    assert model.step_index == 24
    plan.close()
    assert json.loads((tmp_path / "run.json").read_text())["groups"] == groups


# -- signals --------------------------------------------------------------------
class KillsOnFirstUpdate(HostStep):
    """Counts its samples; with ``kill=True`` sends SIGTERM to this process on
    its first update (on the host worker thread)."""

    def __init__(self, *args, kill=False, **kwargs):
        super().__init__(*args, **kwargs)
        self.kill = kill
        self.updates = 0

    def init(self, specs):
        return {"n": 0}

    def update(self, carry, fields, time):
        self.updates += 1
        if self.kill and self.updates == 1:
            os.kill(os.getpid(), signal.SIGTERM)
        return {"n": carry["n"] + 1}

    def emit(self, carry, time):
        return pd.DataFrame({"n": [carry["n"]]}), {"n": 0}


def test_sigterm_checkpoints_at_next_cut(tmp_path):
    def plan(root, kill, resume=None):
        return OutputPlan(root, [
            Output("time_mean_1d", ["air_temperature"], [Mean(Every(days=1))]),
            Output("kills_on_first_update_1d", ["air_temperature"],
                   [Sample(Every(hours=1)), KillsOnFirstUpdate(Every(days=1), kill=kill)])],
            max_stretch=timedelta(hours=6), resume=resume)

    received = []

    def fallback(signum, frame):   # keeps pytest alive if the plan installs nothing
        received.append(signum)

    before = (signal.getsignal(signal.SIGTERM), signal.getsignal(signal.SIGINT))
    signal.signal(signal.SIGTERM, fallback)
    try:
        model = cheap_column("numba")
        with pytest.raises(RunInterrupted) as info:
            model.run(96, outputs=plan(tmp_path / "run", kill=True))
        assert signal.getsignal(signal.SIGTERM) is fallback
        assert signal.getsignal(signal.SIGINT) is before[1]
    finally:
        signal.signal(signal.SIGTERM, before[0])
    assert received == []
    assert info.value.signum == signal.SIGTERM

    # The signal came during the first cut (06:00); the run stopped there.
    first_cut = START + timedelta(hours=6)
    assert model.time == first_cut
    assert checkpoint_names(tmp_path / "run") == ["ckpt-2000-01-01T06:00:00"]
    ckpt = load_checkpoint(tmp_path / "run", "ckpt-2000-01-01T06:00:00")
    assert ckpt["time"] == first_cut
    assert ckpt["model"]["time"] == first_cut
    assert ckpt["host"]["kills_on_first_update_1d"] == {"n": 6}
    assert Path(info.value.checkpoint) == tmp_path / "run" / "checkpoints" / \
        "ckpt-2000-01-01T06:00:00"

    # Resumed, the day's mean and the host count equal an uninterrupted day's.
    model = cheap_column("numba")
    resumed = plan(tmp_path / "run", kill=False, resume="latest")
    model.run_until(START + timedelta(days=1), outputs=resumed)
    resumed.close()
    reference = cheap_column("numba")
    ref_plan = plan(tmp_path / "ref", kill=False)
    reference.run(48, outputs=ref_plan)
    ref_plan.close()
    assert list(open_run(tmp_path / "run")["kills_on_first_update_1d"]["n"]) == [24]
    assert_stores_equal(tmp_path / "run", tmp_path / "ref")


def test_close_keeps_open_period_in_checkpoint(tmp_path):
    def plan(root, resume=None):
        return OutputPlan(root, [Output("time_mean_2d", ["air_temperature"],
                                        [Mean(Every(days=2))]),
                                 Checkpoint(Every(days=10))], resume=resume)

    model = cheap_column("numba")
    first = plan(tmp_path / "run")
    model.run_until(START + timedelta(days=1), outputs=first)
    first.close()
    assert "time_mean_2d" not in open_run(tmp_path / "run")   # the open period: not emitted
    assert checkpoint_names(tmp_path / "run") == ["ckpt-2000-01-02T00:00:00"]
    ckpt = load_checkpoint(tmp_path / "run", "ckpt-2000-01-02T00:00:00")
    assert int(ckpt["device"]["time_mean_2d/0"]["n"]) == 48
    assert ckpt["period_start"]["time_mean_2d"] == START

    model = cheap_column("numba")
    resumed = plan(tmp_path / "run", resume="latest")
    model.run_until(START + timedelta(days=2), outputs=resumed)
    resumed.close()
    reference = cheap_column("numba")
    ref_plan = plan(tmp_path / "ref")
    reference.run_until(START + timedelta(days=2), outputs=ref_plan)
    ref_plan.close()
    got = open_run(tmp_path / "run")["time_mean_2d"]
    np.testing.assert_array_equal(got["n_samples"].values, [96])
    assert_stores_equal(tmp_path / "run", tmp_path / "ref")


# -- model checkpoints ------------------------------------------------------------
@pytest.mark.parametrize("backend", BACKENDS)
def test_model_checkpoint_round_trip(backend):
    model = surface_column(backend)
    # Step 13: mid surface interval and mid convection interval, AB history full.
    model.run(13, outputs=["air_temperature"])
    ckpt = model.checkpoint()
    assert set(ckpt) >= {"state", "time", "step_index"}
    for leaf in _leaves(ckpt):
        assert isinstance(leaf, _PLAIN), type(leaf)
    frozen = copy.deepcopy(ckpt)

    model.run(20, outputs=["air_temperature"])
    ref_state = {k: np.array(v) for k, v in model.state.items()}
    ref_time, ref_index = model.time, model.step_index
    # The checkpoint does not alias the live model.
    for a, b in zip(_leaves(ckpt), _leaves(frozen)):
        if isinstance(a, np.ndarray):
            np.testing.assert_array_equal(a, b)

    model.restore(pickle.loads(pickle.dumps(ckpt)))
    assert model.time == ref_time - 20 * timedelta(minutes=10)
    assert model.step_index == 13
    model.run(20, outputs=["air_temperature"])
    assert model.time == ref_time and model.step_index == ref_index
    assert_states_equal(ref_state, model.state)


def test_restore_refuses_another_models_checkpoint():
    ckpt = cheap_column("numba").checkpoint()
    with pytest.raises(ValueError, match="state"):
        surface_column("numba").restore(ckpt)


@pytest.mark.jax
def test_gcm_checkpoint_round_trip():
    pytest.importorskip("jax")
    pytest.importorskip("gfs_dynamical_core.jax.pure_step",
                        reason="build_gcm(backend='jax') needs gfs_dynamical_core's pure step")
    from tests.column_demo_cases import demo_components
    from tests.test_build_gcm_jax import _gcm_state

    components = demo_components("earth", cork=False)
    state = _gcm_state("earth", components, nx=79, ny=40, nz=25)
    gcm = climt.build_gcm(state, timestep=timedelta(minutes=30),
                          tendency_components=components["tendency_components"],
                          backend="jax")
    gcm.run(2, outputs=["air_temperature"])
    ckpt = gcm.checkpoint()
    for leaf in _leaves(ckpt):
        assert isinstance(leaf, _PLAIN), type(leaf)
    ckpt = pickle.loads(pickle.dumps(ckpt))

    gcm.run(6, outputs=["air_temperature"])
    ref_state = {k: np.array(v) for k, v in gcm.state.items()}
    ref_carry = [np.array(x) for x in jax.tree_util.tree_leaves(gcm._carry)]
    gcm.restore(ckpt)
    assert gcm.step_index == 2
    gcm.run(6, outputs=["air_temperature"])
    assert gcm.step_index == 8
    assert gcm.time == START + 8 * timedelta(minutes=30)
    assert_states_equal(ref_state, gcm.state)
    got_carry = [np.array(x) for x in jax.tree_util.tree_leaves(gcm._carry)]
    assert len(got_carry) == len(ref_carry)
    for a, b in zip(got_carry, ref_carry):
        np.testing.assert_array_equal(a, b)


# -- the monitor ------------------------------------------------------------------
def test_monitor_resume_continues_the_plan(tmp_path):
    from tests.test_io_plan_numba import dry_column, sympl_loop

    def plan(root, resume=None):
        return OutputPlan(root, [Output("time_mean_1d", ["air_temperature"],
                                        [Mean(Every(days=1))]),
                                 Checkpoint(Every(hours=12))], resume=resume)

    dt = timedelta(minutes=10)
    state, kwargs = dry_column(start=START)
    reference = plan(tmp_path / "ref")
    sympl_loop(state, kwargs, 144, reference.monitor(dt))
    reference.close()

    first = plan(tmp_path / "run")
    half = sympl_loop(state, kwargs, 72, first.monitor(dt))    # checkpoint at 12:00
    assert half["time"] == START + timedelta(hours=12)
    assert checkpoint_names(tmp_path / "run") == ["ckpt-2000-01-01T12:00:00"]
    ckpt = load_checkpoint(tmp_path / "run", "ckpt-2000-01-01T12:00:00")
    assert ckpt["model"] is None and ckpt["time"] == half["time"]
    assert int(ckpt["device"]["time_mean_1d/0"]["n"]) == 72
    # The loop restarts from its own state at the checkpoint (the script's job).
    resumed = plan(tmp_path / "run", resume="latest")
    sympl_loop(half, kwargs, 72, resumed.monitor(dt))
    resumed.close()
    assert_stores_equal(tmp_path / "run", tmp_path / "ref")


# -- signatures -------------------------------------------------------------------
def _derived_fn(xp, air_temperature):
    names = {"a", "b", "c"}
    return xp.asarray([v for v in (air_temperature,) if "a" in names][0]) * 2.0


def test_derived_signature_tells_functions_apart_and_is_stable():
    f = Derived("t2", "K", ("mid_levels",), ("air_temperature",), lambda xp, air_temperature:
                air_temperature * 2.0)
    g = Derived("t2", "K", ("mid_levels",), ("air_temperature",), lambda xp, air_temperature:
                air_temperature * 3.0)
    assert f.signature() != g.signature()
    h = Derived("t2", "K", ("mid_levels",), ("air_temperature",), _derived_fn)
    assert h.signature() == Derived("t2", "K", ("mid_levels",), ("air_temperature",),
                                    _derived_fn).signature()
    code = ("from climt.io import Derived; from tests.test_io_restart import _derived_fn; "
            "print(repr(Derived('t2', 'K', ('mid_levels',), ('air_temperature',), "
            "_derived_fn).signature()))")
    root = str(Path(__file__).resolve().parents[1])
    out = set()
    for seed in ("1", "2"):
        env = dict(os.environ, PYTHONHASHSEED=seed,
                   PYTHONPATH=root + os.pathsep + os.environ.get("PYTHONPATH", ""))
        out.add(subprocess.run([sys.executable, "-c", code], env=env, cwd=root, check=True,
                               capture_output=True, text=True).stdout.strip())
    assert out == {repr(h.signature())}


# -- committed output is never deleted or overwritten ------------------------------
def _store_bytes(root):
    """Every file of the store (run.json, output.zarr) by relative path."""
    root = Path(root)
    files = [root / "run.json"] + sorted(p for p in (root / "output.zarr").rglob("*")
                                         if p.is_file())
    return {str(p.relative_to(root)): p.read_bytes() for p in files}


def _six_hourly(root, resume=None, extra=()):
    return OutputPlan(root, [Output("time_mean_6h", ["air_temperature"],
                                    [Mean(Every(hours=6))]), *extra],
                      resume=resume)


@pytest.mark.parametrize("resume", [None, "latest"])
def test_committed_output_without_a_checkpoint_is_refused(tmp_path, resume):
    # A finished run whose plan had no Checkpoint: there is nothing to resume from.
    model = cheap_column("numba")
    first = _six_hourly(tmp_path)
    model.run_until(START + timedelta(hours=12), outputs=first)
    first.close()
    assert not (tmp_path / "checkpoints").exists()
    before = _store_bytes(tmp_path)

    model = cheap_column("numba")
    with pytest.raises(ValueError) as info:
        model.run_until(START + timedelta(days=1), outputs=_six_hourly(tmp_path, resume))
    message = str(info.value)
    assert str(tmp_path) in message and "delete" in message
    assert model.time == START and model.step_index == 0
    assert _store_bytes(tmp_path) == before


@pytest.mark.parametrize("resume", [None, "latest"])
def test_another_plans_store_is_refused(tmp_path, resume):
    # An empty commit, but written by a plan with other outputs.
    other = _six_hourly(tmp_path, extra=[Output("snapshot_6h", ["air_temperature"],
                                                [Sample(Every(hours=6))])])
    cheap_column("numba").run(0, outputs=other)
    other.close()
    before = _store_bytes(tmp_path)
    with pytest.raises(ValueError, match="another plan"):
        cheap_column("numba").run(12, outputs=_six_hourly(tmp_path, resume))
    assert _store_bytes(tmp_path) == before


@pytest.mark.parametrize("resume", [None, "latest"])
def test_fresh_start_over_an_empty_commit_clears_leftovers(tmp_path, resume):
    # An attempt that died before its first commit with data: run.json has no
    # emits and this plan's signature; a zarr append was never committed.
    from climt._core.compile import ArraySpec
    plan = _six_hourly(tmp_path / "run", resume)
    store = RunStore(tmp_path / "run", plan.signature(), START, "datetime")
    store.commit()
    spec = ArraySpec("degK", ("mid_levels", "lat", "lon"), (25, 1, 1))
    store.append_grids("time_mean_6h", START + timedelta(hours=6), (START, START +
                       timedelta(hours=6)), {"air_temperature": np.full(spec.shape, -1.0)},
                       {"air_temperature": spec}, {})

    cheap_column("numba").run_until(START + timedelta(hours=12), outputs=plan)
    plan.close()
    reference = _six_hourly(tmp_path / "ref")
    cheap_column("numba").run_until(START + timedelta(hours=12), outputs=reference)
    reference.close()
    got = open_run(tmp_path / "run")["time_mean_6h"]
    assert got.sizes["time"] == 2 and np.all(got["air_temperature"].values > 0)
    assert_stores_equal(tmp_path / "run", tmp_path / "ref")


# -- a run that stops between cuts ------------------------------------------------
class Counts(HostStep):
    """Counts its samples; emits the count as a table."""

    def init(self, specs):
        return 0

    def update(self, carry, fields, time):
        return carry + 1

    def emit(self, carry, time):
        return pd.DataFrame({"n": [carry]}), 0


def _daily(root, resume=None):
    return OutputPlan(root, [Output("time_mean_1d", ["air_temperature"], [Mean(Every(days=1))]),
                             Output("counts_1d", ["air_temperature"], [Counts(Every(days=1))]),
                             Checkpoint(Every(days=1))], resume=resume)


def test_monitor_stopped_mid_stretch_checkpoints_where_it_stopped(tmp_path):
    """A sympl loop that stops at hour 30 (daily cuts): ``close`` flushes the
    steps since the cut, so the checkpoint is at hour 30 with 6 samples and a
    loop resumed from its own hour-30 state repeats the uninterrupted run."""
    from tests.test_io_plan_numba import dry_column, sympl_loop

    dt = timedelta(hours=1)
    state, kwargs = dry_column(start=START, timestep=dt)
    reference = _daily(tmp_path / "ref")
    sympl_loop(state, kwargs, 48, reference.monitor(dt))
    reference.close()

    first = _daily(tmp_path / "run")
    stopped = sympl_loop(state, kwargs, 30, first.monitor(dt))
    first.close()
    assert checkpoint_names(tmp_path / "run") == ["ckpt-2000-01-02T00:00:00",
                                                  "ckpt-2000-01-02T06:00:00"]
    ckpt = load_checkpoint(tmp_path / "run", "ckpt-2000-01-02T06:00:00")
    assert ckpt["time"] == stopped["time"] == START + timedelta(hours=30)
    assert int(ckpt["device"]["time_mean_1d/0"]["n"]) == 6
    assert ckpt["host"]["counts_1d"] == 6

    resumed = _daily(tmp_path / "run", resume="latest")
    sympl_loop(stopped, kwargs, 18, resumed.monitor(dt))
    resumed.close()
    assert list(open_run(tmp_path / "run")["counts_1d"]["n"]) == [24, 24]
    assert_stores_equal(tmp_path / "run", tmp_path / "ref")


def test_monitor_stopped_mid_stretch_emits_its_partial_period(tmp_path):
    from tests.test_io_plan_numba import dry_column, sympl_loop

    dt = timedelta(hours=1)
    state, kwargs = dry_column(start=START, timestep=dt)
    plan = _daily(tmp_path)
    sympl_loop(state, kwargs, 30, plan.monitor(dt))
    plan.close(emit_partial=True)
    out = open_run(tmp_path)
    tm = out["time_mean_1d"]
    np.testing.assert_array_equal(tm["n_samples"].values, [24, 6])
    assert pd.Timestamp(tm["time_bnds"].values[1, 0]) == START + timedelta(days=1)
    assert pd.Timestamp(tm["time_bnds"].values[1, 1]) == START + timedelta(hours=30)
    assert list(out["counts_1d"]["n"]) == [24, 6]
    assert checkpoint_names(tmp_path)[-1] == "ckpt-2000-01-02T06:00:00"


class _StepFails(Exception):
    pass


@pytest.mark.parametrize("emit_partial", [False, True])
def test_close_after_a_run_that_raised_mid_stretch(tmp_path, emit_partial):
    """A built model whose run raised between cuts: its carries hold steps the
    plan's time does not, so ``close`` warns and writes neither a checkpoint nor
    a partial period, instead of raising or mislabelling them."""
    from tests.test_io_plan_numba import dry_model

    model = dry_model()
    real_step, calls = model.step, {"n": 0}

    def step():
        calls["n"] += 1
        if calls["n"] == 9:          # hour 1 is cut after step 6
            raise _StepFails("step 9")
        real_step()

    model.step = step
    plan = OutputPlan(tmp_path, [Output("time_mean_1h", ["air_temperature"],
                                        [Mean(Every(hours=1))]),
                                 Checkpoint(Every(hours=1))])
    with pytest.raises(_StepFails):
        model.run(12, outputs=plan)
    with pytest.warns(UserWarning, match="between cuts"):
        plan.close(emit_partial=emit_partial)
    assert checkpoint_names(tmp_path) == ["ckpt-2000-01-01T01:00:00"]
    tm = open_run(tmp_path)["time_mean_1h"]
    np.testing.assert_array_equal(tm["n_samples"].values, [6])


# -- latest_checkpoint ------------------------------------------------------------
def test_latest_checkpoint(tmp_path):
    from climt.io import latest_checkpoint
    from tests.test_io_plan_numba import dry_model

    assert latest_checkpoint(tmp_path / "nothing") is None
    plan = OutputPlan(tmp_path, [Output("snapshot_1h", ["air_temperature"],
                                        [Sample(Every(hours=1))]),
                                 Checkpoint(Every(hours=1))])
    assert latest_checkpoint(tmp_path) is None
    dry_model().run(18, outputs=plan)
    plan.close()
    newest = tmp_path / "checkpoints" / "ckpt-2000-01-01T03:00:00"
    assert latest_checkpoint(tmp_path) == newest
    # An incomplete directory (no checkpoint.pkl yet) is not a checkpoint.
    (tmp_path / "checkpoints" / "ckpt-2000-01-01T05:00:00").mkdir()
    assert latest_checkpoint(str(tmp_path)) == newest


def test_monitor_store_that_raised_is_not_flushed(tmp_path):
    """A ``store`` whose device update raised: the carries stop at the step
    before, so ``close`` does not label them with the failed step's time."""
    from tests.test_io_plan_numba import dry_column, sympl_loop

    class FailsAtHour27(Mean):
        def update(self, carry, fields, xp):
            self.calls = getattr(self, "calls", 0) + 1
            if self.calls == 27:
                raise _StepFails("update 27")
            return super().update(carry, fields, xp)

    dt = timedelta(hours=1)
    state, kwargs = dry_column(start=START, timestep=dt)
    plan = OutputPlan(tmp_path, [Output("time_mean_1d", ["air_temperature"],
                                        [FailsAtHour27(Every(days=1))]),
                                 Checkpoint(Every(days=1))])
    with pytest.raises(_StepFails):
        sympl_loop(state, kwargs, 30, plan.monitor(dt))
    with pytest.warns(UserWarning, match="between cuts"):
        plan.close()
    assert checkpoint_names(tmp_path) == ["ckpt-2000-01-02T00:00:00"]
