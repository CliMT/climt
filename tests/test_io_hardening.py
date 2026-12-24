"""Errors, messages and hardening of ``climt.io``: one test per behaviour."""
import os
import pickle
import signal
import threading
import warnings
from datetime import datetime, timedelta

import numpy as np
import pytest

pd = pytest.importorskip("pandas")
pytest.importorskip("pyarrow")
pytest.importorskip("zarr")
pytest.importorskip("xarray")

from climt._core.compile import ArraySpec  # noqa: E402
from climt.io import (  # noqa: E402
    Checkpoint, Derived, Every, Mean, Output, OutputPlan, PressureLevels, RunStore, Sample,
    Transform, ZonalMean)
from climt.io.host import HostWorker  # noqa: E402
from climt.io.output import BoundOutput  # noqa: E402
from climt.io.schedule import emit_times  # noqa: E402

START = datetime(2000, 1, 1)
DT = timedelta(hours=1)
X = ArraySpec("K", ("lat", "lon"), (3, 4))


def _bound_plan(root, analyses, specs=None, model=None, **kwargs):
    specs = specs or {"x": X}
    plan = OutputPlan(root, analyses, **kwargs)
    plan.bind(specs, START, DT, 0, np, model=model)
    return plan


# -- errors and messages ------------------------------------------------------
def test_mixed_datetime_and_timedelta_is_a_type_error():
    with pytest.raises(TypeError, match="mixes datetime and timedelta"):
        emit_times(Every(hours=1), timedelta(0), START, START + DT)


def test_derived_dim_that_no_input_has():
    d = Derived("y", "K", ("lat", "plev"), ["x"], lambda xp, x: x)
    with pytest.raises(ValueError, match="'y'.*'plev'"):
        d.spec({"x": X})


def test_mean_over_a_missing_dim_names_output_step_and_field():
    o = Output("bad", ["x"], [ZonalMean(), Mean(Every(hours=1))])
    with pytest.raises(ValueError, match="bad.*'x'.*ZonalMean.*lon"):
        BoundOutput(o, {"x": ArraySpec("K", ("lat",), (3,))})


def test_submit_to_an_unknown_output():
    w = HostWorker(None, {}, {}, maxsize=1)
    with pytest.raises(KeyError, match="nope"):
        w.submit("nope", "samples", [])
    w.close()


# -- hardening -------------------------------------------------------------------
def test_one_output_in_two_plans():
    """What an output learns from a model stays with the plan: here pressure
    decreases along the column in one model and increases in the other."""
    spec = ArraySpec("K", ("mid_levels",), (4,))
    out = Output("t", ["x"], [PressureLevels([50000.0]), Sample(Every(hours=1))])
    p = np.array([1e5, 7e4, 4e4, 1e4])
    plans = []
    for pressure in (p, p[::-1]):
        plan = OutputPlan(None, [out])
        fields = {"x": np.log(pressure), "air_pressure": pressure}
        plan.bind({"x": spec, "air_pressure": ArraySpec("Pa", spec.dims, spec.shape)},
                  START, DT, 0, np, fields=fields)
        plans.append((plan, fields))
    for plan, fields in plans:
        emitted, _ = plan.device_emit(plan.carries, fields, ("t",), np)
        np.testing.assert_allclose(emitted["t"]["x"], [np.log(50000.0)], rtol=1e-13)


def test_pressure_levels_refuse_other_dim_order():
    p = np.broadcast_to(np.linspace(1e5, 1e4, 5)[:, None, None], (5, 3, 4)).copy()
    spec = ArraySpec("K", ("mid_levels", "lat", "lon"), (5, 3, 4))
    pspec = ArraySpec("Pa", ("mid_levels", "lon", "lat"), (5, 4, 3))
    levels = PressureLevels([50000.0])
    levels.bind(p, axis=0)
    with pytest.raises(ValueError, match="order"):
        levels.transform(p, spec, {"air_pressure": p.transpose(0, 2, 1)},
                         {"air_pressure": pspec}, np)


def test_pressure_levels_need_the_air_pressure_spec():
    p = np.linspace(1e5, 1e4, 5)
    spec = ArraySpec("K", ("mid_levels",), (5,))
    with pytest.raises(KeyError, match="PressureLevels.*air_pressure"):
        PressureLevels([50000.0]).transform(p, spec, {"air_pressure": p}, {}, np)


def test_second_bind_with_other_specs_is_refused():
    plan = _bound_plan(None, [Output("time_mean_1h", ["x"], [Mean(Every(hours=1))])])
    with pytest.raises(ValueError, match="'x'"):
        plan.bind({"x": ArraySpec("degC", X.dims, X.shape)}, START, DT, 0, np)


@pytest.mark.parametrize("name", ["a/b", "a" + os.sep + "b"])
def test_store_refuses_group_names_with_a_separator(tmp_path, name):
    store = RunStore(tmp_path, (), START, "datetime")
    with pytest.raises(ValueError, match="group"):
        store.append_table(name, pd.DataFrame({"v": [1]}))
    with pytest.raises(ValueError, match="group"):
        store.append_grids(name, START, None, {"v": np.zeros(3)}, {}, {})


def test_commit_and_checkpoint_fsync_file_and_directory(tmp_path, monkeypatch):
    synced = []
    real = os.fsync

    def record(fd):
        synced.append(fd)
        real(fd)

    monkeypatch.setattr(os, "fsync", record)
    store = RunStore(tmp_path / "s", (), START, "datetime")
    store.commit()
    assert len(synced) >= 2          # run.json.tmp, then the directory
    synced.clear()
    plan = _bound_plan(tmp_path / "p", [Output("time_mean_1h", ["x"], [Mean(Every(hours=1))]),
                                        Checkpoint(Every(hours=1))])
    synced.clear()
    plan._write_checkpoint(None)
    assert len(synced) >= 3          # checkpoint.pkl, its directory, checkpoints/


def test_signal_between_last_check_and_restore_is_redelivered(monkeypatch):
    if threading.current_thread() is not threading.main_thread():
        pytest.skip("signals need the main thread")
    plan = _bound_plan(None, [Output("time_mean_1h", ["x"], [Mean(Every(hours=1))])])
    real = OutputPlan._restore_handlers

    def late(installed):
        os.kill(os.getpid(), signal.SIGINT)   # arrives after the post-yield check
        real(installed)

    monkeypatch.setattr(OutputPlan, "_restore_handlers", staticmethod(late))
    with pytest.raises(KeyboardInterrupt):
        with plan.running(None):
            pass


class _Model:
    def __init__(self):
        self.time = START
        self.step_index = 0


def test_resume_refuses_a_checkpoint_with_another_carry_layout(tmp_path):
    analyses = [Output("time_mean_1h", ["x"], [Mean(Every(hours=1))]), Checkpoint(Every(hours=1))]
    plan = _bound_plan(tmp_path, analyses)
    ckpt = plan._write_checkpoint(None) / "checkpoint.pkl"
    payload = pickle.loads(ckpt.read_bytes())
    del payload["device"]["time_mean_1h/0"]["own"]["sum:x"]  # an older carry layout
    ckpt.write_bytes(pickle.dumps(payload))
    resumed = OutputPlan(tmp_path, [Output("time_mean_1h", ["x"], [Mean(Every(hours=1))]),
                                    Checkpoint(Every(hours=1))], resume="latest")
    with pytest.raises(ValueError, match="carry layout"):
        resumed.bind({"x": X}, START, DT, 0, np)


def test_a_transform_that_changes_the_shape_must_say_so():
    class FirstLongitude(Transform):
        def apply(self, field, xp):
            return field[..., 0]

    bound = BoundOutput(Output("o", ["x"], [FirstLongitude(), Sample(Every(hours=1))]), {"x": X})
    with pytest.raises(ValueError, match=r"FirstLongitude.*\(3,\).*spec\(\)"):
        bound.emit({}, {"x": np.zeros((3, 4))}, np)


def test_stale_parquet_parts_without_run_json_are_refused(tmp_path):
    (tmp_path / "tracks").mkdir()
    pd.DataFrame({"v": [1]}).to_parquet(tmp_path / "tracks" / "part-0000.parquet")
    with pytest.raises(ValueError, match="run.json"):
        _bound_plan(tmp_path, [Output("time_mean_1h", ["x"], [Mean(Every(hours=1))])])


def test_zarr_without_run_json_is_refused(tmp_path):
    (tmp_path / "output.zarr").mkdir()
    with pytest.raises(ValueError, match="output.zarr but no run.json"):
        _bound_plan(tmp_path, [Output("time_mean_1h", ["x"], [Mean(Every(hours=1))])])


def test_close_is_quiet_when_nothing_is_pending():
    model = _Model()
    plan = _bound_plan(None, [Output("time_mean_1h", ["x"], [Mean(Every(hours=1))])], model=model)
    model.time = START + 5 * DT   # advanced elsewhere (run_function, a list run)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        plan.close()


def test_monitor_attaches_through_the_public_hook():
    plan = OutputPlan(None, [Output("time_mean_1h", ["x"], [Mean(Every(hours=1))])])
    monitor = plan.monitor(DT)
    assert plan.attached_monitor is monitor
    assert plan.steps_since_cut == 0


def test_signal_does_not_mask_an_error_in_the_body():
    if threading.current_thread() is not threading.main_thread():
        pytest.skip("signals need the main thread")
    plan = _bound_plan(None, [Output("time_mean_1h", ["x"], [Mean(Every(hours=1))])])
    previous = signal.getsignal(signal.SIGINT)
    with pytest.raises(RuntimeError, match="blow-up"):
        with plan.running(None):
            os.kill(os.getpid(), signal.SIGINT)   # sets the flag mid-stretch
            raise RuntimeError("blow-up")
    assert signal.getsignal(signal.SIGINT) is previous
