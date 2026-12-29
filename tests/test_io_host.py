import time as _time
from datetime import datetime, timedelta

import numpy as np
import pytest

pd = pytest.importorskip("pandas")
pytest.importorskip("pyarrow")

from climt._core.compile import ArraySpec  # noqa: E402
from climt.io.host import HostWorker  # noqa: E402
from climt.io.schedule import Every  # noqa: E402
from climt.io.steps import HostStep  # noqa: E402

T0 = datetime(2000, 1, 1)


class Recording(HostStep):
    def init(self, specs):
        return {"seen": [], "emits": []}

    def update(self, carry, fields, time):
        carry["seen"].append(time)
        return carry

    def emit(self, carry, time):
        carry["emits"].append((time, list(carry["seen"])))
        return None, carry


def test_signature_is_the_class_and_the_period():
    assert Recording(Every(hours=1)).signature() == ("Recording", "1h")


def test_samples_and_emits_arrive_in_order():
    a = Recording(Every(hours=1))
    w = HostWorker(None, {"rec": a}, {"rec": {}})
    for i in range(1, 11):
        w.submit("rec", "samples", [(i, {"x": np.zeros(1)})])
        if i % 5 == 0:
            w.submit("rec", "emit", (i, (i - 5, i)))
    w.drain()
    w.raise_pending()
    carry = w.get_carries()["rec"]
    assert carry["seen"] == list(range(1, 11))
    assert carry["emits"] == [(5, [1, 2, 3, 4, 5]), (10, list(range(1, 11)))]
    w.close()
    w.close()


class Boom(HostStep):
    updates = 0

    def init(self, specs):
        return None

    def update(self, carry, fields, time):
        type(self).updates += 1
        raise ValueError("boom")


def test_worker_exception_raised_in_caller():
    Boom.updates = 0
    w = HostWorker(None, {"b": Boom(Every(hours=1))}, {"b": {}}, maxsize=1)
    for i in range(5):   # must not deadlock after the exception
        w.submit("b", "samples", [(i, {"x": 0})])
    w.drain()
    assert Boom.updates == 1   # the worker stops processing after the exception
    with pytest.raises(ValueError, match="boom"):
        w.raise_pending()
    w.close()


class Slow(Recording):
    def update(self, carry, fields, time):
        _time.sleep(0.05)
        return super().update(carry, fields, time)


def test_full_queue_blocks_not_drops():
    w = HostWorker(None, {"s": Slow(Every(hours=1))}, {"s": {}}, maxsize=1)
    t = _time.perf_counter()
    for i in range(20):
        w.submit("s", "samples", [(i, {"x": 0})])
    elapsed = _time.perf_counter() - t
    w.drain()
    assert w.get_carries()["s"]["seen"] == list(range(20))
    assert elapsed >= 0.5
    w.close()


class Table(HostStep):
    def init(self, specs):
        return []

    def update(self, carry, fields, time):
        return carry + [float(fields["x"])]

    def emit(self, carry, time):
        return pd.DataFrame({"x": carry}), []


class Grid(Table):
    def output_specs(self, specs):
        return {"x": ArraySpec("1", ("sample",), (1,))}

    def emit(self, carry, time):
        return {"x": np.array(carry)}, []


def test_dataframe_emit_becomes_parquet_part(tmp_path):
    from climt.io.store import RunStore
    store = RunStore(tmp_path, ("sig",), T0, "datetime")
    hours = [T0 + timedelta(hours=i) for i in range(3)]
    w = HostWorker(store, {"tab": Table(Every(hours=1))}, {"tab": {}})
    w.submit("tab", "samples", [(t, {"x": i}) for i, t in enumerate(hours)])
    w.submit("tab", "emit", (hours[-1], (T0, hours[-1])))
    w.drain()
    w.raise_pending()
    w.close()
    store.commit()
    df = pd.read_parquet(tmp_path / "tab" / "part-0000.parquet")
    assert list(df["x"]) == [0.0, 1.0, 2.0]


def test_grid_emit_goes_to_zarr(tmp_path):
    from climt.io.store import RunStore, open_run
    store = RunStore(tmp_path, ("sig",), T0, "datetime")
    t1 = T0 + timedelta(hours=1)
    w = HostWorker(store, {"g": Grid(Every(hours=1))}, {"g": {}})
    w.submit("g", "samples", [(t1, {"x": 3.0})])
    w.submit("g", "emit", (t1, (T0, t1)))
    w.drain()
    w.raise_pending()
    w.close()
    store.commit()
    assert float(open_run(tmp_path)["g"]["x"].values[0, 0]) == 3.0


def test_in_memory_results():
    w = HostWorker(None, {"g": Grid(Every(hours=1))}, {"g": {}})
    w.submit("g", "samples", [(1, {"x": 2.0})])
    w.submit("g", "emit", (1, (0, 1)))
    w.drain()
    w.close()
    name, t, bounds, out = w.results[0]
    assert (name, t, bounds) == ("g", 1, (0, 1))
    assert list(out["x"]) == [2.0]


X_SPEC = {"x": ArraySpec("K", ("lat",), (3,))}


class MeanOfX(HostStep):
    def init(self, specs):
        return []

    def update(self, carry, fields, time):
        return carry + [fields["x"]]

    def emit(self, carry, time):
        return {"x": np.mean(carry, axis=0)}, []


def _emit_once(tmp_path, step, name="out"):
    from climt.io.store import RunStore
    store = RunStore(tmp_path, ("sig",), T0, "datetime")
    t1 = T0 + timedelta(hours=1)
    w = HostWorker(store, {name: step}, {name: X_SPEC})
    w.submit(name, "samples", [(t1, {"x": np.arange(3.0)})])
    w.submit(name, "emit", (t1, (T0, t1)))
    w.drain()
    try:
        w.raise_pending()
    finally:
        w.close()
    store.commit()
    return store


def test_grid_emit_named_as_a_field_takes_its_spec(tmp_path):
    from climt.io.store import open_run
    _emit_once(tmp_path, MeanOfX(Every(hours=1)), "m")
    x = open_run(tmp_path)["m"]["x"]
    assert x.dims == ("time", "lat") and x.attrs["units"] == "K"


class WrongShape(MeanOfX):
    def emit(self, carry, time):
        return {"x": np.zeros(5)}, []


class NotAField(MeanOfX):
    def emit(self, carry, time):
        return {"histogram": np.zeros(5)}, []


@pytest.mark.parametrize("cls", [WrongShape, NotAField])
def test_grid_emit_without_a_spec_raises(tmp_path, cls):
    with pytest.raises(ValueError, match="output_specs"):
        _emit_once(tmp_path, cls(Every(hours=1)))


class HistogramWithSpecs(NotAField):
    def output_specs(self, specs):
        return {"histogram": ArraySpec("1", ("bin",), (5,))}


def test_grid_emit_with_output_specs(tmp_path):
    from climt.io.store import open_run
    _emit_once(tmp_path, HistogramWithSpecs(Every(hours=1)), "h")
    assert open_run(tmp_path)["h"]["histogram"].dims == ("time", "bin")
