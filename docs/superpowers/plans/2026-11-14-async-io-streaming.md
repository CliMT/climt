# Asynchronous Output and Live Monitoring Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Take output and visualisation out of the climt time loop: a `sympl.Monitor` that hands each sample to a storage server (lossless, zarr) which re-publishes it to any number of live viewers (lossy), with a terminal tail, a plot-function viewer and a Panel dashboard.

**Architecture:** The simulation's `StreamPublisher` (ZeroMQ DEALER) sends *segments* to a `StreamServer` (ROUTER), which appends each to a `RunStore` (zarr via xarray, a small summary store, and an atomically replaced status file), acknowledges it, then fans it out on a PUB socket. Viewers use `StreamSubscriber` (SUB, newest-wins) and read history from the store. Acknowledgements give the publisher bounded backpressure, so storage is lossless and viewing never slows the run.

**Tech Stack:** Python ≥ 3.10, pyzmq, numpy, xarray, zarr (2 or 3), sympl, matplotlib, Panel + HoloViews, pytest.

**Spec:** `docs/superpowers/specs/2026-11-14-async-io-streaming-design.md`

## Global Constraints

- All code lives in `climt/io/`. `import climt` must not import `climt.io`, `zmq`, `zarr`, `panel`, `holoviews` or `matplotlib`.
- `import climt.io` may import `zmq`, `numpy`, `sympl` only. `xarray`/`zarr` are imported inside the functions that use a store. `matplotlib` only inside `climt/io/liveplot.py`; `panel`/`holoviews` only inside `climt/io/dashboard.py`; neither module is imported by `climt/io/__init__.py`.
- Nothing received from a socket is ever unpickled or evaluated. Wire format is JSON + raw array bytes only.
- Magic frames, verbatim: segment `b"CLIMTSEG1"`, acknowledgement `b"CLIMTACK1"`.
- Run id pattern, verbatim: `^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$`. Every function that turns a run id into a path validates it first.
- PUB topic frame is `run_id.encode() + b"\x00"`.
- Default endpoints: ingest `tcp://127.0.0.1:5555`, publish `tcp://127.0.0.1:5556`. Never default to `0.0.0.0` or `*` as the host.
- Summary statistics, in this order: `("mean", "min", "max", "nonfinite")`.
- All zarr access goes through xarray with `consolidated=False`. Code must work with zarr-python 2 and 3.
- Model time types supported: `datetime.datetime` and `datetime.timedelta` (including subclasses such as climt's `UnytTimeDelta`). Anything else raises `TypeError`.
- Every socket this package creates sets `zmq.LINGER` to at most 2000 ms.
- Python: run everything with `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python`, as `python -m pytest ...` from the worktree root `/Users/joymonteiro/github/climt/.worktrees/async-io` (branch `feature/async-io-streaming`). Do not push.
- Lint: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini` stays clean (max line length 150).
- Tests that need an optional package start with `pytest.importorskip("<package>")`. Tests bind only `tcp://127.0.0.1:*` (free port) and never fixed ports. Test output must be free of warnings this package causes.
- Every test that waits uses a deadline (`wait_for` from `tests/io_helpers.py`), never a bare long `sleep`.
- Commit messages end with the committing agent's own `Co-Authored-By:` attribution trailer.

## Review Focus

- **The simulation exits without calling `close()`** (crash, Ctrl-C, forgotten call) while segments are unsent: the interpreter must exit within seconds, not hang on ZeroMQ's default infinite linger. Pinned in Task 4 (`test_exit_without_close_does_not_hang`).
- **The storage server is restarted, or crashed between writing data and committing the status file:** a new `RunStore` on the same root continues an intact run from its status file, and refuses with `StoreInconsistentError` when the zarr length disagrees with the committed length. Pinned in Task 2.
- **Model time beyond the nanosecond datetime range** (a run that reaches year 2263 or starts in year 3000): appends succeed and `open(run_id, decode_times=False)` returns correct seconds. Pinned in Task 2.
- **A field that is entirely NaN, or integer/boolean:** the summary is computed without warnings; `nonfinite` counts are right; dtypes survive storage. Pinned in Task 2.
- **Two run ids where one is a prefix of the other** (`a` and `ab`): a subscriber filtered to `a` never receives `ab`. Pinned in Task 5.

## File Structure

| File | Responsibility | Action |
|---|---|---|
| `climt/io/__init__.py` | public names of the package | Create (Task 1), extend in later tasks |
| `climt/io/errors.py` | exception types | Create |
| `climt/io/segment.py` | `Segment`, `Field`, state/array → segment, wire encode/decode, segment → state | Create |
| `climt/io/store.py` | `RunStore`: zarr + summary + status file | Create |
| `climt/io/server.py` | `StreamServer` | Create |
| `climt/io/publisher.py` | `StreamPublisher` (a `sympl.Monitor`) | Create |
| `climt/io/subscriber.py` | `StreamSubscriber` | Create |
| `climt/io/local.py` | `monitor_session`, `MonitorSession`: child-process lifecycle | Create |
| `climt/io/cli.py`, `climt/io/__main__.py` | `python -m climt.io ...` | Create |
| `climt/io/liveplot.py` | plot-function viewer | Create |
| `climt/io/dashboard.py` | `DashboardModel` and the Panel app | Create |
| `setup.py` | `extras_require` `stream` and `dashboard` | Modify |
| `requirements_dev.txt` | add `pyzmq`, `zarr` | Modify |
| `tests/io_helpers.py` | `make_state`, `make_segment`, `wait_for` | Create |
| `tests/conftest.py` | `stream_server` fixture | Modify |
| `tests/test_io_*.py` | one test file per module | Create |
| `examples/async_monitoring.py` | runnable example | Create |
| `docs/user-guide/async_monitoring.qmd`, `docs/_quarto.yml`, `HISTORY.rst` | user documentation | Create / Modify |

---

### Task 1: Segments and the wire format

**Files:**
- Create: `climt/io/__init__.py`, `climt/io/errors.py`, `climt/io/segment.py`, `tests/io_helpers.py`, `tests/test_io_segment.py`
- Modify: `setup.py` (add `extras_require={"stream": ["pyzmq", "zarr"], "dashboard": ["pyzmq", "zarr", "panel", "holoviews", "bokeh"]}` to the `setup(...)` call), `requirements_dev.txt` (append `pyzmq` and `zarr`)

**Interfaces:**
- Produces, in `climt/io/errors.py`: `StreamError(Exception)`; `SegmentFormatError(StreamError, ValueError)`; `StreamStalledError(StreamError)`; `StreamRejectedError(StreamError)`; `StoreSchemaError(StreamError, ValueError)`; `StoreInconsistentError(StreamError)`.
- Produces, in `climt/io/segment.py` (all re-exported from `climt.io`):

```python
MAGIC = b"CLIMTSEG1"
ACK_MAGIC = b"CLIMTACK1"
RUN_ID_PATTERN = r"^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$"

@dataclass(frozen=True)
class Field:
    name: str
    dims: tuple          # spatial dimension names, time excluded
    units: str
    data: np.ndarray     # shape (n_times, *spatial_shape), C-contiguous

@dataclass(frozen=True)
class Segment:
    run_id: str
    session: str
    seq: int
    time_kind: str       # "datetime" or "timedelta"
    time_origin: str     # ISO 8601 of the first time for "datetime"; "" for "timedelta"
    times: np.ndarray    # float64, shape (n_times,): seconds from time_origin, or elapsed seconds
    fields: tuple        # of Field, in publish order
    wall_time: float     # time.time() when built

    @property
    def field_names(self) -> tuple: ...
    def field(self, name: str) -> Field: ...        # KeyError if absent
    def model_times(self) -> list: ...              # datetime or timedelta objects

def validate_run_id(run_id: str) -> str            # returns run_id; SegmentFormatError if it does not match
def new_run_id() -> str                            # "run-" + UTC "%Y%m%dT%H%M%S" + "-" + 4 hex chars
def segment_from_arrays(times, arrays, dims, units, *, run_id, session, seq) -> Segment
def segment_from_state(state, *, run_id, session, seq, store_names=None) -> Segment
def encode_segment(segment: Segment) -> list       # frames: MAGIC, header JSON, one buffer per field
def decode_segment(frames) -> Segment              # SegmentFormatError on any inconsistency
def encode_ack(run_id, session, seq, status, message="") -> list   # [ACK_MAGIC, JSON bytes]
def decode_ack(frames) -> dict                     # keys run_id, session, seq, status, message
def segment_to_state(segment: Segment, index: int = -1) -> dict
```

- `segment_from_arrays`: `times` is a sequence of `datetime` or of `timedelta` (not mixed → `TypeError`); `arrays` maps name → anything `np.asarray` accepts with leading length `len(times)` (else `ValueError`); `dims` maps name → tuple of spatial dim names whose length must equal `array.ndim - 1` (else `ValueError`); `units` maps name → str. Arrays are copied to C order. Only dtype kinds `b`, `i`, `u`, `f` are allowed (else `TypeError`).
- `segment_from_state`: reads `state["time"]`; for every other entry takes `np.asarray(value.values)`, `value.dims`, `value.attrs.get("units", "")`; silently skips entries whose dtype kind is not in `biuf`; with `store_names`, keeps only those names and raises `KeyError` naming any that are absent or non-numeric. The result has one time sample and its data is a copy.
- Header JSON keys, exactly: `run_id`, `session`, `seq`, `time_kind`, `time_origin`, `times` (list of float), `wall_time`, `fields` (list of `{"name", "dims", "units", "dtype", "shape"}`; `dtype` is `array.dtype.str`).
- `encode_ack` and `decode_ack` do not validate `run_id` (an error acknowledgement may echo a bad one).
- `segment_to_state` returns `{"time": <datetime|timedelta>, name: sympl.DataArray(data[index], dims=field.dims, attrs={"units": field.units}), ...}`.
- Produces, in `tests/io_helpers.py`:

```python
T0 = datetime(2000, 1, 1)

def make_state(step=0, nlev=4, dt=600):
    """Column state at T0 + step*dt seconds. air_temperature is 250.0 + step everywhere."""
    return {
        "time": T0 + timedelta(seconds=step * dt),
        "air_temperature": DataArray(np.full((nlev, 1, 1), 250.0 + step),
                                     dims=("mid_levels", "lat", "lon"), attrs={"units": "degK"}),
        "surface_temperature": DataArray(np.full((1, 1), 300.0),
                                         dims=("lat", "lon"), attrs={"units": "degK"}),
        "area_type": DataArray(np.array([["sea"]]), dims=("lat", "lon"),
                               attrs={"units": "dimensionless"}),
    }

def make_segment(step=0, run_id="run", session="s", seq=None, **state_kwargs) -> Segment
    # segment_from_state(make_state(step, **state_kwargs), run_id=run_id, session=session,
    #                    seq=step if seq is None else seq)

def wait_for(predicate, timeout=5.0, interval=0.02) -> bool
    # polls predicate() until true or timeout; returns the final truth value
```

(`DataArray` is `sympl.DataArray`.)

- [ ] **Step 1: Write `tests/io_helpers.py` and the failing tests in `tests/test_io_segment.py`**

```python
import json
import subprocess
import sys
from datetime import datetime, timedelta

import numpy as np
import pytest

from .io_helpers import T0, make_segment, make_state


def test_importing_climt_does_not_import_the_io_stack():
    code = ("import sys, climt\n"
            "bad = [m for m in ('climt.io', 'zmq', 'panel', 'holoviews')"
            " if m in sys.modules]\n"
            "print('LOADED:' + ','.join(bad))\n")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip().splitlines()[-1] == "LOADED:"


def test_segment_from_state_copies_numeric_fields_and_skips_strings():
    from climt.io import segment_from_state
    state = make_state(step=3)
    seg = segment_from_state(state, run_id="run", session="abc", seq=7)
    assert seg.field_names == ("air_temperature", "surface_temperature")
    assert (seg.run_id, seg.session, seg.seq) == ("run", "abc", 7)
    assert seg.time_kind == "datetime"
    assert seg.time_origin == (T0 + timedelta(seconds=1800)).isoformat()
    np.testing.assert_array_equal(seg.times, [0.0])
    f = seg.field("air_temperature")
    assert f.dims == ("mid_levels", "lat", "lon") and f.units == "degK"
    assert f.data.shape == (1, 4, 1, 1) and f.data.flags["C_CONTIGUOUS"]
    state["air_temperature"].values[:] = -1.0          # the loop mutates in place
    assert np.all(f.data == 253.0)
    assert seg.model_times() == [T0 + timedelta(seconds=1800)]


def test_store_names_selects_and_reports_missing_names():
    from climt.io import segment_from_state
    seg = segment_from_state(make_state(), run_id="run", session="s", seq=0,
                             store_names=["surface_temperature"])
    assert seg.field_names == ("surface_temperature",)
    with pytest.raises(KeyError, match="not_there"):
        segment_from_state(make_state(), run_id="run", session="s", seq=0,
                           store_names=["not_there"])
    with pytest.raises(KeyError, match="area_type"):
        segment_from_state(make_state(), run_id="run", session="s", seq=0,
                           store_names=["area_type"])


def test_timedelta_time_and_rejected_time_types():
    from climt.io import segment_from_state
    state = make_state()
    state["time"] = timedelta(hours=2)
    seg = segment_from_state(state, run_id="run", session="s", seq=0)
    assert seg.time_kind == "timedelta" and seg.time_origin == ""
    np.testing.assert_array_equal(seg.times, [7200.0])
    assert seg.model_times() == [timedelta(hours=2)]
    state["time"] = 12.5
    with pytest.raises(TypeError):
        segment_from_state(state, run_id="run", session="s", seq=0)


def test_unyt_state_container_is_accepted():
    from climt import UnytStateContainer
    from climt.io import segment_from_state
    state = {"time": T0,
             "air_temperature": UnytStateContainer(
                 np.full((4, 1, 1), 250.0), dims=("mid_levels", "lat", "lon"), attrs={"units": "K"})}
    f = segment_from_state(state, run_id="run", session="s", seq=0).field("air_temperature")
    assert f.dims == ("mid_levels", "lat", "lon") and f.units == "K" and f.data.shape == (1, 4, 1, 1)


def test_segment_from_arrays_stacks_many_times_and_validates():
    from climt.io import segment_from_arrays
    times = [T0 + timedelta(seconds=600 * i) for i in range(3)]
    data = np.asfortranarray(np.arange(24, dtype="float32").reshape(3, 4, 2))
    seg = segment_from_arrays(times, {"x": data}, {"x": ("lev", "lat")}, {"x": "K"},
                              run_id="run", session="s", seq=0)
    np.testing.assert_array_equal(seg.times, [0.0, 600.0, 1200.0])
    f = seg.field("x")
    assert f.data.dtype == np.float32 and f.data.flags["C_CONTIGUOUS"]
    np.testing.assert_array_equal(f.data, data)
    kw = dict(run_id="run", session="s", seq=0)
    with pytest.raises(ValueError):                    # leading length != len(times)
        segment_from_arrays(times, {"x": data[:2]}, {"x": ("lev", "lat")}, {"x": "K"}, **kw)
    with pytest.raises(ValueError):                    # dims do not match rank
        segment_from_arrays(times, {"x": data}, {"x": ("lev",)}, {"x": "K"}, **kw)
    with pytest.raises(TypeError):                     # mixed time types
        segment_from_arrays([T0, timedelta(1), T0], {"x": data}, {"x": ("lev", "lat")}, {"x": "K"}, **kw)
    with pytest.raises(TypeError):                     # non-numeric dtype
        segment_from_arrays(times, {"x": np.array(["a", "b", "c"])}, {"x": ()}, {"x": ""}, **kw)


@pytest.mark.parametrize("dtype", ["float64", "float32", "int64", "bool"])
def test_wire_round_trip_preserves_everything(dtype):
    from climt.io import decode_segment, encode_segment, segment_from_arrays
    times = [timedelta(seconds=s) for s in (0, 30)]
    data = (np.arange(12).reshape(2, 3, 2) % 2).astype(dtype)
    seg = segment_from_arrays(times, {"x": data, "y": data[:, 0, 0]}, {"x": ("a", "b"), "y": ()},
                              {"x": "m s^-1", "y": ""}, run_id="r.1_a-b", session="s1", seq=4)
    frames = [bytes(memoryview(f)) for f in encode_segment(seg)]
    assert frames[0] == b"CLIMTSEG1" and len(frames) == 4
    assert set(json.loads(frames[1])) == {
        "run_id", "session", "seq", "time_kind", "time_origin", "times", "wall_time", "fields"}
    back = decode_segment(frames)
    assert (back.run_id, back.session, back.seq, back.time_kind, back.time_origin) == \
        ("r.1_a-b", "s1", 4, "timedelta", "")
    np.testing.assert_array_equal(back.times, seg.times)
    assert back.wall_time == seg.wall_time
    for name in ("x", "y"):
        a, b = seg.field(name), back.field(name)
        assert (a.dims, a.units, a.data.dtype) == (b.dims, b.units, b.data.dtype)
        np.testing.assert_array_equal(a.data, b.data)


def _frames(seg=None):
    from climt.io import encode_segment
    return [bytes(memoryview(f)) for f in encode_segment(seg or make_segment())]


def _with_header(frames, **changes):
    header = json.loads(frames[1])
    header.update(changes)
    return [frames[0], json.dumps(header).encode()] + frames[2:]


@pytest.mark.parametrize("corrupt", [
    lambda f: [b"NOTCLIMT"] + f[1:],                       # wrong magic
    lambda f: f[:-1],                                      # a payload frame missing
    lambda f: f + [b"extra"],                              # an extra frame
    lambda f: f[:2] + [f[2][:-1]] + f[3:],                 # payload one byte short
    lambda f: [f[0], b"{not json"] + f[2:],                # header is not JSON
    lambda f: [f[0], b"[1, 2]"] + f[2:],                   # header is not an object
    lambda f: _with_header(f, run_id="../evil"),
    lambda f: _with_header(f, run_id=""),
    lambda f: _with_header(f, run_id="a" * 65),
    lambda f: _with_header(f, times=[0.0, 1.0]),           # leading dim != number of times
    lambda f: _with_header(f, time_kind="lunar"),
    lambda f: _with_header(f, seq="zero"),
    lambda f: [f[0], json.dumps({k: v for k, v in json.loads(f[1]).items() if k != "fields"}).encode()] + f[2:],
    lambda f: [],
])
def test_decode_rejects_inconsistent_messages(corrupt):
    from climt.io import SegmentFormatError, decode_segment
    with pytest.raises(SegmentFormatError):
        decode_segment(corrupt(_frames()))


@pytest.mark.parametrize("dtype", ["|O", "<U3", "<M8[ns]", "not-a-dtype"])
def test_decode_rejects_non_numeric_dtypes(dtype):
    from climt.io import SegmentFormatError, decode_segment
    frames = _frames()
    header = json.loads(frames[1])
    header["fields"][0]["dtype"] = dtype
    with pytest.raises(SegmentFormatError):
        decode_segment([frames[0], json.dumps(header).encode()] + frames[2:])


def test_run_id_helpers():
    import re
    from climt.io import RUN_ID_PATTERN, SegmentFormatError, new_run_id, validate_run_id
    assert RUN_ID_PATTERN == r"^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$"
    assert re.match(RUN_ID_PATTERN, new_run_id()) and new_run_id().startswith("run-")
    assert validate_run_id("exp_1.a-b") == "exp_1.a-b"
    for bad in ("", ".hidden", "a/b", "a b", "a\x00", "x" * 65, 5):
        with pytest.raises(SegmentFormatError):
            validate_run_id(bad)


def test_ack_round_trip_and_rejection():
    from climt.io import SegmentFormatError, decode_ack, encode_ack
    frames = encode_ack("run", "s", 3, "error", "schema changed")
    assert frames[0] == b"CLIMTACK1"
    assert decode_ack(frames) == {"run_id": "run", "session": "s", "seq": 3,
                                  "status": "error", "message": "schema changed"}
    for bad in ([b"CLIMTSEG1", frames[1]], [frames[0]], [frames[0], b"nope"], []):
        with pytest.raises(SegmentFormatError):
            decode_ack(bad)


def test_segment_to_state_rebuilds_a_sympl_state():
    import sympl
    from climt.io import segment_from_arrays, segment_to_state
    times = [T0, T0 + timedelta(seconds=600)]
    data = np.stack([np.full((4, 1, 1), 1.0), np.full((4, 1, 1), 2.0)])
    seg = segment_from_arrays(times, {"air_temperature": data},
                              {"air_temperature": ("mid_levels", "lat", "lon")},
                              {"air_temperature": "degK"}, run_id="run", session="s", seq=0)
    state = segment_to_state(seg)
    assert state["time"] == T0 + timedelta(seconds=600)
    da = state["air_temperature"]
    assert isinstance(da, sympl.DataArray)
    assert da.dims == ("mid_levels", "lat", "lon") and da.attrs["units"] == "degK"
    assert np.all(da.values == 2.0)
    assert np.all(segment_to_state(seg, index=0)["air_temperature"].values == 1.0)
```

- [ ] **Step 2: Run the tests and confirm they fail**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_segment.py -q`
Expected: FAIL with `ModuleNotFoundError: No module named 'climt.io'` (the first test passes).

- [ ] **Step 3: Implement `climt/io/errors.py`, `climt/io/segment.py`, `climt/io/__init__.py`; edit `setup.py` and `requirements_dev.txt`**

`decode_segment` wraps every failure (JSON errors, missing keys, wrong types, `np.dtype` failures, length mismatches) in `SegmentFormatError`; it must not let `KeyError`, `TypeError` or `ValueError` from malformed input escape as anything else. Decoded arrays are built with `np.frombuffer(...).reshape(shape)` (a read-only view is fine). `encode_segment` passes array memory without an extra copy (`memoryview(data)`).

- [ ] **Step 4: Run the tests and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_segment.py tests/test_pure_wheel_build.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/io setup.py requirements_dev.txt tests/io_helpers.py tests/test_io_segment.py
git commit -m "feat(io): segments and the stream wire format"
```

---

### Task 2: The run store

**Files:**
- Create: `climt/io/store.py`, `tests/test_io_store.py`
- Modify: `climt/io/__init__.py` (export `RunStore`, `STATS`)

**Interfaces:**
- Consumes: `Segment`, `Field`, `validate_run_id`, `StoreSchemaError`, `StoreInconsistentError`, `make_segment`, `make_state`, `T0` from Task 1.
- Produces:

```python
STATS = ("mean", "min", "max", "nonfinite")

class RunStore:
    def __init__(self, root): ...                 # creates the directory if needed
    root: pathlib.Path
    def append(self, segment: Segment) -> int     # committed n_times after the append
    def list_runs(self) -> list                   # sorted run ids that have a status file
    def status(self, run_id: str) -> dict         # KeyError if the run does not exist
    def open(self, run_id: str, decode_times: bool = True)     # xarray.Dataset, committed samples only
    def open_summary(self, run_id: str)                        # xarray.Dataset, committed samples only
```

- Layout under `root`: `<run_id>.zarr`, `<run_id>.summary.zarr`, `<run_id>.json`.
- `<run_id>.zarr`: one variable per field, dims `("time", *field.dims)`, attr `units`, dtype preserved. Coordinate `time` is float64 seconds from the run origin with attrs `{"units": "seconds since <origin ISO>", "calendar": "proleptic_gregorian"}` for `datetime` runs and `{"units": "s", "long_name": "elapsed model time"}` for `timedelta` runs.
- `<run_id>.summary.zarr`: one float64 variable per field, dims `("time", "stat")`, same `time` coordinate. The `stat` dimension has no stored coordinate (string arrays are not portable across zarr formats); the dataset attribute `stats` holds `"mean,min,max,nonfinite"`, and `open_summary` assigns the coordinate `stat = list(STATS)` after opening. `mean`, `min`, `max` are taken over finite values of each time sample (NaN when none are finite); `nonfinite` is the count of NaN/inf values.
- Status file JSON keys, exactly: `run_id`, `n_times` (int), `time_kind`, `time_origin`, `fields` (`{name: {"dims": [...], "units": str, "shape": [...spatial], "dtype": str}}`), `sessions` (`{session: last seq}`), `missing` (list of `{"session": str, "first": int, "last": int}`), `last_model_time` (float seconds from origin), `last_wall_time` (float: the newest stored segment's `wall_time`). Written to a temporary file in `root` and moved into place with `os.replace`.
- `append` order: validate schema → write main store → write summary store → replace status file. The status file is the commit point.
- A segment from a `datetime` run whose `time_origin` differs from the run's is shifted by the difference (parse both with `datetime.fromisoformat`). A segment whose `time_kind` differs from the run's is a schema error.
- A sequence gap (a session's `seq` greater than its last `seq + 1`, or a session's first `seq` greater than 0) is recorded in `missing`; the segment is still stored.
- Before the first append to a run in a given `RunStore` instance, if a status file exists, compare its `n_times` with the `time` length of both zarr stores; if either differs raise `StoreInconsistentError` naming the run and the three lengths.
- `open`/`open_summary` slice to `status["n_times"]`. `open(..., decode_times=False)` returns `time` as float seconds.
- Chunking along `time`: `max(1, min(4096, 4_000_000 // max(1, bytes_per_sample)))` samples per chunk for each variable; spatial dims are not chunked.

- [ ] **Step 1: Write the failing tests in `tests/test_io_store.py`**

```python
import json
import warnings
from datetime import datetime, timedelta

import numpy as np
import pytest

from .io_helpers import T0, make_segment

pytest.importorskip("zarr")
xr = pytest.importorskip("xarray")


def _store(tmp_path):
    from climt.io import RunStore
    return RunStore(tmp_path / "runs")


def _arrays_segment(times, arrays, dims, seq=0, run_id="run", session="s"):
    from climt.io import segment_from_arrays
    return segment_from_arrays(times, arrays, dims, {k: "1" for k in arrays},
                               run_id=run_id, session=session, seq=seq)


def test_append_writes_three_siblings_and_round_trips(tmp_path):
    store = _store(tmp_path)
    assert store.append(make_segment(0)) == 1
    for name in ("run.zarr", "run.summary.zarr", "run.json"):
        assert (store.root / name).exists()
    ds = store.open("run")
    assert ds["air_temperature"].dims == ("time", "mid_levels", "lat", "lon")
    assert ds["air_temperature"].attrs["units"] == "degK"
    assert np.all(ds["air_temperature"].values == 250.0)
    assert ds["time"].values[0] == np.datetime64(T0)
    assert "area_type" not in ds
    direct = xr.open_zarr(store.root / "run.zarr", consolidated=False)
    assert direct.sizes["time"] == 1


def test_appends_accumulate_in_order(tmp_path):
    store = _store(tmp_path)
    assert [store.append(make_segment(i)) for i in range(3)] == [1, 2, 3]
    ds = store.open("run", decode_times=False)
    np.testing.assert_array_equal(ds["time"].values, [0.0, 600.0, 1200.0])
    np.testing.assert_array_equal(ds["air_temperature"].values[:, 0, 0, 0], [250.0, 251.0, 252.0])
    assert ds["time"].attrs["units"] == "seconds since " + T0.isoformat()
    assert ds["time"].attrs["calendar"] == "proleptic_gregorian"


def test_multi_sample_segment_and_elapsed_time_run(tmp_path):
    store = _store(tmp_path)
    times = [timedelta(seconds=30 * i) for i in range(5)]
    data = np.arange(5 * 3, dtype="float64").reshape(5, 3)
    assert store.append(_arrays_segment(times, {"x": data}, {"x": ("lev",)})) == 5
    ds = store.open("run")
    assert ds["time"].dtype == np.float64
    np.testing.assert_array_equal(ds["time"].values, [0.0, 30.0, 60.0, 90.0, 120.0])
    assert ds["time"].attrs["units"] == "s"
    np.testing.assert_array_equal(ds["x"].values, data)


def test_summary_statistics_ignore_nonfinite_values(tmp_path):
    from climt.io import STATS
    assert STATS == ("mean", "min", "max", "nonfinite")
    store = _store(tmp_path)
    data = np.array([[1.0, 2.0, 3.0, np.nan], [np.inf, 4.0, 6.0, 8.0]])
    store.append(_arrays_segment([T0, T0 + timedelta(seconds=1)], {"x": data}, {"x": ("lev",)}))
    s = store.open_summary("run")
    assert s["x"].dims == ("time", "stat") and list(s["stat"].values) == list(STATS)
    np.testing.assert_allclose(s["x"].sel(stat="mean").values, [2.0, 6.0])
    np.testing.assert_allclose(s["x"].sel(stat="min").values, [1.0, 4.0])
    np.testing.assert_allclose(s["x"].sel(stat="max").values, [3.0, 8.0])
    np.testing.assert_array_equal(s["x"].sel(stat="nonfinite").values, [1.0, 1.0])


def test_all_nan_integer_and_boolean_fields_summarise_without_warnings(tmp_path):
    store = _store(tmp_path)
    arrays = {"nan": np.full((1, 3), np.nan),
              "count": np.array([[1, 2, 3]], dtype="int64"),
              "flag": np.array([[True, False, True, True]])}
    dims = {"nan": ("a",), "count": ("a",), "flag": ("b",)}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        store.append(_arrays_segment([T0], arrays, dims))
        s = store.open_summary("run")
        ds = store.open("run")
    assert np.isnan(s["nan"].sel(stat="mean").values[0])
    assert s["nan"].sel(stat="nonfinite").values[0] == 3.0
    assert s["count"].sel(stat="mean").values[0] == 2.0
    assert s["flag"].sel(stat="mean").values[0] == 0.75
    assert ds["count"].dtype == np.int64 and ds["flag"].dtype == np.bool_


@pytest.mark.parametrize("change", ["shape", "extra_field", "units", "dtype", "dims", "time_kind"])
def test_schema_changes_are_rejected_and_leave_the_run_intact(tmp_path, change):
    from climt.io import StoreSchemaError, segment_from_arrays
    store = _store(tmp_path)
    base = dict(run_id="run", session="s")
    store.append(segment_from_arrays([T0], {"x": np.zeros((1, 3))}, {"x": ("lev",)}, {"x": "K"}, seq=0, **base))
    t1 = [T0 + timedelta(seconds=1)]
    bad = {
        "shape": lambda: segment_from_arrays(t1, {"x": np.zeros((1, 4))}, {"x": ("lev",)}, {"x": "K"}, seq=1, **base),
        "extra_field": lambda: segment_from_arrays(t1, {"x": np.zeros((1, 3)), "y": np.zeros((1, 3))},
                                                   {"x": ("lev",), "y": ("lev",)}, {"x": "K", "y": "K"}, seq=1, **base),
        "units": lambda: segment_from_arrays(t1, {"x": np.zeros((1, 3))}, {"x": ("lev",)}, {"x": "degC"}, seq=1, **base),
        "dtype": lambda: segment_from_arrays(t1, {"x": np.zeros((1, 3), dtype="float32")}, {"x": ("lev",)}, {"x": "K"}, seq=1, **base),
        "dims": lambda: segment_from_arrays(t1, {"x": np.zeros((1, 3))}, {"x": ("lat",)}, {"x": "K"}, seq=1, **base),
        "time_kind": lambda: segment_from_arrays([timedelta(1)], {"x": np.zeros((1, 3))}, {"x": ("lev",)}, {"x": "K"}, seq=1, **base),
    }[change]()
    with pytest.raises(StoreSchemaError):
        store.append(bad)
    assert store.status("run")["n_times"] == 1
    assert store.open("run").sizes["time"] == 1
    assert store.append(segment_from_arrays(t1, {"x": np.ones((1, 3))}, {"x": ("lev",)}, {"x": "K"}, seq=1, **base)) == 2


def test_status_file_contents_and_sequence_gaps(tmp_path):
    store = _store(tmp_path)
    store.append(make_segment(0, seq=0))
    store.append(make_segment(1, seq=2))                       # seq 1 never arrived
    store.append(make_segment(2, session="other", seq=3))      # a session that starts at 3
    status = store.status("run")
    assert set(status) == {"run_id", "n_times", "time_kind", "time_origin", "fields", "sessions",
                           "missing", "last_model_time", "last_wall_time"}
    assert status["n_times"] == 3 and status["time_kind"] == "datetime"
    assert status["time_origin"] == T0.isoformat()
    assert status["fields"]["air_temperature"] == {
        "dims": ["mid_levels", "lat", "lon"], "units": "degK", "shape": [4, 1, 1], "dtype": "<f8"}
    assert status["sessions"] == {"s": 2, "other": 3}
    assert status["missing"] == [{"session": "s", "first": 1, "last": 1},
                                 {"session": "other", "first": 0, "last": 2}]
    assert status["last_model_time"] == 1200.0
    assert json.loads((store.root / "run.json").read_text()) == status
    assert not list(store.root.glob("*.tmp*"))


def test_a_new_session_with_a_different_origin_is_shifted_to_the_run_origin(tmp_path):
    store = _store(tmp_path)
    store.append(make_segment(0, session="first", seq=0))
    store.append(make_segment(6, session="second", seq=0))     # its own origin is T0 + 3600 s
    np.testing.assert_array_equal(store.open("run", decode_times=False)["time"].values, [0.0, 3600.0])


def test_a_new_store_instance_continues_an_intact_run(tmp_path):
    from climt.io import RunStore
    _store(tmp_path).append(make_segment(0))
    again = RunStore(tmp_path / "runs")
    assert again.append(make_segment(1)) == 2
    assert again.list_runs() == ["run"]


def test_uncommitted_data_is_hidden_from_readers_and_refused_by_writers(tmp_path):
    from climt.io import RunStore, StoreInconsistentError
    store = _store(tmp_path)
    store.append(make_segment(0))
    store.append(make_segment(1))
    path = store.root / "run.json"
    status = json.loads(path.read_text())
    status["n_times"] = 1                                      # as if the second commit never happened
    path.write_text(json.dumps(status))
    fresh = RunStore(tmp_path / "runs")
    assert fresh.open("run").sizes["time"] == 1
    assert fresh.open_summary("run").sizes["time"] == 1
    with pytest.raises(StoreInconsistentError, match="run"):
        fresh.append(make_segment(2))


def test_times_beyond_the_nanosecond_datetime_range_are_stored(tmp_path):
    from climt.io import segment_from_arrays
    store = _store(tmp_path)
    far = datetime(3000, 1, 1)
    for i in range(2):
        store.append(segment_from_arrays([far + timedelta(days=365 * 300 * i)], {"x": np.zeros((1, 2))},
                                         {"x": ("lev",)}, {"x": "K"}, run_id="run", session="s", seq=i))
    ds = store.open("run", decode_times=False)
    np.testing.assert_array_equal(ds["time"].values, [0.0, 365.0 * 300 * 86400])


def test_runs_are_listed_and_run_ids_never_reach_the_filesystem_unchecked(tmp_path):
    from climt.io import SegmentFormatError
    store = _store(tmp_path)
    store.append(make_segment(0, run_id="b"))
    store.append(make_segment(0, run_id="a"))
    assert store.list_runs() == ["a", "b"]
    with pytest.raises(KeyError):
        store.status("unknown")
    for method in (store.status, store.open, store.open_summary):
        with pytest.raises(SegmentFormatError):
            method("../a")
```

- [ ] **Step 2: Run the tests and confirm they fail**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_store.py -q`
Expected: FAIL with `ImportError: cannot import name 'RunStore'`.

- [ ] **Step 3: Implement `RunStore` in `climt/io/store.py`**

Write with `xarray.Dataset.to_zarr`: `mode="w"` with an `encoding` giving `chunks` for the first segment, `append_dim="time"` afterwards, always `consolidated=False`. Pass `time` as a plain float64 coordinate carrying the attrs above (xarray decodes it on read; do not hand xarray `datetime64` values, which would overflow for far-future runs). `open(..., decode_times=True)` passes `decode_times=True` only for `datetime` runs. Compute summaries with boolean masks, not `nanmean` on empty slices, so no warning is emitted. `import xarray` inside the methods, not at module top.

- [ ] **Step 4: Run the tests and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_store.py tests/test_io_segment.py -q -W error::UserWarning && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/io/store.py climt/io/__init__.py tests/test_io_store.py
git commit -m "feat(io): RunStore appends segments to zarr with a summary and a commit file"
```

---

### Task 3: The storage server

**Files:**
- Create: `climt/io/server.py`, `tests/test_io_server.py`
- Modify: `climt/io/__init__.py` (export `StreamServer`), `tests/conftest.py` (add the `stream_server` fixture)

**Interfaces:**
- Consumes: `RunStore`, `decode_segment`, `encode_segment`, `encode_ack`, `decode_ack`, `SegmentFormatError`, `StreamError`, helpers from Task 1.
- Produces:

```python
class StreamServer:
    def __init__(self, root, ingest="tcp://127.0.0.1:5555", publish="tcp://127.0.0.1:5556"): ...
    store: RunStore
    ingest_endpoint: str      # concrete after start(); an endpoint ending in ":*" binds a free port
    publish_endpoint: str
    stats: dict               # {"received": int, "stored": int, "rejected": int}
    def start(self) -> None           # bind both sockets; raises StreamError if a bind fails
    def serve_forever(self) -> None   # returns only after stop() is called
    def stop(self) -> None            # safe to call from another thread or a signal handler
    def close(self) -> None           # close sockets; idempotent
```

- For each message `[identity, *frames]` on the ROUTER socket: `received += 1`; decode; `store.append`; send `[identity, *encode_ack(run_id, session, seq, "ok")]`; `stored += 1`; send `[run_id.encode() + b"\x00", *frames]` on the PUB socket.
- If decoding fails: `rejected += 1`, acknowledge with status `"error"`, the exception text as `message`, `run_id`/`session` taken from the header when it parses as a JSON object (else `""`), and `seq` from the header when it is an int (else `-1`). If `store.append` raises `StreamError`: same, with the segment's real ids. Neither case publishes. Any other exception from `append` is also turned into an error acknowledgement; the loop continues.
- PUB socket options: `SNDHWM = 4`. Both sockets: `LINGER = 0`.
- `serve_forever` polls with a timeout no longer than 100 ms so `stop()` takes effect within about 0.2 s.
- Produces, in `tests/conftest.py`:

```python
@pytest.fixture
def stream_server(tmp_path):
    """A StreamServer on free local ports, served from a background thread."""
    pytest.importorskip("zmq")
    pytest.importorskip("zarr")
    from climt.io import StreamServer
    server = StreamServer(tmp_path / "runs", ingest="tcp://127.0.0.1:*", publish="tcp://127.0.0.1:*")
    server.start()
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield server
    server.stop()
    thread.join(timeout=5)
    server.close()
    assert not thread.is_alive()
```

- [ ] **Step 1: Write the failing tests in `tests/test_io_server.py`**

```python
import threading
import time

import pytest

from .io_helpers import make_segment, wait_for

zmq = pytest.importorskip("zmq")
pytest.importorskip("zarr")


@pytest.fixture
def ctx():
    context = zmq.Context()
    yield context
    context.destroy(linger=0)


def _dealer(ctx, server):
    sock = ctx.socket(zmq.DEALER)
    sock.connect(server.ingest_endpoint)
    return sock


def _sub(ctx, server, topic=b""):
    sock = ctx.socket(zmq.SUB)
    sock.setsockopt(zmq.SUBSCRIBE, topic)
    sock.connect(server.publish_endpoint)
    time.sleep(0.3)                       # let the subscription reach the PUB socket
    return sock


def _send(sock, segment):
    from climt.io import encode_segment
    sock.send_multipart(encode_segment(segment))


def _ack(sock, timeout_ms=5000):
    from climt.io import decode_ack
    assert sock.poll(timeout_ms), "no acknowledgement arrived"
    return decode_ack(sock.recv_multipart())


def test_endpoints_are_concrete_after_start(stream_server):
    for endpoint in (stream_server.ingest_endpoint, stream_server.publish_endpoint):
        assert endpoint.startswith("tcp://127.0.0.1:") and endpoint.rsplit(":", 1)[1].isdigit()
    assert stream_server.ingest_endpoint != stream_server.publish_endpoint


def test_segment_is_stored_before_it_is_acknowledged(stream_server, ctx):
    dealer = _dealer(ctx, stream_server)
    _send(dealer, make_segment(0))
    ack = _ack(dealer)
    assert ack == {"run_id": "run", "session": "s", "seq": 0, "status": "ok", "message": ""}
    assert stream_server.store.status("run")["n_times"] == 1
    assert stream_server.stats == {"received": 1, "stored": 1, "rejected": 0}


def test_stored_segments_are_republished_under_the_run_topic(stream_server, ctx):
    from climt.io import decode_segment
    sub = _sub(ctx, stream_server)
    dealer = _dealer(ctx, stream_server)
    _send(dealer, make_segment(0))
    _ack(dealer)
    assert sub.poll(5000)
    frames = sub.recv_multipart()
    assert frames[0] == b"run\x00"
    seg = decode_segment(frames[1:])
    assert (seg.run_id, seg.seq) == ("run", 0)
    assert seg.field("air_temperature").data.shape == (1, 4, 1, 1)


def test_malformed_messages_get_an_error_ack_and_do_not_stop_the_server(stream_server, ctx):
    dealer = _dealer(ctx, stream_server)
    for garbage in ([b"garbage"], [b"CLIMTSEG1", b"{not json"], [b"CLIMTSEG1", b'{"run_id": "../x", "seq": 5}']):
        dealer.send_multipart(garbage)
        ack = _ack(dealer)
        assert ack["status"] == "error" and ack["message"]
    assert ack["seq"] == 5 and ack["run_id"] == "../x"
    _send(dealer, make_segment(0))
    assert _ack(dealer)["status"] == "ok"
    assert stream_server.stats == {"received": 4, "stored": 1, "rejected": 3}
    assert stream_server.store.list_runs() == ["run"]


def test_a_rejected_segment_is_not_published(stream_server, ctx):
    sub = _sub(ctx, stream_server)
    dealer = _dealer(ctx, stream_server)
    _send(dealer, make_segment(0, nlev=4))
    assert _ack(dealer)["status"] == "ok"
    sub.recv_multipart()
    _send(dealer, make_segment(1, nlev=5))                 # the shape changed
    ack = _ack(dealer)
    assert ack["status"] == "error" and ack["seq"] == 1
    assert not sub.poll(300)
    assert stream_server.store.status("run")["n_times"] == 1


def test_an_unexpected_store_failure_becomes_an_error_ack(stream_server, ctx, monkeypatch):
    def boom(segment):
        raise OSError("disk full")
    monkeypatch.setattr(stream_server.store, "append", boom)
    dealer = _dealer(ctx, stream_server)
    _send(dealer, make_segment(0))
    ack = _ack(dealer)
    assert ack["status"] == "error" and "disk full" in ack["message"]


def test_two_clients_and_two_runs_are_kept_apart(stream_server, ctx):
    a, b = _dealer(ctx, stream_server), _dealer(ctx, stream_server)
    for i in range(3):
        _send(a, make_segment(i, run_id="a"))
        _send(b, make_segment(i, run_id="b", nlev=7))
    assert [_ack(a)["run_id"] for _ in range(3)] == ["a"] * 3
    assert [_ack(b)["run_id"] for _ in range(3)] == ["b"] * 3
    assert stream_server.store.list_runs() == ["a", "b"]
    assert stream_server.store.status("b")["fields"]["air_temperature"]["shape"] == [7, 1, 1]


def test_a_subscriber_filtered_to_another_run_receives_nothing(stream_server, ctx):
    sub = _sub(ctx, stream_server, topic=b"other\x00")
    dealer = _dealer(ctx, stream_server)
    _send(dealer, make_segment(0))
    _ack(dealer)
    assert not sub.poll(300)


def test_stop_returns_promptly_and_releases_the_ports(tmp_path):
    from climt.io import StreamServer
    server = StreamServer(tmp_path / "r", ingest="tcp://127.0.0.1:*", publish="tcp://127.0.0.1:*")
    server.start()
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    started = time.monotonic()
    server.stop()
    thread.join(timeout=2)
    assert not thread.is_alive() and time.monotonic() - started < 2
    server.close()
    server.close()                                          # idempotent
    again = StreamServer(tmp_path / "r", ingest=server.ingest_endpoint, publish=server.publish_endpoint)
    again.start()
    again.close()


def test_binding_a_port_already_in_use_raises_stream_error(stream_server, tmp_path):
    from climt.io import StreamError, StreamServer
    clash = StreamServer(tmp_path / "x", ingest=stream_server.ingest_endpoint, publish="tcp://127.0.0.1:*")
    with pytest.raises(StreamError):
        clash.start()
    clash.close()
```

- [ ] **Step 2: Run the tests and confirm they fail**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_server.py -q`
Expected: errors with `ImportError: cannot import name 'StreamServer'`.

- [ ] **Step 3: Implement `StreamServer` and the `stream_server` fixture**

`start()` uses `socket.bind` and reads the concrete address from `socket.getsockopt_string(zmq.LAST_ENDPOINT)`. `stop()` only sets a `threading.Event`; the sockets are used by the serving thread alone.

- [ ] **Step 4: Run the tests and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_server.py tests/test_io_store.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/io/server.py climt/io/__init__.py tests/conftest.py tests/test_io_server.py
git commit -m "feat(io): StreamServer stores, acknowledges, then republishes each segment"
```

---

### Task 4: The publisher

**Files:**
- Create: `climt/io/publisher.py`, `tests/test_io_publisher.py`
- Modify: `climt/io/__init__.py` (export `StreamPublisher`, `PublisherStats`)

**Interfaces:**
- Consumes: `segment_from_state`, `segment_from_arrays`, `encode_segment`, `decode_ack`, `new_run_id`, `validate_run_id`, the error types, the `stream_server` fixture.
- Produces:

```python
PublisherStats = namedtuple("PublisherStats", "published acked dropped blocked_seconds")

class StreamPublisher(sympl.Monitor):
    def __init__(self, endpoint="tcp://127.0.0.1:5555", run_id=None, store_names=None,
                 max_pending=8, stall_timeout=60.0, on_stall="raise"): ...
    run_id: str            # new_run_id() when not given; validated
    session: str           # uuid4().hex
    stats: PublisherStats  # property
    def store(self, state) -> None
    def publish_segment(self, times, arrays, dims, units) -> None
    def flush(self, timeout=None) -> None     # wait for every outstanding ack; None means stall_timeout
    def close(self, timeout=None) -> None     # flush, then close the socket; idempotent
    def __enter__(self): ...                  # returns self
    def __exit__(self, exc_type, exc, tb): ...
```

- `published` counts segments sent; `acked` counts acknowledgements received (ok or error); `dropped` counts segments discarded under `on_stall="drop"`; pending = `published - acked`.
- Before sending, drain any waiting acknowledgements without blocking. While pending ≥ `max_pending`, wait for acknowledgements; time spent waiting accumulates in `blocked_seconds`. If `stall_timeout` elapses with pending still ≥ `max_pending`:
  - `on_stall="raise"`: raise `StreamStalledError` naming the endpoint, the timeout and the number pending. The segment is not sent.
  - `on_stall="drop"`: emit one `RuntimeWarning` (once per publisher), `dropped += 1`, return. While stalled, later calls drop immediately without waiting; the stalled state ends when an acknowledgement arrives.
- An acknowledgement with status `"error"` is remembered; the next `store`, `publish_segment`, `flush` or `close` raises `StreamRejectedError` carrying the server's message, once per error.
- `flush` raises `StreamStalledError` if acknowledgements are still outstanding at its timeout, under either `on_stall` policy.
- `close()` flushes first; if the flush raises, the socket is still closed and the exception propagates. `__exit__` with an exception in flight closes without flushing and does not replace that exception. After `close()`, `store`/`publish_segment` raise `StreamError("publisher is closed")`.
- `ValueError` at construction for `on_stall` not in `("raise", "drop")`, `max_pending < 1`, `stall_timeout < 0`.
- Socket: DEALER, `connect(endpoint)`, `LINGER = 2000`, `SNDHWM = max_pending + 1`. Sending never blocks the caller beyond the pending-limit wait described above.

- [ ] **Step 1: Write the failing tests in `tests/test_io_publisher.py`**

```python
import subprocess
import sys
import textwrap
import time
import warnings
from datetime import timedelta

import numpy as np
import pytest
import sympl

from .io_helpers import T0, make_state

zmq = pytest.importorskip("zmq")
pytest.importorskip("zarr")


def _free_endpoint():
    """An endpoint nobody is listening on."""
    ctx = zmq.Context()
    sock = ctx.socket(zmq.ROUTER)
    sock.bind("tcp://127.0.0.1:*")
    endpoint = sock.getsockopt_string(zmq.LAST_ENDPOINT)
    sock.close(linger=0)
    ctx.term()
    return endpoint


def _publisher(server, **kwargs):
    from climt.io import StreamPublisher
    kwargs.setdefault("run_id", "run")
    return StreamPublisher(server.ingest_endpoint, **kwargs)


def test_is_a_sympl_monitor_with_a_valid_default_run_id(stream_server):
    import re
    from climt.io import RUN_ID_PATTERN, SegmentFormatError, StreamPublisher
    pub = StreamPublisher(stream_server.ingest_endpoint)
    assert isinstance(pub, sympl.Monitor)
    assert re.match(RUN_ID_PATTERN, pub.run_id) and len(pub.session) == 32
    pub.close()
    with pytest.raises(SegmentFormatError):
        StreamPublisher(stream_server.ingest_endpoint, run_id="../x")


@pytest.mark.parametrize("kwargs", [{"on_stall": "ignore"}, {"max_pending": 0}, {"stall_timeout": -1}])
def test_invalid_options_are_rejected(kwargs):
    from climt.io import StreamPublisher
    with pytest.raises(ValueError):
        StreamPublisher(_free_endpoint(), **kwargs)


def test_every_stored_state_reaches_the_store_in_order(stream_server):
    pub = _publisher(stream_server)
    state = make_state(0)
    for step in range(5):
        state["air_temperature"].values[:] = 250.0 + step      # mutate in place, as loops do
        state["time"] = T0 + timedelta(seconds=600 * step)
        pub.store(state)
    pub.close()
    assert pub.stats.published == 5 and pub.stats.acked == 5 and pub.stats.dropped == 0
    ds = stream_server.store.open("run", decode_times=False)
    np.testing.assert_array_equal(ds["air_temperature"].values[:, 0, 0, 0], 250.0 + np.arange(5))
    np.testing.assert_array_equal(ds["time"].values, 600.0 * np.arange(5))
    assert stream_server.store.status("run")["missing"] == []


def test_store_names_limits_what_is_published(stream_server):
    with _publisher(stream_server, store_names=["surface_temperature"]) as pub:
        pub.store(make_state(0))
    assert list(stream_server.store.status("run")["fields"]) == ["surface_temperature"]


def test_a_slow_writer_makes_the_publisher_wait_and_nothing_is_lost(stream_server, monkeypatch):
    real_append = stream_server.store.append

    def slow_append(segment):
        time.sleep(0.05)
        return real_append(segment)
    monkeypatch.setattr(stream_server.store, "append", slow_append)
    pub = _publisher(stream_server, max_pending=2)
    for step in range(8):
        pub.store(make_state(step))
    pub.close()
    assert stream_server.store.status("run")["n_times"] == 8
    assert pub.stats.acked == 8 and pub.stats.blocked_seconds > 0


def test_no_server_raises_stream_stalled_error_after_the_timeout():
    from climt.io import StreamPublisher, StreamStalledError
    pub = StreamPublisher(_free_endpoint(), run_id="run", max_pending=1, stall_timeout=0.2)
    pub.store(make_state(0))                                    # fits in the pending budget
    started = time.monotonic()
    with pytest.raises(StreamStalledError, match="0.2"):
        pub.store(make_state(1))
    assert 0.15 < time.monotonic() - started < 2.0
    assert pub.stats.published == 1
    with pytest.raises(StreamStalledError):
        pub.close(timeout=0.1)
    pub.close(timeout=0)                                        # idempotent, socket already closed


def test_drop_policy_warns_once_then_drops_without_waiting():
    from climt.io import StreamPublisher
    pub = StreamPublisher(_free_endpoint(), run_id="run", max_pending=1, stall_timeout=0.2, on_stall="drop")
    pub.store(make_state(0))
    with pytest.warns(RuntimeWarning, match="drop"):
        pub.store(make_state(1))
    with warnings.catch_warnings():
        warnings.simplefilter("error")                          # no second warning
        started = time.monotonic()
        pub.store(make_state(2))
        assert time.monotonic() - started < 0.1
    assert pub.stats == pub.stats._replace(published=1, acked=0, dropped=2)
    from climt.io import StreamStalledError
    with pytest.raises(StreamStalledError):                         # the first segment was never acknowledged
        pub.close(timeout=0.05)


def test_a_rejected_segment_raises_on_the_next_call(stream_server):
    from climt.io import StreamRejectedError
    pub = _publisher(stream_server)
    pub.store(make_state(0, nlev=4))
    pub.store(make_state(1, nlev=5))                            # schema change, rejected by the server
    with pytest.raises(StreamRejectedError):
        pub.flush()
    pub.store(make_state(2, nlev=4))                            # reported once; publishing continues
    pub.close()
    assert stream_server.store.status("run")["n_times"] == 2


def test_publish_segment_sends_stacked_arrays(stream_server):
    times = [T0 + timedelta(seconds=60 * i) for i in range(4)]
    with _publisher(stream_server) as pub:
        pub.publish_segment(times, {"x": np.arange(12.0).reshape(4, 3)}, {"x": ("lev",)}, {"x": "K"})
    ds = stream_server.store.open("run", decode_times=False)
    assert ds.sizes["time"] == 4
    np.testing.assert_array_equal(ds["x"].values, np.arange(12.0).reshape(4, 3))


def test_publish_segment_accepts_jax_arrays(stream_server):
    jnp = pytest.importorskip("jax.numpy")
    with _publisher(stream_server) as pub:
        pub.publish_segment([T0, T0 + timedelta(seconds=1)], {"x": jnp.ones((2, 3))}, {"x": ("lev",)}, {"x": "K"})
    assert stream_server.store.status("run")["n_times"] == 2


def test_closed_publisher_refuses_and_close_is_idempotent(stream_server):
    from climt.io import StreamError
    pub = _publisher(stream_server)
    pub.close()
    pub.close()
    with pytest.raises(StreamError, match="closed"):
        pub.store(make_state(0))


def test_an_exception_inside_the_with_block_is_not_replaced():
    from climt.io import StreamPublisher
    started = time.monotonic()
    with pytest.raises(ZeroDivisionError):
        with StreamPublisher(_free_endpoint(), run_id="run", stall_timeout=30.0) as pub:
            pub.store(make_state(0))
            1 / 0
    assert time.monotonic() - started < 5.0                     # did not wait 30 s to flush


def test_exit_without_close_does_not_hang():
    code = textwrap.dedent("""
        import sys
        sys.path.insert(0, {tests!r})
        from io_helpers import make_state
        from climt.io import StreamPublisher
        pub = StreamPublisher({endpoint!r}, run_id="run")
        pub.store(make_state(0))
        print("STORED", flush=True)
    """).format(endpoint=_free_endpoint(), tests=str(__import__("pathlib").Path(__file__).parent))
    started = time.monotonic()
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=30)
    assert "STORED" in out.stdout, out.stderr
    assert out.returncode == 0 and time.monotonic() - started < 20
```

- [ ] **Step 2: Run the tests and confirm they fail**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_publisher.py -q`
Expected: FAIL with `ImportError: cannot import name 'StreamPublisher'`.

- [ ] **Step 3: Implement `StreamPublisher` in `climt/io/publisher.py`**

No threads: acknowledgements are drained inside `store`/`publish_segment`/`flush` with `socket.poll`. Send with `send_multipart(frames, copy=False, flags=zmq.DONTWAIT)`; because pending is bounded below `SNDHWM`, `zmq.Again` should not occur — if it does, treat it as a stall.

- [ ] **Step 4: Run the tests and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_publisher.py tests/test_io_server.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/io/publisher.py climt/io/__init__.py tests/test_io_publisher.py
git commit -m "feat(io): StreamPublisher, a Monitor with acknowledged, bounded publishing"
```

---

### Task 5: The subscriber, and the lossless-plus-lossy guarantee

**Files:**
- Create: `climt/io/subscriber.py`, `tests/test_io_subscriber.py`
- Modify: `climt/io/__init__.py` (export `StreamSubscriber`)

**Interfaces:**
- Consumes: `decode_segment`, `validate_run_id`, `StreamPublisher`, `stream_server`.
- Produces:

```python
class StreamSubscriber:
    def __init__(self, endpoint="tcp://127.0.0.1:5556", run_id=None): ...   # run_id None: every run
    dropped: int                                   # segments discarded because a newer one was waiting
    def poll(self, timeout: float = 0.0)           # newest Segment available, or None after `timeout` seconds
    def __iter__(self)                             # yields poll() results forever, blocking, never None
    def close(self) -> None                        # idempotent
    def __enter__(self): ...
    def __exit__(self, *exc): ...
```

- Socket: SUB, `RCVHWM = 4`, `LINGER = 0`, subscribed to `run_id.encode() + b"\x00"` (or `b""` for every run).
- `poll` waits up to `timeout` for the first message, then drains everything already queued and returns the last one that decodes; each earlier decodable segment adds one to `dropped`. Messages that fail to decode (or have a topic frame not ending in `\x00`) are skipped silently and never raise.

- [ ] **Step 1: Write the failing tests in `tests/test_io_subscriber.py`**

```python
import time

import pytest

from .io_helpers import make_state

zmq = pytest.importorskip("zmq")
pytest.importorskip("zarr")


def _publisher(server, run_id="run", **kwargs):
    from climt.io import StreamPublisher
    return StreamPublisher(server.ingest_endpoint, run_id=run_id, **kwargs)


def _subscriber(server, run_id=None):
    from climt.io import StreamSubscriber
    sub = StreamSubscriber(server.publish_endpoint, run_id=run_id)
    time.sleep(0.3)                                   # let the subscription reach the server
    return sub


def test_poll_returns_none_after_its_timeout(stream_server):
    sub = _subscriber(stream_server)
    started = time.monotonic()
    assert sub.poll(timeout=0.2) is None
    assert 0.15 < time.monotonic() - started < 1.0
    assert sub.poll() is None
    sub.close()
    sub.close()


def test_a_live_segment_arrives_decoded(stream_server):
    with _subscriber(stream_server) as sub, _publisher(stream_server) as pub:
        pub.store(make_state(3))
        seg = sub.poll(timeout=5)
    assert seg is not None and (seg.run_id, seg.seq) == ("run", 0)
    assert float(seg.field("air_temperature").data[0, 0, 0, 0]) == 253.0


def test_storage_is_lossless_while_a_slow_viewer_only_sees_the_newest(stream_server):
    sub = _subscriber(stream_server)
    with _publisher(stream_server) as pub:
        for step in range(10):
            pub.store(make_state(step))
    assert stream_server.store.status("run")["n_times"] == 10     # lossless side
    got = []                                                        # the viewer was not polling
    seg = sub.poll(timeout=5)
    while seg is not None:
        got.append(seg.seq)
        seg = sub.poll(timeout=0.3)
    assert got == sorted(got) and got[-1] == 9                      # it ends on the newest sample
    assert sub.dropped >= 1 and len(got) + sub.dropped <= 10        # lossy side: it skipped some
    sub.close()


def test_a_viewer_that_never_reads_does_not_slow_the_run(stream_server):
    sub = _subscriber(stream_server)                                # never polled
    started = time.monotonic()
    with _publisher(stream_server) as pub:
        for step in range(50):
            pub.store(make_state(step))
    assert time.monotonic() - started < 20
    assert stream_server.store.status("run")["n_times"] == 50
    sub.close()


def test_run_filter_is_exact_not_a_prefix_match(stream_server):
    sub = _subscriber(stream_server, run_id="a")
    with _publisher(stream_server, run_id="ab") as other, _publisher(stream_server, run_id="a") as mine:
        other.store(make_state(0))
        other.flush()
        assert sub.poll(timeout=0.4) is None
        mine.store(make_state(1))
        seg = sub.poll(timeout=5)
    assert seg.run_id == "a"
    sub.close()


def test_iteration_yields_segments_as_they_arrive(stream_server):
    sub = _subscriber(stream_server)
    with _publisher(stream_server) as pub:
        pub.store(make_state(0))
        first = next(iter(sub))
        pub.store(make_state(1))
        pub.flush()
        second = next(iter(sub))
    assert (first.seq, second.seq) == (0, 1)
    sub.close()


def test_undecodable_published_messages_are_skipped():
    from climt.io import StreamSubscriber, encode_segment
    from .io_helpers import make_segment
    ctx = zmq.Context()
    pub = ctx.socket(zmq.PUB)
    pub.bind("tcp://127.0.0.1:*")
    endpoint = pub.getsockopt_string(zmq.LAST_ENDPOINT)
    sub = StreamSubscriber(endpoint)
    good = [b"run\x00"] + [bytes(memoryview(f)) for f in encode_segment(make_segment(7))]

    seg = None
    deadline = time.monotonic() + 5
    while seg is None and time.monotonic() < deadline:             # resend until the subscription is live
        pub.send_multipart([b"run\x00", b"garbage"])
        pub.send_multipart([b"no-terminator", b"CLIMTSEG1"])
        pub.send_multipart(good)
        seg = sub.poll(timeout=0.1)                                 # must skip the bad ones, never raise
    assert seg is not None and seg.seq == 7
    sub.close()
    pub.close(linger=0)
    ctx.term()


def test_late_joiner_reads_history_from_the_store_and_then_goes_live(stream_server):
    with _publisher(stream_server) as pub:
        for step in range(3):
            pub.store(make_state(step))
        pub.flush()
        sub = _subscriber(stream_server)                            # joins after three samples
        history = stream_server.store.open("run", decode_times=False)
        assert history.sizes["time"] == 3
        pub.store(make_state(3))
        seg = sub.poll(timeout=5)
    assert seg.seq == 3
    assert float(seg.times[0] + 1800.0) > float(history["time"].values[-1])
    sub.close()
```

- [ ] **Step 2: Run the tests and confirm they fail**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_subscriber.py -q`
Expected: FAIL with `ImportError: cannot import name 'StreamSubscriber'`.

- [ ] **Step 3: Implement `StreamSubscriber` in `climt/io/subscriber.py`**

- [ ] **Step 4: Run every io test and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_segment.py tests/test_io_store.py tests/test_io_server.py tests/test_io_publisher.py tests/test_io_subscriber.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/io/subscriber.py climt/io/__init__.py tests/test_io_subscriber.py
git commit -m "feat(io): StreamSubscriber delivers the newest segment and counts what it skipped"
```

---

### Task 6: Command line and `monitor_session`

**Files:**
- Create: `climt/io/cli.py`, `climt/io/__main__.py`, `climt/io/local.py`, `tests/test_io_cli.py`
- Modify: `climt/io/__init__.py` (export `monitor_session`, `MonitorSession`)

**Interfaces:**
- Consumes: `StreamServer`, `StreamPublisher`, `StreamSubscriber`, `RunStore`, `StreamError`.
- Produces, in `climt/io/cli.py`: `main(argv=None) -> int`; `climt/io/__main__.py` runs `sys.exit(main())`.
  - `serve --root DIR [--ingest EP] [--publish EP]`: starts a `StreamServer`; prints exactly one line `READY {"ingest": "<ep>", "publish": "<ep>", "root": "<abs path>"}` to stdout and flushes; serves until SIGINT or SIGTERM; then closes and returns 0. A failed start prints the error to stderr and returns 1 without printing `READY`.
  - `runs --root DIR`: one line per run, tab-separated: run id, `n_times`, and the last model time (ISO 8601 for `datetime` runs, `<seconds> s` for elapsed-time runs). Returns 0; prints nothing for an empty root.
  - `tail [--subscribe EP] [--run RUN] [--count N]`: one line per received segment, `"{run_id} seq={seq} time={last model time} fields={n} nonfinite={total}"`, flushed; with `--count N` returns 0 after N lines.
  - Unknown or missing subcommand: usage on stderr, return 2 (argparse default).
- Produces, in `climt/io/local.py`:

```python
class MonitorSession:
    publisher: StreamPublisher
    run_id: str
    root: pathlib.Path
    ingest_endpoint: str
    publish_endpoint: str
    dashboard_url: str | None          # None in this task; set in Task 8
    server_process: subprocess.Popen
    def store(self, state) -> None     # delegates to publisher.store

@contextmanager
def monitor_session(root, run_id=None, store_names=None, dashboard=False, dashboard_port=0,
                    startup_timeout=30.0, **publisher_kwargs): ...   # yields MonitorSession
```

  - Starts `[sys.executable, "-m", "climt.io", "serve", "--root", root, "--ingest", "tcp://127.0.0.1:*", "--publish", "tcp://127.0.0.1:*"]`, reads the `READY` line (within `startup_timeout`, else `StreamError` including the child's stderr; the child is killed), connects a `StreamPublisher`, yields.
  - On normal exit: `publisher.close()`, then terminate children (SIGTERM, wait 5 s, then kill). On an exception inside the block: close the publisher without flushing, terminate children, re-raise the original exception. Children never outlive the block.
  - `dashboard=True` raises `NotImplementedError("dashboard support arrives with climt.io.dashboard")` in this task; Task 8 replaces that.

- [ ] **Step 1: Write the failing tests in `tests/test_io_cli.py`**

```python
import json
import signal
import subprocess
import sys

import pytest

from .io_helpers import make_state

pytest.importorskip("zmq")
pytest.importorskip("zarr")

PY = [sys.executable, "-m", "climt.io"]


def _serve(root):
    proc = subprocess.Popen(PY + ["serve", "--root", str(root), "--ingest", "tcp://127.0.0.1:*",
                                  "--publish", "tcp://127.0.0.1:*"],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    line = proc.stdout.readline()
    assert line.startswith("READY "), proc.stderr.read()
    return proc, json.loads(line[len("READY "):])


def test_serve_announces_endpoints_stores_data_and_stops_on_sigterm(tmp_path):
    from climt.io import RunStore, StreamPublisher
    proc, info = _serve(tmp_path / "runs")
    try:
        assert set(info) == {"ingest", "publish", "root"}
        assert info["ingest"].startswith("tcp://127.0.0.1:")
        with StreamPublisher(info["ingest"], run_id="run") as pub:
            for step in range(3):
                pub.store(make_state(step))
    finally:
        proc.send_signal(signal.SIGTERM)
        assert proc.wait(timeout=10) == 0
    assert RunStore(tmp_path / "runs").status("run")["n_times"] == 3


def test_serve_reports_a_failed_start(tmp_path):
    blocker = tmp_path / "file"
    blocker.write_text("not a directory")
    out = subprocess.run(PY + ["serve", "--root", str(blocker)], capture_output=True, text=True, timeout=30)
    assert out.returncode == 1 and "READY" not in out.stdout and out.stderr.strip()


def test_runs_lists_each_run(tmp_path):
    from climt.io import RunStore
    from .io_helpers import make_segment
    store = RunStore(tmp_path)
    store.append(make_segment(0, run_id="a"))
    store.append(make_segment(1, run_id="a"))
    store.append(make_segment(0, run_id="b"))
    out = subprocess.run(PY + ["runs", "--root", str(tmp_path)], capture_output=True, text=True, check=True)
    assert out.stdout.splitlines() == ["a\t2\t2000-01-01T00:10:00", "b\t1\t2000-01-01T00:00:00"]


def test_tail_prints_one_line_per_segment(tmp_path):
    import time
    from climt.io import StreamPublisher
    proc, info = _serve(tmp_path / "runs")
    try:
        tail = subprocess.Popen(PY + ["tail", "--subscribe", info["publish"], "--count", "2"],
                                stdout=subprocess.PIPE, text=True)
        time.sleep(1.0)
        with StreamPublisher(info["ingest"], run_id="run") as pub:
            for step in range(2):
                pub.store(make_state(step))
                pub.flush()
                time.sleep(0.2)
        out, _ = tail.communicate(timeout=20)
    finally:
        proc.terminate()
        proc.wait(timeout=10)
    lines = out.splitlines()
    assert len(lines) == 2 and tail.returncode == 0
    assert lines[0] == "run seq=0 time=2000-01-01T00:00:00 fields=2 nonfinite=0"
    assert lines[1].startswith("run seq=1 time=2000-01-01T00:10:00 ")


def test_no_subcommand_is_a_usage_error():
    out = subprocess.run(PY, capture_output=True, text=True)
    assert out.returncode == 2 and "usage" in out.stderr.lower()


def test_monitor_session_stores_everything_and_leaves_no_child_behind(tmp_path):
    from climt.io import RunStore, monitor_session
    with monitor_session(tmp_path / "runs", run_id="run") as session:
        assert session.run_id == "run" and session.dashboard_url is None
        assert session.ingest_endpoint.startswith("tcp://127.0.0.1:")
        for step in range(3):
            session.store(make_state(step))
        child = session.server_process
        assert child.poll() is None
    assert child.poll() is not None
    assert RunStore(tmp_path / "runs").status("run")["n_times"] == 3


def test_monitor_session_cleans_up_when_the_body_raises(tmp_path):
    from climt.io import monitor_session
    with pytest.raises(ZeroDivisionError):
        with monitor_session(tmp_path / "runs") as session:
            child = session.server_process
            1 / 0
    assert child.poll() is not None


def test_monitor_session_reports_a_server_that_fails_to_start(tmp_path):
    from climt.io import StreamError, monitor_session
    blocker = tmp_path / "file"
    blocker.write_text("x")
    with pytest.raises(StreamError):
        with monitor_session(blocker, startup_timeout=20):
            pass
```

- [ ] **Step 2: Run the tests and confirm they fail**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_cli.py -q`
Expected: FAIL (`No module named climt.io.__main__`, `cannot import name 'monitor_session'`).

- [ ] **Step 3: Implement `climt/io/cli.py`, `climt/io/__main__.py`, `climt/io/local.py`**

`serve` installs SIGINT and SIGTERM handlers that call `server.stop()`. `tail` computes `nonfinite` as the total count of non-finite values across the segment's float fields. Subcommands `plot` and `dashboard` are added by Tasks 7 and 8; structure the parser so adding a subcommand is one function plus one registration line.

- [ ] **Step 4: Run the tests and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_cli.py tests/test_io_subscriber.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/io/cli.py climt/io/__main__.py climt/io/local.py climt/io/__init__.py tests/test_io_cli.py
git commit -m "feat(io): python -m climt.io serve/runs/tail and monitor_session"
```

---

### Task 7: The plot-function viewer

**Files:**
- Create: `climt/io/liveplot.py`, `tests/test_io_liveplot.py`
- Modify: `climt/io/cli.py` (add the `plot` subcommand)

**Interfaces:**
- Consumes: `StreamSubscriber`, `segment_to_state`.
- Produces, in `climt/io/liveplot.py` (not imported by `climt/io/__init__.py`):

```python
def load_plot_function(spec: str)      # "module:function" -> callable; ValueError when there is no single ":" or
                                       # the attribute is missing or not callable; the current directory is importable
def run_plot_viewer(plot_function, endpoint="tcp://127.0.0.1:5556", run_id=None,
                    max_frames=None, poll_timeout=0.5, show=True, figure=None) -> int
```

- `run_plot_viewer` creates one matplotlib figure (or uses `figure`), and for each segment from the subscriber: `figure.clear()`, `plot_function(figure, segment_to_state(segment))`, redraw. It returns the number of frames drawn, after `max_frames` frames (`None`: until KeyboardInterrupt, which returns normally). With `show=True` it uses interactive mode and `plt.pause`; with `show=False` it never opens a window or calls `plt.pause`.
- An exception raised by `plot_function` is printed to stderr with its traceback and the viewer continues; that frame is not counted.
- CLI: `plot --function MODULE:NAME [--subscribe EP] [--run RUN] [--max-frames N] [--no-show]`; returns 0; a bad `--function` prints the error to stderr and returns 2.

- [ ] **Step 1: Write the failing tests in `tests/test_io_liveplot.py`**

```python
import subprocess
import sys
import threading
import time

import pytest

from .io_helpers import make_state

pytest.importorskip("zmq")
pytest.importorskip("zarr")
matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")


def _publish_in_background(server, steps, delay=0.3):
    from climt.io import StreamPublisher

    def run():
        time.sleep(0.8)                                   # let the viewer subscribe
        with StreamPublisher(server.ingest_endpoint, run_id="run") as pub:
            for step in range(steps):
                pub.store(make_state(step))
                pub.flush()
                time.sleep(delay)
    thread = threading.Thread(target=run, daemon=True)
    thread.start()
    return thread


def test_viewer_calls_an_examples_style_plot_function_with_a_rebuilt_state(stream_server):
    import sympl
    from matplotlib.figure import Figure
    from climt.io.liveplot import run_plot_viewer
    seen = []

    def plot_function(fig, state):                        # the signature every climt example uses
        ax = fig.add_subplot(1, 1, 1)
        state["air_temperature"].mean(dim="lon").plot(ax=ax)
        seen.append((state["time"], state["air_temperature"], len(fig.axes)))

    fig = Figure()
    thread = _publish_in_background(stream_server, steps=4)
    drawn = run_plot_viewer(plot_function, stream_server.publish_endpoint, max_frames=2, show=False, figure=fig)
    thread.join(timeout=20)
    assert drawn == 2 and len(seen) == 2
    for when, da, n_axes in seen:
        assert isinstance(da, sympl.DataArray) and da.dims == ("mid_levels", "lat", "lon")
        assert da.attrs["units"] == "degK"
        assert n_axes == 1                                # the figure was cleared between frames
    assert seen[0][0] < seen[1][0]


def test_a_failing_plot_function_is_reported_and_does_not_stop_the_viewer(stream_server, capsys):
    from matplotlib.figure import Figure
    from climt.io.liveplot import run_plot_viewer
    calls = []

    def plot_function(fig, state):
        calls.append(state["time"])
        if len(calls) == 1:
            raise RuntimeError("bad plot")

    thread = _publish_in_background(stream_server, steps=5)
    drawn = run_plot_viewer(plot_function, stream_server.publish_endpoint, max_frames=1, show=False, figure=Figure())
    thread.join(timeout=20)
    assert drawn == 1 and len(calls) >= 2
    assert "bad plot" in capsys.readouterr().err


def test_load_plot_function(tmp_path, monkeypatch):
    from climt.io.liveplot import load_plot_function
    (tmp_path / "my_plots.py").write_text("def draw(fig, state):\n    return 'drawn'\nNOT_CALLABLE = 3\n")
    monkeypatch.chdir(tmp_path)
    assert load_plot_function("my_plots:draw")(None, None) == "drawn"
    for bad in ("my_plots", "my_plots:missing", "my_plots:NOT_CALLABLE", "a:b:c", "no_such_module_xyz:f"):
        with pytest.raises(ValueError):
            load_plot_function(bad)


def test_plot_subcommand_rejects_a_bad_function_spec():
    out = subprocess.run([sys.executable, "-m", "climt.io", "plot", "--function", "nope"],
                         capture_output=True, text=True, timeout=60)
    assert out.returncode == 2 and out.stderr.strip()


def test_importing_climt_io_does_not_import_matplotlib():
    code = "import sys, climt.io; print('matplotlib' in sys.modules)"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "False"
```

- [ ] **Step 2: Run the tests and confirm they fail**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_liveplot.py -q`
Expected: FAIL with `ModuleNotFoundError: No module named 'climt.io.liveplot'`.

- [ ] **Step 3: Implement `climt/io/liveplot.py` and the `plot` subcommand**

- [ ] **Step 4: Run the tests and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_liveplot.py tests/test_io_cli.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/io/liveplot.py climt/io/cli.py tests/test_io_liveplot.py
git commit -m "feat(io): run an example's plot function in its own viewer process"
```

---

### Task 8: The dashboard

**Files:**
- Create: `climt/io/dashboard.py`, `tests/test_io_dashboard.py`
- Modify: `climt/io/cli.py` (add `dashboard`), `climt/io/local.py` (implement `dashboard=True`)

**Interfaces:**
- Consumes: `RunStore`, `StreamSubscriber`, `Segment`, `STATS`, `monitor_session`.
- Produces, in `climt/io/dashboard.py` (not imported by `climt/io/__init__.py`; `panel`/`holoviews` imported inside `build_app`/`serve` only, so `DashboardModel` works without them):

```python
class DashboardModel:
    def __init__(self, root, run_id=None): ...
    run_id: str | None            # None until a run is known
    field_names: list             # [] until a run is known
    def backfill(self) -> None    # load history from the store; safe to call when the run does not exist yet
    def update(self, segment) -> bool
    def series(self, name, stat="mean") -> tuple     # (seconds from run origin, values), two equal-length float arrays
    def latest_frame(self, name) -> tuple            # (array of rank <= 2, tuple of its dim names)
    def reduction_note(self, name) -> str            # "" or e.g. "mean over lon"
    def status(self, now=None) -> dict

def build_app(root, endpoint="tcp://127.0.0.1:5556", run_id=None, period_ms=500)   # a panel Viewable
def serve(root, endpoint="tcp://127.0.0.1:5556", run_id=None, port=5006, show=False) -> None
```

- `run_id=None`: `backfill()` picks the run in `root` with the greatest `last_wall_time`; if there is none, the first segment passed to `update` fixes the run.
- `backfill()` reads the whole summary store (`open_summary`) into memory and the last committed sample of each field from the main store (one sample, not the whole store).
- `update(segment)`: returns `False` and changes nothing if the segment belongs to another run or its last time is not later than the last time already held (this is what prevents duplicates between history and the live stream, and across a different session origin — compare in seconds from the run origin). Otherwise it appends each sample's four statistics (same definitions as `RunStore`) and keeps the last sample as the latest frame, and returns `True`.
- `latest_frame`: take the latest sample, drop size-one dimensions, then average over the last remaining dimension until rank ≤ 2. `reduction_note` names the averaged dimensions in the order they were averaged: `"mean over lon"`, `"mean over lon, lat"`, or `""`.
- `status(now=None)` keys, exactly: `run_id`, `model_time` (ISO 8601 string, or `"<seconds> s"` for elapsed-time runs, or `""` when empty), `n_times` (samples held), `seconds_since_update` (`now` minus the newest sample's wall time; `None` when empty; `now` defaults to `time.time()`), `nonfinite` (sum of the latest sample's non-finite counts over all fields), `missing` (number of missing segments recorded in the store status at backfill time).
- `build_app`: a field selector; the domain-mean time series of the selected field with its min–max envelope; the latest frame drawn by rank (0: a number; 1: a profile, with the value on the x-axis when the dimension name contains `levels`; 2: an image) with the reduction note in its title and the words "unweighted mean" in the series title; a status line built from `status()`. A periodic callback every `period_ms` polls one `StreamSubscriber` and calls `model.update`. An empty root (no run yet) builds and shows "waiting for data".
- `serve` prints one line `READY {"url": "http://localhost:<port>"}` (flushed) once the server is listening; `port=0` picks a free port.
- CLI: `dashboard --root DIR [--subscribe EP] [--run RUN] [--port N] [--show]`.
- `monitor_session(..., dashboard=True, dashboard_port=0)` starts `python -m climt.io dashboard --root <root> --subscribe <publish endpoint> --run <run_id> --port <dashboard_port>` as a second child, reads its `READY` line, sets `session.dashboard_url`, and terminates it on exit like the server.

- [ ] **Step 1: Write the failing tests in `tests/test_io_dashboard.py`**

```python
import subprocess
import sys
import urllib.request
from datetime import timedelta

import numpy as np
import pytest

from .io_helpers import T0, make_segment, make_state

pytest.importorskip("zmq")
pytest.importorskip("zarr")


def _filled_store(tmp_path, n=5, run_id="run"):
    from climt.io import RunStore
    store = RunStore(tmp_path / "runs")
    for step in range(n):
        store.append(make_segment(step, run_id=run_id))
    return store


def _model(tmp_path, run_id=None):
    from climt.io.dashboard import DashboardModel
    return DashboardModel(tmp_path / "runs", run_id=run_id)


def test_importing_the_model_needs_neither_panel_nor_holoviews():
    code = "import sys, climt.io.dashboard; print(any(m in sys.modules for m in ('panel', 'holoviews')))"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "False"


def test_backfill_loads_history_from_the_summary_store(tmp_path):
    store = _filled_store(tmp_path)
    model = _model(tmp_path)
    model.backfill()
    assert model.run_id == "run"
    assert model.field_names == ["air_temperature", "surface_temperature"]
    t, mean = model.series("air_temperature")
    np.testing.assert_array_equal(t, 600.0 * np.arange(5))
    np.testing.assert_array_equal(mean, 250.0 + np.arange(5))
    np.testing.assert_array_equal(model.series("air_temperature", stat="max")[1],
                                  store.open_summary("run")["air_temperature"].sel(stat="max").values)
    frame, dims = model.latest_frame("air_temperature")
    assert dims == ("mid_levels",) and np.all(frame == 254.0)


def test_live_segments_extend_history_without_duplicates(tmp_path):
    _filled_store(tmp_path)
    model = _model(tmp_path)
    model.backfill()
    assert model.update(make_segment(4)) is False                   # already in the store
    assert model.update(make_segment(2, session="other")) is False  # older, different origin
    assert model.update(make_segment(5)) is True
    assert model.update(make_segment(5)) is False
    assert model.update(make_segment(6, run_id="another")) is False
    t, mean = model.series("air_temperature")
    np.testing.assert_array_equal(t, 600.0 * np.arange(6))
    assert mean[-1] == 255.0
    assert np.all(model.latest_frame("air_temperature")[0] == 255.0)


def test_most_recent_run_is_chosen_and_an_empty_root_waits_for_the_stream(tmp_path):
    _filled_store(tmp_path, n=1, run_id="old")
    _filled_store(tmp_path, n=2, run_id="new")
    model = _model(tmp_path)
    model.backfill()
    assert model.run_id == "new"

    empty = _model(tmp_path / "nothing")
    empty.backfill()
    assert empty.run_id is None and empty.field_names == []
    assert empty.status()["n_times"] == 0 and empty.status()["seconds_since_update"] is None
    assert empty.update(make_segment(0, run_id="first")) is True
    assert empty.run_id == "first"
    assert empty.update(make_segment(1, run_id="second")) is False


def test_latest_frame_is_reduced_to_at_most_two_dimensions(tmp_path):
    from climt.io import RunStore, segment_from_arrays
    data = np.arange(3 * 4 * 5, dtype="float64").reshape(1, 3, 4, 5)
    arrays = {"three_d": data, "two_d": data[:, 0], "four_d": np.zeros((1, 2, 3, 4, 5)),
              "scalar": np.full((1, 1, 1), 7.0)}
    dims = {"three_d": ("mid_levels", "lat", "lon"), "two_d": ("lat", "lon"),
            "four_d": ("band", "mid_levels", "lat", "lon"), "scalar": ("lat", "lon")}
    RunStore(tmp_path / "runs").append(segment_from_arrays(
        [T0], arrays, dims, {k: "1" for k in arrays}, run_id="run", session="s", seq=0))
    model = _model(tmp_path)
    model.backfill()
    frame, frame_dims = model.latest_frame("three_d")
    assert frame_dims == ("mid_levels", "lat") and model.reduction_note("three_d") == "mean over lon"
    np.testing.assert_allclose(frame, data[0].mean(axis=-1))
    assert model.latest_frame("two_d")[1] == ("lat", "lon") and model.reduction_note("two_d") == ""
    assert model.latest_frame("four_d")[1] == ("band", "mid_levels")
    assert model.reduction_note("four_d") == "mean over lon, lat"
    scalar, scalar_dims = model.latest_frame("scalar")
    assert scalar_dims == () and float(scalar) == 7.0


def test_status_reports_time_staleness_nonfinite_and_gaps(tmp_path):
    from climt.io import RunStore
    store = RunStore(tmp_path / "runs")
    store.append(make_segment(0, seq=0))
    store.append(make_segment(1, seq=3))                             # two segments missing
    model = _model(tmp_path)
    model.backfill()
    bad = make_state(2)
    bad["air_temperature"].values[0] = np.nan
    from climt.io import segment_from_state
    seg = segment_from_state(bad, run_id="run", session="s", seq=4)
    assert model.update(seg) is True
    status = model.status(now=seg.wall_time + 12.0)
    assert set(status) == {"run_id", "model_time", "n_times", "seconds_since_update", "nonfinite", "missing"}
    assert status["run_id"] == "run" and status["n_times"] == 3
    assert status["model_time"] == (T0 + timedelta(seconds=1200)).isoformat()
    assert status["seconds_since_update"] == pytest.approx(12.0)
    assert status["nonfinite"] == 1 and status["missing"] == 2


def test_app_builds_for_a_populated_and_an_empty_root(tmp_path, stream_server):
    pn = pytest.importorskip("panel")
    pytest.importorskip("holoviews")
    from climt.io.dashboard import build_app
    _filled_store(tmp_path)
    assert isinstance(build_app(tmp_path / "runs", stream_server.publish_endpoint), pn.viewable.Viewable)
    assert isinstance(build_app(tmp_path / "empty", stream_server.publish_endpoint), pn.viewable.Viewable)


def test_monitor_session_serves_a_reachable_dashboard(tmp_path):
    pytest.importorskip("panel")
    pytest.importorskip("holoviews")
    from climt.io import monitor_session
    with monitor_session(tmp_path / "runs", run_id="run", dashboard=True, startup_timeout=90) as session:
        assert session.dashboard_url.startswith("http://localhost:")
        for step in range(3):
            session.store(make_state(step))
        with urllib.request.urlopen(session.dashboard_url, timeout=30) as response:
            assert response.status == 200
        children = [session.server_process, session.dashboard_process]
    assert all(child.poll() is not None for child in children)
```

`MonitorSession` therefore gains `dashboard_process: subprocess.Popen | None`.

- [ ] **Step 2: Run the tests and confirm they fail**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_dashboard.py -q`
Expected: FAIL with `ModuleNotFoundError: No module named 'climt.io.dashboard'`.

- [ ] **Step 3: Implement `DashboardModel`, then `build_app`/`serve`, the `dashboard` subcommand and `monitor_session(dashboard=True)`**

Keep `DashboardModel` free of any plotting import. In `build_app`, drive the plots from the model through HoloViews streams or Panel reactive bindings updated by `pn.state.add_periodic_callback`; one model and one subscriber are created per call to `build_app`. After implementing, start the dashboard by hand against a short run (`python -m climt.io dashboard --root <dir> --port 0`), load the page, and record in your report what rendered.

- [ ] **Step 4: Run every io test and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_segment.py tests/test_io_store.py tests/test_io_server.py tests/test_io_publisher.py tests/test_io_subscriber.py tests/test_io_cli.py tests/test_io_liveplot.py tests/test_io_dashboard.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/io/dashboard.py climt/io/cli.py climt/io/local.py tests/test_io_dashboard.py
git commit -m "feat(io): Panel dashboard with history from the store and live updates"
```

---

### Task 9: Example, user guide, changelog

**Files:**
- Create: `examples/async_monitoring.py`, `docs/user-guide/async_monitoring.qmd`, `tests/test_io_example.py`
- Modify: `docs/_quarto.yml` (add `user-guide/async_monitoring.qmd` to the User Guide sidebar directly after `user-guide/memory_management.qmd`), `HISTORY.rst` (one entry under `Unreleased`)

**Interfaces:**
- Consumes: `monitor_session`, `RunStore`, the CLI.
- Produces: `examples/async_monitoring.py` with a module-level `plot_function(fig, state)` and a `main(argv=None) -> int` guarded by `if __name__ == "__main__":`, accepting `--root DIR` (default `runs`), `--steps N` (default 2000), `--every N` (publish every N steps, default 20), `--dashboard`.

The example is a grey radiative–convective column built only from pure-Python components (start from `examples/radiative_equilibrium.py`: `GrayLongwaveRadiation` stepped with `AdamsBashforth`, plus `DryConvectiveAdjustment` if it runs without compiled extensions). The loop body's only I/O is `session.store(state)`, called after every step for which `(step + 1) % every == 0`. It prints the run id, the store path, the dashboard URL when requested, and the two viewer commands (`python -m climt.io tail ...` and `python -m climt.io plot --function async_monitoring:plot_function ...`). `plot_function` draws the temperature profile against pressure, the same way the existing examples' plot functions do.

The user-guide page covers, in this order: the one-block quickstart with `monitor_session`; running the three processes by hand (`serve`, the simulation with `StreamPublisher`, a viewer); reusing an example's `plot_function`; the dashboard; watching a remote run through an SSH tunnel (`ssh -L 5006:localhost:5006 <host>`, dashboard started on the remote host); what "lossless storage, lossy viewing" means, including `max_pending`, `stall_timeout`, `on_stall` and reading the status file's `missing` list; publishing stacked output with `publish_segment` (the `jax.lax.scan` path); reading a run back with `RunStore(root).open(run_id)` or `xarray.open_zarr(..., consolidated=False)`; limits and security (no authentication, loopback by default, standard-calendar or elapsed time only, not for more than about ten segments per second). Every code block on the page must run as written against this branch.

- [ ] **Step 1: Write the failing test in `tests/test_io_example.py`**

```python
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("zmq")
pytest.importorskip("zarr")

REPO = Path(__file__).resolve().parent.parent


def test_example_runs_and_stores_every_published_sample(tmp_path):
    from climt.io import RunStore
    out = subprocess.run(
        [sys.executable, str(REPO / "examples" / "async_monitoring.py"),
         "--root", str(tmp_path / "runs"), "--steps", "60", "--every", "20"],
        capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr
    store = RunStore(tmp_path / "runs")
    (run_id,) = store.list_runs()
    assert run_id in out.stdout
    status = store.status(run_id)
    assert status["n_times"] == 3 and status["missing"] == []
    assert "air_temperature" in status["fields"]


def test_example_plot_function_is_importable_without_running_the_model(tmp_path):
    code = ("import sys; sys.path.insert(0, {!r}); import async_monitoring as m; "
            "print(callable(m.plot_function))").format(str(REPO / "examples"))
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=120)
    assert out.stdout.strip() == "True", out.stderr


def test_user_guide_page_is_in_the_sidebar():
    quarto = (REPO / "docs" / "_quarto.yml").read_text()
    assert "user-guide/async_monitoring.qmd" in quarto
    page = (REPO / "docs" / "user-guide" / "async_monitoring.qmd").read_text()
    for phrase in ("monitor_session", "python -m climt.io serve", "ssh -L", "publish_segment",
                   "consolidated=False", "on_stall"):
        assert phrase in page
```

- [ ] **Step 2: Run the tests and confirm they fail**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_example.py -q`
Expected: FAIL (example and page do not exist).

- [ ] **Step 3: Write the example, the user-guide page, the sidebar entry and the changelog entry**

Run each code block of the page by hand once and note the result in your report.

- [ ] **Step 4: Run the full io suite, the pure-wheel test and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_io_segment.py tests/test_io_store.py tests/test_io_server.py tests/test_io_publisher.py tests/test_io_subscriber.py tests/test_io_cli.py tests/test_io_liveplot.py tests/test_io_dashboard.py tests/test_io_example.py tests/test_pure_wheel_build.py tests/test_no_scipy_import.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add examples/async_monitoring.py docs/user-guide/async_monitoring.qmd docs/_quarto.yml HISTORY.rst tests/test_io_example.py
git commit -m "docs(io): example and user guide for asynchronous monitoring"
```
