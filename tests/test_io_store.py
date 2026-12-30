import json
from datetime import datetime, timedelta

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("zarr")
pytest.importorskip("pyarrow")

from climt._core.compile import ArraySpec  # noqa: E402
from climt.io.store import RunStore, open_run  # noqa: E402

T0 = datetime(2000, 1, 1)
SPEC = {"air_temperature": ArraySpec("degK", ("mid_levels",), (3,))}
ATTR = {"air_temperature": {"cell_methods": "time: mean"}}


def emit(s, day, group="g", value=280.0, **kw):
    s.append_grids(group, datetime(2000, 1, day),
                   (datetime(2000, 1, day - 1), datetime(2000, 1, day)),
                   {"air_temperature": np.full((3,), value + day),
                    "n_samples": np.array(144)}, SPEC, ATTR, **kw)


def test_round_trip_with_cf_time_and_bounds(tmp_path):
    s = RunStore(tmp_path, ("sig",), T0, "datetime")
    s.append_grids("time_mean_daily", datetime(2000, 1, 2),
                   (datetime(2000, 1, 1), datetime(2000, 1, 2)),
                   {"air_temperature": np.full((3,), 280.0), "n_samples": np.array(144)},
                   SPEC, ATTR)
    s.commit()
    ds = open_run(tmp_path)["time_mean_daily"]
    assert ds["time"].values[0] == np.datetime64("2000-01-02")
    assert ds["air_temperature"].attrs["units"] == "degK"
    assert ds["air_temperature"].attrs["cell_methods"] == "time: mean"
    assert ds["n_samples"].attrs["units"] == "1"
    assert int(ds["n_samples"].values[0]) == 144
    assert "time_bnds" in ds
    assert ds["time_bnds"].values[0, 0] == np.datetime64("2000-01-01")
    assert ds["time_bnds"].values[0, 1] == np.datetime64("2000-01-02")


def test_elapsed_time(tmp_path):
    s = RunStore(tmp_path, ("sig",), timedelta(0), "elapsed")
    s.append_grids("g", timedelta(days=1), (timedelta(0), timedelta(days=1)),
                   {"air_temperature": np.zeros(3)}, SPEC, {})
    s.commit()
    ds = open_run(tmp_path)["g"]
    assert ds["time"].values[0] == np.timedelta64(1, "D")
    assert ds["time_bnds"].values[0, 0] == np.timedelta64(0, "D")


def test_run_json_is_serialisable(tmp_path):
    s = RunStore(tmp_path, (("a", 1), ("b", 2.5)), T0, "datetime")
    emit(s, 2)
    s.commit()
    meta = json.loads((tmp_path / "run.json").read_text())
    assert meta["plan_signature"] == repr((("a", 1), ("b", 2.5)))
    assert meta["time_kind"] == "datetime"
    assert meta["groups"]["g"]["emits"] == 1
    assert RunStore.open(tmp_path).plan_signature == meta["plan_signature"]


def test_extra_coords_written_once(tmp_path):
    s = RunStore(tmp_path, ("sig",), T0, "datetime")
    emit(s, 2, coords={"plev": np.array([85000.0, 30000.0])})
    emit(s, 3, coords={"plev": np.array([85000.0, 30000.0])})
    s.commit()
    ds = open_run(tmp_path)["g"]
    assert list(ds["plev"].values) == [85000.0, 30000.0]
    assert ds.sizes["time"] == 2


def test_uncommitted_append_is_invisible_and_truncated(tmp_path):
    s = RunStore(tmp_path, ("sig",), T0, "datetime")
    emit(s, 2)
    emit(s, 3)
    s.commit()
    emit(s, 4)          # appended, then "crash" before commit
    assert open_run(tmp_path)["g"].sizes["time"] == 2
    r = RunStore.open(tmp_path)
    r.truncate_to_commit()
    import zarr
    g = zarr.open_group(str(tmp_path / "output.zarr"), mode="r", path="g")
    for name in ("time", "time_bnds", "air_temperature", "n_samples"):
        assert g[name].shape[0] == 2
    emit_r = r  # resume: appending continues from the commit
    emit(emit_r, 4, value=300.0)
    emit_r.commit()
    ds = open_run(tmp_path)["g"]
    assert ds.sizes["time"] == 3
    assert ds["air_temperature"].values[2, 0] == 304.0


def test_crash_between_append_and_commit_reads_last_commit(tmp_path):
    s = RunStore(tmp_path, ("sig",), T0, "datetime")
    emit(s, 2)
    s.commit()
    emit(s, 3)
    s.append_table("t", pd.DataFrame({"x": [1]}))
    del s               # process dies; run.json still says one emit
    ds = open_run(tmp_path)
    assert ds["g"].sizes["time"] == 1
    assert "t" not in ds
    assert float(ds["g"]["air_temperature"].values[0, 0]) == 282.0


def test_table_parts(tmp_path):
    s = RunStore(tmp_path, ("sig",), T0, "datetime")
    s.append_table("track", pd.DataFrame({"x": [1, 2]}))
    s.commit()
    s.append_table("track", pd.DataFrame({"x": [3]}))
    s.commit()
    assert (tmp_path / "track" / "part-0000.parquet").exists()
    assert (tmp_path / "track" / "part-0001.parquet").exists()
    df = open_run(tmp_path)["track"]
    assert list(df["x"]) == [1, 2, 3]


def test_truncate_deletes_uncommitted_parts(tmp_path):
    s = RunStore(tmp_path, ("sig",), T0, "datetime")
    s.append_table("track", pd.DataFrame({"x": [1]}))
    s.commit()
    s.append_table("track", pd.DataFrame({"x": [2]}))
    r = RunStore.open(tmp_path)
    r.truncate_to_commit()
    assert not (tmp_path / "track" / "part-0001.parquet").exists()
    assert list(open_run(tmp_path)["track"]["x"]) == [1]


def test_scalars_share_a_chunk(tmp_path):
    s = RunStore(tmp_path, ("sig",), T0, "datetime")
    for d in range(2, 6):
        emit(s, d)
    s.commit()
    import zarr
    g = zarr.open_group(str(tmp_path / "output.zarr"), mode="r", path="g")
    assert g["n_samples"].chunks[0] >= 1024
    assert g["air_temperature"].chunks[0] >= 1


_ZARR_MAJOR = int(__import__("zarr").__version__.split(".")[0])


@pytest.mark.parametrize("fmt", [2, pytest.param(3, marks=pytest.mark.skipif(
    _ZARR_MAJOR < 3, reason="zarr 2 writes only format 2"))])
def test_zarr_2_and_3_layouts(tmp_path, fmt):
    s = RunStore(tmp_path, ("sig",), T0, "datetime", zarr_format=fmt)
    emit(s, 2)
    emit(s, 3)
    s.commit()
    emit(s, 4)
    marker = "zarr.json" if fmt == 3 else ".zgroup"
    assert (tmp_path / "output.zarr" / "g" / marker).exists()
    assert open_run(tmp_path)["g"].sizes["time"] == 2
    RunStore.open(tmp_path).truncate_to_commit()
    import zarr
    g = zarr.open_group(str(tmp_path / "output.zarr"), mode="r", path="g")
    assert g["time"].shape[0] == 2
    if _ZARR_MAJOR >= 3:
        assert g.metadata.zarr_format == fmt


@pytest.mark.skipif(_ZARR_MAJOR >= 3, reason="zarr 3 writes format 3")
def test_zarr_2_refuses_format_3(tmp_path):
    with pytest.raises(ValueError, match="zarr_format=3 needs zarr >= 3"):
        RunStore(tmp_path, ("sig",), T0, "datetime", zarr_format=3)


def test_resume_after_crash_in_first_emit_of_a_group(tmp_path):
    s = RunStore(tmp_path, ("sig",), T0, "datetime")
    emit(s, 2, group="g")
    s.commit()
    emit(s, 2, group="h")                       # first emit of h, never committed
    s.append_table("t", pd.DataFrame({"x": [1]}))
    r = RunStore.open(tmp_path)
    r.truncate_to_commit()
    assert not (tmp_path / "output.zarr" / "h").exists()
    assert not (tmp_path / "t").exists()
    emit(r, 2, group="h")
    r.commit()
    out = open_run(tmp_path)
    assert out["h"].sizes["time"] == 1 and out["g"].sizes["time"] == 1


def test_table_last_emit_time_recorded(tmp_path):
    s = RunStore(tmp_path, ("sig",), T0, "datetime")
    s.append_table("t", pd.DataFrame({"x": [1]}), time=datetime(2000, 1, 3))
    s.commit()
    meta = json.loads((tmp_path / "run.json").read_text())
    assert meta["groups"]["t"]["last"] == 2 * 86400.0


def test_truncate_leaves_directories_the_store_did_not_write(tmp_path):
    s = RunStore(tmp_path, ("sig",), T0, "datetime")
    emit(s, 2, group="g")
    s.commit()
    s.append_table("t", pd.DataFrame({"x": [1]}))   # never committed
    (tmp_path / "figures").mkdir()
    (tmp_path / "figures" / "a.png").write_bytes(b"x")
    ck = tmp_path / "checkpoints" / "ckpt-x"
    ck.mkdir(parents=True)
    (ck / "checkpoint.pkl").write_bytes(b"x")
    mixed = tmp_path / "mixed"
    mixed.mkdir()
    pd.DataFrame({"x": [1]}).to_parquet(mixed / "part-0000.parquet")
    (mixed / "notes.txt").write_text("keep")
    RunStore.open(tmp_path).truncate_to_commit()
    assert (tmp_path / "figures" / "a.png").exists()
    assert (ck / "checkpoint.pkl").exists()
    assert not (tmp_path / "t").exists()
    assert (mixed / "notes.txt").exists()
    assert not (mixed / "part-0000.parquet").exists()


def test_no_bounds_for_instantaneous_output(tmp_path):
    store = RunStore(tmp_path, ("sig",), T0, "datetime")
    for h in (1, 2):
        store.append_grids("snap", T0 + timedelta(hours=h), None, {"x": np.ones(3)},
                           {"x": ArraySpec("K", ("z",), (3,))}, {})
    store.commit()
    ds = open_run(tmp_path)["snap"]
    assert ds.sizes["time"] == 2
    assert "time_bnds" not in ds.variables
    assert "bounds" not in ds["time"].attrs
