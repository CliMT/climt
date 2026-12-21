"""The run store: zarr groups for gridded output, parquet parts for tables,
and ``run.json``, the commit point.

Nothing is visible until :meth:`RunStore.commit` has replaced ``run.json``
(``os.replace``, atomic on one file system).  Data appended after the last
commit is cut off by :func:`open_run` and removed by
:meth:`RunStore.truncate_to_commit`.  A group with zero committed emits is
omitted from :func:`open_run`.

``run.json`` holds, per group, ``"emits"`` (the committed count, which
:func:`open_run` and the truncation read) and ``"last"`` (the time of the last
committed emit, in seconds since the epoch).  ``"last"`` is informational, for
readers of the store that want the end of a group without opening it; climt
does not read it.

``plan_signature`` is a nested tuple of strings and numbers; it is stored in
``run.json`` as ``repr(signature)`` and compared by the same conversion.
"""
import json
import os
import shutil
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
import zarr

_ZARR_MAJOR = int(zarr.__version__.split(".")[0])

_CHUNK_BYTES = 4 * 2**20
_SCALAR_TIME_CHUNK = 4096
_ZARR = "output.zarr"
_RUN_JSON = "run.json"


def _check_group(group):
    seps = {"/", os.sep} | ({os.altsep} if os.altsep else set())
    if not group or any(s in group for s in seps):
        raise ValueError(f"store group names must be non-empty and contain no path "
                         f"separator, got {group!r}")


def _fsync_dir(path):
    """Make a rename in ``path`` durable (no-op where directories cannot be opened)."""
    try:
        fd = os.open(str(path), os.O_RDONLY)
    except OSError:
        return
    try:
        os.fsync(fd)
    except OSError:
        pass
    finally:
        os.close(fd)


def _seconds(value, epoch):
    return float((value - epoch).total_seconds())


class RunStore:
    """Writer for one run.  ``time_kind`` is ``"datetime"`` (``epoch`` a
    datetime) or ``"elapsed"`` (``epoch`` a timedelta, normally 0)."""

    def __init__(self, root, plan_signature, epoch, time_kind,
                 zarr_format=None):
        if time_kind not in ("datetime", "elapsed"):
            raise ValueError(f"time_kind must be 'datetime' or 'elapsed', not {time_kind!r}")
        self.root = Path(root)
        self.plan_signature = repr(plan_signature)
        self.epoch = epoch
        self.time_kind = time_kind
        if zarr_format == 3 and _ZARR_MAJOR < 3:
            raise ValueError(f"zarr_format=3 needs zarr >= 3; zarr {zarr.__version__} is installed")
        self.zarr_format = zarr_format
        self._committed = {}   # group -> {"emits": int, "last": float seconds}
        self._pending = {}
        self.root.mkdir(parents=True, exist_ok=True)

    @classmethod
    def open(cls, root, commit=None):
        """The store at ``root`` as of its ``run.json``, or as of ``commit`` (the
        ``run.json`` contents a checkpoint saved).  Nothing is written or
        truncated: call :meth:`commit` and then :meth:`truncate_to_commit` to
        make the store match."""
        meta = commit if commit is not None else json.loads((Path(root) / _RUN_JSON).read_text())
        kind = meta["time_kind"]
        epoch = (datetime.fromisoformat(meta["epoch"]) if kind == "datetime"
                 else timedelta(seconds=float(meta["epoch"])))
        store = cls.__new__(cls)
        store.root = Path(root)
        store.plan_signature = meta["plan_signature"]
        store.epoch = epoch
        store.time_kind = kind
        store.zarr_format = meta["zarr_format"]
        store._committed = {g: dict(v) for g, v in meta["groups"].items()}
        store._pending = {g: dict(v) for g, v in meta["groups"].items()}
        return store

    # -- gridded output -------------------------------------------------
    def _time_attrs(self):
        if self.time_kind == "datetime":
            return {"units": f"seconds since {self.epoch.isoformat(sep=' ')}",
                    "calendar": "proleptic_gregorian"}
        return {"units": "seconds"}

    def _seconds(self, value):
        return _seconds(value, self.epoch)

    def append_grids(self, group, time, bounds, arrays, specs, attrs,
                     coords=None):
        """One emit of ``arrays`` into ``output.zarr/<group>``.  ``bounds`` is
        ``(start, end)`` of the period, written as ``time_bnds``, or None for
        instantaneous output (CF: no bounds); a group keeps the choice of its
        first emit.  Arrays with
        no spec are written with dims taken from their shape (a scalar gets
        only the time dimension) and ``units="1"``.  ``coords`` are written
        once, when the group is created."""
        _check_group(group)
        tattrs = self._time_attrs()
        if bounds is None:
            data = {"time": xr.Variable(("time",), np.array([self._seconds(time)]),
                                        dict(tattrs))}
        else:
            data = {
                "time": xr.Variable(("time",), np.array([self._seconds(time)]),
                                    dict(tattrs, bounds="time_bnds")),
                "time_bnds": xr.Variable(
                    ("time", "nv"),
                    np.array([[self._seconds(bounds[0]), self._seconds(bounds[1])]]),
                    dict(tattrs)),
            }
        for name, value in arrays.items():
            value = np.asarray(value)
            spec = specs.get(name)
            if spec is not None:
                dims, units = tuple(spec.dims), spec.units
            else:
                dims, units = tuple(f"{name}_dim{i}" for i in range(value.ndim)), "1"
            a = dict(attrs.get(name, {}))
            a["units"] = units
            data[name] = xr.Variable(("time",) + dims, value[None], a)
        path = self.root / _ZARR
        new = group not in self._pending
        kwargs = {"consolidated": False, "group": group}
        if self.zarr_format is not None:
            kwargs["zarr_format"] = self.zarr_format
        if new:
            enc = {}
            for name, var in data.items():
                if name == "time" or name == "time_bnds":
                    continue
                if var.ndim == 1:
                    chunks = (_SCALAR_TIME_CHUNK,)
                else:
                    per = max(var.dtype.itemsize * int(np.prod(var.shape[1:])), 1)
                    chunks = (max(_CHUNK_BYTES // per, 1),) + var.shape[1:]
                enc[name] = {"chunks": chunks}
            enc["time"] = {"chunks": (_SCALAR_TIME_CHUNK,)}
            if "time_bnds" in data:
                enc["time_bnds"] = {"chunks": (_SCALAR_TIME_CHUNK, 2)}
            ds = xr.Dataset(data)
            for cname, cval in (coords or {}).items():
                ds = ds.assign_coords({cname: (cname, np.asarray(cval))})
            ds.to_zarr(path, mode="a", encoding=enc, **kwargs)
            self._pending[group] = {"emits": 0, "last": 0.0}
        else:
            xr.Dataset(data).to_zarr(path, mode="a", append_dim="time", **kwargs)
        self._pending[group]["emits"] += 1
        self._pending[group]["last"] = self._seconds(time)

    # -- tables ----------------------------------------------------------
    def append_table(self, group, df, time=None):
        _check_group(group)
        entry = self._pending.setdefault(group, {"emits": 0, "last": 0.0})
        d = self.root / group
        d.mkdir(parents=True, exist_ok=True)
        df.to_parquet(d / f"part-{entry['emits']:04d}.parquet")
        entry["emits"] += 1
        if time is not None:
            entry["last"] = self._seconds(time)

    # -- commit ------------------------------------------------------------
    def commit(self):
        meta = {
            "plan_signature": self.plan_signature,
            "epoch": (self.epoch.isoformat() if self.time_kind == "datetime"
                      else self.epoch.total_seconds()),
            "time_kind": self.time_kind,
            "zarr_format": self.zarr_format,
            "groups": self._pending,
        }
        tmp = self.root / (_RUN_JSON + ".tmp")
        with open(tmp, "w") as f:
            f.write(json.dumps(meta))
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, self.root / _RUN_JSON)
        _fsync_dir(self.root)
        self._committed = {g: dict(v) for g, v in self._pending.items()}

    def truncate_to_commit(self):
        """Cut every zarr group and parquet directory back to ``run.json``."""
        zpath = self.root / _ZARR
        for group in _zarr_groups(zpath):
            if group not in self._committed:
                shutil.rmtree(zpath / group)
            else:
                _resize_group(zpath, group, self._committed[group]["emits"])
        for group, entry in self._committed.items():
            d = self.root / group
            if d.is_dir():
                for p in d.glob("part-*.parquet"):
                    if int(p.stem.split("-")[1]) >= entry["emits"]:
                        p.unlink()
        # A table group that was never committed is known only by its
        # part-*.parquet files: delete those, and the directory only if it is
        # then empty. Anything else in the run root (checkpoints/, figures)
        # is not the store's and is left alone.
        for d in self.root.iterdir():
            if d.is_dir() and d.name != _ZARR and d.name not in self._committed:
                parts = list(d.glob("part-*.parquet"))
                for p in parts:
                    p.unlink()
                if parts and not any(d.iterdir()):
                    d.rmdir()
        self._pending = {g: dict(v) for g, v in self._committed.items()}


def _zarr_groups(zpath):
    if not zpath.exists():
        return []
    root = zarr.open_group(str(zpath), mode="r")
    return [name for name, _ in root.groups()]


def _resize_group(zpath, group, n):
    path = str(zpath)
    ds = xr.open_zarr(path, group=group, consolidated=False, decode_times=False)
    names = [v for v in ds.variables if ds[v].dims and ds[v].dims[0] == "time"]
    ds.close()
    g = zarr.open_group(path, mode="r+", path=group)
    for v in names:
        arr = g[v]
        if arr.shape[0] > n:
            arr.resize((n,) + tuple(arr.shape[1:]))


def open_run(root):
    """Every committed group as ``xarray.Dataset`` (zarr) or
    ``pandas.DataFrame`` (parquet), cut at the commit point."""
    root = Path(root)
    meta = json.loads((root / _RUN_JSON).read_text())
    out = {}
    zpath = root / _ZARR
    zgroups = set(_zarr_groups(zpath))
    for group, entry in meta["groups"].items():
        n = entry["emits"]
        if n == 0:
            continue
        if group in zgroups:
            ds = xr.open_zarr(str(zpath), group=group, consolidated=False,
                              decode_timedelta=True)
            out[group] = ds.isel(time=slice(0, n))
        else:
            parts = [pd.read_parquet(root / group / f"part-{i:04d}.parquet")
                     for i in range(n)]
            out[group] = pd.concat(parts, ignore_index=True)
    return out
