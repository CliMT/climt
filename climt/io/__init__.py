"""Output plans.  Names are imported lazily, so ``import climt.io`` pulls in
neither zarr nor pyarrow.

Only the names a user writes are exported here; the machinery the builders
use (``Stretch``, ``plan_cuts``, ``HostWorker`` ...) stays importable from its
module."""
import importlib

_LAZY = {
    "Every": "climt.io.schedule",
    "Monthly": "climt.io.schedule",
    "Analysis": "climt.io.analysis",
    "DeviceAnalysis": "climt.io.analysis",
    "Snapshot": "climt.io.analysis",
    "TimeMean": "climt.io.analysis",
    "TimeMin": "climt.io.analysis",
    "TimeMax": "climt.io.analysis",
    "Derived": "climt.io.analysis",
    "PressureLevels": "climt.io.fields",
    "GlobalMean": "climt.io.fields",
    "ZonalMean": "climt.io.fields",
    "Mean": "climt.io.filters",
    "HostAnalysis": "climt.io.host",
    "OutputPlan": "climt.io.plan",
    "Checkpoint": "climt.io.plan",
    "RunInterrupted": "climt.io.plan",
    "latest_checkpoint": "climt.io.plan",
    "PlanMonitor": "climt.io.monitor",
    "RunStore": "climt.io.store",
    "open_run": "climt.io.store",
    "ArraySpec": "climt._core.compile",
}

__all__ = sorted(_LAZY)


def __getattr__(name):
    if name in _LAZY:
        return getattr(importlib.import_module(_LAZY[name]), name)
    raise AttributeError(f"module 'climt.io' has no attribute {name!r}")


def __dir__():
    return list(__all__)
