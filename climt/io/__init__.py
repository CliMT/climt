"""Output plans.  Names are imported lazily, so ``import climt.io`` pulls in
neither zarr nor pyarrow.

Only the names a user writes are exported here; the machinery the builders
use (``Stretch``, ``plan_cuts``, ``HostWorker`` ...) stays importable from its
module."""
import importlib

_LAZY = {
    "Every": "climt.io.schedule",
    "Monthly": "climt.io.schedule",
    "Output": "climt.io.output",
    "Derived": "climt.io.output",
    "Transform": "climt.io.steps",
    "PressureLevels": "climt.io.steps",
    "GlobalMean": "climt.io.steps",
    "BoxMean": "climt.io.steps",
    "ZonalMean": "climt.io.steps",
    "TimeStep": "climt.io.steps",
    "Sample": "climt.io.steps",
    "Mean": "climt.io.steps",
    "Min": "climt.io.steps",
    "Max": "climt.io.steps",
    "HostStep": "climt.io.steps",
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
