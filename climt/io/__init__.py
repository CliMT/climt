"""Output plans.  Names are imported lazily, so ``import climt.io`` pulls in
neither zarr nor pyarrow."""
import importlib

_LAZY = {
    "Every": "climt.io.schedule",
    "Monthly": "climt.io.schedule",
    "emit_times": "climt.io.schedule",
    "plan_cuts": "climt.io.schedule",
    "period_bounds": "climt.io.schedule",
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
    "RunStore": "climt.io.store",
    "open_run": "climt.io.store",
    "HostAnalysis": "climt.io.host",
    "HostWorker": "climt.io.host",
    "check_unique_names": "climt.io.analysis",
    "OutputPlan": "climt.io.plan",
    "Stretch": "climt.io.plan",
    "Checkpoint": "climt.io.plan",
    "RunInterrupted": "climt.io.plan",
    "PlanMonitor": "climt.io.monitor",
}

__all__ = sorted(_LAZY)


def __getattr__(name):
    if name in _LAZY:
        return getattr(importlib.import_module(_LAZY[name]), name)
    raise AttributeError(f"module 'climt.io' has no attribute {name!r}")
