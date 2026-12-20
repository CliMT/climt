"""Output plans.  Names are imported lazily, so ``import climt.io`` pulls in
neither zarr nor pyarrow."""
import importlib

_LAZY = {
    "Every": "climt.io.schedule",
    "Monthly": "climt.io.schedule",
    "emit_times": "climt.io.schedule",
    "plan_cuts": "climt.io.schedule",
    "period_bounds": "climt.io.schedule",
}

__all__ = sorted(_LAZY)


def __getattr__(name):
    if name in _LAZY:
        return getattr(importlib.import_module(_LAZY[name]), name)
    raise AttributeError(f"module 'climt.io' has no attribute {name!r}")
