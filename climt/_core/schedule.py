"""Translate sympl component lists and wrappers into a uniform schedule.

This module is shared by the numba ``ColumnModel`` and the JAX column/GCM
builders. It deliberately does not import JAX so ``import climt`` stays
JAX-free.
"""

from dataclasses import dataclass
from typing import Any

import numpy as np
import sympl

from .._components.diagnostic_as_tendency import DiagnosticAsTendency
from .compile import CompileError, CompiledComponent, compile_component

__all__ = (
    "GROUP_KINDS",
    "ScheduledComponent",
    "call_scheduled",
    "labels",
    "translate",
)

GROUP_KINDS = {
    "diagnostic_components": "diagnostic",
    "tendency_components": "tendency",
    "steppers": "stepper",
}


@dataclass
class ScheduledComponent:
    """A compiled component together with its wrapper schedule metadata."""

    compiled: CompiledComponent
    kind: str
    every: int
    time_differenced: bool
    label: str
    component: Any


def _unwrap_component(component):
    """Return the innermost component beneath supported wrappers."""
    inner = component
    while True:
        if isinstance(inner, sympl.UpdateFrequencyWrapper):
            inner = inner.component
        elif isinstance(inner, sympl.TimeDifferencingWrapper):
            inner = inner._implicit
        elif isinstance(inner, DiagnosticAsTendency):
            inner = inner._component
        else:
            return inner


def _inner_name(component):
    return type(_unwrap_component(component)).__name__


def _seconds(interval):
    total = interval.total_seconds()
    return float(getattr(total, "value", total))


def _format_duration(seconds):
    if seconds > 0 and seconds % 3600 == 0:
        return "{} h".format(int(seconds // 3600))
    if seconds > 0 and seconds % 60 == 0:
        return "{} min".format(int(seconds // 60))
    if float(seconds).is_integer():
        return "{} s".format(int(seconds))
    return "{} s".format(seconds)


def _interval_steps(wrapper, timestep_seconds):
    inner_name = _inner_name(wrapper.component)
    interval_s = _seconds(wrapper._update_timedelta)
    if timestep_seconds <= 0 or interval_s <= 0:
        raise CompileError(
            "{} around {}: interval {} and timestep {} must both be positive".format(
                type(wrapper).__name__,
                inner_name,
                _format_duration(interval_s),
                _format_duration(timestep_seconds),
            )
        )
    ratio = interval_s / timestep_seconds
    steps = round(ratio)
    if steps < 1 or abs(ratio - steps) > 1e-9 * max(1.0, abs(ratio)):
        raise CompileError(
            "{} around {}: interval {} is not a whole multiple of timestep {}".format(
                type(wrapper).__name__,
                inner_name,
                _format_duration(interval_s),
                _format_duration(timestep_seconds),
            )
        )
    return int(steps)


def _unwrap_scheduled(component, timestep_seconds):
    """Walk wrapper layers in order and return ``(inner, every, time_differenced, as_tendency)``."""
    every = 1
    time_differenced = False
    as_tendency = False
    seen_update_frequency = False
    inner = component
    while True:
        if isinstance(inner, sympl.UpdateFrequencyWrapper):
            if time_differenced or as_tendency:
                outer = "TimeDifferencingWrapper" if time_differenced else "DiagnosticAsTendency"
                raise CompileError(
                    "{}(UpdateFrequencyWrapper({})) is not supported; wrap {} inside "
                    "UpdateFrequencyWrapper instead".format(
                        outer, _inner_name(inner.component), outer
                    )
                )
            if seen_update_frequency:
                raise CompileError(
                    "nested UpdateFrequencyWrapper around {} is not supported".format(
                        _inner_name(inner.component)
                    )
                )
            seen_update_frequency = True
            every = _interval_steps(inner, timestep_seconds)
            inner = inner.component
        elif isinstance(inner, sympl.TimeDifferencingWrapper):
            if time_differenced:
                raise CompileError(
                    "nested TimeDifferencingWrapper around {} is not supported".format(
                        _inner_name(inner._implicit)
                    )
                )
            if as_tendency:
                raise CompileError(
                    "DiagnosticAsTendency cannot wrap TimeDifferencingWrapper({})".format(
                        _inner_name(inner._implicit)
                    )
                )
            time_differenced = True
            as_tendency = True
            inner = inner._implicit
        elif isinstance(inner, DiagnosticAsTendency):
            if time_differenced:
                raise CompileError(
                    "TimeDifferencingWrapper cannot wrap DiagnosticAsTendency({})".format(
                        _inner_name(inner._component)
                    )
                )
            if as_tendency:
                raise CompileError(
                    "nested DiagnosticAsTendency around {} is not supported".format(
                        _inner_name(inner._component)
                    )
                )
            as_tendency = True
            inner = inner._component
        elif isinstance(inner, sympl.ScalingWrapper):
            raise CompileError(
                "{} around {} is not supported".format(
                    type(inner).__name__, _inner_name(inner._component)
                )
            )
        else:
            return inner, every, time_differenced, as_tendency


def _assign_label(component, seen_counts):
    name = _inner_name(component)
    count = seen_counts.get(name, 0) + 1
    seen_counts[name] = count
    return name if count == 1 else "{}_{}".format(name, count)


def labels(components):
    """Assign unique labels from the innermost component class name in list order."""
    seen_counts = {}
    return [_assign_label(component, seen_counts) for component in components]


def translate(components, kind_group, state, timestep_seconds, seen_counts=None):
    """Translate ``components`` (including supported wrappers) into ``ScheduledComponent`` entries.

    Parameters
    ----------
    components : sequence
        sympl components, optionally wrapped in ``UpdateFrequencyWrapper``,
        ``TimeDifferencingWrapper``, or ``DiagnosticAsTendency``.
    kind_group : {"diagnostic_components", "tendency_components", "steppers"}
        Group that the translated entries must belong to.
    state : dict
        Example state passed to ``compile_component``.
    timestep_seconds : float
        Model timestep in seconds.
    seen_counts : dict[str, int], optional
        Mutable class-name counters shared across groups so labels stay unique.
    """
    if kind_group not in GROUP_KINDS:
        raise CompileError(
            "unknown component group {!r}; expected one of {}".format(
                kind_group, tuple(GROUP_KINDS)
            )
        )
    expected_kind = GROUP_KINDS[kind_group]
    if seen_counts is None:
        seen_counts = {}
    entries = []
    for component in components:
        inner, every, time_differenced, as_tendency = _unwrap_scheduled(
            component, timestep_seconds
        )
        compiled = compile_component(inner, state)
        inner_name = type(inner).__name__
        if time_differenced and compiled.kind != "stepper":
            raise CompileError(
                "TimeDifferencingWrapper requires a Stepper, got {} ({})".format(
                    inner_name, compiled.kind
                )
            )
        if as_tendency and not time_differenced and compiled.kind != "diagnostic":
            raise CompileError(
                "DiagnosticAsTendency requires a DiagnosticComponent, got {} ({})".format(
                    inner_name, compiled.kind
                )
            )
        if every > 1 and compiled.kind == "stepper" and not time_differenced:
            raise CompileError(
                "UpdateFrequencyWrapper around {} (a Stepper) is not supported: on the "
                "steps it skips it would write the cached outputs back and reset the "
                "state to its value at the last update; wrap the Stepper in "
                "TimeDifferencingWrapper first".format(inner_name)
            )
        if time_differenced or as_tendency or compiled.kind == "implicit":
            kind = "tendency"
        else:
            kind = compiled.kind
        if kind != expected_kind:
            raise CompileError(
                "{}: a {} component cannot be given in {}".format(
                    inner_name, kind, kind_group
                )
            )
        if time_differenced:
            for name in compiled.outputs:
                if name not in state:
                    raise CompileError(
                        "{}: TimeDifferencingWrapper cannot compute tendency of {}, "
                        "which is not in the state".format(inner_name, name)
                    )
        label = _assign_label(inner, seen_counts)
        entries.append(
            ScheduledComponent(
                compiled=compiled,
                kind=kind,
                every=every,
                time_differenced=time_differenced,
                label=label,
                component=inner,
            )
        )
    return entries


def call_scheduled(entry, raw, dt, xp=np, time=None):
    """Run one ``ScheduledComponent`` entry on raw arrays, applying time differencing if set."""
    if entry.time_differenced:
        diagnostics, new_state = entry.compiled(raw, timestep=dt, time=time, xp=xp)
        tendencies = {
            name: (new_state[name] - raw[name]) / dt
            for name in entry.compiled.outputs
        }
        return tendencies, diagnostics
    if entry.compiled.takes_timestep:
        return entry.compiled(raw, timestep=dt, time=time, xp=xp)
    return entry.compiled(raw, time=time, xp=xp)
