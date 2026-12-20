"""Raw-array surface coupler for a single ``Surface`` in ``CoupledSurface``.

``RawSurface`` mirrors the supported subset of ``_MultiSurface``
(``climt/_components/surfaces.py``):

- exactly one ``Surface`` in the list form ``CoupledSurface([Surface(...)])``;
- ``fluxes="state"``;
- an explicit ``interval`` that is a whole number of atmosphere steps;
- a mask covering every cell (no ``over=``);
- ``prescribed`` fields allowed (constant/array for any ``xp``; callable of
  time for ``xp=np`` only).

This module deliberately does not import JAX so ``import climt`` stays
JAX-free. With ``xp=np``, ``update`` uses Python ``if`` on the boundary; with
``xp=jnp``, callers use ``accumulate``, ``boundary``, ``step`` and ``keep``
with ``jax.lax.cond``.
"""

import copy
from datetime import timedelta

import numpy as np
import sympl

from .compile import ArraySpec, CompileError, compile_component
from .schedule import _format_duration

__all__ = ("RawSurface",)

_PROBE_DIM = "_surface_coupling_probe"
_RADIATION = (
    ("downwelling_shortwave_flux_in_air", 1.0),
    ("upwelling_shortwave_flux_in_air", -1.0),
    ("downwelling_longwave_flux_in_air", 1.0),
    ("upwelling_longwave_flux_in_air", -1.0),
)
_STRESSES = (
    "surface_downward_eastward_stress",
    "surface_downward_northward_stress",
)
_SENSIBLE = "surface_upward_sensible_heat_flux"
_LATENT = "surface_upward_latent_heat_flux"
_EVAPORATION = "evaporation_rate"
_HUMIDITY = "surface_specific_humidity"
_TEMPERATURE = "surface_temperature"
_DEEP_TEMPERATURE = "deep_ocean_temperature"
_NET = "surface_net_downward_heat_flux"
_TURBULENT_FLUXES = (_SENSIBLE, _LATENT)
_FLUX_UNITS = {_SENSIBLE: "W m^-2", _LATENT: "W m^-2", _EVAPORATION: "m s^-1"}
_WRAPPER_FIELDS = tuple(_FLUX_UNITS) + (_HUMIDITY,)
_CLOSURE_SUPPLIED_OPTIONAL = (
    ("ocean_heat_transport_convergence", "model_raw"),
    ("ocean_freezing_floor_heat_flux", "produced"),
)
_CLOSURE_FIELD_PREFIX = "surface_energy_closure_"
_RESIDUAL_FIELD = "interface_residual"


def _identity_to_none(perm):
    return None if perm == tuple(range(len(perm))) else perm


def _affine(name, from_units, to_units, backend):
    """Return ``(scale, offset)`` with ``to = from * scale + offset``; None for 1/0."""
    if not from_units or not to_units or from_units == to_units:
        return None, None
    probe = np.array([0.0, 1.0, 2.0])
    try:
        quantity = backend.create_quantity(probe, name, from_units, (_PROBE_DIM,))
        converted = np.asarray(
            backend.get_array(quantity, name, to_units, [_PROBE_DIM], {_PROBE_DIM: 3}),
            dtype=float,
        )
    except Exception as err:
        raise CompileError(
            "RawSurface: cannot convert {} from {!r} to {!r}: {}".format(
                name, from_units, to_units, err
            )
        ) from err
    offset = converted[0]
    scale = converted[1] - converted[0]
    if not abs(converted[2] - (offset + 2.0 * scale)) <= 1e-9 * max(1.0, abs(converted[2])):
        raise CompileError(
            "RawSurface: conversion of {} from {!r} to {!r} is not affine".format(
                name, from_units, to_units
            )
        )
    return (
        None if scale == 1.0 else float(scale),
        None if offset == 0.0 else float(offset),
    )


class _ArrayPlan(object):
    """Pure-``xp`` slice/transpose/reshape/affine/broadcast plan."""

    __slots__ = (
        "slice_axis",
        "slice_index",
        "perm",
        "expand_shape",
        "broadcast_shape",
        "scale",
        "offset",
    )

    def __init__(self, slice_axis, slice_index, perm, expand_shape,
                 broadcast_shape, scale, offset):
        self.slice_axis = slice_axis
        self.slice_index = slice_index
        self.perm = perm
        self.expand_shape = expand_shape
        self.broadcast_shape = broadcast_shape
        self.scale = scale
        self.offset = offset

    def apply(self, array, xp=np):
        if xp is np:
            a = array
        elif (isinstance(array, np.ndarray)
              and not np.issubdtype(array.dtype, np.number)
              and array.dtype != np.bool_):
            a = array
        else:
            a = xp.asarray(array)
        if self.slice_axis is not None:
            slc = [slice(None)] * a.ndim
            slc[self.slice_axis] = self.slice_index
            a = a[tuple(slc)]
        if self.perm is not None:
            a = a.transpose(self.perm)
        if self.expand_shape is not None:
            a = a.reshape(self.expand_shape)
        fresh = False
        if self.scale is not None:
            a = a * self.scale
            fresh = True
        if self.offset is not None:
            a = a + self.offset
            fresh = True
        if self.broadcast_shape is not None:
            a = xp.broadcast_to(a, self.broadcast_shape)
            fresh = False
        if xp is np:
            a = np.asarray(a, order="C") if fresh else np.array(a, order="C")
        return a


def _build_plan(name, from_spec, to_spec, backend, slice_dim=None, slice_index=0):
    cur_dims = list(from_spec.dims)
    cur_shape = list(from_spec.shape)
    slice_axis = None
    if slice_dim is not None:
        if slice_dim not in cur_dims:
            raise CompileError(
                "RawSurface: {} must have dim {!r}, got {}".format(name, slice_dim, tuple(cur_dims))
            )
        slice_axis = cur_dims.index(slice_dim)
        cur_dims.pop(slice_axis)
        cur_shape.pop(slice_axis)
    extra = [d for d in cur_dims if d not in to_spec.dims]
    if extra:
        raise CompileError(
            "RawSurface: {} has dims {} which are not in target dims {}".format(
                name, tuple(cur_dims), to_spec.dims
            )
        )
    cur_lengths = dict(zip(cur_dims, cur_shape))
    for d in cur_dims:
        target_len = to_spec.shape[to_spec.dims.index(d)]
        if cur_lengths[d] != target_len:
            raise CompileError(
                "RawSurface: dim {} of {} has length {}, expected {}".format(
                    d, name, cur_lengths[d], target_len
                )
            )
    present = [d for d in to_spec.dims if d in cur_dims]
    perm = _identity_to_none(tuple(cur_dims.index(d) for d in present))
    expanded = tuple(cur_lengths[d] if d in cur_dims else 1 for d in to_spec.dims)
    expand_shape = None if len(to_spec.dims) == len(cur_dims) else expanded
    broadcast_shape = None if expanded == to_spec.shape else to_spec.shape
    scale, offset = _affine(name, from_spec.units, to_spec.units, backend)
    return _ArrayPlan(slice_axis, slice_index, perm, expand_shape, broadcast_shape, scale, offset)


def _spec_of(state, name, backend):
    value = state[name]
    units = getattr(value, "attrs", {}).get("units", "")
    return ArraySpec(units, tuple(backend.get_dims(value)), tuple(backend.get_shape(value)))


def _canonical_np(state, name, spec, backend):
    if spec.units:
        arr = backend.get_array(
            state[name], name, spec.units, list(spec.dims), dict(zip(spec.dims, spec.shape))
        )
    else:
        arr = backend.get_array(
            state[name], name, None, list(spec.dims), dict(zip(spec.dims, spec.shape))
        )
    return np.array(arr, order="C")


def _whole_steps(interval_seconds, timestep_seconds, label):
    if timestep_seconds <= 0 or interval_seconds <= 0:
        raise CompileError(
            "RawSurface: {}: interval {} and timestep {} must both be positive".format(
                label, _format_duration(interval_seconds), _format_duration(timestep_seconds)
            )
        )
    ratio = interval_seconds / timestep_seconds
    steps = round(ratio)
    if steps < 1 or abs(ratio - steps) > 1e-9 * max(1.0, abs(ratio)):
        raise CompileError(
            "RawSurface: {}: interval {} is not a whole number of steps of timestep {}".format(
                label, _format_duration(interval_seconds), _format_duration(timestep_seconds)
            )
        )
    return int(steps)


def _scalar(value, xp):
    if xp is np:
        return np.array(value, dtype=np.float64)
    return xp.asarray(value, dtype=np.float64)


def _int_scalar(value, xp):
    if xp is np:
        return int(value)
    return xp.asarray(value, dtype=np.int32)


def _check_finite_np(name, surface_name, value):
    bad = ~np.isfinite(value)
    if bad.any():
        raise ValueError(
            "CoupledSurface: {} is not finite on {} cells of surface {!r}".format(
                name, int(bad.sum()), surface_name
            )
        )


def _convert_prescribed_constant(name, source, target_spec, backend):
    if hasattr(source, "dims") and hasattr(source, "attrs"):
        from_units = source.attrs.get("units", target_spec.units)
        from_spec = ArraySpec(from_units, tuple(backend.get_dims(source)),
                              tuple(backend.get_shape(source)))
        arr = np.asarray(
            backend.get_array(source, name, from_units, list(from_spec.dims),
                              dict(zip(from_spec.dims, from_spec.shape))),
            dtype=np.float64,
        )
        return _build_plan(name, from_spec, target_spec, backend).apply(arr, xp=np)
    arr = np.asarray(source, dtype=np.float64)
    if arr.shape == ():
        return np.full(target_spec.shape, float(arr), dtype=np.float64)
    if arr.shape == target_spec.shape:
        return np.array(arr, dtype=np.float64, order="C")
    raise CompileError(
        "RawSurface: prescribed field {!r} has shape {}; expected () or {}".format(
            name, arr.shape, target_spec.shape
        )
    )


class RawSurface(object):
    """Compiled raw-array equivalent of a single-surface ``_MultiSurface``.

    Call ``RawSurface.build(surface, state, timestep_seconds, xp=np)`` to
    validate, prime on a copy of ``state``, and compile both
    ``SurfaceSpecificHumidity`` and the surface model itself.
    """

    def __init__(
        self,
        *,
        name,
        model,
        compiled_model,
        compiled_humidity,
        area_dims,
        area_shape,
        start_time,
        timestep_seconds,
        interval_seconds,
        interval_steps,
        first_boundary_step,
        interface_weights,
        primed,
        primed_specs,
        inputs,
        input_specs,
        output_specs,
        forcing_names,
        reads_inv,
        hum_input_plans,
        hum_to_area_plan,
        flux_input_plans,
        flux_output_plans,
        hum_output_plan,
        radiation_plans,
        stress_plans,
        averaged_specs,
        averaged_input_plans,
        model_input_plans,
        prescribed,
        last_names,
        last_plans,
        initial_last,
        has_closure,
        closure_weights,
        closure_before_plans,
        closure_after_plans,
        closure_supplied_plans,
        grid_state,
        write_state_temperature,
    ):
        self.name = name
        self.model = model
        self.compiled_model = compiled_model
        self.compiled_humidity = compiled_humidity
        self.closure_field = "{}{}".format(_CLOSURE_FIELD_PREFIX, name)
        self.residual_field = _RESIDUAL_FIELD
        self._area_dims = tuple(area_dims)
        self._area_shape = tuple(area_shape)
        self.start_time = start_time
        self.timestep_seconds = float(timestep_seconds)
        self.interval_seconds = float(interval_seconds)
        self.interval_steps = int(interval_steps)
        self.first_boundary_step = int(first_boundary_step)
        self._interface_weights = np.array(interface_weights, dtype=np.float64)
        self.primed = primed
        self.primed_specs = primed_specs
        self.inputs = inputs
        self.input_specs = input_specs
        self.output_specs = output_specs
        self._forcing_names = tuple(forcing_names)
        self._reads_inv = reads_inv
        self._hum_input_plans = hum_input_plans
        self._hum_to_area_plan = hum_to_area_plan
        self._flux_input_plans = flux_input_plans
        self._flux_output_plans = flux_output_plans
        self._hum_output_plan = hum_output_plan
        self._radiation_plans = radiation_plans
        self._stress_plans = stress_plans
        self._averaged_specs = averaged_specs
        self._averaged_input_plans = averaged_input_plans
        self._model_input_plans = model_input_plans
        self._prescribed = prescribed
        self._last_names = tuple(last_names)
        self._last_plans = last_plans
        self._initial_last = initial_last
        self._has_closure = has_closure
        self._closure_weights = closure_weights
        self._closure_before_plans = closure_before_plans
        self._closure_after_plans = closure_after_plans
        self._closure_supplied_plans = closure_supplied_plans
        self._grid_state = grid_state
        self._write_state_temperature = write_state_temperature

    @classmethod
    def build(cls, surface, state, timestep_seconds, xp=np, _extra_specs=None):
        """Validate ``surface``, prime a copy of ``state``, and compile kernels."""
        # Imported lazily to avoid circular imports with coupled_surface/surfaces,
        # which import build_column_model from climt._core.column_model.
        from .._components.codron_ocean.coupling import SurfaceForcingAccumulator
        from .._components.coupled_surface import _boundary_at_or_after, _cell_areas
        from .._components.surface_specific_humidity import SurfaceSpecificHumidity
        from .._components.surfaces import FORCING_UNITS, _MultiSurface

        if not isinstance(surface, _MultiSurface):
            raise CompileError(
                "RawSurface requires the list form CoupledSurface([Surface(...)]), got {}".format(
                    type(surface).__name__
                )
            )
        entries = list(surface._entries)
        for entry in entries:
            if entry.surface.over is not None:
                raise CompileError(
                    "RawSurface: surface {!r} uses over={!r}, which is not supported".format(
                        entry.name, entry.surface.over
                    )
                )
        if len(entries) != 1:
            raise CompileError(
                "RawSurface supports exactly one Surface, got {}".format(len(entries))
            )
        entry = entries[0]
        if entry.surface.fluxes != "state":
            raise CompileError(
                "RawSurface: surface {!r} uses fluxes={!r}; only fluxes='state' is supported"
                .format(entry.name, entry.surface.fluxes)
            )
        if entry.interval is None:
            raise CompileError(
                "RawSurface: surface {!r} has interval=None; an explicit interval is required"
                .format(entry.name)
            )

        dt = float(timestep_seconds)
        interval_seconds = float(entry.interval.total_seconds())
        interval_steps = _whole_steps(interval_seconds, dt, "surface {!r}".format(entry.name))

        primed_state = copy.deepcopy(state)
        try:
            filled = surface.prime(primed_state)
        except ValueError as err:
            msg = str(err)
            if "cells have no surface" in msg:
                raise CompileError(
                    "RawSurface: surface {!r} has a partial mask ({})".format(entry.name, msg)
                ) from err
            raise CompileError("RawSurface: surface {!r}: {}".format(entry.name, msg)) from err
        primed_state.update(filled)

        if entry.mask is None or not bool(np.all(entry.mask)):
            covered = 0 if entry.mask is None else int(np.sum(entry.mask))
            total = 0 if entry.mask is None else int(entry.mask.size)
            raise CompileError(
                "RawSurface: surface {!r} has a partial mask covering {} of {} cells; "
                "the mask must cover every cell".format(entry.name, covered, total)
            )

        t0 = primed_state["time"]
        first_call_time = t0 + timedelta(seconds=dt)
        first_window_end = _boundary_at_or_after(first_call_time, entry.interval)
        offset_seconds = (first_window_end - first_call_time).total_seconds()
        offset_ratio = offset_seconds / dt
        first_boundary_step = round(offset_ratio)
        if (first_boundary_step < 0
                or abs(offset_ratio - first_boundary_step) > 1e-9 * max(1.0, abs(offset_ratio))):
            raise CompileError(
                "RawSurface: surface {!r} starting at {} with interval {} and timestep {} "
                "does not land on a coupling boundary".format(
                    entry.name, t0, _format_duration(interval_seconds), _format_duration(dt)
                )
            )
        first_boundary_step = int(first_boundary_step)

        backend = sympl.get_backend()
        extra_specs = dict(_extra_specs or {})
        area_dims = tuple(surface._area_dims)
        area_shape = tuple(surface._area_shape)
        interface_weights = np.array(surface._weights, dtype=np.float64)

        def lookup_spec(field_name):
            if field_name in primed_state:
                return _spec_of(primed_state, field_name, backend)
            if field_name in extra_specs:
                return extra_specs[field_name]
            return None

        # Validate prescribed fields early so xp != np fails at build time.
        prescribed = {}
        prescribed_quantities = {}
        for model_name, source in entry.surface.prescribed.items():
            if callable(source):
                if xp is not np:
                    raise CompileError(
                        "RawSurface: surface {!r} has callable prescribed field {!r}, which "
                        "cannot be traced with a non-NumPy array module".format(
                            entry.name, model_name
                        )
                    )
                check = getattr(source, "check_grid", None)
                if check is not None:
                    check(primed_state)
                units = getattr(source, "units", entry.model.input_properties[model_name]["units"])
                prescribed[model_name] = ("callable", source, units)
                prescribed_quantities[model_name] = backend.create_quantity(
                    np.zeros(area_shape, dtype=np.float64),
                    name=model_name,
                    units=units,
                    dims=list(area_dims),
                )
            else:
                units = entry.model.input_properties[model_name]["units"]
                target = ArraySpec(units, area_dims, area_shape)
                arr = _convert_prescribed_constant(model_name, source, target, backend)
                prescribed[model_name] = ("array", arr, units)
                prescribed_quantities[model_name] = backend.create_quantity(
                    arr.copy(), name=model_name, units=units, dims=list(area_dims)
                )

        # Build canonical specs for primed fields returned by surface.prime().
        primed_specs = {
            name: _spec_of(filled, name, backend) for name in filled
        }
        primed = {
            name: _canonical_np(filled, name, primed_specs[name], backend)
            for name in filled
        }

        # Compile SurfaceSpecificHumidity against the example state.
        hum_example = {}
        hum_component = SurfaceSpecificHumidity()
        hum_input_plans = {}
        for inp_name, props in hum_component.input_properties.items():
            spec = lookup_spec(inp_name)
            if spec is None:
                raise CompileError(
                    "RawSurface: surface {!r} needs {} for SurfaceSpecificHumidity".format(
                        entry.name, inp_name
                    )
                )
            if inp_name in primed_state:
                hum_example[inp_name] = primed_state[inp_name]
            else:
                hum_example[inp_name] = backend.create_quantity(
                    np.zeros(spec.shape, dtype=np.float64),
                    name=inp_name,
                    units=spec.units,
                    dims=list(spec.dims),
                )
            hum_input_plans[inp_name] = _build_plan(inp_name, spec, spec, backend)
        compiled_humidity = compile_component(hum_component, hum_example)
        hum_area_spec = ArraySpec("kg/kg", area_dims, area_shape)
        hum_src_spec = compiled_humidity.diagnostics[_HUMIDITY]
        hum_to_area_plan = _build_plan(_HUMIDITY, hum_src_spec, hum_area_spec, backend)

        # Flux specs: SENSIBLE and LATENT are required at step time for fluxes="state".
        area_flux_specs = {
            name: ArraySpec(units, area_dims, area_shape)
            for name, units in _FLUX_UNITS.items()
        }
        flux_input_plans = {}
        for name in _FLUX_UNITS:
            spec = lookup_spec(name)
            if spec is None:
                if name in _TURBULENT_FLUXES:
                    raise CompileError(
                        "RawSurface: surface {!r} takes its fluxes from the state, which has "
                        "no {}".format(entry.name, name)
                    )
                continue
            flux_input_plans[name] = _build_plan(name, spec, area_flux_specs[name], backend)

        # Forcing (radiation + stresses) plans onto area_dims/area_shape.
        accumulator = SurfaceForcingAccumulator()
        forcing_names = tuple(entry.forcing_names)
        missing_forcing = [
            name for name in accumulator.required_fields() if lookup_spec(name) is None
        ]
        if forcing_names and missing_forcing:
            raise CompileError(
                "RawSurface: surface {!r} needs {} to force {}".format(
                    entry.name, ", ".join(missing_forcing), type(entry.model).__name__
                )
            )

        radiation_plans = []
        for rad_name, sign in _RADIATION:
            spec = lookup_spec(rad_name)
            if spec is None:
                continue
            target = ArraySpec("W m^-2", area_dims, area_shape)
            plan = _build_plan(rad_name, spec, target, backend,
                               slice_dim="interface_levels", slice_index=0)
            radiation_plans.append((rad_name, sign, plan))

        stress_plans = {}
        for stress_name in _STRESSES:
            spec = lookup_spec(stress_name)
            if spec is None:
                continue
            target = ArraySpec("N m^-2", area_dims, area_shape)
            stress_plans[stress_name] = _build_plan(stress_name, spec, target, backend)

        # Averaged inputs (excluding wrapper-owned fields handled via fluxes/humidity).
        averaged_specs = {}
        for state_name, units in entry.averaged.items():
            spec = lookup_spec(state_name)
            if spec is None:
                continue
            averaged_specs[state_name] = ArraySpec(units, spec.dims, spec.shape)

        # Build example state and compile the surface model itself.
        reads_inv = {model_name: state_name for state_name, model_name in entry.reads.items()}
        model_example = {"time": t0}
        for model_name, props in entry.model.input_properties.items():
            state_name = reads_inv[model_name]
            if model_name in forcing_names:
                model_example[model_name] = backend.create_quantity(
                    np.zeros(area_shape, dtype=np.float64),
                    name=model_name,
                    units=FORCING_UNITS[model_name],
                    dims=list(area_dims),
                )
            elif model_name in prescribed_quantities:
                model_example[model_name] = prescribed_quantities[model_name]
            elif state_name == _HUMIDITY:
                model_example[model_name] = backend.create_quantity(
                    np.zeros(area_shape, dtype=np.float64),
                    name=model_name,
                    units="kg/kg",
                    dims=list(area_dims),
                )
            elif state_name in _FLUX_UNITS:
                model_example[model_name] = backend.create_quantity(
                    np.zeros(area_shape, dtype=np.float64),
                    name=model_name,
                    units=_FLUX_UNITS[state_name],
                    dims=list(area_dims),
                )
            elif state_name in primed_state:
                model_example[model_name] = primed_state[state_name]
            elif state_name in extra_specs:
                spec = extra_specs[state_name]
                model_example[model_name] = backend.create_quantity(
                    np.zeros(spec.shape, dtype=np.float64),
                    name=model_name,
                    units=spec.units,
                    dims=list(spec.dims),
                )
            else:
                raise CompileError(
                    "RawSurface: surface {!r} reads {} from the state's {}, which the state "
                    "does not hold".format(entry.name, model_name, state_name)
                )

        compiled_model = compile_component(entry.model, model_example)

        # Plans from raw / accumulator / averaged inputs to compiled_model canonical specs.
        averaged_input_plans = {}
        for state_name, avg_spec in averaged_specs.items():
            if state_name == _HUMIDITY:
                src_spec = hum_area_spec
            elif state_name in _FLUX_UNITS:
                src_spec = area_flux_specs[state_name]
            else:
                src_spec = lookup_spec(state_name)
            averaged_input_plans[state_name] = _build_plan(state_name, src_spec, avg_spec, backend)

        model_input_plans = {}
        for model_name, target_spec in compiled_model.inputs.items():
            state_name = reads_inv[model_name]
            if model_name in forcing_names:
                continue
            if model_name in prescribed:
                if prescribed[model_name][0] == "array":
                    arr = prescribed[model_name][1]
                    src_spec = ArraySpec(prescribed[model_name][2], area_dims, area_shape)
                    plan = _build_plan(model_name, src_spec, target_spec, backend)
                    prescribed[model_name] = ("array", plan.apply(arr, xp=np), target_spec.units)
                else:
                    prescribed[model_name] = (
                        "callable", prescribed[model_name][1], prescribed[model_name][2]
                    )
                continue
            if state_name in averaged_specs:
                src_spec = averaged_specs[state_name]
            elif state_name == _HUMIDITY:
                src_spec = hum_area_spec
            elif state_name in _FLUX_UNITS:
                src_spec = area_flux_specs[state_name]
            else:
                src_spec = lookup_spec(state_name)
            model_input_plans[model_name] = _build_plan(state_name, src_spec, target_spec, backend)

        # Output specs and plans for model fields (excluding wrapper-owned fields).
        model_produced_specs = dict(compiled_model.diagnostics)
        if compiled_model.kind == "stepper":
            model_produced_specs.update(compiled_model.outputs)

        output_specs = {}
        last_names = []
        last_plans = {}
        initial_last = {}

        write_state_temperature = _TEMPERATURE in primed_state or _TEMPERATURE in extra_specs
        if write_state_temperature:
            output_specs[_TEMPERATURE] = lookup_spec(_TEMPERATURE)

        for model_name, src_spec in model_produced_specs.items():
            state_name = entry.state_names.get(model_name, model_name)
            if state_name in _WRAPPER_FIELDS:
                continue
            target_spec = lookup_spec(state_name) or src_spec
            output_specs[state_name] = target_spec
            last_names.append(state_name)
            last_plans[state_name] = (
                model_name,
                _build_plan(state_name, src_spec, target_spec, backend),
            )
            if state_name in primed_state:
                initial_last[state_name] = _canonical_np(
                    primed_state, state_name, target_spec, backend
                )
            else:
                initial_last[state_name] = np.zeros(target_spec.shape, dtype=np.float64)

        # Wrapper-owned output fields: humidity and fluxes.
        hum_target_spec = lookup_spec(_HUMIDITY) or hum_area_spec
        output_specs[_HUMIDITY] = hum_target_spec
        hum_output_plan = _build_plan(_HUMIDITY, hum_area_spec, hum_target_spec, backend)

        flux_output_plans = {}
        for name, units in _FLUX_UNITS.items():
            target_spec = lookup_spec(name) or area_flux_specs[name]
            output_specs[name] = target_spec
            flux_output_plans[name] = _build_plan(name, area_flux_specs[name], target_spec, backend)

        # Diagnostic scalar fields for interface residual and energy closure.
        closure_field = "{}{}".format(_CLOSURE_FIELD_PREFIX, entry.name)
        output_specs[_RESIDUAL_FIELD] = ArraySpec("W m^-2", (), ())
        output_specs[closure_field] = ArraySpec("W m^-2", (), ())

        # Canonical specs and initial arrays for every input read from raw.
        raw_input_names = set(hum_input_plans) | set(flux_input_plans) | set(stress_plans)
        raw_input_names.update(rad_name for rad_name, _, _ in radiation_plans)
        raw_input_names.update(
            state_name for state_name in averaged_specs
            if state_name != _HUMIDITY and state_name not in _FLUX_UNITS
        )
        raw_input_names.update(
            reads_inv[model_name] for model_name in model_input_plans
            if (reads_inv[model_name] not in averaged_specs
                and reads_inv[model_name] != _HUMIDITY
                and reads_inv[model_name] not in _FLUX_UNITS)
        )
        if write_state_temperature:
            raw_input_names.add(_TEMPERATURE)
        input_specs = {}
        inputs = {}
        for state_name in sorted(raw_input_names):
            if state_name in primed_state:
                spec = _spec_of(primed_state, state_name, backend)
                input_specs[state_name] = spec
                inputs[state_name] = _canonical_np(primed_state, state_name, spec, backend)

        # Save grid metadata needed by MonthlyClimatology.check_grid and _cell_areas.
        grid_state = {
            k: primed_state[k] for k in ("latitude", "longitude", "cell_area")
            if k in primed_state
        }

        # Closure setup mirroring _MultiSurface._closure and coupled_surface._layer_closure.
        params = getattr(entry.model, "_params", None)
        layers = (_TEMPERATURE, _DEEP_TEMPERATURE)
        has_closure = (
            params is not None
            and _NET in entry.model.input_properties
            and all(n in entry.model.input_properties and n in model_produced_specs for n in layers)
        )
        closure_weights = None
        closure_before_plans = {}
        closure_after_plans = {}
        closure_supplied_plans = []
        if has_closure:
            ts_spec = model_produced_specs[_TEMPERATURE]
            if hasattr(entry.model, "_ocean_grid"):
                ocean_grid_state = {}
                for k in ("latitude", "longitude", "area_type"):
                    if k in model_example:
                        props_k = entry.model.input_properties[k]
                        dims_k = list(props_k["dims"])
                        units_k = (
                            props_k["units"]
                            if "units" in getattr(model_example[k], "attrs", {})
                            else None
                        )
                        shape_k = [
                            backend.get_shape(model_example[k])[
                                list(backend.get_dims(model_example[k])).index(d)
                            ]
                            for d in dims_k
                        ]
                        ocean_grid_state[k] = np.array(
                            backend.get_array(
                                model_example[k], k, units_k, dims_k, dict(zip(dims_k, shape_k))
                            ),
                            order="C",
                        )
                entry.model._ocean_grid(ocean_grid_state)
            closure_weights = np.array(
                _cell_areas(entry.model, primed_state, ts_spec.dims, ts_spec.shape),
                dtype=np.float64,
            )
            layer_target = ArraySpec("degK", ts_spec.dims, ts_spec.shape)
            flux_target = ArraySpec("W m^-2", ts_spec.dims, ts_spec.shape)
            for layer_name in layers:
                closure_before_plans[layer_name] = _build_plan(
                    layer_name, compiled_model.inputs[layer_name], layer_target, backend
                )
                closure_after_plans[layer_name] = _build_plan(
                    layer_name, model_produced_specs[layer_name], layer_target, backend
                )
            closure_after_plans[_NET] = _build_plan(
                _NET, compiled_model.inputs[_NET], flux_target, backend
            )
            for opt_name, src in _CLOSURE_SUPPLIED_OPTIONAL:
                if src == "produced" and opt_name in model_produced_specs:
                    plan = _build_plan(opt_name, model_produced_specs[opt_name],
                                       flux_target, backend)
                    closure_supplied_plans.append((opt_name, src, plan))
                elif src == "model_raw" and opt_name in compiled_model.inputs:
                    plan = _build_plan(opt_name, compiled_model.inputs[opt_name],
                                       flux_target, backend)
                    closure_supplied_plans.append((opt_name, src, plan))

        return cls(
            name=entry.name,
            model=entry.model,
            compiled_model=compiled_model,
            compiled_humidity=compiled_humidity,
            area_dims=area_dims,
            area_shape=area_shape,
            start_time=t0,
            timestep_seconds=dt,
            interval_seconds=interval_seconds,
            interval_steps=interval_steps,
            first_boundary_step=first_boundary_step,
            interface_weights=interface_weights,
            primed=primed,
            primed_specs=primed_specs,
            inputs=inputs,
            input_specs=input_specs,
            output_specs=output_specs,
            forcing_names=forcing_names,
            reads_inv=reads_inv,
            hum_input_plans=hum_input_plans,
            hum_to_area_plan=hum_to_area_plan,
            flux_input_plans=flux_input_plans,
            flux_output_plans=flux_output_plans,
            hum_output_plan=hum_output_plan,
            radiation_plans=radiation_plans,
            stress_plans=stress_plans,
            averaged_specs=averaged_specs,
            averaged_input_plans=averaged_input_plans,
            model_input_plans=model_input_plans,
            prescribed=prescribed,
            last_names=last_names,
            last_plans=last_plans,
            initial_last=initial_last,
            has_closure=has_closure,
            closure_weights=closure_weights,
            closure_before_plans=closure_before_plans,
            closure_after_plans=closure_after_plans,
            closure_supplied_plans=closure_supplied_plans,
            grid_state=grid_state,
            write_state_temperature=write_state_temperature,
        )

    def _hum_to_area(self, raw, xp):
        hum_raw = {
            name: plan.apply(raw[name], xp=xp) for name, plan in self._hum_input_plans.items()
        }
        _, hum_out = self.compiled_humidity(hum_raw, xp=xp)
        return self._hum_to_area_apply(hum_out[_HUMIDITY], xp)

    def _hum_to_area_apply(self, arr, xp):
        return self._hum_to_area_plan.apply(arr, xp=xp)

    def initial_carry(self, xp=np):
        """Return initial carry (forcing sums, count, cached outputs, step offset)."""
        return {
            "flux_sum": xp.zeros(self._area_shape, dtype=np.float64),
            "taux_sum": xp.zeros(self._area_shape, dtype=np.float64),
            "tauy_sum": xp.zeros(self._area_shape, dtype=np.float64),
            "returned_flux_sum": xp.zeros(self._area_shape, dtype=np.float64),
            "count": _int_scalar(0, xp),
            "averaged": {
                name: xp.zeros(spec.shape, dtype=np.float64)
                for name, spec in self._averaged_specs.items()
            },
            "last": {
                name: (arr.copy() if xp is np else xp.asarray(arr.copy()))
                for name, arr in self._initial_last.items()
            },
            "interface_residual": _scalar(np.nan, xp),
            "closure": _scalar(np.nan, xp),
            "step_offset": _int_scalar(self.first_boundary_step, xp),
        }

    def boundary(self, step_index):
        """True (or JAX bool scalar) when ``step_index`` lands on a coupling boundary."""
        return (step_index % self.interval_steps) == self.first_boundary_step

    def _humidity_and_fluxes(self, raw, xp=np):
        humidity = self._hum_to_area(raw, xp)
        fluxes = {}
        for name in _FLUX_UNITS:
            if name in self._flux_input_plans:
                value = self._flux_input_plans[name].apply(raw[name], xp=xp)
            else:
                value = xp.zeros(self._area_shape, dtype=np.float64)
            if xp is np:
                _check_finite_np(name, self.name, value)
            fluxes[name] = value
        return humidity, fluxes

    def accumulate(self, raw, carry, xp=np):
        """Compute step 1 humidity, step 2 fluxes, and add step 3 forcing sums."""
        humidity, fluxes = self._humidity_and_fluxes(raw, xp=xp)
        rad_net = xp.zeros(self._area_shape, dtype=np.float64)
        for rad_name, sign, plan in self._radiation_plans:
            rad_net = rad_net + sign * plan.apply(raw[rad_name], xp=xp)
        net_flux = rad_net - fluxes[_SENSIBLE] - fluxes[_LATENT]
        returned_net_flux = rad_net
        for name in _TURBULENT_FLUXES:
            out_val = self._flux_output_plans[name].apply(fluxes[name], xp=xp)
            returned_net_flux = returned_net_flux - self._flux_input_plans[name].apply(
                out_val, xp=xp
            )

        if _STRESSES[0] in self._stress_plans:
            taux = self._stress_plans[_STRESSES[0]].apply(raw[_STRESSES[0]], xp=xp)
        else:
            taux = xp.zeros(self._area_shape, dtype=np.float64)
        if _STRESSES[1] in self._stress_plans:
            tauy = self._stress_plans[_STRESSES[1]].apply(raw[_STRESSES[1]], xp=xp)
        else:
            tauy = xp.zeros(self._area_shape, dtype=np.float64)

        averaged = {}
        for state_name, plan in self._averaged_input_plans.items():
            if state_name == _HUMIDITY:
                src_val = humidity
            elif state_name in _FLUX_UNITS:
                src_val = fluxes[state_name]
            else:
                src_val = raw[state_name]
            averaged[state_name] = carry["averaged"][state_name] + plan.apply(src_val, xp=xp)

        new_carry = {
            "flux_sum": carry["flux_sum"] + net_flux,
            "taux_sum": carry["taux_sum"] + taux,
            "tauy_sum": carry["tauy_sum"] + tauy,
            "returned_flux_sum": carry["returned_flux_sum"] + returned_net_flux,
            "count": carry["count"] + 1,
            "averaged": averaged,
            "last": carry["last"],
            "interface_residual": carry["interface_residual"],
            "closure": carry["closure"],
            "step_offset": carry["step_offset"],
        }
        return humidity, fluxes, new_carry

    def _writes(self, raw, humidity, fluxes, last, residual, closure, xp=np):
        writes = {}
        if self._write_state_temperature and _TEMPERATURE not in last:
            arr = raw[_TEMPERATURE]
            writes[_TEMPERATURE] = arr.copy() if xp is np else xp.asarray(arr)
        for name in self._last_names:
            val = last[name]
            writes[name] = val.copy() if xp is np else xp.asarray(val)
        writes[_HUMIDITY] = self._hum_output_plan.apply(humidity, xp=xp)
        for name, plan in self._flux_output_plans.items():
            writes[name] = plan.apply(fluxes[name], xp=xp)
        writes[_RESIDUAL_FIELD] = residual.copy() if xp is np else residual
        writes[self.closure_field] = closure.copy() if xp is np else closure
        return writes

    def keep(self, raw, carry, xp=np, _humidity=None, _fluxes=None):
        """Non-boundary branch: keep cached outputs and advance ``step_offset``."""
        if _humidity is None or _fluxes is None:
            humidity, fluxes = self._humidity_and_fluxes(raw, xp=xp)
        else:
            humidity, fluxes = _humidity, _fluxes
        new_carry = {
            "flux_sum": carry["flux_sum"],
            "taux_sum": carry["taux_sum"],
            "tauy_sum": carry["tauy_sum"],
            "returned_flux_sum": carry["returned_flux_sum"],
            "count": carry["count"],
            "averaged": carry["averaged"],
            "last": carry["last"],
            "interface_residual": carry["interface_residual"],
            "closure": carry["closure"],
            "step_offset": carry["step_offset"] - 1,
        }
        writes = self._writes(
            raw, humidity, fluxes, new_carry["last"],
            new_carry["interface_residual"], new_carry["closure"], xp=xp,
        )
        return writes, new_carry

    def step(self, raw, carry, step_index=None, xp=np, compiled_model=None,
             _humidity=None, _fluxes=None):
        """Boundary branch: step the surface model on mean forcing and reset sums."""
        if _humidity is None or _fluxes is None:
            humidity, fluxes = self._humidity_and_fluxes(raw, xp=xp)
        else:
            humidity, fluxes = _humidity, _fluxes

        cm = self.compiled_model if compiled_model is None else compiled_model
        count = carry["count"]
        mean_flux = carry["flux_sum"] / count
        mean_taux = carry["taux_sum"] / count
        mean_tauy = carry["tauy_sum"] / count
        mean_returned_flux = carry["returned_flux_sum"] / count
        mean_forcing = {
            _NET: mean_flux,
            _STRESSES[0]: mean_taux,
            _STRESSES[1]: mean_tauy,
        }
        if xp is np:
            for name in self._forcing_names:
                _check_finite_np(name, self.name, mean_forcing[name])

        model_time = None
        middle = None
        if xp is np and step_index is not None:
            end = self.start_time + timedelta(seconds=(int(step_index) + 1) * self.timestep_seconds)
            start = end - timedelta(seconds=self.interval_seconds)
            middle = start + timedelta(seconds=self.interval_seconds / 2.0)
            model_time = start if cm.kind == "stepper" else end

        model_raw = {}
        backend = sympl.get_backend() if (xp is np and any(
            v[0] == "callable" for v in self._prescribed.values()
        )) else None
        for model_name in cm.inputs:
            state_name = self._reads_inv[model_name]
            if model_name in self._forcing_names:
                val = mean_forcing[model_name]
                model_raw[model_name] = val.copy() if xp is np else xp.asarray(val)
            elif model_name in self._prescribed:
                kind, source, units = self._prescribed[model_name]
                if kind == "callable":
                    if xp is not np:
                        raise CompileError(
                            "RawSurface: surface {!r} has callable prescribed field {!r}, which "
                            "cannot be traced with a non-NumPy array module".format(
                                self.name, model_name
                            )
                        )
                    if middle is None:
                        raise ValueError(
                            "RawSurface.step requires step_index for callable prescribed field "
                            "{!r}".format(model_name)
                        )
                    raw_val = np.asarray(source(middle, self._grid_state), dtype=np.float64)
                    src_spec = ArraySpec(units, ("lat", "lon"), raw_val.shape)
                    val = _build_plan(
                        model_name, src_spec, cm.inputs[model_name], backend
                    ).apply(raw_val, xp=np)
                    _check_finite_np(model_name, self.name, val)
                    model_raw[model_name] = val
                else:
                    model_raw[model_name] = source.copy() if xp is np else xp.asarray(source)
            elif state_name in carry["averaged"]:
                val = carry["averaged"][state_name] / count
                model_raw[model_name] = self._model_input_plans[model_name].apply(val, xp=xp)
            elif state_name == _HUMIDITY:
                model_raw[model_name] = self._model_input_plans[model_name].apply(humidity, xp=xp)
            elif state_name in _FLUX_UNITS:
                model_raw[model_name] = self._model_input_plans[model_name].apply(
                    fluxes[state_name], xp=xp
                )
            else:
                model_raw[model_name] = self._model_input_plans[model_name].apply(
                    raw[state_name], xp=xp
                )

        if cm.takes_timestep:
            diagnostics, outputs = cm(
                model_raw, timestep=self.interval_seconds, time=model_time, xp=xp
            )
        else:
            _, diagnostics = cm(model_raw, time=model_time, xp=xp)
            outputs = {}
        produced = dict(diagnostics)
        produced.update(outputs)

        if self._has_closure:
            params = cm.component._params
            rho_c = params.sea_water_density * params.sea_water_heat_capacity
            before_ts = self._closure_before_plans[_TEMPERATURE].apply(
                model_raw[_TEMPERATURE], xp=xp
            )
            before_td = self._closure_before_plans[_DEEP_TEMPERATURE].apply(
                model_raw[_DEEP_TEMPERATURE], xp=xp
            )
            after_ts = self._closure_after_plans[_TEMPERATURE].apply(
                produced[_TEMPERATURE], xp=xp
            )
            after_td = self._closure_after_plans[_DEEP_TEMPERATURE].apply(
                produced[_DEEP_TEMPERATURE], xp=xp
            )
            storage = rho_c * (
                params.mixed_layer_depth * (after_ts - before_ts)
                + params.deep_layer_depth * (after_td - before_td)
            ) / self.interval_seconds
            supplied = self._closure_after_plans[_NET].apply(model_raw[_NET], xp=xp)
            for opt_name, src, plan in self._closure_supplied_plans:
                arr = produced[opt_name] if src == "produced" else model_raw[opt_name]
                supplied = supplied + plan.apply(arr, xp=xp)
            w = self._closure_weights if xp is np else xp.asarray(self._closure_weights)
            closure = xp.sum(w * (storage - supplied)) / xp.sum(w)
            closure = _scalar(closure, xp)
        else:
            closure = _scalar(np.nan, xp)

        iw = self._interface_weights if xp is np else xp.asarray(self._interface_weights)
        interface_residual = xp.sum(iw * (mean_flux - mean_returned_flux)) / xp.sum(iw)
        interface_residual = _scalar(interface_residual, xp)

        last = {}
        for state_name in self._last_names:
            model_name, plan = self._last_plans[state_name]
            last[state_name] = plan.apply(produced[model_name], xp=xp)

        new_carry = {
            "flux_sum": xp.zeros(self._area_shape, dtype=np.float64),
            "taux_sum": xp.zeros(self._area_shape, dtype=np.float64),
            "tauy_sum": xp.zeros(self._area_shape, dtype=np.float64),
            "returned_flux_sum": xp.zeros(self._area_shape, dtype=np.float64),
            "count": _int_scalar(0, xp),
            "averaged": {
                name: xp.zeros(spec.shape, dtype=np.float64)
                for name, spec in self._averaged_specs.items()
            },
            "last": last,
            "interface_residual": interface_residual,
            "closure": closure,
            "step_offset": _int_scalar(self.interval_steps - 1, xp),
        }
        writes = self._writes(
            raw, humidity, fluxes, last, interface_residual, closure, xp=xp
        )
        return writes, new_carry

    def update(self, raw, carry, step_index, xp=np, compiled_model=None):
        """Advance the surface coupler by one atmospheric step (``xp=np`` only).

        For JAX tracing, call ``accumulate``, then branch on
        ``boundary(step_index)`` with ``jax.lax.cond`` calling ``step`` or
        ``keep``.
        """
        if xp is not np:
            raise TypeError(
                "RawSurface.update uses Python branching and supports xp=np only; "
                "for JAX, call accumulate() and wrap step()/keep() in jax.lax.cond "
                "on boundary(step_index)"
            )
        humidity, fluxes, acc_carry = self.accumulate(raw, carry, xp=np)
        if self.boundary(step_index):
            return self.step(
                raw, acc_carry, step_index=step_index, xp=np,
                compiled_model=compiled_model, _humidity=humidity, _fluxes=fluxes,
            )
        return self.keep(raw, acc_carry, xp=np, _humidity=humidity, _fluxes=fluxes)
