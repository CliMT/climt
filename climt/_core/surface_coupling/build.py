"""Validate a ``CoupledSurface([...])``, prime it on a copy of the state and
compile it into a ``SurfaceCoupler`` (``core.py``)."""

import copy
from datetime import timedelta

import numpy as np
import sympl
from sympl import get_constant

from ..compile import ArraySpec, CompileError, check_jax_time, compile_component
from ..surface_fluxes import condensate_latent_heat_and_density
from ..schedule import _format_duration
from .core import (_AREA_TYPE, _BULK_AIR, _CLOSURE_FIELD_PREFIX, _CLOSURE_SUPPLIED_OPTIONAL,
                   _DEEP_TEMPERATURE, _DRAG, _FLUX_UNITS, _HUMIDITY, _NET, _RADIATION,
                   _RESIDUAL_FIELD, _STRESSES, _TEMPERATURE, _TURBULENT_FLUXES,
                   _WRAPPER_FIELDS, _Bulk, _Surface, _check_finite_np, _plan)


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
            "SurfaceCoupler: {}: interval {} and timestep {} must both be positive".format(
                label, _format_duration(interval_seconds), _format_duration(timestep_seconds)
            )
        )
    ratio = interval_seconds / timestep_seconds
    steps = round(ratio)
    if steps < 1 or abs(ratio - steps) > 1e-9 * max(1.0, abs(ratio)):
        raise CompileError(
            "SurfaceCoupler: {}: interval {} is not a whole number of steps of timestep {}".format(
                label, _format_duration(interval_seconds), _format_duration(timestep_seconds)
            )
        )
    return int(steps)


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
        return _plan(name, from_spec, target_spec, backend).apply(arr, xp=np)
    arr = np.asarray(source, dtype=np.float64)
    if arr.shape == ():
        return np.full(target_spec.shape, float(arr), dtype=np.float64)
    if arr.shape == target_spec.shape:
        return np.array(arr, dtype=np.float64, order="C")
    raise CompileError(
        "SurfaceCoupler: prescribed field {!r} has shape {}; expected () or {}".format(
            name, arr.shape, target_spec.shape
        )
    )


def _check_drag_has_jax_kernel(components):
    from ..._components.surface_layer_diagnostics.drag import ConstantDrag

    for component in components:
        if not (type(component) is ConstantDrag
                or getattr(component, "has_jax_kernel", False)):
            raise CompileError(
                "SurfaceCoupler: CoupledSurface's drag component {} has no JAX path".format(
                    type(component).__name__))


def _build_bulk(surface, name, owned, primed_state, lookup_spec, area_dims, area_shape,
                backend, xp):
    """The plans of the bulk fluxes: the lowest level, the drag list of
    ``CoupledSurface(diagnostics=)`` and the constants, read here. Returns the
    ``_Bulk`` and the state fields it reads. ``owned`` is the union of the bulk
    surfaces' masks."""
    from ..._components.coupled_surface import _mask_for

    reads = set()

    def spec_or_raise(field_name):
        spec = lookup_spec(field_name)
        if spec is None:
            raise CompileError(
                "SurfaceCoupler: surface {!r} takes the bulk fluxes, which need {}; the "
                "state has none".format(name, field_name))
        reads.add(field_name)
        return spec

    air_plans = {}
    for field_name, units in _BULK_AIR:
        spec = spec_or_raise(field_name)
        vertical = [d for d in spec.dims if d not in area_dims]
        if len(vertical) != 1:
            raise CompileError("SurfaceCoupler: {} must have one vertical dim, has dims "
                               "{}".format(field_name, spec.dims))
        air_plans[field_name] = _plan(
            field_name, spec, ArraySpec(units, area_dims, area_shape), backend,
            slice_dim=vertical[0], slice_index=0)
    air_plans[_TEMPERATURE] = _plan(
        _TEMPERATURE, spec_or_raise(_TEMPERATURE), ArraySpec("degK", area_dims, area_shape),
        backend)

    if xp is not np:
        _check_drag_has_jax_kernel(surface._drag_diagnostics)
    made = {}       # {field: spec} of what the drag list has written so far
    chain = []
    for component in surface._drag_diagnostics:
        example = {"time": primed_state["time"]}
        for field_name in component.input_properties:
            if field_name in made:
                spec = made[field_name]
            elif field_name in primed_state:
                example[field_name] = primed_state[field_name]
                continue
            else:
                spec = lookup_spec(field_name)
                if spec is None:
                    continue        # compile_component names it
            example[field_name] = backend.create_quantity(
                np.zeros(spec.shape), name=field_name, units=spec.units,
                dims=list(spec.dims))
        compiled = compile_component(component, example)
        plans = {}
        owned_on = {}
        static = {}
        for field_name, target in compiled.inputs.items():
            if field_name == _AREA_TYPE:    # strings: fixed at build, the whole grid
                spec = lookup_spec(field_name)
                area = _canonical_np(primed_state, field_name, spec, backend)
                static[field_name] = _plan(field_name, spec, target, backend).apply(
                    area, xp=np)
                continue
            if field_name in made:
                spec = made[field_name]
            else:
                spec = spec_or_raise(field_name)
            plans[field_name] = _plan(field_name, spec, target, backend)
            owned_on[field_name] = _mask_for(owned, area_dims, target.dims)
        chain.append((compiled, plans, owned_on, static))
        made.update(compiled.diagnostics)

    drag_spec = made.get(_DRAG)
    if drag_spec is None:
        if lookup_spec(_DRAG) is None:
            raise CompileError(
                "SurfaceCoupler: surface {!r} takes the bulk fluxes, which need {}; the state "
                "has none and diagnostics=[] makes none".format(name, _DRAG))
        drag_spec = spec_or_raise(_DRAG)
    latent_heat, liquid_density = condensate_latent_heat_and_density()
    bulk = _Bulk(
        owned=owned,
        air_plans=air_plans,
        chain=tuple(chain),
        drag_plan=_plan(_DRAG, drag_spec, ArraySpec("dimensionless", area_dims, area_shape),
                        backend),
        gas_constant=get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1"),
        heat_capacity=get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1"),
        latent_heat=latent_heat,
        liquid_density=liquid_density,
    )
    return bulk, reads


def _check_options(surface):
    """Refuse, by name, what the compiled coupler does not do."""
    from ..._components.surfaces import _MultiSurface

    if not isinstance(surface, _MultiSurface):
        raise CompileError(
            "SurfaceCoupler requires the list form CoupledSurface([Surface(...)]), got {}"
            .format(type(surface).__name__))
    if surface._air_response:
        raise CompileError("SurfaceCoupler: CoupledSurface(air_response=True) is not supported")
    if surface._mixed_humidity:
        raise CompileError(
            "SurfaceCoupler: CoupledSurface(surface_humidity='evaporation_efficiency') is not "
            "supported")
    for entry in surface._entries:
        if entry.surface.over is not None:
            raise CompileError(
                "SurfaceCoupler: surface {!r} uses over={!r}, which is not supported".format(
                    entry.name, entry.surface.over))
    for entry in surface._entries:
        if entry.surface.fluxes not in ("state", "bulk", "model"):
            raise CompileError(
                "SurfaceCoupler: surface {!r} uses fluxes={!r}, which is not supported".format(
                    entry.name, entry.surface.fluxes))


def build_coupler(cls, surface, state, timestep_seconds, xp=np, extra_specs=None):
    """``SurfaceCoupler.build``."""
    # Imported lazily to avoid circular imports with coupled_surface/surfaces,
    # which import build_column_model from climt._core.column_model.
    from ..._components.codron_ocean.coupling import SurfaceForcingAccumulator
    from ..._components.coupled_surface import _boundary_at_or_after, _cell_areas, _mask_for
    from ..._components.surface_specific_humidity import SurfaceSpecificHumidity
    from ..._components.surfaces import (CORRECTIONS, FORCING_UNITS, NOT_OWNED,
                                         _FIELD_DEFAULTS)

    _check_options(surface)
    dt = float(timestep_seconds)

    # Each surface's window, before any model is run.
    primed_state = copy.deepcopy(state)
    try:
        filled = surface.prime(primed_state)
    except ValueError as err:
        raise CompileError("SurfaceCoupler: {}".format(err)) from err
    primed_state.update(filled)

    t0 = primed_state["time"]
    first_call_time = t0 + timedelta(seconds=dt)
    windows = {}       # {name: (interval_seconds, interval_steps, first_boundary_step)}
    for entry in surface._entries:
        if not entry.mask.any():
            continue
        if entry.interval is None:
            windows[entry.name] = (dt, None, 0)
            continue
        interval_seconds = float(entry.interval.total_seconds())
        if entry.surface.fluxes == "model" and interval_seconds > dt:
            raise CompileError(
                "SurfaceCoupler: surface {!r}: fluxes='model' with an interval ({}) longer "
                "than one call ({}) is not supported; give it interval=None".format(
                    entry.name, entry.interval, timedelta(seconds=dt)))
        interval_steps = _whole_steps(interval_seconds, dt, "surface {!r}".format(entry.name))
        first_window_end = _boundary_at_or_after(first_call_time, entry.interval)
        offset_ratio = (first_window_end - first_call_time).total_seconds() / dt
        first_boundary_step = round(offset_ratio)
        if (first_boundary_step < 0
                or abs(offset_ratio - first_boundary_step) > 1e-9 * max(1.0, abs(offset_ratio))):
            raise CompileError(
                "SurfaceCoupler: surface {!r} starting at {} with interval {} and timestep {} "
                "does not land on a coupling boundary".format(
                    entry.name, t0, _format_duration(interval_seconds), _format_duration(dt)))
        windows[entry.name] = (interval_seconds, interval_steps, int(first_boundary_step))

    backend = sympl.get_backend()
    extra_specs = dict(extra_specs or {})
    area_dims = tuple(surface._area_dims)
    area_shape = tuple(surface._area_shape)
    interface_weights = np.array(surface._weights, dtype=np.float64)

    def lookup_spec(field_name):
        # Prefer extra_specs (e.g. build_column_model's canonical specs for
        # atmosphere diagnostics absent from initial state) over primed_state.
        if field_name in extra_specs:
            return extra_specs[field_name]
        if field_name in primed_state:
            return _spec_of(primed_state, field_name, backend)
        return None

    def zeros_quantity(name, units, dims, shape):
        return backend.create_quantity(np.zeros(shape, dtype=np.float64), name=name,
                                       units=units, dims=list(dims))

    # Build canonical specs for primed fields returned by surface.prime().
    primed_specs = {name: _spec_of(filled, name, backend) for name in filled}
    primed = {name: _canonical_np(filled, name, primed_specs[name], backend)
              for name in filled}

    # Compile SurfaceSpecificHumidity against the example state.
    hum_example = {}
    hum_component = SurfaceSpecificHumidity()
    hum_requested_specs = {}
    for inp_name in hum_component.input_properties:
        spec = lookup_spec(inp_name)
        if spec is None:
            raise CompileError(
                "SurfaceCoupler: the state has no {} for SurfaceSpecificHumidity".format(
                    inp_name))
        hum_requested_specs[inp_name] = spec
        hum_example[inp_name] = (
            primed_state[inp_name] if inp_name in primed_state
            else zeros_quantity(inp_name, spec.units, spec.dims, spec.shape))
    compiled_humidity = compile_component(hum_component, hum_example)
    hum_input_plans = {
        inp_name: _plan(inp_name, hum_requested_specs[inp_name],
                        compiled_humidity.inputs[inp_name], backend)
        for inp_name in hum_component.input_properties
    }
    hum_area_spec = ArraySpec("kg/kg", area_dims, area_shape)
    hum_to_area_plan = _plan(_HUMIDITY, compiled_humidity.diagnostics[_HUMIDITY],
                             hum_area_spec, backend)

    bulk_names = [e.name for e in surface._entries
                  if e.name in windows and e.surface.fluxes == "bulk"]
    bulk, bulk_reads = None, set()
    if bulk_names:
        owned = np.any([np.array(e.mask, dtype=bool) for e in surface._entries
                        if e.name in bulk_names], axis=0)
        bulk, bulk_reads = _build_bulk(
            surface, bulk_names[0], owned, primed_state, lookup_spec, area_dims, area_shape,
            backend, xp)

    # Flux specs: SENSIBLE and LATENT are required at step time for fluxes="state".
    area_flux_specs = {name: ArraySpec(units, area_dims, area_shape)
                       for name, units in _FLUX_UNITS.items()}
    flux_input_plans = {}
    for name in _FLUX_UNITS:
        spec = lookup_spec(name)
        if spec is None:
            if name in _TURBULENT_FLUXES:
                raise CompileError(
                    "SurfaceCoupler: surface {!r} takes its fluxes from the state, which has "
                    "no {}".format(next(iter(windows)), name))
            continue
        flux_input_plans[name] = _plan(name, spec, area_flux_specs[name], backend)

    # Forcing (radiation + stresses) plans onto area_dims/area_shape.
    radiation_plans = []
    for rad_name, sign in _RADIATION:
        spec = lookup_spec(rad_name)
        if spec is None:
            continue
        target = ArraySpec("W m^-2", area_dims, area_shape)
        radiation_plans.append((rad_name, sign, _plan(
            rad_name, spec, target, backend, slice_dim="interface_levels", slice_index=0)))
    stress_plans = {}
    for stress_name in _STRESSES:
        spec = lookup_spec(stress_name)
        if spec is None:
            continue
        stress_plans[stress_name] = _plan(
            stress_name, spec, ArraySpec("N m^-2", area_dims, area_shape), backend)

    write_state_temperature = _TEMPERATURE in extra_specs or _TEMPERATURE in primed_state
    output_specs = {}
    if write_state_temperature:
        output_specs[_TEMPERATURE] = lookup_spec(_TEMPERATURE)
    defaults = dict(_FIELD_DEFAULTS)
    writers = {}       # fields without horizontal dims: {name: surface name}
    raw_input_names = (set(hum_input_plans) | set(flux_input_plans) | set(stress_plans)
                       | {rad_name for rad_name, _, _ in radiation_plans} | bulk_reads)
    if write_state_temperature:
        raw_input_names.add(_TEMPERATURE)

    surfaces = []
    for entry in surface._entries:
        closure_field = "{}{}".format(_CLOSURE_FIELD_PREFIX, entry.name)
        output_specs[closure_field] = ArraySpec("W m^-2", (), ())
        if entry.name not in windows:
            surfaces.append(_Surface(
                name=entry.name, active=False, closure_field=closure_field,
                interval_steps=None))
            continue
        interval_seconds, interval_steps, first_boundary_step = windows[entry.name]
        model = entry.model
        mask = np.array(entry.mask, dtype=bool)

        def mask_on(dims, mask=mask):
            return _mask_for(mask, area_dims, dims)

        forcing_names = tuple(entry.forcing_names)
        missing_forcing = [name for name in SurfaceForcingAccumulator().required_fields()
                           if lookup_spec(name) is None]
        if forcing_names and missing_forcing:
            raise CompileError(
                "SurfaceCoupler: surface {!r} needs {} to force {}".format(
                    entry.name, ", ".join(missing_forcing), type(model).__name__))

        # Prescribed fields: callables of time are refused for a traced xp.
        prescribed = {}
        prescribed_quantities = {}
        for model_name, source in entry.surface.prescribed.items():
            if callable(source):
                if xp is not np:
                    raise CompileError(
                        "SurfaceCoupler: surface {!r} has callable prescribed field {!r}, which "
                        "cannot be traced with a non-NumPy array module".format(
                            entry.name, model_name))
                check = getattr(source, "check_grid", None)
                if check is not None:
                    check(primed_state)
                units = getattr(source, "units", model.input_properties[model_name]["units"])
                prescribed[model_name] = ("callable", source, units)
                prescribed_quantities[model_name] = zeros_quantity(
                    model_name, units, area_dims, area_shape)
            else:
                units = model.input_properties[model_name]["units"]
                target = ArraySpec(units, area_dims, area_shape)
                arr = _convert_prescribed_constant(model_name, source, target, backend)
                prescribed[model_name] = ("array", arr, units)
                prescribed_quantities[model_name] = backend.create_quantity(
                    arr.copy(), name=model_name, units=units, dims=list(area_dims))

        # Averaged inputs (none for a surface stepped every call).
        averaged_specs = {}
        for state_name, units in entry.averaged.items():
            spec = lookup_spec(state_name)
            if spec is None:
                continue
            averaged_specs[state_name] = ArraySpec(units, spec.dims, spec.shape)

        # The area type this model sees: "none" off its cells, fixed for the run.
        area_spec = lookup_spec(_AREA_TYPE)
        area = _canonical_np(primed_state, _AREA_TYPE, area_spec, backend)
        fill = NOT_OWNED.encode() if area.dtype.kind == "S" else NOT_OWNED
        area = np.where(mask_on(area_spec.dims), area, fill)

        # Build example state and compile the surface model itself.
        reads_inv = {model_name: state_name for state_name, model_name in entry.reads.items()}
        model_example = {"time": t0}
        for model_name in model.input_properties:
            state_name = reads_inv[model_name]
            if model_name in forcing_names:
                model_example[model_name] = zeros_quantity(
                    model_name, FORCING_UNITS[model_name], area_dims, area_shape)
            elif model_name in prescribed_quantities:
                model_example[model_name] = prescribed_quantities[model_name]
            elif state_name == _AREA_TYPE:
                model_example[model_name] = backend.create_quantity(
                    area.copy(), name=model_name, units="dimensionless",
                    dims=list(area_spec.dims))
            elif state_name == _HUMIDITY:
                model_example[model_name] = zeros_quantity(
                    model_name, "kg/kg", area_dims, area_shape)
            elif state_name in _FLUX_UNITS:
                model_example[model_name] = zeros_quantity(
                    model_name, _FLUX_UNITS[state_name], area_dims, area_shape)
            elif state_name in primed_state:
                model_example[model_name] = primed_state[state_name]
            elif state_name in extra_specs:
                spec = extra_specs[state_name]
                model_example[model_name] = zeros_quantity(
                    model_name, spec.units, spec.dims, spec.shape)
            else:
                raise CompileError(
                    "SurfaceCoupler: surface {!r} reads {} from the state's {}, which the state "
                    "does not hold".format(entry.name, model_name, state_name))

        compiled_model = compile_component(model, model_example)
        if xp is not np:
            check_jax_time(model, t0)

        def source_spec(state_name):
            if state_name == _HUMIDITY:
                return hum_area_spec
            if state_name in _FLUX_UNITS:
                return area_flux_specs[state_name]
            return lookup_spec(state_name)

        # Plans from raw / accumulator / averaged inputs to compiled_model canonical specs.
        averaged_input_plans = {
            state_name: _plan(state_name, source_spec(state_name), spec, backend)
            for state_name, spec in averaged_specs.items()
        }
        model_input_plans = {}
        forcing_plans = {}
        input_masks = {}
        area_input = None
        for model_name, target_spec in compiled_model.inputs.items():
            state_name = reads_inv[model_name]
            # None for what the model needs as concrete NumPy (grid coordinates).
            input_masks[model_name] = (
                None if state_name in getattr(model, "host_inputs", ())
                else mask_on(target_spec.dims))
            if model_name in forcing_names:
                forcing_plans[model_name] = _plan(
                    model_name, ArraySpec(FORCING_UNITS[model_name], area_dims, area_shape),
                    target_spec, backend)
            elif model_name in prescribed:
                kind, source, units = prescribed[model_name]
                if kind == "array":
                    plan = _plan(model_name, ArraySpec(units, area_dims, area_shape),
                                 target_spec, backend)
                    value = plan.apply(source, xp=np)
                    _check_finite_np(model_name, entry.name, input_masks[model_name], value)
                    prescribed[model_name] = (
                        "array", np.where(input_masks[model_name], value, 0.0),
                        target_spec.units)
            elif state_name == _AREA_TYPE:
                area_input = _plan(state_name, area_spec, target_spec, backend).apply(
                    area, xp=np)
                raw_input_names.add(state_name)
            else:
                if state_name in averaged_specs:
                    spec = averaged_specs[state_name]
                else:
                    spec = source_spec(state_name)
                    if state_name != _HUMIDITY and state_name not in _FLUX_UNITS:
                        raw_input_names.add(state_name)
                model_input_plans[model_name] = _plan(state_name, spec, target_spec, backend)
        raw_input_names.update(
            name for name in averaged_specs
            if name != _HUMIDITY and name not in _FLUX_UNITS)

        # Output specs and plans for model fields (excluding wrapper-owned fields).
        model_produced_specs = dict(compiled_model.diagnostics)
        if compiled_model.kind == "stepper":
            model_produced_specs.update(compiled_model.outputs)
        model_flux_plans = {}
        if entry.surface.fluxes == "model":
            for model_name, src_spec in model_produced_specs.items():
                state_name = entry.state_names.get(model_name, model_name)
                if state_name in _FLUX_UNITS:
                    model_flux_plans[state_name] = (model_name, _plan(
                        state_name, src_spec, area_flux_specs[state_name], backend))
        last_plans = {}
        initial_last = {}
        output_masks = {}
        for model_name, src_spec in model_produced_specs.items():
            state_name = entry.state_names.get(model_name, model_name)
            if state_name in _WRAPPER_FIELDS:
                continue
            target_spec = lookup_spec(state_name) or output_specs.get(state_name, src_spec)
            output_specs[state_name] = target_spec
            last_plans[state_name] = (model_name, _plan(state_name, src_spec, target_spec, backend))
            output_masks[state_name] = mask_on(target_spec.dims)
            if output_masks[state_name] is None:
                if state_name in writers:
                    raise CompileError(
                        "SurfaceCoupler: surfaces {!r} and {!r} both write {}, which has no "
                        "horizontal dims to share; rename one with state_names".format(
                            writers[state_name], entry.name, state_name))
                writers[state_name] = entry.name
            if state_name in primed_state:
                initial_last[state_name] = _canonical_np(
                    primed_state, state_name, target_spec, backend)
            else:
                initial_last[state_name] = np.full(
                    target_spec.shape, defaults.get(state_name, 0.0), dtype=np.float64)

        # Closure setup mirroring _MultiSurface._closure and coupled_surface._layer_closure.
        params = getattr(model, "_params", None)
        layers = (_TEMPERATURE, _DEEP_TEMPERATURE)
        has_closure = (
            params is not None
            and _NET in model.input_properties
            and all(n in model.input_properties and n in model_produced_specs for n in layers)
        )
        closure_weights = None
        closure_mask = None
        closure_before_plans = {}
        closure_after_plans = {}
        closure_supplied_plans = []
        if has_closure:
            ts_spec = model_produced_specs[_TEMPERATURE]
            host_inputs = tuple(getattr(model, "host_inputs", ()))
            if host_inputs:
                grid_inputs = {}
                for k in host_inputs:
                    if k in model_example:
                        props_k = model.input_properties[k]
                        dims_k = list(props_k["dims"])
                        units_k = (
                            props_k["units"]
                            if "units" in getattr(model_example[k], "attrs", {})
                            else None
                        )
                        shape_k = [
                            backend.get_shape(model_example[k])[
                                list(backend.get_dims(model_example[k])).index(d)]
                            for d in dims_k
                        ]
                        grid_inputs[k] = np.array(
                            backend.get_array(model_example[k], k, units_k, dims_k,
                                              dict(zip(dims_k, shape_k))),
                            order="C")
                model.prepare_grid(grid_inputs)
            closure_mask = mask_on(ts_spec.dims)
            closure_mask = (np.ones(ts_spec.shape, bool) if closure_mask is None
                            else np.broadcast_to(closure_mask, ts_spec.shape))
            closure_weights = np.where(
                closure_mask,
                np.array(_cell_areas(model, primed_state, ts_spec.dims, ts_spec.shape),
                         dtype=np.float64),
                0.0)
            layer_target = ArraySpec("degK", ts_spec.dims, ts_spec.shape)
            flux_target = ArraySpec("W m^-2", ts_spec.dims, ts_spec.shape)
            for layer_name in layers:
                closure_before_plans[layer_name] = _plan(
                    layer_name, compiled_model.inputs[layer_name], layer_target, backend)
                closure_after_plans[layer_name] = _plan(
                    layer_name, model_produced_specs[layer_name], layer_target, backend)
            closure_after_plans[_NET] = _plan(
                _NET, compiled_model.inputs[_NET], flux_target, backend)
            for opt_name, src in _CLOSURE_SUPPLIED_OPTIONAL:
                if src == "produced" and opt_name in model_produced_specs:
                    closure_supplied_plans.append((opt_name, src, _plan(
                        opt_name, model_produced_specs[opt_name], flux_target, backend)))
                elif src == "model_raw" and opt_name in compiled_model.inputs:
                    closure_supplied_plans.append((opt_name, src, _plan(
                        opt_name, compiled_model.inputs[opt_name], flux_target, backend)))

        surfaces.append(_Surface(
            name=entry.name,
            active=True,
            fluxes=entry.surface.fluxes,
            model_flux_plans=model_flux_plans,
            closure_field=closure_field,
            model=model,
            compiled_model=compiled_model,
            mask=mask,
            weights=np.where(mask, interface_weights, 0.0),
            interval_seconds=interval_seconds,
            interval_steps=interval_steps,
            first_boundary_step=first_boundary_step,
            forcing_names=forcing_names,
            forcing_plans=forcing_plans,
            reads_inv=reads_inv,
            averaged_specs=averaged_specs,
            averaged_input_plans=averaged_input_plans,
            model_input_plans=model_input_plans,
            area_input=area_input,
            prescribed=prescribed,
            input_masks=input_masks,
            last_plans=last_plans,
            initial_last=initial_last,
            output_masks=output_masks,
            has_closure=has_closure,
            closure_weights=closure_weights,
            closure_mask=closure_mask,
            closure_before_plans=closure_before_plans,
            closure_after_plans=closure_after_plans,
            closure_supplied_plans=closure_supplied_plans,
        ))

    # Wrapper-owned output fields: humidity and fluxes.
    hum_target_spec = lookup_spec(_HUMIDITY) or hum_area_spec
    output_specs[_HUMIDITY] = hum_target_spec
    hum_output_plan = _plan(_HUMIDITY, hum_area_spec, hum_target_spec, backend)
    flux_output_plans = {}
    for name in _FLUX_UNITS:
        target_spec = lookup_spec(name) or area_flux_specs[name]
        output_specs[name] = target_spec
        flux_output_plans[name] = _plan(name, area_flux_specs[name], target_spec, backend)
        for s in surfaces:
            if s.active:
                s.output_masks[name] = _mask_for(s.mask, area_dims, target_spec.dims)
    output_specs[_RESIDUAL_FIELD] = ArraySpec("W m^-2", (), ())

    input_specs = {}
    inputs = {}
    for state_name in sorted(raw_input_names):
        if state_name in primed_state:
            spec = lookup_spec(state_name)
            input_specs[state_name] = spec
            inputs[state_name] = _canonical_np(primed_state, state_name, spec, backend)

    # Grid metadata needed by MonthlyClimatology.check_grid and _cell_areas.
    grid_state = {k: primed_state[k] for k in ("latitude", "longitude", "cell_area")
                  if k in primed_state}

    return cls(
        surfaces=tuple(surfaces),
        compiled_humidity=compiled_humidity,
        start_time=t0,
        timestep_seconds=dt,
        primed=primed,
        primed_specs=primed_specs,
        inputs=inputs,
        input_specs=input_specs,
        output_specs=output_specs,
        _area_shape=area_shape,
        _total_weight=np.sum(interface_weights),
        _hum_input_plans=hum_input_plans,
        _hum_to_area_plan=hum_to_area_plan,
        _hum_output_plan=hum_output_plan,
        _flux_input_plans=flux_input_plans,
        _flux_output_plans=flux_output_plans,
        _bulk=bulk,
        _radiation_plans=radiation_plans,
        _stress_plans=stress_plans,
        _grid_state=grid_state,
        _write_state_temperature=write_state_temperature,
        _defaults=defaults,
        _zero_based=frozenset(CORRECTIONS),
    )
