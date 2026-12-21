"""JAX GCM builder pairing ``climt`` physics/surface steps with GFS dynamics.

This module is imported lazily by ``climt.build_gcm`` only when
``backend="jax"`` is requested and ``steppers`` is empty, keeping
``import climt`` free of JAX.
"""

from collections.abc import Mapping

import jax
import jax.numpy as jnp
import numpy as np
import sympl
from gfs_dynamical_core.jax.pure_step import gfs_setup, gfs_step

from .column_model import (
    _attach_surface_raw,
    _check_duplicate_diagnostics,
    _collect_static_fields,
)
from .column_model_jax import (
    _build_entry_static_inputs,
    _build_surface_static_inputs,
    _declared_dtypes,
    _is_plan,
    _refuse_output_every,
    _update_state,
    _validate_run_counts,
    build_run_result,
    checkpoint_jax_model,
    collect_tendency_keys,
    extract_jax_params,
    initial_entry_cache,
    restore_jax_model,
    run_physics_step,
    run_surface_step,
    run_until_jax_model,
    split_static_and_traced,
    to_sympl_state,
    validate_outputs,
    validate_params,
)
from .compile import ArraySpec, CompileError, build_array_plan, tendency_units
from .jax_support import require_x64
from .schedule import _assign_label, translate
from .surface_coupling import RawSurface

__all__ = ("JaxGCM", "build_jax_gcm")

_A_COORD_NAME = "atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels"
_B_COORD_NAME = "atmosphere_hybrid_sigma_pressure_b_coordinate_on_interface_levels"

_PREPEND_TRACERS = (("specific_humidity", "kg/kg"),)
_TRACER_DIMS = ("tracer", "mid_levels", "lat", "lon")

_DYCORE_KEYS = frozenset({
    "adiabatic",
    "zero_negative_moisture",
    "topography_filter_factor",
    "number_of_damped_levels",
    "damping_timescale",
})

_GFS_OUT_FIELDS = (
    "air_temperature",
    "eastward_wind",
    "northward_wind",
    "surface_air_pressure",
    "air_pressure",
    "air_pressure_on_interface_levels",
)

_GFS_REQUIRED_INPUTS = (
    "eastward_wind",
    "northward_wind",
    "air_temperature",
    "surface_air_pressure",
    "surface_geopotential",
    _A_COORD_NAME,
    _B_COORD_NAME,
    "air_pressure",
    "air_pressure_on_interface_levels",
)

_GFS_BASE_TEND_NAMES = (
    "eastward_wind",
    "northward_wind",
    "air_temperature",
    "surface_air_pressure",
)


def _get_tracer_specs():
    props = sympl.get_tracer_input_properties(_PREPEND_TRACERS, _TRACER_DIMS)
    registered = sympl.get_tracer_names()
    ordered = []
    for name, _ in _PREPEND_TRACERS:
        if name not in registered:
            ordered.append(name)
    for name in registered:
        ordered.append(name)
    return tuple(ordered), props


def _validate_dycore_options(dycore):
    if dycore is None:
        return {}
    if not isinstance(dycore, Mapping):
        raise CompileError(
            "dycore must be a dict of GFSDynamicsJAX keyword arguments, got {}".format(
                type(dycore).__name__
            )
        )
    extra = sorted(set(dycore) - _DYCORE_KEYS)
    if extra:
        raise CompileError(
            "unsupported dycore option(s): {}; supported options: {}".format(
                ", ".join(repr(key) for key in extra),
                ", ".join(sorted(_DYCORE_KEYS)),
            )
        )
    return dict(dycore)


def _extract_state_field(state, name, backend):
    value = state[name]
    dims = tuple(backend.get_dims(value))
    shape = tuple(backend.get_shape(value))
    units = getattr(value, "attrs", {}).get("units", "")
    array = np.array(
        backend.get_array(value, name, units, list(dims), dict(zip(dims, shape))),
        order="C",
    )
    return array, ArraySpec(units=units, dims=dims, shape=shape)


def _validate_gl_grid(state, tracer_names, backend):
    required = _GFS_REQUIRED_INPUTS + tracer_names
    missing = [name for name in required if name not in state]
    if missing:
        raise CompileError(
            "build_gcm state is missing required GFS field(s): {}".format(
                ", ".join(missing)
            )
        )
    t_dims = tuple(backend.get_dims(state["air_temperature"]))
    t_shape = tuple(backend.get_shape(state["air_temperature"]))
    for dim in ("mid_levels", "lat", "lon"):
        if dim not in t_dims:
            raise CompileError(
                "air_temperature must have dims containing 'mid_levels', 'lat', and 'lon'; "
                "got {}".format(t_dims)
            )
    n_lev = int(t_shape[t_dims.index("mid_levels")])
    n_lat = int(t_shape[t_dims.index("lat")])
    n_lon = int(t_shape[t_dims.index("lon")])
    if n_lev < 1 or n_lat < 1:
        raise CompileError(
            "build_gcm requires positive grid dimensions, got n_lev={}, n_lat={}, n_lon={}".format(
                n_lev, n_lat, n_lon
            )
        )
    if n_lon != 2 * n_lat - 1:
        raise CompileError(
            "build_gcm requires a Gauss-Legendre grid with n_lon == 2 * n_lat - 1 "
            "(for example, nx=79, ny=40 for T24), got n_lat={}, n_lon={}".format(
                n_lat, n_lon
            )
        )
    return n_lev, n_lat, n_lon


def _gfs_field_specs(n_lev, n_lat, n_lon, tracer_names, tracer_props):
    grid_3d = (n_lev, n_lat, n_lon)
    int_3d = (n_lev + 1, n_lat, n_lon)
    grid_2d = (n_lat, n_lon)
    int_1d = (n_lev + 1,)
    specs = {
        "eastward_wind": ArraySpec("m s^-1", ("mid_levels", "lat", "lon"), grid_3d),
        "northward_wind": ArraySpec("m s^-1", ("mid_levels", "lat", "lon"), grid_3d),
        "air_temperature": ArraySpec("K", ("mid_levels", "lat", "lon"), grid_3d),
        "surface_air_pressure": ArraySpec("Pa", ("lat", "lon"), grid_2d),
        "surface_geopotential": ArraySpec("m^2 s^-2", ("lat", "lon"), grid_2d),
        _A_COORD_NAME: ArraySpec("dimensionless", ("interface_levels",), int_1d),
        _B_COORD_NAME: ArraySpec("dimensionless", ("interface_levels",), int_1d),
        "air_pressure": ArraySpec("Pa", ("mid_levels", "lat", "lon"), grid_3d),
        "air_pressure_on_interface_levels": ArraySpec(
            "Pa", ("interface_levels", "lat", "lon"), int_3d
        ),
    }
    for name in tracer_names:
        specs[name] = ArraySpec(
            tracer_props[name]["units"], ("mid_levels", "lat", "lon"), grid_3d
        )
    return specs


def _collect_gcm_raw(all_entries, state, gfs_names, backend):
    specs = {}
    raw = {}
    for entry in all_entries:
        c = entry.compiled
        for name, array in c.extract(state).items():
            if name not in raw:
                raw[name] = array
                specs[name] = c.inputs[name]
    for name in gfs_names:
        if name not in raw:
            raw[name], specs[name] = _extract_state_field(state, name, backend)
    for entry in all_entries:
        c = entry.compiled
        if entry.time_differenced:
            for name, spec in c.outputs.items():
                if name not in raw:
                    raw[name] = np.array(
                        backend.get_array(
                            state[name],
                            name,
                            spec.units,
                            list(spec.dims),
                            dict(zip(spec.dims, spec.shape)),
                        ),
                        order="C",
                    )
                    specs[name] = spec
            output_specs = list(c.diagnostics.items())
        else:
            output_specs = list(c.diagnostics.items()) + list(c.outputs.items())
        for name, spec in output_specs:
            if name not in raw:
                raw[name] = np.zeros(spec.shape)
                specs[name] = spec
        for name in c.tendencies:
            if name not in raw:
                raise CompileError(
                    "{}: tendency of {}, which is not in the state".format(
                        type(entry.component).__name__, name
                    )
                )
    return raw, specs


def _build_gfs_plans(specs, gfs_specs, tendency_keys, tracer_names, backend):
    in_plans = {
        name: build_array_plan(
            name, specs[name], gfs_spec, backend, error_prefix="build_gcm"
        )
        for name, gfs_spec in gfs_specs.items()
    }
    out_plans = {
        name: build_array_plan(
            name, gfs_specs[name], specs[name], backend, error_prefix="build_gcm"
        )
        for name in _GFS_OUT_FIELDS + tracer_names
    }
    gfs_tend_names = set(_GFS_BASE_TEND_NAMES) | set(tracer_names)
    tend_plans = {}
    for name in tendency_keys:
        if name not in gfs_tend_names:
            continue
        from_spec = ArraySpec(
            tendency_units(specs[name].units), specs[name].dims, specs[name].shape
        )
        gfs_spec = gfs_specs[name]
        to_spec = ArraySpec(
            tendency_units(gfs_spec.units), gfs_spec.dims, gfs_spec.shape
        )
        tend_plans[name] = build_array_plan(
            name, from_spec, to_spec, backend, error_prefix="build_gcm"
        )
    return in_plans, out_plans, tend_plans


def _build_gfs_setup_grid(raw_np, in_plans, tracer_names):
    grid = {
        "eastward_wind": in_plans["eastward_wind"].apply(raw_np["eastward_wind"], xp=np),
        "northward_wind": in_plans["northward_wind"].apply(raw_np["northward_wind"], xp=np),
        "air_temperature": in_plans["air_temperature"].apply(
            raw_np["air_temperature"], xp=np
        ),
        "surface_air_pressure": in_plans["surface_air_pressure"].apply(
            raw_np["surface_air_pressure"], xp=np
        ),
        "surface_geopotential": in_plans["surface_geopotential"].apply(
            raw_np["surface_geopotential"], xp=np
        ),
        "a_coord": in_plans[_A_COORD_NAME].apply(raw_np[_A_COORD_NAME], xp=np),
        "b_coord": in_plans[_B_COORD_NAME].apply(raw_np[_B_COORD_NAME], xp=np),
        "tracers": np.stack(
            [in_plans[name].apply(raw_np[name], xp=np) for name in tracer_names],
            axis=0,
        ),
    }
    return grid


class JaxGCM(object):
    """A GCM compiled to pure JAX ``lax.scan`` / ``lax.cond`` with GFS dynamics.

    Attributes
    ----------
    state : dict
        Canonical traced JAX arrays (numeric fields only).
    specs : dict
        ``{name: ArraySpec}`` covering both traced and static state fields.
    time : datetime.datetime
    step_index : int
    params : dict
        ``{label: {field: float}}`` extracted from components exposing ``jax_parameters``.
    """

    def __init__(
        self,
        state,
        static_raw,
        specs,
        time,
        timestep,
        diagnostic_components,
        tendency_components,
        setup,
        initial_spec_state,
        tracer_names,
        gfs_in_plans,
        gfs_out_plans,
        gfs_tend_plans,
        surface=None,
        surface_label=None,
        params=None,
        entry_static_inputs=None,
        surface_static_inputs=None,
        static_fields=None,
        static_specs=None,
    ):
        self.state = state
        self.static_fields = dict(static_fields or {})
        self.static_specs = dict(static_specs or {})
        self._static_raw = static_raw
        self.specs = specs
        self.time = time
        self._timestep = timestep
        self._dt = float(getattr(timestep.total_seconds(), "value", timestep.total_seconds()))
        self._diagnostic_components = list(diagnostic_components)
        self._tendency_components = list(tendency_components)
        self._all_entries = self._diagnostic_components + self._tendency_components
        self._gfs_setup = setup
        self._initial_spec_state = initial_spec_state
        self._tracer_names = tuple(tracer_names)
        self._gfs_in_plans = gfs_in_plans
        self._gfs_out_plans = gfs_out_plans
        self._gfs_tend_plans = gfs_tend_plans
        self._gfs_stepped_names = frozenset(_GFS_OUT_FIELDS + self._tracer_names)
        self._surface = surface
        self._surface_label = surface_label
        self._entry_static_inputs = dict(entry_static_inputs or {})
        self._surface_static_inputs = dict(surface_static_inputs or {})
        self._dtypes = _declared_dtypes(self._all_entries)
        self.params = dict(params or {})
        self._expected_params = {
            label: tuple(fields) for label, fields in self.params.items()
        }
        self._carry = self.initial_carry()
        self.step_index = 0
        self._run_fn_cache = {}
        self._plan_kernels = {}

    def clear_plan_cache(self):
        """Drop the compiled ``OutputPlan`` kernels (and the plans they keep alive)."""
        self._plan_kernels.clear()

    def initial_carry(self):
        """Return a fresh JAX carry pytree at step 0 with the initial spectral state."""
        return {
            "step_index": jnp.asarray(0, dtype=jnp.int32),
            "spec_state": self._initial_spec_state,
            "cached": initial_entry_cache(self._all_entries, self.specs, dtypes=self._dtypes),
            "surface": self._surface.initial_carry(xp=jnp) if self._surface is not None else None,
        }

    def _step(self, state, params, carry):
        step_index = carry["step_index"]
        next_state, full_raw, tendencies, tendency_diagnostics, new_cached = run_physics_step(
            state,
            self._static_raw,
            params,
            carry["cached"],
            step_index,
            diagnostic_cs=self._diagnostic_components,
            tendency_cs=self._tendency_components,
            dt=self._dt,
            static_inputs=self._entry_static_inputs,
        )

        gfs_grid = {
            "air_temperature": self._gfs_in_plans["air_temperature"].apply(
                full_raw["air_temperature"], xp=jnp
            ),
            "surface_air_pressure": self._gfs_in_plans["surface_air_pressure"].apply(
                full_raw["surface_air_pressure"], xp=jnp
            ),
            "tracers": jnp.stack(
                [
                    self._gfs_in_plans[name].apply(full_raw[name], xp=jnp)
                    for name in self._tracer_names
                ],
                axis=0,
            ),
        }
        gfs_tends = {
            name: plan.apply(tendencies[name], xp=jnp)
            for name, plan in self._gfs_tend_plans.items()
            if name in tendencies
        }

        next_spec, gfs_out = gfs_step(
            carry["spec_state"], gfs_grid, gfs_tends, self._gfs_setup
        )

        gfs_updates = {
            name: self._gfs_out_plans[name].apply(gfs_out[name], xp=jnp)
            for name in _GFS_OUT_FIELDS
        }
        for idx, name in enumerate(self._tracer_names):
            gfs_updates[name] = self._gfs_out_plans[name].apply(
                gfs_out["tracers"][idx], xp=jnp
            )
        _update_state(next_state, full_raw, gfs_updates)

        non_gfs_updates = {
            name: next_state[name] + value * self._dt
            for name, value in tendencies.items()
            if name not in self._gfs_stepped_names
        }
        if non_gfs_updates:
            _update_state(next_state, full_raw, non_gfs_updates)
        _update_state(next_state, full_raw, tendency_diagnostics)

        surface_carry = carry["surface"]
        if self._surface is not None:
            writes, surface_carry = run_surface_step(
                full_raw,
                self._surface,
                surface_carry,
                step_index,
                self._surface_label,
                params,
                self._surface_static_inputs,
            )
            _update_state(next_state, full_raw, writes)

        next_carry = {
            "step_index": step_index + jnp.asarray(1, dtype=jnp.int32),
            "spec_state": next_spec,
            "cached": new_cached,
            "surface": surface_carry,
        }
        return next_state, next_carry

    def run_function(self, n_steps, outputs, output_every=1):
        """Return a jitted pure ``f(state, params, carry=None) -> (state, carry, record)``.

        With ``outputs`` a ``climt.io.OutputPlan`` (in memory, device analyses
        only), ``f`` returns ``(state, carry, emitted)`` instead; see
        ``climt.io._jax.plan_run_function``.
        """
        n_steps, output_every = _validate_run_counts(n_steps, output_every)
        if _is_plan(outputs):
            _refuse_output_every(output_every)
            from climt.io._jax import plan_run_function
            return plan_run_function(self, outputs, n_steps)
        out_names = validate_outputs(outputs, self.state)
        n_samples = n_steps // output_every
        remainder = n_steps % output_every
        expected_params = self._expected_params
        specs = self.specs

        @jax.jit
        def kernel(state, params, carry):
            def inner_body(pair, _):
                st, cy = pair
                return self._step(st, params, cy), None

            if output_every == 1:
                def emit_body(pair, _):
                    st, cy = self._step(pair[0], params, pair[1])
                    return (st, cy), {name: st[name] for name in out_names}

                (final_state, final_carry), record = jax.lax.scan(
                    emit_body, (state, carry), None, length=n_steps
                )
                return final_state, final_carry, record

            pair = (state, carry)
            if n_samples > 0:
                def chunk_body(chunk_pair, _):
                    next_pair, _ = jax.lax.scan(
                        inner_body, chunk_pair, None, length=output_every
                    )
                    return next_pair, {name: next_pair[0][name] for name in out_names}

                pair, record = jax.lax.scan(chunk_body, pair, None, length=n_samples)
            else:
                record = {
                    name: jnp.empty((0,) + specs[name].shape, dtype=state[name].dtype)
                    for name in out_names
                }

            if remainder > 0:
                pair, _ = jax.lax.scan(inner_body, pair, None, length=remainder)
            return pair[0], pair[1], record

        def run_fn(state, params, carry=None):
            validate_params(params, expected_params)
            if carry is None:
                carry = self.initial_carry()
            require_x64(*jax.tree_util.tree_leaves((state, params, carry)))
            return kernel(state, params, carry)

        return run_fn

    def run(self, n_steps, params=None, outputs=None, output_every=1):
        """Step ``n_steps`` times, advancing state, time, step_index and carry.

        ``outputs`` is a list of state names, returned every ``output_every``
        steps as a ``RunResult``; or a ``climt.io.OutputPlan``, which writes its
        own output, and then ``run`` returns None.  A plan made with
        ``resume=`` first restores the model from its checkpoint and then runs
        ``n_steps`` more steps; to stop at a given time whether or not the run
        resumes, use ``run_until``.

        Each plan run compiles kernels cached on the model by plan; the cache
        keeps those plans alive until ``clear_plan_cache()``.
        """
        if outputs is None:
            raise ValueError("outputs is required for JaxGCM.run")
        n_steps, output_every = _validate_run_counts(n_steps, output_every)
        if _is_plan(outputs):
            from climt.io._jax import run_with_plan
            run_with_plan(self, outputs, n_steps, params, output_every)
            return None
        out_names = validate_outputs(outputs, self.state)
        use_params = self.params if params is None else params
        validate_params(use_params, self._expected_params)

        cache_key = (n_steps, out_names, output_every)
        run_fn = self._run_fn_cache.get(cache_key)
        if run_fn is None:
            run_fn = self.run_function(n_steps, outputs=out_names, output_every=output_every)
            self._run_fn_cache[cache_key] = run_fn

        new_state, new_carry, record = run_fn(self.state, use_params, self._carry)
        start_time = self.time
        self.state = new_state
        self._carry = new_carry
        self.step_index = int(new_carry["step_index"])
        self.time = self.time + n_steps * self._timestep
        return build_run_result(
            record, out_names, self.specs, start_time, self._timestep, n_steps, output_every
        )

    def run_until(self, end_time, params=None, outputs=None, output_every=1):
        """Step until ``self.time == end_time``; as ``run`` otherwise.

        ``end_time - self.time`` must be a whole number of steps
        (``ValueError`` otherwise); if it is not positive, nothing happens and
        the result is None.  With an ``OutputPlan`` made with ``resume=``, the
        model is first restored from the plan's checkpoint.
        """
        return run_until_jax_model(self, end_time, params, outputs, output_every)

    def checkpoint(self):
        """The state, carry (spectral state, cached outputs, surface carry), time
        and step index as numpy and Python values, picklable; see
        ``climt._core.column_model_jax.checkpoint_jax_model``."""
        return checkpoint_jax_model(self)

    def restore(self, checkpoint):
        """Continue from ``checkpoint`` (from ``checkpoint()`` on a GCM built the
        same way), bit for bit."""
        restore_jax_model(self, checkpoint)

    def to_state(self):
        """The current state (including static fields) as active sympl backend quantities."""
        return to_sympl_state(self.state, self._static_raw, self.specs, self.time)


def build_jax_gcm(
    state,
    *,
    timestep,
    tendency_components=(),
    diagnostic_components=(),
    steppers=(),
    surface=None,
    dycore=None,
):
    """Compile components and the JAX GFS dynamical core into a ``JaxGCM``."""
    if steppers:
        raise CompileError(
            "build_gcm does not accept steppers; wrap them in "
            "sympl.TimeDifferencingWrapper and pass them in tendency_components"
        )
    require_x64()
    dycore_options = _validate_dycore_options(dycore)
    dt = float(getattr(timestep.total_seconds(), "value", timestep.total_seconds()))
    backend = sympl.get_backend()

    tracer_names, tracer_props = _get_tracer_specs()
    n_lev, n_lat, n_lon = _validate_gl_grid(state, tracer_names, backend)
    gfs_specs = _gfs_field_specs(n_lev, n_lat, n_lon, tracer_names, tracer_props)

    seen_counts = {}
    diagnostic_cs = translate(
        diagnostic_components, "diagnostic_components", state, dt, seen_counts=seen_counts
    )
    tendency_cs = translate(
        tendency_components, "tendency_components", state, dt, seen_counts=seen_counts
    )
    all_entries = diagnostic_cs + tendency_cs
    _check_duplicate_diagnostics(all_entries)

    spectral_names = set(_GFS_BASE_TEND_NAMES) | set(tracer_names)
    gfs_pressure_names = {"air_pressure", "air_pressure_on_interface_levels"}
    gfs_owned_diag_names = spectral_names | gfs_pressure_names
    for entry in all_entries:
        bad = set(entry.compiled.diagnostics).intersection(gfs_owned_diag_names)
        if bad:
            raise CompileError(
                "{}: may not emit {} as diagnostics; these are owned by GFS "
                "(stepped spectrally or diagnosed from surface_air_pressure)".format(
                    entry.label, ", ".join(sorted(bad))
                )
            )
    for entry in tendency_cs:
        emitted = (
            entry.compiled.outputs if entry.time_differenced else entry.compiled.tendencies
        )
        bad = set(emitted).intersection(gfs_pressure_names)
        if bad:
            raise CompileError(
                "{}: may not emit tendencies for {}; these are diagnosed from "
                "surface_air_pressure by GFS".format(
                    entry.label, ", ".join(sorted(bad))
                )
            )

    raw_np, specs = _collect_gcm_raw(all_entries, state, tuple(gfs_specs), backend)
    declared_dtypes = _declared_dtypes(all_entries)
    for name, dtype in declared_dtypes.items():
        if name in raw_np and name not in state:
            raw_np[name] = raw_np[name].astype(dtype, copy=False)

    raw_surface = None
    surface_label = None
    surface_model = None
    if surface is not None:
        raw_surface = RawSurface.build(surface, state, dt, xp=jnp, _extra_specs=specs)
        _attach_surface_raw(raw_np, specs, raw_surface, backend)
        surface_label = _assign_label(raw_surface.model, seen_counts)
        surface_model = raw_surface.model

    tendency_keys = collect_tendency_keys(tendency_cs)
    gfs_in_plans, gfs_out_plans, gfs_tend_plans = _build_gfs_plans(
        specs, gfs_specs, tendency_keys, tracer_names, backend
    )
    gfs_setup_grid = _build_gfs_setup_grid(raw_np, gfs_in_plans, tracer_names)
    gfs_options = dict(dycore_options)
    gfs_options["tracer_names"] = tracer_names
    setup, initial_spec_state = gfs_setup(gfs_setup_grid, dt, gfs_options)

    params = extract_jax_params(
        all_entries, surface_label=surface_label, surface_model=surface_model
    )
    entry_static_inputs = _build_entry_static_inputs(all_entries, raw_np)
    surface_static_inputs = _build_surface_static_inputs(raw_surface, raw_np)
    static_fields, static_specs = _collect_static_fields(state, raw_np, backend)
    traced_state, static_raw = split_static_and_traced(raw_np)

    return JaxGCM(
        traced_state,
        static_raw,
        specs,
        state["time"],
        timestep,
        diagnostic_cs,
        tendency_cs,
        setup,
        initial_spec_state,
        tracer_names,
        gfs_in_plans,
        gfs_out_plans,
        gfs_tend_plans,
        surface=raw_surface,
        surface_label=surface_label,
        params=params,
        entry_static_inputs=entry_static_inputs,
        surface_static_inputs=surface_static_inputs,
        static_fields=static_fields,
        static_specs=static_specs,
    )
