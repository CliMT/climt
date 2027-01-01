"""JAX column model builder and reusable traced physics/surface step helpers.

This module is imported lazily by ``climt._core.column_model.build_column_model``
only when ``backend="jax"`` is requested, keeping ``import climt`` JAX-free.
"""

from collections.abc import Mapping
import copy

import jax
import jax.numpy as jnp
import numpy as np
import sympl

from .column_model import (
    RunResult,
    _attach_surface_raw,
    _check_duplicate_diagnostics,
    _collect_initial_raw,
    _collect_prescribed,
    _collect_static_fields,
    _validate_time_stepping,
    check_checkpoint_state,
    extrapolated_precipitation,
    steps_until,
)
from .compile import CompileError, check_jax_time
from .jax_support import JaxPrecisionError, require_x64
from .planet_time import seconds_since_epoch
from .schedule import _assign_label, call_scheduled, translate
from .surface_coupling import SurfaceCoupler

__all__ = (
    "JaxColumnModel",
    "bind_compiled_parameters",
    "build_jax_column_model",
    "build_run_result",
    "collect_tendency_keys",
    "entry_output_specs",
    "extract_jax_params",
    "initial_ab_carry",
    "initial_entry_cache",
    "run_physics_step",
    "update_surface",
    "split_static_and_traced",
    "to_sympl_state",
    "validate_outputs",
    "validate_params",
)


def _is_numeric_array(array):
    return isinstance(array, np.ndarray) and np.issubdtype(array.dtype, np.number)


def split_static_and_traced(raw):
    """Split raw canonical NumPy arrays into traced JAX arrays and static NumPy arrays.

    Non-numeric arrays (such as string ``area_type``) stay out of the traced
    state pytree so ``state`` stays compatible with ``jit``, ``grad`` and ``vmap``.
    """
    traced = {}
    static = {}
    for name, array in raw.items():
        if _is_numeric_array(array):
            if np.issubdtype(array.dtype, np.floating):
                traced[name] = jnp.asarray(array, dtype=jnp.float64)
            else:
                traced[name] = jnp.asarray(array)
        else:
            static[name] = np.array(array, copy=True)
    return traced, static


def _build_static_coord_inputs(compiled, input_arrays_np):
    """Build-time NumPy values of the inputs a component declares in ``host_inputs``.

    A component reads these host-side (``CodronOcean`` builds its ocean grid
    from latitude, longitude and the land-sea mask), so they are handed to it
    as NumPy arrays and never traced.
    """
    host_inputs = tuple(getattr(compiled.component, "host_inputs", ()))
    if not host_inputs:
        return {}
    return {
        plan.key: plan.apply(input_arrays_np[plan.name], xp=np)
        for plan in compiled._input_plans
        if plan.name in input_arrays_np and plan.name in host_inputs
    }


def _build_entry_static_inputs(entries, raw_np):
    static_inputs = {}
    for entry in entries:
        coords = _build_static_coord_inputs(entry.compiled, raw_np)
        if coords:
            static_inputs[entry.label] = coords
    return static_inputs


def _build_surface_static_inputs(coupler, raw_np):
    """``{surface name: static inputs}`` of the surfaces that declare ``host_inputs``."""
    if coupler is None:
        return {}
    static_inputs = {}
    for surface in coupler.active:
        coords = _build_static_coord_inputs(
            surface.compiled_model, coupler.host_input_arrays(surface, raw_np))
        if coords:
            static_inputs[surface.name] = coords
    return static_inputs


def extract_jax_params(entries, surfaces=()):
    """Extract ``{label: {field: float}}`` from components exposing ``jax_parameters``.

    Components without ``jax_parameters`` contribute nothing. Components that
    define ``jax_parameters`` without ``with_jax_parameters`` raise ``CompileError``.
    """
    params = {}
    items = [(entry.label, entry.component) for entry in entries]
    items.extend(surfaces)
    for label, component in items:
        get_params = getattr(component, "jax_parameters", None)
        if not callable(get_params):
            continue
        if not callable(getattr(component, "with_jax_parameters", None)):
            raise CompileError(
                "{} defines jax_parameters() without with_jax_parameters()".format(
                    type(component).__name__
                )
            )
        values = get_params()
        params[label] = {name: float(val) for name, val in values.items()}
    return params


def validate_params(params, expected_params):
    """Validate ``params`` keys (labels and field names) without inspecting values.

    Safe to call under ``jax.grad`` and ``jax.vmap`` because only dictionary
    keys are touched, never array contents or tracers.
    """
    if not isinstance(params, Mapping):
        raise ValueError(
            "params must be a dict mapping component labels to field dicts, got {}".format(
                type(params).__name__
            )
        )
    expected_labels = tuple(expected_params)
    extra_labels = [label for label in params if label not in expected_params]
    missing_labels = [label for label in expected_labels if label not in params]
    if extra_labels or missing_labels:
        parts = []
        if extra_labels:
            parts.append("unexpected label(s): {}".format(", ".join(repr(x) for x in extra_labels)))
        if missing_labels:
            parts.append("missing label(s): {}".format(", ".join(repr(x) for x in missing_labels)))
        raise ValueError(
            "invalid params ({}); expected labels: {}".format(
                "; ".join(parts), ", ".join(expected_labels) or "none"
            )
        )
    for label in expected_labels:
        expected_fields = expected_params[label]
        given_fields = params[label]
        if not isinstance(given_fields, Mapping):
            raise ValueError(
                "params[{!r}] must be a dict mapping field names to values, got {}".format(
                    label, type(given_fields).__name__
                )
            )
        extra = [name for name in given_fields if name not in expected_fields]
        missing = [name for name in expected_fields if name not in given_fields]
        if extra or missing:
            parts = []
            if extra:
                parts.append("unexpected field(s): {}".format(", ".join(repr(x) for x in extra)))
            if missing:
                parts.append("missing field(s): {}".format(", ".join(repr(x) for x in missing)))
            raise ValueError(
                "invalid params for {!r} ({}); expected fields: {}".format(
                    label, "; ".join(parts), ", ".join(expected_fields) or "none"
                )
            )


def bind_compiled_parameters(compiled, param_values=None, static_inputs=None):
    """Return ``compiled`` rebound to ``with_jax_parameters(param_values)`` and static coords."""
    if not param_values and not static_inputs:
        return compiled
    bound = copy.copy(compiled)
    if param_values:
        bound_component = compiled.component.with_jax_parameters(param_values)
        bound.component = bound_component
        bound._array_call = bound_component.array_call
    if static_inputs:
        orig_array_call = bound._array_call

        def wrapped_array_call(state, *args):
            merged = dict(state)
            merged.update(static_inputs)
            return orig_array_call(merged, *args)

        bound._array_call = wrapped_array_call
    return bound


def entry_output_specs(entry, specs):
    """Return ``(first_specs, second_specs)`` matching ``call_scheduled(entry, ...)``."""
    compiled = entry.compiled
    if entry.time_differenced:
        first_specs = {name: specs[name] for name in compiled.outputs}
        return first_specs, compiled.diagnostics
    if entry.kind == "stepper":
        return compiled.diagnostics, compiled.outputs
    if entry.kind == "diagnostic":
        return {}, compiled.diagnostics
    return compiled.tendencies, compiled.diagnostics


def collect_tendency_keys(tendency_cs):
    """Collect unique tendency quantity names in component order."""
    keys = []
    seen = set()
    for entry in tendency_cs:
        names = entry.compiled.outputs if entry.time_differenced else entry.compiled.tendencies
        for name in names:
            if name not in seen:
                seen.add(name)
                keys.append(name)
    return tuple(keys)


def _declared_dtypes(entries):
    """Collect declared numpy dtypes for component diagnostics and outputs."""
    dtypes = {}
    for entry in entries:
        comp = entry.component
        for props in (
            getattr(comp, "diagnostic_properties", {}),
            getattr(comp, "output_properties", {}),
        ):
            for name, spec in props.items():
                dtype = spec.get("dtype")
                if dtype is not None:
                    dtypes[name] = np.dtype(dtype)
    return dtypes


def initial_entry_cache(entries, specs, dtypes=None):
    """Build zero-initialized carry entries for periodic (``every > 1``) components."""
    dtypes = dtypes or _declared_dtypes(entries)
    cache = {}
    for entry in entries:
        if entry.every <= 1:
            continue
        first_specs, second_specs = entry_output_specs(entry, specs)
        cache[entry.label] = (
            {
                name: jnp.zeros(spec.shape, dtype=jnp.dtype(dtypes.get(name, np.float64)))
                for name, spec in first_specs.items()
            },
            {
                name: jnp.zeros(spec.shape, dtype=jnp.dtype(dtypes.get(name, np.float64)))
                for name, spec in second_specs.items()
            },
        )
    return cache


def initial_ab_carry(tendency_keys, specs, order):
    """Build initial Adams-Bashforth history arrays and length counter."""
    ab_history = {
        name: jnp.zeros((order,) + specs[name].shape, dtype=jnp.float64)
        for name in tendency_keys
    }
    ab_len = jnp.asarray(0, dtype=jnp.int32)
    return ab_history, ab_len


def _wrap_jax_trace_error(label, func):
    try:
        return func()
    except (CompileError, JaxPrecisionError):
        raise
    except (jax.errors.TracerArrayConversionError, jax.errors.ConcretizationTypeError) as err:
        raise CompileError(
            "{}: does not support JAX tracing ({}: {})".format(label, type(err).__name__, err)
        ) from err
    except Exception as err:
        # A bug in a kernel keeps its own type and traceback; it is not missing
        # JAX support.
        if hasattr(err, "add_note"):
            err.add_note("raised while tracing {} under JAX".format(label))
        raise


def _run_scheduled_entry(entry, raw, dt, step_index, params, cached, static_inputs, time):
    param_values = params.get(entry.label)
    bound_compiled = bind_compiled_parameters(
        entry.compiled,
        param_values=param_values,
        static_inputs=static_inputs.get(entry.label),
    )
    bound_entry = entry if bound_compiled is entry.compiled else copy.copy(entry)
    if bound_entry is not entry:
        bound_entry.compiled = bound_compiled

    def do_call(_):
        return _wrap_jax_trace_error(
            entry.label,
            lambda: call_scheduled(bound_entry, raw, dt, xp=jnp, time=time),
        )

    if entry.every == 1:
        return do_call(None)

    def do_reuse(_):
        return cached[entry.label]

    return jax.lax.cond(
        (step_index % entry.every) == 0,
        do_call,
        do_reuse,
        operand=None,
    )


def _update_state(next_state, full_raw, updates):
    for name, value in updates.items():
        if name in next_state:
            next_state[name] = value
        full_raw[name] = value


def run_physics_step(
    state,
    static_raw,
    params,
    cached,
    step_index,
    *,
    diagnostic_cs,
    tendency_cs,
    dt,
    static_inputs,
    time,
):
    """Run diagnostic and tendency components on ``state`` with periodic ``lax.cond``.

    Returns ``(next_state, full_raw, tendencies, tendency_diagnostics, new_cached)``.
    Does not apply time stepping, so ``JaxGCM`` can hand ``tendencies`` to its dycore.
    """
    next_state = dict(state)
    full_raw = dict(state)
    full_raw.update(static_raw)
    new_cached = dict(cached)

    for entry in diagnostic_cs:
        _, diagnostics = _run_scheduled_entry(
            entry, full_raw, dt, step_index, params, cached, static_inputs, time
        )
        if entry.every > 1:
            new_cached[entry.label] = ({}, diagnostics)
        _update_state(next_state, full_raw, diagnostics)

    tendencies = {}
    tendency_diagnostics = {}
    for entry in tendency_cs:
        tnd, diagnostics = _run_scheduled_entry(
            entry, full_raw, dt, step_index, params, cached, static_inputs, time
        )
        if entry.every > 1:
            new_cached[entry.label] = (tnd, diagnostics)
        for name, value in tnd.items():
            if name in tendencies:
                tendencies[name] = tendencies[name] + value
            else:
                tendencies[name] = value
        tendency_diagnostics.update(diagnostics)

    return next_state, full_raw, tendencies, tendency_diagnostics, new_cached


def update_surface(
    full_raw,
    coupler,
    surface_carry,
    step_index,
    end_seconds,
    surface_labels,
    params,
    surface_static_inputs,
):
    """``coupler.update`` under JAX, with each model's parameters and static inputs
    bound; ``surface_labels`` is ``{surface name: parameter label}``."""
    compiled_models = {
        surface.name: bind_compiled_parameters(
            surface.compiled_model,
            param_values=params.get(surface_labels[surface.name]),
            static_inputs=surface_static_inputs.get(surface.name),
        )
        for surface in coupler.active
    }
    return _wrap_jax_trace_error(
        ", ".join(surface_labels.values()),
        lambda: coupler.update(
            full_raw, surface_carry, coupler.boundaries(step_index), xp=jnp,
            end_seconds=end_seconds, compiled_models=compiled_models,
        ),
    )


def _ab_branch(k, state, history, dt, precipitation=()):
    def apply_order():
        out = dict(state)
        for name, h in history.items():
            if k == 1:
                rate = h[0]
            elif k == 2:
                rate = 1.5 * h[0] - 0.5 * h[1]
            elif k == 3:
                rate = 23.0 / 12.0 * h[0] - 4.0 / 3.0 * h[1] + 5.0 / 12.0 * h[2]
            else:
                rate = (55.0 / 24.0 * h[0] - 59.0 / 24.0 * h[1]
                        + 37.0 / 24.0 * h[2] - 3.0 / 8.0 * h[3])
            out[name] = rate if name in precipitation else state[name] + dt * rate
        return out

    return apply_order


def _adams_bashforth_update(state, tendencies, ab_history, ab_len, dt, order, precipitation=()):
    """``(state, history, length)`` after the step. The names in ``precipitation``
    are rates among ``tendencies`` that get the weighted sum itself."""
    if not ab_history:
        return state, ab_history, ab_len
    new_history = {}
    for name, hist in ab_history.items():
        head = tendencies[name][None, ...]
        if order == 1:
            new_history[name] = head
        else:
            new_history[name] = jnp.concatenate([head, hist[:-1]], axis=0)
    new_len = jnp.minimum(
        jnp.asarray(order, dtype=jnp.int32),
        ab_len + jnp.asarray(1, dtype=jnp.int32),
    )
    if order == 1:
        new_state = _ab_branch(1, state, new_history, dt, precipitation)()
    else:
        branches = [_ab_branch(k, state, new_history, dt, precipitation)
                    for k in range(1, order + 1)]
        new_state = jax.lax.switch(new_len - jnp.asarray(1, dtype=jnp.int32), branches)
    return new_state, new_history, new_len


def validate_outputs(outputs, state_keys):
    """Validate requested output names against ``state_keys`` before tracing."""
    if isinstance(outputs, (str, bytes)):
        raise CompileError(
            "outputs must be a sequence of quantity names, got {!r}".format(outputs)
        )
    out_names = tuple(outputs)
    for name in out_names:
        if name not in state_keys:
            raise CompileError(
                "output {!r} is not in the model state".format(name)
            )
    return out_names


def _is_plan(outputs):
    """A ``climt.io.OutputPlan``, by duck typing (``climt._core`` never imports ``climt.io``)."""
    return callable(getattr(outputs, "stretches", None))


def _refuse_output_every(output_every):
    if output_every != 1:
        raise ValueError("output_every does not apply to an OutputPlan; give each "
                         "output its own schedule")


def _to_host(leaf):
    """A host copy of one carry leaf.  A weakly typed 0-d array (one that came
    from a Python scalar) goes back to a Python scalar, which a jitted function
    sees as weakly typed again; other arrays become numpy copies."""
    if isinstance(leaf, jax.Array):
        if leaf.weak_type and leaf.ndim == 0:
            return jax.device_get(leaf).item()
        return np.array(jax.device_get(leaf))
    if isinstance(leaf, np.ndarray):
        return leaf.copy()
    return leaf


def _to_device(leaf):
    if isinstance(leaf, (np.ndarray, np.generic)):
        return jnp.array(leaf, dtype=leaf.dtype)
    return leaf


def checkpoint_jax_model(model):
    """``model.checkpoint()`` for ``JaxColumnModel`` and ``JaxGCM``: numpy copies
    of the state and of the carry's leaves (Adams-Bashforth history, cached
    outputs, surface carry, the GCM's spectral state), the time and step index.

    The carry is stored as its flattened leaves, so a checkpoint holds only
    numpy and Python values; ``restore`` rebuilds it with the live model's
    tree structure.
    """
    return {
        "state": {name: _to_host(value) for name, value in model.state.items()},
        "carry": [_to_host(leaf) for leaf in jax.tree_util.tree_leaves(model._carry)],
        "time": copy.deepcopy(model.time),
        "step_index": int(model.step_index),
    }


def restore_jax_model(model, checkpoint):
    """``model.restore(checkpoint)``: device copies with the saved dtypes."""
    check_checkpoint_state(checkpoint["state"], model.state)
    live, treedef = jax.tree_util.tree_flatten(model._carry)
    saved = checkpoint["carry"]
    if len(saved) != len(live):
        raise ValueError("the checkpoint's carry has {} arrays, this model's has {}: it was "
                         "written by a model built differently".format(len(saved), len(live)))
    for i, (a, b) in enumerate(zip(saved, live)):
        if np.shape(a) != np.shape(b):
            raise ValueError("the checkpoint's carry array {} has shape {}, this model's has "
                             "shape {}".format(i, np.shape(a), np.shape(b)))
    model.state = {name: _to_device(value) for name, value in checkpoint["state"].items()}
    model._carry = jax.tree_util.tree_unflatten(treedef, [_to_device(x) for x in saved])
    model.time = copy.deepcopy(checkpoint["time"])
    model.step_index = int(checkpoint["step_index"])


def run_until_jax_model(model, end_time, params, outputs, output_every):
    """``model.run_until``: restore first if ``outputs`` is a plan that resumes,
    then ``model.run`` for the whole number of steps left (none if not positive)."""
    if _is_plan(outputs) and outputs.resume_pending:
        from climt.io._jax import bind_plan
        bind_plan(model, outputs)
    n_steps = steps_until(model.time, end_time, model._timestep)
    if n_steps <= 0:
        return None
    return model.run(n_steps, params=params, outputs=outputs, output_every=output_every)


def _validate_run_counts(n_steps, output_every):
    if (not isinstance(n_steps, (int, np.integer)) or isinstance(n_steps, bool)
            or n_steps < 0):
        raise ValueError("n_steps must be a non-negative integer, got {!r}".format(n_steps))
    if (not isinstance(output_every, (int, np.integer)) or isinstance(output_every, bool)
            or output_every < 1):
        raise ValueError(
            "output_every must be a positive integer, got {!r}".format(output_every)
        )
    return int(n_steps), int(output_every)


def build_run_result(record, out_names, specs, start_time, timestep, n_steps, output_every):
    """Convert a stacked JAX record dict into a ``RunResult``."""
    n_samples = n_steps // output_every
    times = [start_time + (k * output_every) * timestep for k in range(1, n_samples + 1)]
    arrays = {name: np.array(record[name]) for name in out_names}
    return RunResult(times, arrays, {name: specs[name] for name in out_names})


def to_sympl_state(state, static_raw, specs, time):
    """Convert traced JAX state + static NumPy arrays into active sympl quantities."""
    backend = sympl.get_backend()
    out = {"time": time}
    for name, value in state.items():
        spec = specs[name]
        out[name] = backend.create_quantity(
            np.array(value), name=name, units=spec.units, dims=spec.dims
        )
    for name, value in static_raw.items():
        spec = specs[name]
        out[name] = backend.create_quantity(
            np.array(value), name=name, units=spec.units, dims=spec.dims
        )
    return out


class _JaxScanModel(object):
    """Run machinery shared by ``JaxColumnModel`` and ``JaxGCM``.

    Subclasses set the attributes below in ``__init__`` (through
    ``_init_run_state``) and define ``initial_carry(state=None)`` and
    ``_step(state, params, carry) -> (state, carry)``.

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
    carry : dict
        What the run remembers between steps besides the state (step counter,
        Adams-Bashforth history or the dynamics' spectral state, the outputs
        of periodic components, the surface's running sums). Pass it to the
        function ``run_function`` returns to continue a run exactly.
    """

    def _init_run_state(self, state, static_raw, specs, time, timestep, params):
        self.state = state
        self._static_raw = static_raw
        self.specs = specs
        self.time = time
        self._timestep = timestep
        self._dt = float(getattr(timestep.total_seconds(), "value", timestep.total_seconds()))
        self.params = dict(params or {})
        self._expected_params = {
            label: tuple(fields) for label, fields in self.params.items()
        }
        self.step_index = 0
        self._run_fn_cache = {}
        self._plan_kernels = {}

    def clear_plan_cache(self):
        """Drop the compiled ``OutputPlan`` kernels (and the plans they keep alive)."""
        self._plan_kernels.clear()

    @property
    def carry(self):
        """The carry after the last ``run``; see the class docstring."""
        return self._carry

    def run_function(self, n_steps, outputs, output_every=1):
        """Return a pure ``f(state, params, carry=None) -> (state, carry, record)``.

        With ``carry=None`` the run starts afresh from ``state``: Adams-Bashforth
        at order 1, every periodic component run on the first step, the
        surface's running sums empty, and the clock starting at the model's
        current ``time`` (``state`` holds no time). Pass
        ``model.carry`` to continue a run exactly instead.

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

        # Bind params explicitly as an argument to the jitted kernel so grad/vmap trace cleanly.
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
                carry = self.initial_carry(state)
            require_x64(*jax.tree_util.tree_leaves((state, params, carry)))
            return kernel(state, params, carry)

        return run_fn

    def ensemble_run_function(self, n_steps, plan):
        """Return ``f(states, params, carries) -> (states, carries, emitted)``, which
        steps many members ``n_steps`` times in one call.

        Every array in ``states`` and ``carries`` has a leading member axis, except
        ``carries["step_index"]``: one number for all members, so that radiation and
        the other periodic components still run on their own steps only. ``params``
        are shared. Members may have different ``carries["time_seconds"]``; each gets
        its own sunlight and noise. Each member's run is that of ``run_function`` to
        round-off, and the model itself does not advance.

        ``plan`` is an in-memory ``climt.io.OutputPlan(None, outputs)`` whose periods
        are ``Every(...)``. They count from the start of the call and not from the
        calendar, and means start empty on each call, so ``n_steps`` must be a whole
        number of every output's period (``ValueError`` otherwise).
        ``emitted[output][field]`` has the axes (member, period, ...);
        ``f.emit_times`` gives the end of each period as time since the start of the
        call.

        ``carries["step_index"]`` may be set back to 0 between calls when it is a
        multiple of every update interval in steps, as after whole days from step 0.
        """
        n_steps, _ = _validate_run_counts(n_steps, 1)
        from climt.io._jax import ensemble_plan_run_function
        return ensemble_plan_run_function(self, plan, n_steps)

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
            raise ValueError("outputs is required for {}.run".format(type(self).__name__))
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
        """The state, carry (Adams-Bashforth history or the dynamics' spectral
        state, cached outputs, surface carry), time and step index as numpy and
        Python values, picklable; see ``checkpoint_jax_model``."""
        return checkpoint_jax_model(self)

    def restore(self, checkpoint):
        """Continue from ``checkpoint`` (from ``checkpoint()`` on a model built the
        same way), bit for bit."""
        restore_jax_model(self, checkpoint)

    def to_state(self):
        """The current state (including static fields) as active sympl backend quantities."""
        return to_sympl_state(self.state, self._static_raw, self.specs, self.time)


class JaxColumnModel(_JaxScanModel):
    """A column model compiled to pure JAX ``lax.scan`` / ``lax.cond`` functions.

    See ``_JaxScanModel`` for the attributes and the run methods.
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
        steppers,
        order,
        prescribed,
        surface=None,
        surface_labels=None,
        params=None,
        entry_static_inputs=None,
        surface_static_inputs=None,
        static_fields=None,
        static_specs=None,
    ):
        self._init_run_state(state, static_raw, specs, time, timestep, params)
        self.static_fields = dict(static_fields or {})
        self.static_specs = dict(static_specs or {})
        self._diagnostic_components = list(diagnostic_components)
        self._tendency_components = list(tendency_components)
        self._steppers = list(steppers)
        self._all_entries = (
            self._diagnostic_components + self._tendency_components + self._steppers
        )
        self._order = int(order)
        self._prescribed = {
            name: (
                jnp.asarray(val, dtype=jnp.float64)
                if np.issubdtype(np.asarray(val).dtype, np.floating)
                else jnp.asarray(val)
            )
            for name, val in prescribed.items()
            if name in state
        }
        self._surface = surface
        self._surface_labels = dict(surface_labels or {})
        self._entry_static_inputs = dict(entry_static_inputs or {})
        self._surface_static_inputs = dict(surface_static_inputs or {})
        self._tendency_keys = collect_tendency_keys(self._tendency_components)
        self._precipitation = extrapolated_precipitation(self._tendency_components, self._order)
        self._dtypes = _declared_dtypes(self._all_entries)
        self._carry = self.initial_carry()

    def initial_carry(self, state=None):
        """A fresh carry at step 0, at ``self.time``: empty history, sums and caches.

        ``state`` is accepted for the common interface and not read: nothing
        in a column's carry is derived from the state.
        """
        del state
        ab_history, ab_len = initial_ab_carry(
            self._tendency_keys + self._precipitation, self.specs, self._order)
        return {
            "step_index": jnp.asarray(0, dtype=jnp.int32),
            "time_seconds": jnp.asarray(seconds_since_epoch(self.time), dtype=jnp.float64),
            "ab_history": ab_history,
            "ab_len": ab_len,
            "cached": initial_entry_cache(self._all_entries, self.specs, dtypes=self._dtypes),
            "surface": self._surface.initial_carry(xp=jnp) if self._surface is not None else None,
        }

    def _step(self, state, params, carry):
        step_index = carry["step_index"]
        time_seconds = carry["time_seconds"]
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
            time=time_seconds,
        )

        ab_history = carry["ab_history"]
        ab_len = carry["ab_len"]
        if self._tendency_components:
            for name in self._precipitation:
                tendencies[name] = tendency_diagnostics.pop(name)
            updated_state, ab_history, ab_len = _adams_bashforth_update(
                next_state, tendencies, ab_history, ab_len, self._dt, self._order,
                self._precipitation,
            )
            _update_state(next_state, full_raw, updated_state)
        _update_state(next_state, full_raw, tendency_diagnostics)

        for entry in self._steppers:
            diagnostics, outputs = _run_scheduled_entry(
                entry, full_raw, self._dt, step_index, params, carry["cached"],
                self._entry_static_inputs, time_seconds,
            )
            if entry.every > 1:
                new_cached[entry.label] = (diagnostics, outputs)
            _update_state(next_state, full_raw, diagnostics)
            _update_state(next_state, full_raw, outputs)

        if self._prescribed:
            _update_state(next_state, full_raw, self._prescribed)

        surface_carry = carry["surface"]
        if self._surface is not None:
            writes, surface_carry = update_surface(
                full_raw,
                self._surface,
                surface_carry,
                step_index,
                time_seconds + self._dt,
                self._surface_labels,
                params,
                self._surface_static_inputs,
            )
            _update_state(next_state, full_raw, writes)

        next_carry = {
            "step_index": step_index + jnp.asarray(1, dtype=jnp.int32),
            "time_seconds": time_seconds + jnp.asarray(self._dt, dtype=jnp.float64),
            "ab_history": ab_history,
            "ab_len": ab_len,
            "cached": new_cached,
            "surface": surface_carry,
        }
        return next_state, next_carry


def build_jax_column_model(
    state,
    *,
    timestep,
    tendency_components=(),
    diagnostic_components=(),
    steppers=(),
    time_stepping="adams_bashforth",
    order=3,
    prescribed=(),
    threads=None,
    surface=None,
):
    """Compile components against ``state`` into a ``JaxColumnModel``."""
    del threads  # Ignored under JAX.
    require_x64()
    order = _validate_time_stepping(time_stepping, order)
    dt = float(getattr(timestep.total_seconds(), "value", timestep.total_seconds()))

    seen_counts = {}
    diagnostic_cs = translate(
        diagnostic_components, "diagnostic_components", state, dt, seen_counts=seen_counts
    )
    tendency_cs = translate(
        tendency_components, "tendency_components", state, dt, seen_counts=seen_counts
    )
    stepper_cs = translate(
        steppers, "steppers", state, dt, seen_counts=seen_counts
    )
    all_entries = diagnostic_cs + tendency_cs + stepper_cs
    _check_duplicate_diagnostics(all_entries)
    for entry in all_entries:
        check_jax_time(entry.component, state["time"])

    raw_np, specs = _collect_initial_raw(all_entries, state)
    declared_dtypes = _declared_dtypes(all_entries)
    for name, dtype in declared_dtypes.items():
        if name in raw_np and name not in state:
            raw_np[name] = raw_np[name].astype(dtype, copy=False)
    backend = sympl.get_backend()

    raw_surface = None
    surface_labels = {}
    if surface is not None:
        raw_surface = SurfaceCoupler.build(surface, state, dt, xp=jnp, extra_specs=specs)
        _attach_surface_raw(raw_np, specs, raw_surface, backend)
        surface_labels = {
            s.name: _assign_label(s.model, seen_counts) for s in raw_surface.active}

    prescribed_values = _collect_prescribed(raw_np, state, prescribed)
    params = extract_jax_params(all_entries, surfaces=[
        (surface_labels[s.name], s.model) for s in (raw_surface.active if raw_surface else ())
    ])
    entry_static_inputs = _build_entry_static_inputs(all_entries, raw_np)
    surface_static_inputs = _build_surface_static_inputs(raw_surface, raw_np)
    static_fields, static_specs = _collect_static_fields(state, raw_np, backend)
    traced_state, static_raw = split_static_and_traced(raw_np)

    return JaxColumnModel(
        traced_state,
        static_raw,
        specs,
        state["time"],
        timestep,
        diagnostic_cs,
        tendency_cs,
        stepper_cs,
        order,
        prescribed_values,
        surface=raw_surface,
        surface_labels=surface_labels,
        params=params,
        entry_static_inputs=entry_static_inputs,
        surface_static_inputs=surface_static_inputs,
        static_fields=static_fields,
        static_specs=static_specs,
    )
