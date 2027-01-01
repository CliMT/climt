"""A column model stepped on raw arrays: compiled components composed into one step.

``build_column_model`` compiles every component once against an example
state; ``ColumnModel.step`` then reproduces one iteration of the sympl loop
of ``examples/gmd_radiative_convective_unyt.py`` using only NumPy:

1. diagnostic components on state *n*, outputs written into the state;
2. tendency components on state *n*, tendencies of one quantity summed in
   component order;
3. the time-stepping update (Euler or Adams-Bashforth with sympl's
   coefficients and start-up at lower order) of every quantity with a
   tendency, then the tendency components' diagnostics written. Their
   precipitation (``PRECIPITATION``) is written with the weights of the
   tendencies, unlike sympl's: it is the water the air lost in the step;
4. each stepper in order: its diagnostics, then its outputs, written;
5. prescribed quantities reset to their build-time values; time advanced.
"""
import contextlib
import copy
import warnings
from datetime import timedelta

import numpy as np
import sympl

from .compile import ArraySpec, CompileError, build_array_plan, compile_component
from .fortran import openmp_modules
from .parameters import PARALLEL_MIN_COLUMNS, with_parameters
from .schedule import GROUP_KINDS, ScheduledComponent, call_scheduled, translate
from .surface_coupling import SurfaceCoupler

__all__ = ("ColumnModel", "RunResult", "Scenarios", "build_column_model")


def _is_output_plan(outputs):
    """A ``climt.io.OutputPlan``, detected by duck typing so ``climt._core``
    never imports ``climt.io``."""
    return callable(getattr(outputs, "stretches", None))


def steps_until(time, end_time, timestep):
    """The number of steps of ``timestep`` from ``time`` to ``end_time``.

    Raises ``ValueError`` unless ``end_time - time`` is a whole number of steps;
    the result is negative or zero when ``end_time`` is not after ``time``."""
    plain = timedelta(days=timestep.days, seconds=timestep.seconds,
                      microseconds=timestep.microseconds)
    n, rem = divmod(end_time - time, plain)
    if rem != timedelta(0):
        raise ValueError(
            "run_until({}): the model is at {}, and {} is not a whole number of time "
            "steps of {}".format(end_time, time, end_time - time, plain))
    return int(n)


def check_checkpoint_state(saved, state):
    """Refuse a checkpoint whose state does not have this model's names and shapes."""
    missing = sorted(set(state) - set(saved))
    extra = sorted(set(saved) - set(state))
    if missing or extra:
        raise ValueError(
            "the checkpoint's state does not match this model's state: missing {}, "
            "not in the model {}".format(missing, extra))
    for name, value in saved.items():
        if np.shape(value) != np.shape(state[name]):
            raise ValueError("the checkpoint's state has {} with shape {}, this model's "
                             "has shape {}".format(name, np.shape(value), np.shape(state[name])))


#: Diagnostics that say how much of the water a component takes out of the air
#: reaches the surface. Adams-Bashforth takes a weighted sum of the tendencies of
#: several steps from the air, so these get the same sum: otherwise the ground
#: receives other water than the air loses. Only those of tendency components; a
#: Stepper's own step is not extrapolated.
PRECIPITATION = ("convective_precipitation_rate", "stratiform_precipitation_rate",
                 "precipitation_amount", "snowfall_amount")

_TIME_STEPPING = ("euler", "adams_bashforth")
_BACKENDS = ("numba", "jax")


def _validate_time_stepping(time_stepping, order):
    if time_stepping not in _TIME_STEPPING:
        raise CompileError(
            "time_stepping {!r} is not supported; use one of {}".format(
                time_stepping, _TIME_STEPPING))
    if time_stepping == "euler":
        order = 1
    if isinstance(order, float) and order.is_integer():
        order = int(order)
    if (not isinstance(order, int) or isinstance(order, bool)
            or not 1 <= order <= 4):
        raise CompileError("Adams-Bashforth order must be an integer from 1 to 4, got {!r}"
                           .format(order))
    return order


def extrapolated_precipitation(tendency_entries, order):
    """Names in ``PRECIPITATION`` that the tendency components report, in their
    order; none at order 1, whose step takes the tendency as it is."""
    if order == 1:
        return ()
    return tuple(name for entry in tendency_entries for name in entry.compiled.diagnostics
                 if name in PRECIPITATION)


def _check_duplicate_diagnostics(all_entries):
    producer = {}
    for entry in all_entries:
        for name in entry.compiled.diagnostics:
            if name in producer:
                raise CompileError(
                    "diagnostic {} is produced by both {} and {}".format(
                        name, type(producer[name].component).__name__,
                        type(entry.component).__name__))
            producer[name] = entry


def _state_field_raw(state, name, backend):
    """``state[name]`` as a C-ordered array in its own units and dims, with its spec."""
    value = state[name]
    dims = tuple(backend.get_dims(value))
    shape = tuple(backend.get_shape(value))
    units = getattr(value, "attrs", {}).get("units", "")
    array = np.array(
        backend.get_array(value, name, units, list(dims), dict(zip(dims, shape))),
        order="C",
    )
    return array, ArraySpec(units=units, dims=dims, shape=shape)


def _collect_initial_raw(all_entries, state, extra_names=()):
    """Raw arrays and specs of every field the components read or write.

    ``extra_names`` are state fields no component reads but the caller needs
    (``build_gcm``'s dynamical-core fields), taken in the state's own units.
    """
    specs = {}
    raw = {}
    backend = sympl.get_backend()
    for entry in all_entries:
        c = entry.compiled
        for name, array in c.extract(state).items():
            if name not in raw:
                raw[name] = array
                specs[name] = c.inputs[name]
    for name in extra_names:
        if name not in raw:
            raw[name], specs[name] = _state_field_raw(state, name, backend)
    for entry in all_entries:
        c = entry.compiled
        if entry.time_differenced:
            for name, spec in c.outputs.items():
                if name not in raw:
                    raw[name] = np.array(
                        backend.get_array(
                            state[name], name, spec.units, list(spec.dims),
                            dict(zip(spec.dims, spec.shape))),
                        order="C")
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
                raise CompileError("{}: tendency of {}, which is not in the state".format(
                    type(entry.component).__name__, name))
    return raw, specs


def _static_units(value):
    attrs = getattr(value, "attrs", None)
    if isinstance(attrs, dict) and "units" in attrs:
        return attrs["units"]
    units = getattr(getattr(value, "data", None), "units", None)
    return None if units is None else str(units)


def _collect_static_fields(state, raw, backend):
    """Numeric quantities of ``state`` on the horizontal grid only (``latitude``,
    ``longitude`` ...) that no component reads or writes, as canonical arrays and
    their specs.  The model never changes them; output plans read them."""
    horizontal = set(_horizontal_dims(state))
    fields, specs = {}, {}
    for name, value in state.items():
        if name == "time" or name in raw:
            continue
        dims = tuple(backend.get_dims(value))
        units = _static_units(value)
        if not dims or not set(dims) <= horizontal or units is None:
            continue
        shape = tuple(backend.get_shape(value))
        array = np.array(backend.get_array(value, name, units, list(dims),
                                           dict(zip(dims, shape))))
        if not np.issubdtype(array.dtype, np.number):
            continue
        fields[name] = array
        specs[name] = ArraySpec(units, dims, shape)
    return fields, specs


def _attach_surface_raw(raw, specs, raw_surface, backend):
    for name, array in raw_surface.inputs.items():
        if name not in raw:
            raw[name] = array.copy()
            specs[name] = raw_surface.input_specs[name]
    for name, array in raw_surface.primed.items():
        if name not in raw:
            raw[name] = array.copy()
            specs[name] = raw_surface.primed_specs[name]
        else:
            from_spec = raw_surface.primed_specs[name]
            to_spec = specs[name]
            if from_spec == to_spec:
                raw[name] = array.copy()
            else:
                raw[name] = build_array_plan(name, from_spec, to_spec, backend).apply(
                    array, xp=np
                )
    for name, spec in raw_surface.output_specs.items():
        if name not in raw:
            raw[name] = raw_surface.initial_value(name)
            specs[name] = spec


def _collect_prescribed(raw, state, prescribed):
    prescribed_values = {}
    for name in prescribed:
        if name not in raw:
            if name not in state:
                raise CompileError("prescribed quantity {} is not in the state".format(name))
            raise CompileError(
                "prescribed quantity {} is not read or written by any component".format(name))
        prescribed_values[name] = raw[name].copy()
    return prescribed_values


def build_column_model(state, *, timestep, tendency_components=(), diagnostic_components=(),
                       steppers=(), time_stepping="adams_bashforth", order=3,
                       prescribed=(), scenarios=None, threads=None, surface=None,
                       backend="numba"):
    """Compile components against ``state`` into a ``ColumnModel`` or ``JaxColumnModel``.

    Parameters
    ----------
    state : dict
        Example state; its units and dimension order become the canonical form.
    timestep : datetime.timedelta or UnytTimeDelta
    tendency_components, diagnostic_components, steppers : sequence
        sympl components, applied as described in the module docstring.
    time_stepping : {"euler", "adams_bashforth"}
    order : int
        Adams-Bashforth order, 1 to 4. From order 2, the precipitation that the
        tendency components report (``PRECIPITATION``) is extrapolated with the
        weights of their tendencies, so that the surface gets the water the air
        loses in the step. Where rain stops suddenly this can be negative for a
        step or two: water goes back from the ground to the air.
    prescribed : sequence of str
        Quantities reset to their values in ``state`` after every step.
    scenarios : Scenarios, optional
        Many scenarios run as columns; see ``Scenarios``.
    threads : int, optional
        numba and RRTMG OpenMP threads used during ``run``. Default: 1 below
        ``PARALLEL_MIN_COLUMNS`` columns, else ``numba.config.NUMBA_NUM_THREADS``.
        Ignored without numba or under JAX.
    surface : CoupledSurface, optional
        List-form ``CoupledSurface([Surface(...)])``, run after the steppers and
        the prescribed reset. The sympl loop calls the surface after advancing
        the time; the builders call it before, but count its coupling
        boundaries from the end of the step, so both step it on the same calls.
    backend : {"numba", "jax"}, optional
        Default ``"numba"``. Passing ``"jax"`` lazily imports
        ``climt._core.column_model_jax`` and returns a ``JaxColumnModel``.

    Raises
    ------
    CompileError
        For any unsupported component, backend or configuration.
    """
    if backend not in _BACKENDS:
        raise CompileError(
            "unknown backend {!r}; use one of {}".format(backend, _BACKENDS))
    if backend == "jax":
        if scenarios is not None:
            raise CompileError(
                "scenarios are not supported with backend='jax'; "
                "run ensembles with jax.vmap over params")
        from .column_model_jax import build_jax_column_model
        return build_jax_column_model(
            state,
            timestep=timestep,
            tendency_components=tendency_components,
            diagnostic_components=diagnostic_components,
            steppers=steppers,
            time_stepping=time_stepping,
            order=order,
            prescribed=prescribed,
            threads=threads,
            surface=surface,
        )

    order = _validate_time_stepping(time_stepping, order)

    columns = None
    grouped = {}
    if scenarios is not None:
        for component in (list(diagnostic_components) + list(tendency_components)
                          + list(steppers)):
            if getattr(component, "couples_columns", False):
                raise CompileError(
                    "{} couples neighbouring columns; it cannot be used with scenarios, "
                    "whose columns are independent copies".format(type(component).__name__))
        for entry in getattr(surface, "_entries", ()):
            if getattr(entry.model, "couples_columns", False):
                raise CompileError(
                    "{} couples neighbouring columns; it cannot be used with scenarios, "
                    "whose columns are independent copies".format(type(entry.model).__name__))
        state, columns = _scenario_state(state, scenarios.n)
        replace, grouped = _resolve_parameters(scenarios)
        diagnostic_components = [replace.get(id(c), c) for c in diagnostic_components]
        tendency_components = [replace.get(id(c), c) for c in tendency_components]
        steppers = [replace.get(id(c), c) for c in steppers]

    dt = float(getattr(timestep.total_seconds(), "value", timestep.total_seconds()))
    groups = (
        (diagnostic_components, "diagnostic_components"),
        (tendency_components, "tendency_components"),
        (steppers, "steppers"),
    )
    seen_counts = {}
    scheduled = []
    for components, label in groups:
        group = []
        for component in components:
            if id(component) in grouped:
                gc = _GroupedComponent(component, grouped[id(component)], state, columns)
                kind = "tendency" if gc.kind == "implicit" else gc.kind
                if kind != GROUP_KINDS[label]:
                    raise CompileError("{}: a {} component cannot be given in {}".format(
                        type(component).__name__, kind, label))
                name = type(component).__name__
                count = seen_counts.get(name, 0) + 1
                seen_counts[name] = count
                entry_label = name if count == 1 else "{}_{}".format(name, count)
                group.append(ScheduledComponent(
                    compiled=gc, kind=kind, every=1, time_differenced=False,
                    label=entry_label, component=component))
            else:
                group.extend(translate([component], label, state, dt, seen_counts=seen_counts))
        scheduled.append(group)
    diagnostic_cs, tendency_cs, stepper_cs = scheduled

    all_entries = diagnostic_cs + tendency_cs + stepper_cs
    _check_duplicate_diagnostics(all_entries)

    raw, specs = _collect_initial_raw(all_entries, state)
    sympl_backend = sympl.get_backend()

    if scenarios is not None:
        for name, value in scenarios.inputs.items():
            if name not in raw:
                raise ValueError(
                    "scenario input {} is not read or written by any component".format(name))
            value = _convert_input(name, value, specs[name].units)
            _set_columns(raw[name], specs[name].dims, columns, value, name)

    raw_surface = None
    if surface is not None:
        raw_surface = SurfaceCoupler.build(surface, state, dt, extra_specs=specs)
        _attach_surface_raw(raw, specs, raw_surface, sympl_backend)

    prescribed_values = _collect_prescribed(raw, state, prescribed)

    static_fields, static_specs = _collect_static_fields(state, raw, sympl_backend)
    model = ColumnModel(raw, specs, state["time"], timestep, diagnostic_cs, tendency_cs,
                        stepper_cs, order, prescribed_values, columns, surface=raw_surface,
                        static_fields=static_fields, static_specs=static_specs)
    model.threads = _choose_threads(state, threads)
    return model


def _numba():
    try:
        import numba
    except ImportError:
        return None
    return numba


def _openmp_modules():
    """Loaded Fortran extension modules that expose OpenMP thread controls."""
    return openmp_modules()


def _choose_threads(state, threads):
    """The numba thread count for ``run``; None without numba."""
    numba = _numba()
    if numba is None:
        return None
    available = numba.config.NUMBA_NUM_THREADS
    if threads is None:
        lengths = _dim_lengths(state)
        ncol = int(np.prod([lengths[d] for d in _horizontal_dims(state)]))
        return 1 if ncol < PARALLEL_MIN_COLUMNS else available
    if (not isinstance(threads, (int, np.integer)) or isinstance(threads, bool)
            or not 1 <= threads <= available):
        raise ValueError("threads must be an integer from 1 to {}, got {!r}"
                         .format(available, threads))
    return int(threads)


class RunResult(object):
    """Stored steps of ``ColumnModel.run``.

    Attributes
    ----------
    times : list of datetime
    arrays : dict
        ``{name: ndarray of shape (n_stored, *canonical shape)}``.
    specs : dict
        ``{name: ArraySpec}``.
    """

    def __init__(self, times, arrays, specs):
        self.times = times
        self.arrays = arrays
        self.specs = specs

    def to_xarray(self):
        """An ``xarray.Dataset`` with dims ``("time", *spec.dims)``; units in attrs."""
        import xarray as xr
        data_vars = {
            name: (("time",) + tuple(self.specs[name].dims), array,
                   {"units": self.specs[name].units})
            for name, array in self.arrays.items()
        }
        return xr.Dataset(data_vars, coords={"time": list(self.times)})


class ColumnModel(object):
    """A model stepped on raw canonical arrays; built by ``build_column_model``.

    Attributes
    ----------
    state : dict
        Raw arrays in canonical form of every quantity any component reads or writes.
    specs : dict
        ``{name: ArraySpec}`` of ``state``.
    static_fields, static_specs : dict
        Quantities of the build state on the horizontal grid only (``latitude``,
        ``longitude``) that no component reads or writes, and their specs; never
        stepped, read by output plans.
    time : datetime.datetime
    threads : int or None
        numba's thread count during ``run`` (restored afterwards); None without numba.
    """

    def __init__(self, state, specs, time, timestep, diagnostic_components,
                 tendency_components, steppers, order, prescribed, columns=None,
                 surface=None, static_fields=None, static_specs=None):
        self.state = state
        self.specs = specs
        self.static_fields = dict(static_fields or {})
        self.static_specs = dict(static_specs or {})
        self.time = time
        self._timestep = timestep
        # UnytTimeDelta.total_seconds() is a unyt quantity in s: keep a float.
        self._dt = float(getattr(timestep.total_seconds(), "value", timestep.total_seconds()))
        self._diagnostic_components = diagnostic_components
        self._tendency_components = tendency_components
        self._steppers = steppers
        self._order = order
        self._precipitation = extrapolated_precipitation(tendency_components, order)
        self._prescribed = prescribed
        self._history = []
        self._cached = {}
        self.step_index = 0
        # (horizontal dims, their lengths) when built with scenarios.
        self._columns = columns
        self._surface = surface
        self._surface_carry = surface.initial_carry() if surface is not None else None
        # numba threads during run; None without numba.
        self.threads = None

    def _call(self, entry, state, dt, time):
        if entry.every == 1:
            return call_scheduled(entry, state, dt, time=time)
        if self.step_index % entry.every == 0:
            result = call_scheduled(entry, state, dt, time=time)
            self._cached[entry.label] = result
            return result
        return self._cached[entry.label]

    def step(self):
        """Advance the model one timestep, in place."""
        state = self.state
        dt = self._dt
        time = self.time

        for entry in self._diagnostic_components:
            _, diagnostics = self._call(entry, state, dt, time)
            state.update(diagnostics)

        tendencies = {}
        tendency_diagnostics = {}
        for entry in self._tendency_components:
            tnd, diagnostics = self._call(entry, state, dt, time)
            for name, value in tnd.items():
                if name in tendencies:
                    tendencies[name] += value
                else:
                    tendencies[name] = value.copy()
            tendency_diagnostics.update(diagnostics)

        if self._tendency_components:
            for name in self._precipitation:
                tendencies[name] = tendency_diagnostics.pop(name)
            self._history.append(tendencies)
            state.update(self._update(state, self._history, dt))
            if len(self._history) == self._order:
                self._history.pop(0)
        state.update(tendency_diagnostics)

        for entry in self._steppers:
            diagnostics, outputs = self._call(entry, state, dt, time)
            state.update(diagnostics)
            state.update(outputs)

        for name, value in self._prescribed.items():
            state[name] = value.copy()
        if self._surface is not None:
            writes, self._surface_carry = self._surface.update(
                state, self._surface_carry, self._surface.boundaries(self.step_index),
                xp=np, step_index=self.step_index)
            state.update(writes)
        self.time = self.time + self._timestep
        self.step_index += 1

    def _update(self, state, history, dt):
        # The expressions of sympl/_components/timesteppers.py, in its order.
        order = min(self._order, len(history))
        t = history
        new = {}
        for key in t[0]:
            if order == 1:
                rate = t[-1][key]
            elif order == 2:
                rate = 1.5 * t[-1][key] - 0.5 * t[-2][key]
            elif order == 3:
                rate = 23. / 12 * t[-1][key] - 4. / 3 * t[-2][key] + 5. / 12 * t[-3][key]
            else:
                rate = (55. / 24 * t[-1][key] - 59. / 24 * t[-2][key]
                        + 37. / 24 * t[-3][key] - 3. / 8 * t[-4][key])
            new[key] = rate if key in self._precipitation else state[key] + dt * rate
        return new

    def run(self, n_steps, output_every=1, outputs=None):
        """Step ``n_steps`` times.

        ``outputs`` is a list of the quantities to store every
        ``output_every``-th step (default: all of ``state``), returned as a
        ``RunResult``; or a ``climt.io.OutputPlan``, which receives every step
        and writes its own output, and then ``run`` returns None.  A plan made
        with ``resume=`` first restores the model from its checkpoint and then
        runs ``n_steps`` more steps; to stop at a given time whether or not the
        run resumes, use ``run_until``.
        """
        if (not isinstance(n_steps, (int, np.integer)) or isinstance(n_steps, bool)
                or n_steps < 0):
            raise ValueError("n_steps must be a non-negative integer, got {!r}".format(n_steps))
        if (not isinstance(output_every, (int, np.integer)) or isinstance(output_every, bool)
                or output_every < 1):
            raise ValueError("output_every must be a positive integer, got {!r}"
                             .format(output_every))
        if _is_output_plan(outputs):
            if output_every != 1:
                raise ValueError("output_every does not apply to an OutputPlan; give each "
                                 "output its own schedule")
            self._bind_plan(outputs)
            with self._run_threads(), outputs.running(self):
                self._run_plan(outputs, n_steps)
            return None
        names = list(self.state) if outputs is None else list(outputs)
        for name in names:
            if name not in self.state:
                raise KeyError("{} is not in the model state".format(name))
        times = []
        stored = {name: [] for name in names}
        with self._run_threads():
            for i in range(n_steps):
                self.step()
                if (i + 1) % output_every == 0:
                    times.append(self.time)
                    for name in names:
                        stored[name].append(np.array(self.state[name]))
        arrays = {
            name: (np.stack(values) if values
                   else np.empty((0,) + self.specs[name].shape))
            for name, values in stored.items()
        }
        return RunResult(times, arrays, {name: self.specs[name] for name in names})

    def run_until(self, end_time, output_every=1, outputs=None):
        """Step until ``self.time == end_time``; as ``run`` otherwise.

        ``end_time - self.time`` must be a whole number of steps
        (``ValueError`` otherwise); if it is not positive, nothing happens and
        the result is None.  With an ``OutputPlan`` made with ``resume=``, the
        model is first restored from the plan's checkpoint, so the same call
        finishes an interrupted run when it is repeated.
        """
        if _is_output_plan(outputs) and outputs.resume_pending:
            self._bind_plan(outputs)
        n_steps = steps_until(self.time, end_time, self._timestep)
        if n_steps <= 0:
            return None
        return self.run(n_steps, output_every=output_every, outputs=outputs)

    def checkpoint(self):
        """Everything a continued run needs to repeat an uninterrupted one bit for
        bit: the state, time, step index, Adams-Bashforth history, the cached
        outputs of scheduled components and the surface carry.

        A deep copy (numpy arrays and Python values, picklable) that shares no
        array with the live model; arrays shared inside the model (a cached
        output that is also in the state) stay shared inside the copy.
        """
        return copy.deepcopy({
            "state": self.state,
            "time": self.time,
            "step_index": self.step_index,
            "history": self._history,
            "cached": self._cached,
            "surface_carry": self._surface_carry,
        })

    def restore(self, checkpoint):
        """Continue from ``checkpoint`` (from ``checkpoint()`` on a model built the
        same way); ``checkpoint`` is copied, not kept."""
        check_checkpoint_state(checkpoint["state"], self.state)
        saved = copy.deepcopy(checkpoint)
        for name in self._precipitation:
            if any(name not in step for step in saved["history"]):
                raise ValueError(
                    "the checkpoint's Adams-Bashforth history has no {}: it was written before "
                    "climt extrapolated precipitation with the tendencies".format(name))
        self.state.clear()
        self.state.update(saved["state"])
        self.time = saved["time"]
        self.step_index = int(saved["step_index"])
        self._history = list(saved["history"])
        self._cached = dict(saved["cached"])
        self._surface_carry = saved["surface_carry"]

    def _bind_plan(self, plan):
        plan.bind({**self.static_specs, **self.specs}, self.time, self._timestep,
                  self.step_index, np, fields={**self.static_fields, **self.state},
                  model=self)

    def _run_plan(self, plan, n_steps):
        """Step in Python; the plan advances in numpy after every step."""
        for stretch in plan.stretches(self.time, self.step_index, n_steps):
            samples = {}
            for _ in range(stretch.n_steps):
                self.step()
                fields = {**self.static_fields, **self.state}
                carries = plan.device_step(plan.carries, fields, self.step_index, np)
                plan.host_step(samples, fields, self.step_index, self.time, np, carries)
                plan.stepped(carries)
            emitted, plan.carries = plan.device_emit(plan.carries, fields,
                                                     stretch.emits, np)
            plan.at_cut(stretch, emitted, samples, self)

    @contextlib.contextmanager
    def _run_threads(self):
        """numba and OpenMP threads set to ``self.threads``, restored on exit."""
        numba = _numba() if self.threads is not None else None
        if numba is not None:
            previous = numba.get_num_threads()
            numba.set_num_threads(self.threads)
        omp_modules = _openmp_modules() if self.threads is not None else ()
        previous_omp = [(mod, mod.get_max_threads()) for mod in omp_modules]
        for mod in omp_modules:
            mod.set_num_threads(self.threads)
        try:
            yield
        finally:
            for mod, prev in reversed(previous_omp):
                mod.set_num_threads(prev)
            if numba is not None:
                numba.set_num_threads(previous)

    def to_state(self, scenario=None):
        """The current state as quantities of the active sympl backend.

        With ``scenario=i``, only column ``i`` (as a one-column state).
        """
        backend = sympl.get_backend()
        out = {"time": self.time}
        for name, array in self.state.items():
            spec = self.specs[name]
            if scenario is not None:
                array = _get_column(array, spec.dims, self._columns, scenario)
            out[name] = backend.create_quantity(
                np.array(array), name=name, units=spec.units, dims=spec.dims)
        return out


class Scenarios(object):
    """Many single-column scenarios, run as the columns of one model.

    Parameters
    ----------
    n : int
        Number of scenarios.
    inputs : dict, optional
        ``{quantity name: array}``, of shape
        ``(n,)`` (one value per scenario, broadcast over the quantity's other
        dims) or ``(n, *quantity shape without its horizontal dims)``. A plain
        array is in the example state's units; an array carrying units (a unyt
        array, or a ``DataArray`` with a ``units`` attribute) is converted to
        them at build time.
    parameters : dict, optional
        ``{(component, name): array of shape (n,)}``; ``name`` is in
        ``type(component).per_column_parameters`` or
        ``type(component).grouped_parameters``. Values are plain numbers in
        the component's own units; a value carrying units is refused.

    Raises
    ------
    ValueError
        For an array of the wrong length or shape; names the quantity or parameter.
    """

    def __init__(self, n, inputs=None, parameters=None):
        if not isinstance(n, (int, np.integer)) or n < 1:
            raise ValueError("the number of scenarios must be a positive integer, got {!r}"
                             .format(n))
        self.n = int(n)
        self.inputs = {}
        for name, value in (inputs or {}).items():
            units = _units_of(value)
            if units is None:
                value = np.array(value)
            else:
                value = _WithUnits(np.array(_magnitude(value), dtype=float), units)
            if value.ndim == 0 or value.shape[0] != self.n:
                raise ValueError(
                    "scenario input {} has shape {}; expected ({}, ...)".format(
                        name, value.shape, self.n))
            self.inputs[name] = value
        self.parameters = {}
        for key, value in (parameters or {}).items():
            component, name = key
            if _units_of(value) is not None:
                raise ValueError(
                    "scenario parameter {} of {} carries units; give plain numbers in the "
                    "component's own units".format(name, type(component).__name__))
            value = np.array(value, dtype=np.float64)
            if value.shape != (self.n,):
                raise ValueError(
                    "scenario parameter {} of {} has shape {}; expected ({},)".format(
                        name, type(component).__name__, value.shape, self.n))
            self.parameters[key] = value


def _units_of(value):
    """The units string ``value`` carries, or None."""
    if hasattr(value, "units"):
        return str(value.units)
    attrs = getattr(value, "attrs", None)
    if isinstance(attrs, dict) and "units" in attrs:
        return attrs["units"]
    return None


def _magnitude(value):
    """The plain numbers of a value carrying units (pint, unyt or DataArray)."""
    if hasattr(value, "magnitude"):
        return value.magnitude
    if hasattr(value, "units"):
        return np.asarray(value)
    return value.values


class _WithUnits(object):
    """A scenario input array (a copy) with the units it was given in."""

    def __init__(self, array, units):
        self.array = array
        self.units = units
        self.shape = array.shape
        self.ndim = array.ndim


def _convert_input(name, value, to_units):
    """``value`` as a plain array in ``to_units``, converted by the active backend."""
    if not isinstance(value, _WithUnits):
        return value
    backend = sympl.get_backend()
    flat = value.array.reshape(-1)
    dim = "_scenario_values"
    try:
        quantity = backend.create_quantity(flat, name, value.units, (dim,))
        out = np.array(backend.get_array(quantity, name, to_units, [dim], {dim: flat.size}),
                       dtype=float)
    except Exception as err:
        raise ValueError("scenario input {}: cannot convert {!r} to {!r}: {}".format(
            name, value.units, to_units, err)) from err
    return out.reshape(value.shape)


def _horizontal_dims(state):
    for name in ("latitude", "longitude"):
        if name in state:
            return tuple(sympl.get_backend().get_dims(state[name]))
    dims = set()
    for name, value in state.items():
        if name != "time":
            dims.update(sympl.get_backend().get_dims(value))
    return tuple(d for d in ("lat", "lon") if d in dims)


def _dim_lengths(state):
    backend = sympl.get_backend()
    lengths = {}
    for name, value in state.items():
        if name != "time":
            lengths.update(zip(backend.get_dims(value), backend.get_shape(value)))
    return lengths


def _map_quantities(state, dim, function):
    """A copy of ``state`` with ``function(array, axis)`` applied along ``dim``."""
    backend = sympl.get_backend()
    out = {}
    for name, value in state.items():
        dims = tuple(backend.get_dims(value)) if name != "time" else ()
        if dim not in dims:
            out[name] = value
            continue
        units = getattr(value, "attrs", {}).get("units")
        array = np.asarray(backend.get_array(
            value, name, units, list(dims), dict(zip(dims, backend.get_shape(value)))))
        out[name] = backend.create_quantity(
            function(array, dims.index(dim)), name=name, units=units, dims=dims)
    return out


def _scenario_state(state, n):
    """The state to compile on, and (horizontal dims, their lengths)."""
    horizontal = _horizontal_dims(state)
    lengths = _dim_lengths(state)
    shape = tuple(lengths[d] for d in horizontal)
    ncol = int(np.prod(shape)) if shape else 1
    if ncol == n:
        return state, (horizontal, shape)
    if ncol == 1:
        if "lon" not in horizontal:
            raise ValueError("cannot expand the state to {} scenarios: it has no lon dim"
                             .format(n))
        state = _map_quantities(state, "lon", lambda a, axis: np.repeat(a, n, axis=axis))
        shape = tuple(n if d == "lon" else 1 for d in horizontal)
        return state, (horizontal, shape)
    raise ValueError("{} scenarios, but the state has {} columns".format(n, ncol))


def _resolve_parameters(scenarios):
    """``({id: component with per-column values}, {id: {attribute: values}})``."""
    by_component = {}
    for (component, name), value in scenarios.parameters.items():
        by_component.setdefault(id(component), (component, {}))[1][name] = value
    replace = {}
    grouped = {}
    for key, (component, values) in by_component.items():
        cls = type(component)
        per_column = tuple(getattr(cls, "per_column_parameters", ()))
        group_names = dict(getattr(cls, "grouped_parameters", {}))
        column_values = {}
        if (any(n in group_names for n in values)
                and any(n in per_column and n not in group_names for n in values)):
            raise CompileError("{}: grouped and per-column scenario parameters on one "
                               "component are not supported".format(cls.__name__))
        for name, value in values.items():
            if name in group_names:
                grouped.setdefault(key, {})[group_names[name]] = value
            elif name in per_column:
                column_values[name] = value
            else:
                raise CompileError(
                    "{} does not declare {!r} as a per-scenario parameter; declared: {}"
                    .format(cls.__name__, name,
                            ", ".join(per_column + tuple(group_names)) or "none"))
        new = component
        if column_values:
            new = with_parameters(component, column_values, scenarios.n)
        replace[key] = new
        if key in grouped:
            grouped[id(new)] = grouped.pop(key)
    return replace, grouped


def _column_axes(dims, columns):
    horizontal, _ = columns
    return [dims.index(d) for d in horizontal if d in dims]


def _set_columns(array, dims, columns, value, name):
    """Write per-scenario ``value`` into the canonical ``array``, in place."""
    horizontal, shape = columns
    dims = tuple(dims)
    if not all(d in dims for d in horizontal):
        raise ValueError("scenario input {} has no column dims {}".format(name, horizontal))
    axes = _column_axes(dims, columns)
    view = np.moveaxis(array, axes, list(range(len(axes))))
    rest = view.shape[len(axes):]
    if value.shape == (value.shape[0],):
        value = value.reshape(shape + (1,) * len(rest))
    elif value.shape == (value.shape[0],) + rest:
        value = value.reshape(shape + rest)
    else:
        raise ValueError(
            "scenario input {} has shape {}; expected ({},) or ({}, {})".format(
                name, value.shape, value.shape[0], value.shape[0],
                ", ".join(str(r) for r in rest)))
    view[...] = value


def _get_column(array, dims, columns, scenario):
    """Column ``scenario`` of a canonical array, keeping its column dims (length 1)."""
    horizontal, shape = columns
    index = np.unravel_index(scenario, shape)
    out = array
    for d, i in zip(horizontal, index):
        if d in dims:
            axis = tuple(dims).index(d)
            out = np.take(out, [i], axis=axis)
    return np.array(out)


class _GroupedComponent(object):
    """A component called once per group of columns sharing grouped-parameter values.

    Behaves as a ``CompiledComponent`` on the full canonical state.
    """

    def __init__(self, component, values, state, columns):
        horizontal, shape = columns
        varying = [d for d, length in zip(horizontal, shape) if length > 1]
        name = type(component).__name__
        if len(varying) > 1:
            raise CompileError(
                "{}: grouped parameters need the scenarios along one horizontal dim, "
                "but they span {}".format(name, varying))
        self.dim = varying[0] if varying else horizontal[-1]
        attributes = sorted(values)
        keys = list(zip(*(values[a] for a in attributes)))
        order = []
        members = {}
        for i, key in enumerate(keys):
            if key not in members:
                members[key] = []
                order.append(key)
            members[key].append(i)
        if len(order) > 1:
            warnings.warn("{}: grouped parameters {} split the scenarios into {} groups; "
                          "the component is called once per group".format(
                              name, ", ".join(attributes), len(order)), UserWarning)
        self._groups = []
        for key in order:
            indices = np.array(members[key])
            copied = copy.copy(component)
            for attribute, value in zip(attributes, key):
                setattr(copied, attribute, float(value))
            substate = _map_quantities(
                state, self.dim, lambda a, axis: np.take(a, indices, axis=axis))
            self._groups.append((indices, compile_component(copied, substate)))
        first = copy.copy(component)
        for attribute, value in zip(attributes, order[0]):
            setattr(first, attribute, float(value))
        full = compile_component(first, state)
        self.component = component
        self.kind = full.kind
        self.takes_timestep = full.takes_timestep
        self.inputs = full.inputs
        self.tendencies = full.tendencies
        self.diagnostics = full.diagnostics
        self.outputs = full.outputs
        self.extract = full.extract
        # Specs of (first, second) of what __call__ returns.
        if self.kind == "stepper":
            self._specs = (full.diagnostics, full.outputs)
        else:
            self._specs = (full.tendencies, full.diagnostics)

    def __call__(self, raw, timestep=None, time=None, xp=np):
        results = ({}, {})
        for indices, c in self._groups:
            sub = {}
            for name, spec in c.inputs.items():
                if self.dim in spec.dims:
                    sub[name] = np.take(raw[name], indices, axis=spec.dims.index(self.dim))
                else:
                    sub[name] = raw[name]
            returned = c(sub, timestep=timestep, time=time, xp=xp)
            for out, arrays, specs in zip(results, returned, self._specs):
                for name, array in arrays.items():
                    spec = specs[name]
                    if self.dim not in spec.dims:
                        out.setdefault(name, array)
                        continue
                    if name not in out:
                        out[name] = np.empty(spec.shape, dtype=np.asarray(array).dtype)
                    axis = spec.dims.index(self.dim)
                    np.moveaxis(out[name], axis, 0)[indices] = np.moveaxis(array, axis, 0)
        return results
