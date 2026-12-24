"""``PlanMonitor``: an ``OutputPlan`` driven from a plain sympl loop.

Each ``store(state)`` call is one model step: ``state`` is the state after the
step.  The first call binds the plan with start time ``state["time"] -
timestep``; the units and dimension order of that first state become the
plan's specs, and every later state is converted to them by the active sympl
backend (``DataArray`` and ``UnytStateContainer`` alike), so values reach the
store in the state's own units.  Only the fields the plan reads are converted.

The monitor cuts where a built model would: at every emit time and at least
once per ``max_stretch``, so a loop and a built model with the same plan write
the same store.  A loop that stops between cuts leaves steps in the carries
and host samples in the monitor; ``plan.close()`` hands them to the plan with
:meth:`PlanMonitor.flush`, so its checkpoint and partial periods are at the
loop's last time.
"""
import numpy as np
import sympl

from climt._core.compile import ArraySpec
from climt.io.plan import Stretch, _plain


def _units(value):
    attrs = getattr(value, "attrs", None)
    if isinstance(attrs, dict) and "units" in attrs:
        return attrs["units"]
    units = getattr(getattr(value, "data", None), "units", None)
    return "" if units is None else str(units)


def _specs_of(state, backend):
    return {name: ArraySpec(_units(value), tuple(backend.get_dims(value)),
                            tuple(backend.get_shape(value)))
            for name, value in state.items() if name != "time"}


class PlanMonitor(sympl.Monitor):
    """A ``sympl.Monitor`` for ``plan``; call ``store(state)`` after every step.

    Made by ``plan.monitor(timestep)``; the plan keeps the newest monitor made
    for it and flushes it at ``close``."""

    def __init__(self, plan, timestep):
        self.plan = plan
        plan.attach_monitor(self)
        self.timestep = _plain(timestep)
        self._specs = None
        self._names = ()
        self._time = None
        self._step_index = 0
        self._stretch = None
        self._left = 0
        self._samples = {}
        self._max_steps = max(1, plan.max_stretch // self.timestep)

    def _fields(self, state, backend):
        out = {}
        for name in self._names:
            spec = self._specs[name]
            out[name] = np.asarray(backend.get_array(
                state[name], name, spec.units, list(spec.dims),
                dict(zip(spec.dims, spec.shape))))
        return out

    def store(self, state):
        plan = self.plan
        backend = sympl.get_backend()
        time = state["time"]
        if self._specs is None:
            specs = _specs_of(state, backend)
            start = time - self.timestep
            self._specs = specs
            self._names = tuple(n for n in plan.required_fields() if n in specs)
            fields = self._fields(state, backend)
            try:
                plan.bind(specs, start, self.timestep, self._step_index, np, fields=fields)
            except BaseException:
                self._specs = None
                raise
            self._time = start
        else:
            if time != self._time + self.timestep:
                raise ValueError(
                    f"PlanMonitor expects one call per time step of {self.timestep}: "
                    f"the previous state was at {self._time}, this one is at {time}")
            fields = self._fields(state, backend)

        if self._left == 0:
            self._stretch = plan.stretches(self._time, self._step_index, self._max_steps)[0]
            self._left = self._stretch.n_steps
        self._time = time
        self._step_index += 1
        self._left -= 1
        # Host samples first: if device_step raises, the plan's step count
        # (device_step counts) falls behind the monitor's and flush drops them.
        # For the same reason the windows' carries reach the plan only with
        # device_step's.
        carries = plan.filter_step(plan.carries, fields, self._step_index, np)
        plan.host_step(self._samples, fields, self._step_index, time, np, carries)
        plan.carries = plan.device_step(carries, fields, self._step_index, np)
        if self._left == 0:
            emitted, plan.carries = plan.device_emit(plan.carries, fields,
                                                     self._stretch.emits, np)
            samples, self._samples = self._samples, {}
            plan.at_cut(self._stretch, emitted, samples, None)

    def flush(self):
        """Hand the plan the steps since its last cut, as a cut at the current
        time that emits nothing: the plan's time becomes the loop's, and the
        host samples held here go to the worker.  Nothing happens at a cut, or
        after a ``store`` call that raised before the plan counted its step (the
        carries are not at the loop's time; ``close`` then sees that).
        ``plan.close()`` calls it."""
        if self._left == 0:
            return
        n_steps = self._stretch.n_steps - self._left
        samples, self._samples = self._samples, {}
        self._left, self._stretch = 0, None
        if self.plan.steps_since_cut != n_steps:
            return
        stretch = Stretch(n_steps, self._time, (), False,
                          {name: len(v) for name, v in samples.items()})
        self.plan.at_cut(stretch, {}, samples, None)
