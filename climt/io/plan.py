"""``OutputPlan``: one declaration of what a run writes, used by every builder.

A plan holds the analyses, their carries and the store.  A builder drives it
through the builder protocol only:

``fields`` is always ``{**static_fields, **state}`` and ``specs`` likewise
(static fields: coordinates such as ``latitude`` that no component steps).

``bind(specs, start_time, timestep, step_index, xp, fields=None)``
    Once per ``run`` call, before the first step.  The first call checks every
    schedule and field, records the epoch (the start time), sets
    ``plan.carries`` and opens the store.  A later call checks that the run
    continues where the previous one ended and keeps the carries.
``stretches(time, step_index, n_steps) -> list[Stretch]``
    The run cut at every emit time and at least once per ``max_stretch``.
``device_step(carries, fields, step_index, xp) -> carries``
    After every step, with the post-step ``step_index``; each analysis updates
    on its own sample schedule (:meth:`OutputPlan._gated_update`).
``device_emit(carries, fields, names, xp) -> (emitted, carries)``
    At the end of a stretch, for the analyses named in ``Stretch.emits``.
``host_fields(fields, xp)``
    The transformed copies each host analysis receives.
``at_cut(stretch, emitted, host_samples, model)``
    Emits to the store, host samples and emits to the worker, then drain,
    re-raise a worker error, commit.

The builder keeps ``plan.carries`` current (assign the carries returned by
``device_step`` and ``device_emit`` back to it), so a plan spans any number of
``run`` calls and a checkpoint can read the carries at a cut.

Sampling: a sample belongs to the period that contains the end of its step.
An analysis with ``sample=Every(k dt)`` samples after the steps that end on a
multiple of its period, counted from 00:00 of the epoch's date (from
``timedelta(0)`` for elapsed time), as emits are.  The first period of every
analysis starts at the first run's start time, so a run that starts mid-period
emits a partial first period with its true ``time_bnds`` and ``n_samples``.
"""
from datetime import datetime, timedelta
from pathlib import Path
from typing import NamedTuple

import numpy as np

from climt.io.analysis import Derived, Snapshot, check_unique_names
from climt.io.schedule import Every, _check_time, emit_times, plan_cuts


class Stretch(NamedTuple):
    """Steps run without a cut; ``host_samples`` counts each host analysis's
    samples in the stretch."""

    n_steps: int
    end_time: object
    emits: tuple
    checkpoint: bool
    host_samples: dict


def _plain(timestep):
    """A plain ``timedelta`` (``UnytTimeDelta.total_seconds`` returns a quantity)."""
    return timedelta(days=timestep.days, seconds=timestep.seconds,
                     microseconds=timestep.microseconds)


def _fmt_dt(timestep):
    return f"{timestep.total_seconds() / 60:g} min"


class OutputPlan:
    """What a run writes, and where.

    Parameters
    ----------
    root : path or None
        The run store's directory, or None to keep emitted output in memory, in
        ``plan.results``: ``{name: [(time, (start, end), arrays), ...]}``.
    analyses : sequence
        Device analyses (``Snapshot``, ``TimeMean`` ...) and host analyses.
    resume : None
        Restarting from a checkpoint is not supported yet.
    max_stretch : timedelta
        The longest run between two cuts (default one day); each cut commits
        the store.
    host_queue : int
        Bound of the host worker's queue; a full queue makes the model wait.

    Notes
    -----
    Output written by ``close(emit_partial=True)`` covers the open period up to
    the current time; ``Snapshot`` has no open period and writes nothing then.
    A snapshot is instantaneous: its group has no ``time_bnds``, and its
    in-memory results have bounds None.
    """

    def __init__(self, root, analyses, *, resume=None, max_stretch=timedelta(days=1),
                 host_queue=4):
        if resume is not None:
            raise NotImplementedError("resuming an OutputPlan is not supported yet")
        self.root = None if root is None else Path(root)
        self.analyses = tuple(analyses)
        check_unique_names(self.analyses)
        for a in self.analyses:
            if a.on not in ("device", "host"):
                raise NotImplementedError(
                    f"{a.name}: analyses run on {a.on!r} are not supported yet")
        self.device = tuple(a for a in self.analyses if a.on == "device")
        self.host = tuple(a for a in self.analyses if a.on == "host")
        self.max_stretch = max_stretch
        self.host_queue = host_queue
        self.results = (None if root is not None
                        else {a.name: [] for a in self.device + self.host})
        self.carries = None
        self.store = None
        self.epoch = None
        self._worker = None
        self._bound = False
        self._closed = False

    # -- declaration ---------------------------------------------------------
    def signature(self):
        """The analyses' signatures, in order; a resumed store must match it."""
        return tuple(a.signature() for a in self.analyses)

    def required_fields(self):
        """Every model field the plan reads, including ``Derived`` inputs and
        what the transforms need (``air_pressure``, ``latitude``)."""
        names = []
        for a in self.device + self.host:
            for _, needed in self._needs(a):
                names.append(needed)
        return tuple(dict.fromkeys(names))

    @staticmethod
    def _needs(a):
        for f in a.fields:
            for n in (f.inputs if isinstance(f, Derived) else (f,)):
                yield a, n
        for t in (a.levels, a.reduce):
            for n in getattr(t, "requires", ()):
                yield a, n

    def monitor(self, timestep):
        """A ``sympl.Monitor`` that drives this plan from a sympl loop."""
        from climt.io.monitor import PlanMonitor
        return PlanMonitor(self, timestep)

    # -- builder protocol ------------------------------------------------------
    def bind(self, specs, start_time, timestep, step_index, xp, fields=None):
        if self._closed:
            raise RuntimeError("this OutputPlan is closed")
        _check_time(start_time)
        timestep = _plain(timestep)
        for a, n in (x for a in self.device + self.host for x in self._needs(a)):
            if n not in specs:
                raise KeyError(f"{a.name}: {n} is not in the model")
        if self._bound:
            if start_time != self._time or timestep != self._timestep:
                raise ValueError(
                    f"a run with this OutputPlan must continue the previous one, which "
                    f"ended at {self._time} with dt = {_fmt_dt(self._timestep)}; this run "
                    f"starts at {start_time} with dt = {_fmt_dt(timestep)}")
            self._gates = self._sample_gates(start_time, step_index)
            return

        self.epoch = start_time
        self._timestep = timestep
        self._check_schedules(start_time)
        self._gates = self._sample_gates(start_time, step_index)
        self._specs = dict(specs)
        if fields is not None:
            for a in self.device + self.host:
                if a.levels is not None and hasattr(a.levels, "bind"):
                    a.levels.bind(fields["air_pressure"], self._specs["air_pressure"])
        self._xp = xp
        self.carries = self.device_init(xp)
        self._out_specs = {a.name: a.output_specs(self._specs) for a in self.device}
        if self.root is not None:
            from climt.io.store import RunStore
            elapsed = not isinstance(start_time, datetime)
            self.store = RunStore(self.root, self.signature(),
                                  timedelta(0) if elapsed else start_time,
                                  "elapsed" if elapsed else "datetime")
            self.store.commit()
        if self.host:
            from climt.io.host import HostWorker
            self._worker = HostWorker(
                self.store, {a.name: a for a in self.host}, self._specs,
                maxsize=self.host_queue,
                analysis_specs={a.name: {**self._specs, **self._host_specs(a)}
                                for a in self.host})
        self._period_start = {a.name: start_time for a in self.device + self.host}
        self._time = start_time
        self._bound = True

    def stretches(self, time, step_index, n_steps):
        cuts = plan_cuts(self.epoch, time, n_steps, self._timestep,
                         {a.name: a.emit_schedule for a in self.device + self.host},
                         None, self.max_stretch)
        out, s = [], step_index
        for n, end, emits, checkpoint in cuts:
            counts = {a.name: sum(1 for i in range(s + 1, s + n + 1)
                                  if self._is_sample_step(a, i))
                      for a in self.host}
            out.append(Stretch(n, end, emits, checkpoint, counts))
            s += n
        return out

    def device_init(self, xp):
        return {a.name: a.init(self._specs, xp) for a in self.device}

    def device_step(self, carries, fields, step_index, xp):
        return {a.name: self._gated_update(a, carries[a.name], fields, step_index, xp)
                for a in self.device}

    def device_emit(self, carries, fields, names, xp):
        carries = dict(carries)
        emitted = {}
        for a in self.device:
            if a.name in names:
                emitted[a.name], carries[a.name] = a.emit(carries[a.name], fields, xp)
        return emitted, carries

    def host_fields(self, fields, xp):
        return {a.name: self._host_values(a, fields, xp) for a in self.host}

    def host_step(self, samples, fields, step_index, time, xp):
        """For builders that step in Python: append ``(time, host fields)`` to
        ``samples[name]`` for each host analysis that samples at ``step_index``."""
        for a in self.host:
            if self._is_sample_step(a, step_index):
                samples.setdefault(a.name, []).append((time, self._host_values(a, fields, xp)))

    def at_cut(self, stretch, emitted, host_samples, model):
        t = stretch.end_time
        for a in self.device:
            if a.name in emitted:
                arrays = {k: np.asarray(v) for k, v in emitted[a.name].items()}
                self._write(a, t, self._bounds(a, t), arrays)
        for a in self.host:
            if host_samples.get(a.name):
                self._worker.submit(a.name, "samples", list(host_samples[a.name]))
            if a.name in stretch.emits:
                self._worker.submit(a.name, "emit", (t, self._bounds(a, t)))
        for name in stretch.emits:
            self._period_start[name] = t
        self._time = t
        self._finish_cut()

    def close(self, emit_partial=False):
        """Wait for the host analyses and close the worker.  With
        ``emit_partial=True``, first emit every open period, with bounds
        (period start, current time)."""
        if self._closed:
            return
        self._closed = True
        if not self._bound:
            return
        try:
            if emit_partial:
                t = self._time
                for a in self.device:
                    if isinstance(a, Snapshot) or self._period_start[a.name] >= t:
                        continue
                    out, self.carries[a.name] = a.emit(self.carries[a.name], {}, self._xp)
                    self._write(a, t, self._bounds(a, t),
                                {k: np.asarray(v) for k, v in out.items()})
                    self._period_start[a.name] = t
                for a in self.host:
                    if self._period_start[a.name] < t:
                        self._worker.submit(a.name, "emit", (t, self._bounds(a, t)))
                        self._period_start[a.name] = t
            self._finish_cut()
        finally:
            if self._worker is not None:
                self._worker.close()

    # -- internals -------------------------------------------------------------
    def _check_schedules(self, start_time):
        for a in self.device + self.host:
            for s in (a.emit_schedule, a.sample):
                if s is None:
                    continue
                s.step_multiple(self._timestep)
                emit_times(s, self.epoch, start_time, start_time)  # type check (Monthly)
            if a.sample is not None and not isinstance(a.sample, Every):
                raise ValueError(f"{a.name}: sample must be an Every schedule, not {a.sample!r}")

    def _sample_gates(self, start_time, step_index):
        """``{name: (k, offset)}``: sample after the steps with ``(step_index -
        offset) % k == 0``, the steps that end on the calendar grid of the schedule."""
        if not any(a.sample is not None for a in self.device + self.host):
            return {}
        since_anchor, rem = divmod(start_time - Every._anchor(self.epoch), self._timestep)
        if rem != timedelta(0):
            raise ValueError(f"the run starts at {start_time}, which is not on the "
                             f"dt = {_fmt_dt(self._timestep)} grid of its sample schedules")
        gates = {}
        for a in self.device + self.host:
            if a.sample is not None:
                k = a.sample.step_multiple(self._timestep)
                gates[a.name] = (k, (step_index - since_anchor) % k)
        return gates

    def _is_sample_step(self, a, step_index):
        if a.sample is None:
            return True
        k, offset = self._gates[a.name]
        return (step_index - offset) % k == 0

    def _gated_update(self, a, carry, fields, step_index, xp):
        """The one place a sample schedule is applied to a device analysis.

        With a traced ``step_index`` (the JAX builders) the gate is a
        ``lax.cond``; otherwise it is a Python ``if``."""
        if a.sample is None:
            return a.update(carry, fields, xp)
        sample = self._is_sample_step(a, step_index)
        if isinstance(sample, (bool, np.bool_)):
            return a.update(carry, fields, xp) if sample else carry
        from jax import lax
        return lax.cond(sample, lambda c: a.update(c, fields, xp), lambda c: c, carry)

    def _host_specs(self, a):
        out = {}
        for n, f in zip(a.field_names, a.fields):
            s = f.spec(self._specs) if isinstance(f, Derived) else self._specs[f]
            if a.levels is not None:
                s = a.levels.spec(s, self._specs)
            out[n] = s
        return out

    def _host_values(self, a, fields, xp):
        out = {}
        for n, f in zip(a.field_names, a.fields):
            v = f.compute(xp, fields) if isinstance(f, Derived) else fields[f]
            if a.levels is not None:
                spec = f.spec(self._specs) if isinstance(f, Derived) else self._specs[f]
                v, _ = a.levels.apply(v, spec, fields, self._specs, xp)
            out[n] = xp.array(v)
        return out

    def _bounds(self, a, t):
        """``(period start, t)``; None for a snapshot (CF: instantaneous, no bounds)."""
        if isinstance(a, Snapshot):
            return None
        return (self._period_start[a.name], t)

    def _write(self, a, t, bounds, arrays):
        if self.store is None:
            self.results[a.name].append((t, bounds, arrays))
            return
        cm = a.cell_methods()
        attrs = {n: {"cell_methods": cm} for n in a.field_names} if cm else {}
        coords = a.levels.coords() if hasattr(a.levels, "coords") else None
        self.store.append_grids(a.name, t, bounds, arrays, self._out_specs[a.name], attrs,
                                coords=coords)

    def _finish_cut(self):
        if self._worker is not None:
            self._worker.drain()
            if self.store is None:
                for name, t, bounds, out in self._worker.results:
                    self.results[name].append((t, bounds, out))
                self._worker.results.clear()
            self._worker.raise_pending()
        if self.store is not None:
            self.store.commit()
