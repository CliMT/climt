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
``filter_step(carries, fields, step_index, xp) -> carries``
    After every step, before ``device_step`` and ``host_step``: advances the
    windows of every ``Mean`` in the analyses' ``filters``.  Their carries sit
    in ``carries`` as ``"<analysis>/<i>"``, for host analyses too, and hold a
    closed window's mean until the next sample.
``device_step(carries, fields, step_index, xp) -> carries``
    After every step, with the post-step ``step_index``; each analysis updates
    on its own sample schedule, or when its last window closes
    (:meth:`OutputPlan._gated_update`).  Called with
    a concrete ``step_index`` (numpy builders, the monitor), it also counts the
    steps since the last cut, so ``close`` knows when the carries are ahead of
    the plan's time.
``device_emit(carries, fields, names, xp) -> (emitted, carries)``
    At the end of a stretch, for the analyses named in ``Stretch.emits``.
``is_sample_step(analysis, step_index)``
    Whether a host analysis samples after that step (a traced bool for a traced
    ``step_index``); ``gates`` holds the ``(period, offset)`` of every sample
    schedule and window, the constants it bakes in.
``host_values(analysis, fields, xp, carries)``
    The filtered copies a host analysis receives at a sample; ``carries`` are
    those ``filter_step`` returned for the step.
``host_step(samples, fields, step_index, time, xp, carries)``
    For builders that step in Python: ``host_values`` of every host analysis
    that samples at ``step_index``, appended to ``samples``.
``at_cut(stretch, emitted, host_samples, model)``
    Emits to the store, host samples and emits to the worker, then drain,
    re-raise a worker error, commit; then a checkpoint if the stretch ends on
    one, and ``RunInterrupted`` if SIGTERM or SIGINT arrived.
``running(model)``
    A context manager around a builder's stretch loop: SIGTERM and SIGINT
    only set a flag while it is open (main thread only), and the previous
    handlers come back on exit.

``bind`` also takes ``model=`` (the built model, or None for a sympl loop):
a plan made with ``resume=`` restores it from the checkpoint at the first
``bind``, so the builder reads ``model.time`` and ``model.step_index`` after
``bind``, never before.

The builder keeps ``plan.carries`` current (assign the carries returned by
``device_step`` and ``device_emit`` back to it), so a plan spans any number of
``run`` calls and a checkpoint can read the carries at a cut.

Sampling: a sample belongs to the period that contains the end of its step.
An analysis with ``sample=Every(k dt)`` samples after the steps that end on a
multiple of its period, counted from 00:00 of the epoch's date (from
``timedelta(0)`` for elapsed time), as emits are.  The first period of every
analysis starts at the first run's start time, so a run that starts mid-period
emits a partial first period with its true ``time_bnds`` and ``n_samples``.

Restarts: a checkpoint is ``<root>/checkpoints/ckpt-<ISO time>/checkpoint.pkl``
(:func:`latest_checkpoint` finds the newest),
a pickle of ``{"model": model.checkpoint(), "device": analysis carries (numpy),
"host": host carries, "period_start", "time", "epoch", "timestep", "commit":
run.json contents, "signature": plan.signature()}``.  It is written after the
cut's commit, to a temporary name and then renamed, so a crash leaves either
the previous file or the new one.  Only the newest ``keep`` are kept.
"""
import contextlib
import json
import os
import pickle
import shutil
import signal
import sys
import threading
import warnings
from datetime import datetime, timedelta
from pathlib import Path
from typing import NamedTuple

import numpy as np

from climt.io.analysis import Derived, Snapshot, check_unique_names
from climt.io.fields import PressureLevels
from climt.io.schedule import Every, _check_time, emit_times, plan_cuts


_CKPT_DIR = "checkpoints"
_CKPT_FILE = "checkpoint.pkl"
_CKPT_FORMAT = 1


class RunInterrupted(Exception):
    """``run`` stopped at a cut after SIGTERM or SIGINT.

    ``signum`` is the signal, ``time`` the model time of the cut and
    ``checkpoint`` the directory of the checkpoint written there (None for an
    in-memory plan).  Repeat the run with ``OutputPlan(..., resume="latest")``
    to continue it.
    """

    def __init__(self, signum, checkpoint, time):
        self.signum, self.checkpoint, self.time = signum, checkpoint, time
        where = f"; checkpoint {checkpoint}" if checkpoint is not None else ""
        super().__init__(f"run interrupted by signal {signum} at {time}{where}")


class Checkpoint:
    """An entry in a plan's analyses: write a checkpoint every ``every`` (an
    ``Every`` or ``Monthly``), keeping the newest ``keep``.

    Its times are cuts.  A plan takes at most one.  It enters the plan's
    signature with its name and schedule (not ``keep``, which changes nothing
    a run writes).
    """

    on = "checkpoint"
    kind = "checkpoint"
    fields = ()
    sample = None
    levels = None
    reduce = None

    def __init__(self, every, keep=2, name="checkpoint"):
        if not hasattr(every, "step_multiple"):
            raise TypeError(f"Checkpoint needs an Every or Monthly schedule, not {every!r}")
        if not isinstance(keep, int) or isinstance(keep, bool) or keep < 1:
            raise ValueError(f"Checkpoint keep must be a positive integer, not {keep!r}")
        self.every = every
        self.emit_schedule = every
        self.keep = keep
        self.name = name

    def signature(self):
        return ("Checkpoint", self.name, self.every.label)


def _ckpt_name(t):
    if isinstance(t, datetime):
        return "ckpt-" + t.isoformat()
    seconds = t.total_seconds()
    return "ckpt-" + (f"{int(seconds)}s" if seconds == int(seconds) else f"{seconds!r}s")


def _ckpt_key(name):
    text = name[len("ckpt-"):]
    try:
        return datetime.fromisoformat(text)
    except ValueError:
        return timedelta(seconds=float(text.rstrip("s")))


def _list_checkpoints(root):
    """``[(time, directory)]`` of the complete checkpoints under ``root``, oldest
    first; a directory without its ``checkpoint.pkl`` (being written) is skipped."""
    d = Path(root) / _CKPT_DIR
    if not d.is_dir():
        return []
    found = [(_ckpt_key(p.name), p) for p in d.iterdir()
             if p.name.startswith("ckpt-") and (p / _CKPT_FILE).is_file()]
    return sorted(found, key=lambda x: x[0])


def latest_checkpoint(root):
    """The newest complete checkpoint directory of the run store at ``root``
    (a ``Path``), or None if there is none: the checkpoint
    ``OutputPlan(root, ..., resume="latest")`` resumes from."""
    found = _list_checkpoints(root)
    return found[-1][1] if found else None


def _map(fn, tree):
    """``fn`` on every leaf of nested dicts, lists and tuples."""
    if isinstance(tree, dict):
        return {k: _map(fn, v) for k, v in tree.items()}
    if isinstance(tree, (list, tuple)):
        return type(tree)(_map(fn, v) for v in tree)
    return fn(tree)


def _host_array(value):
    return np.array(value) if hasattr(value, "shape") or isinstance(value, np.generic) else value


def _window_key(a, i):
    """The key of window ``i`` of an analysis in the plan's carries and gates."""
    return f"{a.name}/{i}"


def _when(condition, fn, carry):
    """``fn(carry)`` where ``condition``, else ``carry``: a Python ``if`` for a
    concrete condition, ``lax.cond`` for a traced one (the JAX builders)."""
    if isinstance(condition, (bool, np.bool_)):
        return fn(carry) if condition else carry
    from jax import lax
    return lax.cond(condition, fn, lambda c: c, carry)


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
    resume : None, "latest" or path
        Continue from a checkpoint: "latest" (the newest under
        ``root/checkpoints``; with none there, a fresh run) or the path of a
        checkpoint directory or file.  At the first ``bind`` the plan refuses
        (``ValueError``) a checkpoint written by a plan with another signature,
        restores the model (if the builder passes it) and every carry, removes
        checkpoints newer than the one it resumes from, and truncates the store
        to the checkpoint's commit point.  A checkpoint is a pickle, and loading
        a pickle can run arbitrary code: resume only from checkpoints you wrote.
    max_stretch : timedelta
        The longest run between two cuts (default one day); each cut commits
        the store.
    host_queue : int
        Bound of the host worker's queue; a full queue makes the model wait.

    Notes
    -----
    A plan never deletes or overwrites committed output it did not resume
    from.  A fresh run (``resume=None``, or "latest" with no checkpoint) over a
    ``root`` whose ``run.json`` has committed emits, or was written by a plan
    with another signature, raises ``ValueError`` at the first ``bind``; an
    earlier attempt of the same plan that committed nothing is cleared.

    During a builder's ``run`` SIGTERM and SIGINT only set a flag (main thread
    only); at the next cut, after the commit, the plan writes a checkpoint
    (if it has a root, with or without a ``Checkpoint`` entry) and ``run``
    raises :class:`RunInterrupted`.  A sympl loop driving ``plan.monitor()``
    keeps its own signal handling.

    Output written by ``close(emit_partial=True)`` covers the open period up to
    the current time; ``Snapshot`` has no open period and writes nothing then.
    A snapshot is instantaneous: its group has no ``time_bnds``, and its
    in-memory results have bounds None.
    """

    def __init__(self, root, analyses, *, resume=None, max_stretch=timedelta(days=1),
                 host_queue=4):
        if resume is not None and root is None:
            raise ValueError("resume needs a run store: give the plan a root")
        self.root = None if root is None else Path(root)
        self.resume = resume
        self.analyses = tuple(analyses)
        check_unique_names(self.analyses)
        for a in self.analyses:
            if a.on not in ("device", "host", "checkpoint"):
                raise NotImplementedError(
                    f"{a.name}: analyses run on {a.on!r} are not supported yet")
        self.device = tuple(a for a in self.analyses if a.on == "device")
        self.host = tuple(a for a in self.analyses if a.on == "host")
        checkpoints = [a for a in self.analyses if a.on == "checkpoint"]
        if len(checkpoints) > 1:
            raise ValueError("an OutputPlan takes one Checkpoint, not "
                             + ", ".join(a.name for a in checkpoints))
        self._checkpoint = checkpoints[0] if checkpoints else None
        if self._checkpoint is not None and root is None:
            raise ValueError("a Checkpoint needs a run store: give the plan a root")
        self.max_stretch = max_stretch
        self.host_queue = host_queue
        self.results = (None if root is not None
                        else {a.name: [] for a in self.device + self.host})
        self.carries = None
        self.store = None
        self.epoch = None
        self._worker = None
        self._model = None
        self._interrupt = None
        self._bound = False
        self._closed = False
        self._since_cut = 0          # steps in the carries after the plan's time
        self._monitor = None         # the PlanMonitor driving this plan, if any
        self._worker_failed = False  # a host analysis raised (and run raised it)

    @property
    def resume_pending(self):
        """True until the first ``bind`` of a plan made with ``resume=``; a
        builder's ``run_until`` binds first, so it counts steps from the
        restored time."""
        return self.resume is not None and not self._bound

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
        for n in a.chain.requires:
            yield a, n

    def monitor(self, timestep):
        """A ``sympl.Monitor`` that drives this plan from a sympl loop."""
        from climt.io.monitor import PlanMonitor
        return PlanMonitor(self, timestep)

    def attach_monitor(self, monitor):
        """Make ``monitor`` the one ``close`` flushes (``PlanMonitor`` calls it)."""
        self._monitor = monitor

    @property
    def attached_monitor(self):
        """The newest monitor made for this plan, or None."""
        return self._monitor

    @property
    def steps_since_cut(self):
        """Steps counted by ``device_step`` since the last cut."""
        return self._since_cut

    # -- builder protocol ------------------------------------------------------
    def bind(self, specs, start_time, timestep, step_index, xp, fields=None, model=None):
        if self._closed:
            raise RuntimeError("this OutputPlan is closed")
        _check_time(start_time)
        timestep = _plain(timestep)
        for a, n in (x for a in self.device + self.host for x in self._needs(a)):
            if n not in specs:
                raise KeyError(f"{a.name}: {n} is not in the model")
        if self._bound:
            for n in self.required_fields():
                if specs[n] != self._specs[n]:
                    raise ValueError(
                        f"a run with this OutputPlan must use a model like the previous "
                        f"run's: {n!r} was {self._specs[n]} and is now {specs[n]}")
            if start_time != self._time or timestep != self._timestep:
                raise ValueError(
                    f"a run with this OutputPlan must continue the previous one, which "
                    f"ended at {self._time} with dt = {_fmt_dt(self._timestep)}; this run "
                    f"starts at {start_time} with dt = {_fmt_dt(timestep)}")
            self._gates = self._sample_gates(start_time, step_index)
            if model is not None:
                self._model = model
            return

        ckpt = self._load_resume() if self.resume is not None else None
        if ckpt is not None:
            # Everything that can refuse the checkpoint comes before the model
            # or the store is touched.
            self._check_resume(ckpt, timestep)
            restore_model = model is not None and ckpt["model"] is not None
            if not restore_model and start_time != ckpt["time"]:
                raise ValueError(
                    f"the checkpoint {ckpt['path']} is at {ckpt['time']}, but this run starts "
                    f"at {start_time}; start it from the state at the checkpoint")
            self.epoch = ckpt["epoch"]
            start_time = ckpt["time"]
        else:
            clear_leftovers = self._check_fresh_root() if self.root is not None else False
            self.epoch = start_time
        self._timestep = timestep
        self._check_schedules(start_time)
        self._specs = dict(specs)
        self._chains = {a.name: a.bind_filters(self._specs) for a in self.device + self.host}
        if ckpt is not None:
            self._check_carry_layout(ckpt, xp)
        if ckpt is not None and restore_model:
            model.restore(ckpt["model"])
            step_index = model.step_index
        self._gates = self._sample_gates(start_time, step_index)
        if fields is not None:
            for a in self.device + self.host:
                for f in a.filters:
                    if f is a.levels or isinstance(f, PressureLevels):
                        if hasattr(f, "bind"):
                            f.bind(fields["air_pressure"], self._specs["air_pressure"])
        self._xp = xp
        self.carries = self.device_init(xp)
        self._out_specs = {a.name: a.output_specs(self._specs) for a in self.device}
        if ckpt is not None:
            self.carries = _map(lambda v: xp.asarray(v) if isinstance(
                v, (np.ndarray, np.generic)) else v, _map(_host_array, ckpt["device"]))
        if self.root is not None:
            from climt.io.store import RunStore
            if ckpt is not None:
                # Newer checkpoints describe output the truncation removes.
                for key, path in self._checkpoints():
                    if key > ckpt["time"]:
                        shutil.rmtree(path)
                self.store = RunStore.open(self.root, commit=ckpt["commit"])
                self.store.commit()
                self.store.truncate_to_commit()
            else:
                elapsed = not isinstance(start_time, datetime)
                self.store = RunStore(self.root, self.signature(),
                                      timedelta(0) if elapsed else start_time,
                                      "elapsed" if elapsed else "datetime")
                self.store.commit()
                if clear_leftovers:
                    # An earlier attempt of this plan that committed nothing:
                    # remove what it appended without committing.
                    self.store.truncate_to_commit()
        if self.host:
            from climt.io.host import HostWorker
            self._worker = HostWorker(
                self.store, {a.name: a for a in self.host}, self._specs,
                maxsize=self.host_queue,
                analysis_specs={a.name: {**self._specs, **self._chains[a.name].specs}
                                for a in self.host})
            if ckpt is not None:
                self._worker.set_carries(ckpt["host"])
        if ckpt is not None:
            self._period_start = dict(ckpt["period_start"])
        else:
            self._period_start = {a.name: start_time for a in self.device + self.host}
        self._time = start_time
        self._model = model
        self._bound = True

    @contextlib.contextmanager
    def running(self, model=None):
        """Around a builder's stretch loop: SIGTERM and SIGINT set a flag that
        ``at_cut`` acts on (handlers installed in the main thread only, the
        previous ones restored on exit).  A signal after the last cut is acted
        on at exit: the plan, already at that cut, checkpoints and raises."""
        self._interrupt = None
        installed = {}
        if threading.current_thread() is threading.main_thread():
            def handler(signum, frame):
                self._interrupt = signum

            try:
                for s in (signal.SIGTERM, signal.SIGINT):
                    installed[s] = signal.signal(s, handler)
            except BaseException:
                self._restore_handlers(installed)
                raise
        try:
            yield
            if self._interrupt is not None:
                self._interrupted(model, None)
        finally:
            self._restore_handlers(installed)
            # A signal that arrived after the check above and before the
            # handlers were restored goes to the previous handler.
            pending, self._interrupt = self._interrupt, None
            # Not while another exception is propagating: it would be masked.
            if pending is not None and installed and sys.exc_info()[0] is None:
                signal.raise_signal(pending)

    @staticmethod
    def _restore_handlers(installed):
        for s, previous in installed.items():
            signal.signal(s, previous if previous is not None else signal.SIG_DFL)

    @property
    def gates(self):
        """``{analysis name: (period in steps, offset)}`` of the sample schedules:
        an analysis samples after the steps with ``(step_index - offset) % period
        == 0``.  Read-only; fixed by each ``bind``."""
        return dict(self._gates)

    def is_sample_step(self, analysis, step_index):
        """Whether ``analysis`` samples after the step that ends at ``step_index``
        (a traced bool when ``step_index`` is traced).  With a ``Mean`` in its
        filters it samples when the last window closes."""
        return self._gate(analysis.name, step_index)

    def _gate(self, key, step_index):
        if key not in self._gates:
            return True
        k, offset = self._gates[key]
        return (step_index - offset) % k == 0

    def _window_mean(self, a, carries, i, xp):
        """The mean of window ``i`` of ``a`` (the last with -1), from its carry."""
        i %= len(a.chain.windows)
        return self._chains[a.name].window_mean(i, carries[_window_key(a, i)], xp)

    def host_values(self, analysis, fields, xp, carries):
        """``{field name: array}``: copies of the fields a host analysis reads,
        after its filters."""
        chain = self._chains[analysis.name]
        if analysis.chain.windows:
            values = self._window_mean(analysis, carries, -1, xp)
        else:
            values = chain.source(analysis.raw_values(fields, xp), fields)
        start, stop = chain.segment(len(analysis.chain.windows))
        return {n: xp.array(v) for n, v in chain.run(values, start, stop, xp).items()}

    def stretches(self, time, step_index, n_steps):
        cuts = plan_cuts(self.epoch, time, n_steps, self._timestep,
                         {a.name: a.emit_schedule for a in self.device + self.host},
                         None if self._checkpoint is None else self._checkpoint.every,
                         self.max_stretch)
        out, s = [], step_index
        for n, end, emits, checkpoint in cuts:
            counts = {a.name: sum(1 for i in range(s + 1, s + n + 1)
                                  if self.is_sample_step(a, i))
                      for a in self.host}
            out.append(Stretch(n, end, emits, checkpoint, counts))
            s += n
        return out

    def device_init(self, xp):
        """The carries of the device analyses, and of every window."""
        out = {a.name: a.init(self._specs, xp) for a in self.device}
        for a in self.device + self.host:
            for i in range(len(a.chain.windows)):
                out[_window_key(a, i)] = self._chains[a.name].window_init(i, xp)
        return out

    def filter_step(self, carries, fields, step_index, xp):
        """Feed the first window of every chain that reads the model at this step,
        and every later window whose predecessor closes."""
        out = dict(carries)
        for a in self.device + self.host:
            feeds = self._gate(a.name + "/read", step_index)
            for i in range(len(a.chain.windows)):
                closes = self._gate(_window_key(a, i), step_index)

                def add(carry, a=a, i=i, closes=closes):
                    return self._feed_window(a, i, carry, out, fields, closes, xp)

                key = _window_key(a, i)
                out[key] = _when(feeds, add, out[key])
                feeds = closes
        return out

    def _feed_window(self, a, i, carry, carries, fields, closes, xp):
        """``carry`` of window ``i`` with one more sample: the model's fields for
        the first window, the mean of the one before it for the others."""
        chain = self._chains[a.name]
        values = (self._window_mean(a, carries, i - 1, xp) if i
                  else chain.source(a.raw_values(fields, xp), fields))
        return chain.window_add(i, carry, chain.run(values, *chain.segment(i), xp), closes, xp)

    def device_step(self, carries, fields, step_index, xp):
        out = dict(carries)
        for a in self.device:
            out[a.name] = self._gated_update(a, carries, fields, step_index, xp)
        if isinstance(step_index, (int, np.integer)):
            # A traced step (the JAX kernel) is counted by no one: its carries
            # reach the plan only with the cut that follows them.
            self._since_cut += 1
        return out

    def device_emit(self, carries, fields, names, xp):
        carries = dict(carries)
        emitted = {}
        for a in self.device:
            if a.name in names:
                # After a Mean the model's fields are not the analysis's.
                seen = {} if a.chain.windows else fields
                emitted[a.name], carries[a.name] = a.emit(carries[a.name], seen, xp)
        return emitted, carries

    def host_step(self, samples, fields, step_index, time, xp, carries):
        """For builders that step in Python: append ``(time, host fields)`` to
        ``samples[name]`` for each host analysis that samples at ``step_index``."""
        for a in self.host:
            if self.is_sample_step(a, step_index):
                samples.setdefault(a.name, []).append(
                    (time, self.host_values(a, fields, xp, carries)))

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
        self._since_cut = 0
        self._finish_cut()
        written = None
        if stretch.checkpoint and self.root is not None:
            written = self._write_checkpoint(model)
        if self._interrupt is not None:
            self._interrupted(model, written)

    def close(self, emit_partial=False):
        """Wait for the host analyses and close the worker.

        A sympl loop may stop between cuts: ``close`` first hands the plan the
        steps its monitor has seen since the last cut (``PlanMonitor.flush``),
        so the current time is the loop's.  The open period of each analysis is
        not emitted; with a ``Checkpoint`` in the plan, ``close`` writes a
        checkpoint at the current time, so a resumed run continues it.  With
        ``emit_partial=True``, every open period is first emitted, with bounds
        (period start, current time).

        After a built model's ``run`` raised between cuts, the carries hold
        steps the plan's time does not (or the model is past it): ``close``
        warns and writes neither the checkpoint nor the partial periods.  A
        model past the plan's time with no steps in the carries (it ran
        elsewhere, e.g. through ``run_function``) gives that warning only when
        ``close`` has something to write (``emit_partial`` or a ``Checkpoint``).  After
        a host analysis raised in ``run``, ``close`` commits nothing more and
        does not raise the error again."""
        if self._closed:
            return
        self._closed = True
        if not self._bound:
            return
        try:
            if self._worker_failed:
                return
            if self._monitor is not None:
                self._monitor.flush()
            model_time = None if self._model is None else self._model.time
            model_moved = model_time is not None and model_time != self._time
            # A model that moved on with no steps in the carries (run_function,
            # a list run) matters only for what close would write.
            if self._since_cut or (model_moved and (emit_partial
                                                    or self._checkpoint is not None)):
                warnings.warn(
                    f"OutputPlan.close: the run stopped between cuts ({self._since_cut} "
                    f"steps after the cut at {self._time}"
                    + ("" if model_time is None else f", model at {model_time}")
                    + "), so the analyses' carries are not at the plan's time; close "
                    "writes no checkpoint and no partial period", UserWarning, stacklevel=2)
                self._finish_cut()
                return
            if emit_partial:
                t = self._time
                self._close_windows(t)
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
            if self._checkpoint is not None:
                self._write_checkpoint(self._model)
        finally:
            if self._worker is not None:
                self._worker.close()

    def _close_windows(self, t):
        """End every open window at ``t`` and hand its mean on, so that a partial
        period holds the steps up to ``t``."""
        xp = self._xp
        for a in self.device + self.host:
            for i in range(len(a.chain.windows)):
                key = _window_key(a, i)
                if int(self.carries[key]["closed"]):
                    continue
                self.carries[key] = {**self.carries[key], "closed": xp.ones((), dtype=xp.int64)}
                if i + 1 < len(a.chain.windows):
                    after = _window_key(a, i + 1)
                    self.carries[after] = self._feed_window(
                        a, i + 1, self.carries[after], self.carries, None, False, xp)
                elif a.on == "device":
                    self.carries[a.name] = a.update(
                        self.carries[a.name], self._window_mean(a, self.carries, i, xp), xp)
                else:
                    values = self.host_values(a, None, xp, self.carries)
                    self._worker.submit(a.name, "samples", [
                        (t, {n: np.array(v) for n, v in values.items()})])

    # -- checkpoints -------------------------------------------------------------
    def _checkpoints(self):
        """``[(time, directory)]`` of the complete checkpoints, oldest first."""
        return _list_checkpoints(self.root)

    def _write_checkpoint(self, model):
        """Write a checkpoint at the plan's time, after the cut's commit; returns
        its directory.  ``model`` is None for a sympl loop (the plan's own
        carries and commit point only)."""
        t = self._time
        if model is not None and model.time != t:
            raise ValueError(f"the model is at {model.time} and the plan at {t}; a "
                             "checkpoint needs both at one time")
        payload = {
            "format": _CKPT_FORMAT,
            "time": t,
            "epoch": self.epoch,
            "timestep": self._timestep,
            "model": None if model is None else model.checkpoint(),
            "device": _map(_host_array, self.carries),
            "host": self._worker.get_carries() if self._worker is not None else {},
            "period_start": dict(self._period_start),
            "commit": json.loads((self.root / "run.json").read_text()),
            "signature": self.signature(),
        }
        d = self.root / _CKPT_DIR / _ckpt_name(t)
        new_dir = not (self.root / _CKPT_DIR).exists()
        d.mkdir(parents=True, exist_ok=True)
        tmp = d / (_CKPT_FILE + ".tmp")
        with open(tmp, "wb") as f:
            pickle.dump(payload, f, protocol=pickle.HIGHEST_PROTOCOL)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, d / _CKPT_FILE)
        from climt.io.store import _fsync_dir
        _fsync_dir(d)
        _fsync_dir(d.parent)
        if new_dir:
            _fsync_dir(self.root)
        keep = self._checkpoint.keep if self._checkpoint is not None else 2
        for _, old in self._checkpoints()[:-keep]:
            shutil.rmtree(old)
        return d

    def _load_resume(self):
        """The checkpoint to resume from, or None for "latest" with none written."""
        if self.resume == "latest":
            found = self._checkpoints()
            if not found:
                return None
            path = found[-1][1] / _CKPT_FILE
        else:
            path = Path(self.resume)
            if path.is_dir():
                path = path / _CKPT_FILE
        with open(path, "rb") as f:
            ckpt = pickle.load(f)
        ckpt["path"] = path.parent
        return ckpt

    def _check_fresh_root(self):
        """Refuse to start a fresh run over output this plan did not resume from.

        Returns True when ``root`` holds an earlier attempt of this plan that
        committed nothing (its leftovers may be cleared), False when there is no
        store there.  Raises ``ValueError`` for committed output, for another
        plan's store, and for a zarr store or parquet parts without ``run.json``.
        """
        remedy = ("delete it, give the plan a new root, or resume from a checkpoint "
                  "(resume=\"latest\" finds none here)" if self.resume == "latest" else
                  "delete it, give the plan a new root, or resume from a checkpoint")
        run_json = self.root / "run.json"
        if not run_json.is_file():
            if (self.root / "output.zarr").exists():
                raise ValueError(f"{self.root} holds output.zarr but no run.json, so it is "
                                 f"not known to be this plan's; {remedy}")
            parts = sorted(self.root.glob("*/part-*.parquet"))
            if parts:
                raise ValueError(f"{self.root} holds table parts ({parts[0].parent.name}/"
                                 f"{parts[0].name} ...) but no run.json, so they are not "
                                 f"known to be this plan's; {remedy}")
            return False
        meta = json.loads(run_json.read_text())
        if meta.get("plan_signature") != repr(self.signature()):
            raise ValueError(
                f"{self.root} holds the store of another plan; {remedy}.\n  store:     "
                f"{meta.get('plan_signature')}\n  this plan: {self.signature()!r}")
        committed = {g: v["emits"] for g, v in meta.get("groups", {}).items() if v["emits"]}
        if committed:
            raise ValueError(
                f"{self.root} already holds committed output ({committed}) and this plan "
                f"would overwrite it; {remedy}")
        return True

    def _check_resume(self, ckpt, timestep):
        if ckpt.get("format") != _CKPT_FORMAT:
            raise ValueError(f"{ckpt['path']}: checkpoint format {ckpt.get('format')!r}, "
                             f"this climt reads format {_CKPT_FORMAT}")
        mine = self.signature()
        if repr(ckpt["signature"]) != repr(mine):
            raise ValueError(
                f"the checkpoint {ckpt['path']} was written by a plan with another "
                f"signature; resume with the same analyses.\n  checkpoint: "
                f"{ckpt['signature']!r}\n  this plan:  {mine!r}")
        if ckpt["timestep"] != timestep:
            raise ValueError(f"the checkpoint {ckpt['path']} was written with dt = "
                             f"{_fmt_dt(ckpt['timestep'])}, this run has dt = {_fmt_dt(timestep)}")

    def _check_carry_layout(self, ckpt, xp):
        """Refuse a checkpoint whose analysis carries are laid out otherwise
        than this climt lays out the plan's (keys and shapes), before anything
        is restored: a JAX kernel would fail on them with a pytree error."""
        def layout(carries):
            return {name: {k: tuple(np.shape(v)) for k, v in c.items()}
                    for name, c in carries.items()}

        mine, theirs = layout(self.device_init(xp)), layout(ckpt["device"])
        if mine != theirs:
            raise ValueError(
                f"the checkpoint {ckpt['path']} holds analysis carries with another carry "
                f"layout than this climt makes for the same plan (it was written by "
                f"another version); start a fresh run.\n  checkpoint: {theirs}\n  this "
                f"plan:  {mine}")

    def _interrupted(self, model, written):
        signum, self._interrupt = self._interrupt, None
        if written is None and self.root is not None:
            written = self._write_checkpoint(model)
        raise RunInterrupted(signum, written, self._time)

    # -- internals -------------------------------------------------------------
    def _check_schedules(self, start_time):
        if self._checkpoint is not None:
            self._checkpoint.every.step_multiple(self._timestep)
            emit_times(self._checkpoint.every, self.epoch, start_time, start_time)
        for a in self.device + self.host:
            overs = [a.filters[i].over for i in a.chain.windows]
            for s in [a.emit_schedule, a.sample] + overs:
                if s is None:
                    continue
                s.step_multiple(self._timestep)
                emit_times(s, self.epoch, start_time, start_time)  # type check (Monthly)
            if a.sample is not None and not isinstance(a.sample, Every):
                raise ValueError(f"{a.name}: sample must be an Every schedule, not {a.sample!r}")

    def _sample_gates(self, start_time, step_index):
        """``{name: (k, offset)}``: sample after the steps with ``(step_index -
        offset) % k == 0``, the steps that end on the calendar grid of the schedule.

        A chain with windows has a gate per window (``"<name>/<i>"``: it closes),
        its own sample schedule as ``"<name>/read"``, and samples itself when the
        last window closes."""
        schedules = {}
        for a in self.device + self.host:
            overs = [a.filters[i].over for i in a.chain.windows]
            if a.sample is not None:
                schedules[a.name + "/read" if overs else a.name] = a.sample
            for i, over in enumerate(overs):
                schedules[_window_key(a, i)] = schedules[a.name] = over
        if not schedules:
            return {}
        since_anchor, rem = divmod(start_time - Every._anchor(self.epoch), self._timestep)
        if rem != timedelta(0):
            raise ValueError(f"the run starts at {start_time}, which is not on the "
                             f"dt = {_fmt_dt(self._timestep)} grid of its sample schedules")
        gates = {}
        for key, schedule in schedules.items():
            k = schedule.step_multiple(self._timestep)
            gates[key] = (k, (step_index - since_anchor) % k)
        return gates

    def _gated_update(self, a, carries, fields, step_index, xp):
        """The one place a schedule is applied to a device analysis: its sample
        schedule, or the closing of its last window."""
        def update(carry):
            seen = self._window_mean(a, carries, -1, xp) if a.chain.windows else fields
            return a.update(carry, seen, xp)

        return _when(self.is_sample_step(a, step_index), update, carries[a.name])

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
        self.store.append_grids(a.name, t, bounds, arrays, self._out_specs[a.name], attrs,
                                coords=a.chain.coords())

    def _finish_cut(self):
        if self._worker is not None:
            self._worker.drain()
            if self.store is None:
                for name, t, bounds, out in self._worker.results:
                    self.results[name].append((t, bounds, out))
                self._worker.results.clear()
            try:
                self._worker.raise_pending()
            except BaseException:
                self._worker_failed = True
                raise
        if self.store is not None:
            self.store.commit()
