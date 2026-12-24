"""``OutputPlan``: one declaration of what a run writes, used by every builder.

A plan holds the outputs, their carries and the store.  A builder drives it
through the builder protocol only:

``fields`` is always ``{**static_fields, **state}`` and ``specs`` likewise
(static fields: coordinates such as ``latitude`` that no component steps).

``bind(specs, start_time, timestep, step_index, xp, fields=None)``
    Once per ``run`` call, before the first step.  The first call checks every
    schedule and field, records the epoch (the start time), sets
    ``plan.carries`` and opens the store.  A later call checks that the run
    continues where the previous one ended and keeps the carries.
``stretches(time, step_index, n_steps) -> list[Stretch]``
    The run cut at every time something is written, and at least once per
    ``max_stretch``.
``device_step(carries, fields, step_index, xp) -> carries``
    After every step, with the post-step ``step_index``: advances every time
    step of every output (``climt.io.output.BoundOutput.advance``).  Pure, so it
    can be traced.
``host_step(samples, fields, step_index, time, xp, carries)``
    For builders that step in Python: what every host step receives after this
    model step, appended to ``samples``.  ``carries`` are ``device_step``'s.
``stepped(carries)``
    For builders that step in Python, after both: the plan takes the carries and
    counts the step, so ``close`` knows when they are ahead of its time.
``device_emit(carries, fields, names, xp) -> (emitted, carries)``
    At the end of a stretch, for the outputs named in ``Stretch.emits``.
``is_sample_step(output, step_index)``
    Whether an output's host step receives something after that step (a traced
    bool for a traced ``step_index``); ``gates`` holds the ``(period, offset)``
    of every time step that ends inside a stretch, the constants a kernel bakes
    in.
``host_values(output, fields, xp, carries)``
    The copies the host step then receives.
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

A builder that traces keeps ``plan.carries`` current itself, so a plan spans any
number of ``run`` calls and a checkpoint can read the carries at a cut.

A model step belongs to the period that contains its end.  Periods are counted
from 00:00 of the epoch's date (from ``timedelta(0)`` for elapsed time).  The
first period of every output starts at the first run's start time, so a run that
starts inside a period writes a shorter first one, with its true ``time_bnds``
and ``n_samples``.

Restarts: a checkpoint is ``<root>/checkpoints/ckpt-<ISO time>/checkpoint.pkl``
(:func:`latest_checkpoint` finds the newest),
a pickle of ``{"model": model.checkpoint(), "device": the time steps' carries
(numpy), "host": host carries, "period_start", "time", "epoch", "timestep",
"commit": run.json contents, "signature": plan.signature()}``.  It is written
after the cut's commit, to a temporary name and then renamed, so a crash leaves
either the previous file or the new one.  Only the newest ``keep`` are kept.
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

from climt.io.output import BoundOutput, Output, check_unique_names
from climt.io.schedule import Every, _check_time, emit_times, plan_cuts


_CKPT_DIR = "checkpoints"
_CKPT_FILE = "checkpoint.pkl"
_CKPT_FORMAT = 2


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
    """An entry in a plan's list: write a checkpoint every ``every`` (an
    ``Every`` or ``Monthly``), keeping the newest ``keep``.

    Its times are cuts.  A plan takes at most one.  It enters the plan's
    signature with its name and schedule (not ``keep``, which changes nothing
    a run writes).
    """

    def __init__(self, every, keep=2, name="checkpoint"):
        if not hasattr(every, "step_multiple"):
            raise TypeError(f"Checkpoint needs an Every or Monthly schedule, not {every!r}")
        if not isinstance(keep, int) or isinstance(keep, bool) or keep < 1:
            raise ValueError(f"Checkpoint keep must be a positive integer, not {keep!r}")
        self.every = every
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


class Stretch(NamedTuple):
    """Steps run without a cut; ``host_samples`` counts what each host
    step receives in the stretch."""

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
    outputs : sequence
        The ``Output``s, and at most one ``Checkpoint``.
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
    the current time; an output whose last period holds no sample writes nothing
    then.  An output whose last step is a ``Sample`` is instantaneous: its group
    has no ``time_bnds``, and its in-memory results have bounds None.
    """

    def __init__(self, root, outputs, *, resume=None, max_stretch=timedelta(days=1),
                 host_queue=4):
        if resume is not None and root is None:
            raise ValueError("resume needs a run store: give the plan a root")
        self.root = None if root is None else Path(root)
        self.resume = resume
        entries = tuple(outputs)
        for e in entries:
            if not isinstance(e, (Output, Checkpoint)):
                raise TypeError(f"an OutputPlan takes Output(name, fields, steps) and "
                                f"Checkpoint(...) entries, not {e!r}")
        check_unique_names(entries)
        self.entries = entries
        self.outputs = tuple(e for e in entries if isinstance(e, Output))
        self.device = tuple(o for o in self.outputs if o.host is None)
        self.host = tuple(o for o in self.outputs if o.host is not None)
        checkpoints = [e for e in entries if isinstance(e, Checkpoint)]
        if len(checkpoints) > 1:
            raise ValueError("an OutputPlan takes one Checkpoint, not "
                             + ", ".join(a.name for a in checkpoints))
        self._checkpoint = checkpoints[0] if checkpoints else None
        if self._checkpoint is not None and root is None:
            raise ValueError("a Checkpoint needs a run store: give the plan a root")
        self.max_stretch = max_stretch
        self.host_queue = host_queue
        self.results = (None if root is not None
                        else {o.name: [] for o in self.outputs})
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
        self._worker_failed = False  # a host step raised (and run raised it)

    @property
    def resume_pending(self):
        """True until the first ``bind`` of a plan made with ``resume=``; a
        builder's ``run_until`` binds first, so it counts steps from the
        restored time."""
        return self.resume is not None and not self._bound

    # -- declaration ---------------------------------------------------------
    def signature(self):
        """The entries' signatures, in order; a resumed store must match it."""
        return tuple(e.signature() for e in self.entries)

    def required_fields(self):
        """Every model field the plan reads, including ``Derived`` inputs and
        what the transforms need (``air_pressure``, ``latitude``)."""
        return tuple(dict.fromkeys(n for o in self.outputs for n in o.reads))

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
        """Steps counted by ``stepped`` since the last cut."""
        return self._since_cut

    # -- builder protocol ------------------------------------------------------
    def bind(self, specs, start_time, timestep, step_index, xp, fields=None, model=None):
        if self._closed:
            raise RuntimeError("this OutputPlan is closed")
        _check_time(start_time)
        timestep = _plain(timestep)
        for o in self.outputs:
            for n in o.reads:
                if n not in specs:
                    raise KeyError(f"{o.name}: {n} is not in the model")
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
            self._gates = self._find_gates(start_time, step_index)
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
        self._outputs = {o.name: BoundOutput(o, self._specs) for o in self.outputs}
        if ckpt is not None:
            self._check_carry_layout(ckpt, xp)
        if ckpt is not None and restore_model:
            model.restore(ckpt["model"])
            step_index = model.step_index
        self._gates = self._find_gates(start_time, step_index)
        if fields is not None:
            for b in self._outputs.values():
                if "air_pressure" in b.output.requires:
                    b.bind_pressure(fields["air_pressure"], self._specs["air_pressure"])
        self._xp = xp
        self.carries = self.device_init(xp)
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
            bound = {o.name: self._outputs[o.name] for o in self.host}
            self._worker = HostWorker(
                self.store, {o.name: o.host for o in self.host},
                {n: b.specs for n, b in bound.items()}, maxsize=self.host_queue,
                coords={n: b.coords for n, b in bound.items()})
            if ckpt is not None:
                self._worker.set_carries(ckpt["host"])
        if ckpt is not None:
            self._period_start = dict(ckpt["period_start"])
        else:
            self._period_start = {o.name: start_time for o in self.outputs}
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
        """``{"<output>/<j>": (period in steps, offset)}`` of the time steps whose
        period ends inside a stretch: after the steps with ``(step_index -
        offset) % period == 0``.  Read-only; fixed by each ``bind``."""
        return dict(self._gates)

    def _ends(self, bound, step_index):
        """Whether the period of each time step ends with the model step
        ``step_index``; False for the one that ends at a cut."""
        out = []
        for j in range(len(bound.times)):
            gate = self._gates.get(bound.key(j))
            out.append(gate is not None and (step_index - gate[1]) % gate[0] == 0)
        return out

    def is_sample_step(self, output, step_index):
        """Whether ``output``'s host step receives something after the step that
        ends at ``step_index`` (a traced bool when ``step_index`` is traced): when
        the last time step's period ends, or after every step if it has none."""
        ends = self._ends(self._outputs[output.name], step_index)
        return ends[-1] if ends else True

    def host_values(self, output, fields, xp, carries):
        """``{field name: array}``: copies of what a host step receives."""
        return self._outputs[output.name].leaving(carries, fields, xp)

    def stretches(self, time, step_index, n_steps):
        cuts = plan_cuts(self.epoch, time, n_steps, self._timestep,
                         {o.name: o.period for o in self.outputs},
                         None if self._checkpoint is None else self._checkpoint.every,
                         self.max_stretch)
        out, s = [], step_index
        for n, end, emits, checkpoint in cuts:
            counts = {o.name: sum(1 for i in range(s + 1, s + n + 1)
                                  if self.is_sample_step(o, i))
                      for o in self.host}
            out.append(Stretch(n, end, emits, checkpoint, counts))
            s += n
        return out

    def device_init(self, xp):
        """The carries of every output's time steps."""
        out = {}
        for b in self._outputs.values():
            out.update(b.init(xp))
        return out

    def device_step(self, carries, fields, step_index, xp):
        for b in self._outputs.values():
            carries = b.advance(carries, fields, self._ends(b, step_index), xp)
        return carries

    def host_step(self, samples, fields, step_index, time, xp, carries):
        """For builders that step in Python: append ``(time, host fields)`` to
        ``samples[name]`` for each host step that receives something now."""
        for o in self.host:
            if self.is_sample_step(o, step_index):
                samples.setdefault(o.name, []).append(
                    (time, self.host_values(o, fields, xp, carries)))

    def stepped(self, carries):
        """For builders that step in Python: take the carries after one step."""
        self.carries = carries
        self._since_cut += 1

    def device_emit(self, carries, fields, names, xp):
        emitted = {}
        for o in self.device:
            if o.name in names:
                emitted[o.name], carries = self._outputs[o.name].emit(carries, fields, xp)
        return emitted, carries

    def at_cut(self, stretch, emitted, host_samples, model):
        t = stretch.end_time
        for o in self.device:
            if o.name in emitted:
                self._write(o, t, emitted[o.name])
        for o in self.host:
            if host_samples.get(o.name):
                self._worker.submit(o.name, "samples", list(host_samples[o.name]))
            if o.name in stretch.emits:
                self._worker.submit(o.name, "emit", (t, self._bounds(o, t)))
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
        """Wait for the host steps and close the worker.

        A sympl loop may stop between cuts: ``close`` first hands the plan the
        steps its monitor has seen since the last cut (``PlanMonitor.flush``),
        so the current time is the loop's.  The open period of each output is
        not written; with a ``Checkpoint`` in the plan, ``close`` writes a
        checkpoint at the current time, so a resumed run continues it.  With
        ``emit_partial=True``, every open period is first ended and written, with
        bounds (period start, current time).

        After a built model's ``run`` raised between cuts, the carries hold
        steps the plan's time does not (or the model is past it): ``close``
        warns and writes neither the checkpoint nor the partial periods.  A
        model past the plan's time with no steps in the carries (it ran
        elsewhere, e.g. through ``run_function``) gives that warning only when
        ``close`` has something to write (``emit_partial`` or a ``Checkpoint``).  After
        a host step raised in ``run``, ``close`` commits nothing more and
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
                    + "), so the plan's carries are not at the plan's time; close "
                    "writes no checkpoint and no partial period", UserWarning, stacklevel=2)
                self._finish_cut()
                return
            if emit_partial:
                t = self._time
                self._end_open_periods(t)
            self._finish_cut()
            if self._checkpoint is not None:
                self._write_checkpoint(self._model)
        finally:
            if self._worker is not None:
                self._worker.close()

    def _end_open_periods(self, t):
        """End every open period at ``t`` and write it."""
        xp = self._xp
        for o in self.outputs:
            b = self._outputs[o.name]
            self.carries, passed = b.end_open_periods(self.carries, xp)
            if o.host is None:
                if not passed:
                    continue
                out, self.carries = b.emit(self.carries, None, xp)
                self._write(o, t, out)
            else:
                if passed:
                    values = b.leaving(self.carries, None, xp)
                    self._worker.submit(o.name, "samples", [
                        (t, {n: np.array(v) for n, v in values.items()})])
                if self._period_start[o.name] >= t:
                    continue
                self._worker.submit(o.name, "emit", (t, self._bounds(o, t)))
            self._period_start[o.name] = t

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
            raise ValueError(
                f"{ckpt['path']}: checkpoint format {ckpt.get('format')!r}, and this climt "
                f"reads format {_CKPT_FORMAT}; finish the run with the climt that started "
                "it, or start a fresh run in a new root")
        mine = self.signature()
        if repr(ckpt["signature"]) != repr(mine):
            raise ValueError(
                f"the checkpoint {ckpt['path']} was written by a plan with another "
                f"signature; resume with the same outputs.\n  checkpoint: "
                f"{ckpt['signature']!r}\n  this plan:  {mine!r}")
        if ckpt["timestep"] != timestep:
            raise ValueError(f"the checkpoint {ckpt['path']} was written with dt = "
                             f"{_fmt_dt(ckpt['timestep'])}, this run has dt = {_fmt_dt(timestep)}")

    def _check_carry_layout(self, ckpt, xp):
        """Refuse a checkpoint whose carries are laid out otherwise
        than this climt lays out the plan's (keys and shapes), before anything
        is restored: a JAX kernel would fail on them with a pytree error."""
        def layout(carries):
            return _map(lambda v: tuple(np.shape(v)), carries)

        mine, theirs = layout(self.device_init(xp)), layout(ckpt["device"])
        if mine != theirs:
            raise ValueError(
                f"the checkpoint {ckpt['path']} holds carries with another carry "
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
        for o in self.outputs:
            for step in o.steps:
                if hasattr(step, "period"):
                    step.period.step_multiple(self._timestep)
                    # type check (Monthly needs datetimes)
                    emit_times(step.period, self.epoch, start_time, start_time)

    def _find_gates(self, start_time, step_index):
        """``{"<output>/<j>": (k, offset)}``: the period ends after the steps with
        ``(step_index - offset) % k == 0``, those that end on the calendar grid of
        the schedule.  The last time step of an output without a host step has
        none: its period ends at a cut."""
        periods = {}
        for b in self._outputs.values():
            inside = b.times if b.output.host is not None else b.times[:-1]
            for j, position in enumerate(inside):
                periods[b.key(j)] = b.steps[position].period
        if not periods:
            return {}
        since_anchor, rem = divmod(start_time - Every._anchor(self.epoch), self._timestep)
        if rem != timedelta(0):
            raise ValueError(f"the run starts at {start_time}, which is not on the "
                             f"dt = {_fmt_dt(self._timestep)} grid of its output periods")
        gates = {}
        for key, period in periods.items():
            k = period.step_multiple(self._timestep)
            gates[key] = (k, (step_index - since_anchor) % k)
        return gates

    def _bounds(self, output, t):
        """``(period start, t)``; None for instantaneous output (CF: no bounds)."""
        return None if output.instantaneous else (self._period_start[output.name], t)

    def _write(self, output, t, arrays):
        arrays = {k: np.asarray(v) for k, v in arrays.items()}
        bounds = self._bounds(output, t)
        if self.store is None:
            self.results[output.name].append((t, bounds, arrays))
            return
        b = self._outputs[output.name]
        cm = output.cell_methods()
        attrs = {n: {"cell_methods": cm} for n in b.specs} if cm else {}
        self.store.append_grids(output.name, t, bounds, arrays, b.output_specs(), attrs,
                                coords=b.coords(b.specs))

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
