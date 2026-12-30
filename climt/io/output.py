"""``Output``: a name, a list of fields and a list of steps; whatever leaves the
last step is written under the name.

``BoundOutput`` is an output in a model whose field specs are known.  Its steps
are split at the time steps: each time step but ``Sample`` has a carry, and the
transforms between two of them run when the first one's period ends.

The model fields a transform names in ``requires`` pass through the steps before
it, so interpolating after a ``Mean`` uses the mean pressure of the same period.
In a value set such a field is keyed ``"@<name>"``, apart from an output field
of that name.  It goes through a transform only if that changes its dimensions
(pressure must be averaged by a ``ZonalMean``, but not by a step that takes
anomalies), and every time step but ``Sample`` takes its mean.
"""
import copy
from datetime import timedelta

import numpy as np

from climt._core.compile import ArraySpec
from climt.io.schedule import Every, Monthly
from climt.io.signature import function_signature
from climt.io.steps import HostStep, Mean, PressureLevels, Sample, Step, TimeStep, Transform

_DAY = timedelta(days=1)
_COUNT = ArraySpec("1", (), ())


def _get(mapping, key, who):
    try:
        return mapping[key]
    except KeyError:
        raise KeyError(f"{who!r} needs the field {key!r}, which is not available") from None


def when(condition, fn, carry):
    """``fn(carry)`` where ``condition``, else ``carry``: a Python ``if`` for a
    concrete condition, ``lax.cond`` for a traced one (the JAX builders)."""
    if isinstance(condition, (bool, np.bool_)):
        return fn(carry) if condition else carry
    from jax import lax
    return lax.cond(condition, fn, lambda c: c, carry)


class Derived:
    """A field computed from others: ``fn(xp, **arrays)``; usable wherever a field name is.

    ``fn`` enters the plan's signature by its bytecode, constants and names and
    by the values of its defaults and closure cells.  Only simple values
    (numbers, strings, bytes, None and tuples of them) enter by value; any other
    closure or default value (an array, a dict, an object) enters by its type
    name only, so changing its contents does not change the signature."""

    def __init__(self, name, units, dims, inputs, fn):
        self.name, self.units, self.dims = name, units, tuple(dims)
        self.inputs, self.fn = tuple(inputs), fn

    def __repr__(self):
        return f"Derived({self.name!r})"

    def compute(self, xp, fields):
        return self.fn(xp, **{i: _get(fields, i, self.name) for i in self.inputs})

    def spec(self, specs):
        sizes = {}
        for i in self.inputs:
            s = _get(specs, i, self.name)
            sizes.update(zip(s.dims, s.shape))
        missing = [d for d in self.dims if d not in sizes]
        if missing:
            raise ValueError(
                f"Derived {self.name!r}: its dims name {missing[0]!r}, which none of its "
                f"inputs {self.inputs} has")
        return ArraySpec(self.units, self.dims, tuple(sizes[d] for d in self.dims))

    def signature(self):
        return (("Derived", self.name, self.units, self.dims, self.inputs)
                + function_signature(self.fn))


def _list_of(what, value, example):
    if isinstance(value, str) or not isinstance(value, (list, tuple)):
        raise TypeError(f"{what} must be a list, such as {example}, not {value!r}")
    return tuple(value)


class Output:
    """One thing a run writes.

    Parameters
    ----------
    name : str
        What to call it in the store: ``open_run(path)[name]``.
    fields : list
        Names of model fields, and ``Derived`` fields.
    steps : list
        What happens to the fields, in order.  At least one step must have a
        period (``Sample``, ``Mean``, ``Min``, ``Max`` or a host step such as a
        tracker): the last of them says when the output is written.  Each period
        must be a whole multiple of the one before it.

    Examples
    --------
    >>> Output("daily", ["air_temperature"], [PressureLevels([50000]), Mean(Every(days=1))])
    >>> Output("hottest_day", ["surface_temperature"], [Mean(Every(days=1)), Max(Monthly())])
    """

    def __init__(self, name, fields, steps):
        if not isinstance(name, str) or not name or "/" in name or "\\" in name:
            raise ValueError(f"an Output's name must be a non-empty string without a path "
                             f"separator, not {name!r}")
        self.name = name
        self.fields = _list_of(f"{name}: fields", fields, '["air_temperature"]')
        self.steps = _list_of(f"{name}: steps", steps, "[Mean(Every(days=1))]")
        names = self.field_names
        if not names:
            raise ValueError(f"{name}: no fields")
        for f in self.fields:
            if not isinstance(f, (str, Derived)):
                raise TypeError(f"{name}: a field is a name or a Derived, not {f!r}")
        twice = [n for n in names if names.count(n) > 1]
        if twice:
            raise ValueError(f"{name}: the field {twice[0]!r} is listed twice")
        self._check_steps()
        self.times = tuple(i for i, s in enumerate(self.steps) if isinstance(s, TimeStep))
        self.host = self.steps[-1] if isinstance(self.steps[-1], HostStep) else None
        self.period = [s for s in self.steps if hasattr(s, "period")][-1].period

    def _check_steps(self):
        for s in self.steps:
            if not isinstance(s, Step):
                hint = (f"; write {s.__name__}(...)" if isinstance(s, type)
                        and issubclass(s, Step) else "")
                raise TypeError(f"{self.name}: {s!r} is not a step{hint}")
            if isinstance(s, (TimeStep, HostStep)) and not hasattr(s, "period"):
                raise TypeError(f"{self.name}: {type(s).__name__} has no period; its __init__ "
                                "must call super().__init__(period)")
        for s in self.steps[:-1]:
            if isinstance(s, HostStep):
                raise ValueError(f"{self.name}: {s!r} runs on the host, so it must be the "
                                 "last step")
        if sum(isinstance(s, PressureLevels) for s in self.steps) > 1:
            raise ValueError(f"{self.name}: one PressureLevels per output: after the first "
                             "there are no model levels left; give all pressures to one")
        timed = [s for s in self.steps if hasattr(s, "period")]
        if not timed:
            raise ValueError(f"{self.name}: nothing says when to write; end the steps with "
                             "Sample, Mean, Min or Max, such as Sample(Every(hours=6)) for "
                             "snapshots")
        for a, b in zip(timed, timed[1:]):
            if isinstance(a.period, Monthly):
                raise ValueError(f"{self.name}: {b!r} follows {a!r}, but Monthly() can only "
                                 "be the last period")
            if isinstance(b.period, Every):
                whole = b.period.period % a.period.period == timedelta(0)
                needs = "each period must be a whole multiple of the one before it"
            else:
                # Months start at 00:00, on any day.
                whole = _DAY % a.period.period == timedelta(0)
                needs = "a period before Monthly() must divide a day"
            if not whole:
                raise ValueError(f"{self.name}: {b!r} cannot follow {a!r}: {needs}")

    def __repr__(self):
        return f"Output({self.name!r}, {list(self.fields)}, {list(self.steps)})"

    @property
    def field_names(self):
        return tuple(f.name if isinstance(f, Derived) else f for f in self.fields)

    @property
    def requires(self):
        """The model fields its transforms read."""
        return self._required_from(0)

    def _required_from(self, position):
        return tuple(dict.fromkeys(n for s in self.steps[position:]
                                   if isinstance(s, Transform) for n in s.requires))

    @property
    def reads(self):
        """Every model field it reads."""
        own = [n for f in self.fields for n in (f.inputs if isinstance(f, Derived) else (f,))]
        return tuple(dict.fromkeys(own + list(self.requires)))

    @property
    def instantaneous(self):
        """True if its values belong to one time, not to a period."""
        return self.host is None and isinstance(self.steps[self.times[-1]], Sample)

    def signature(self):
        return ("Output", self.name,
                tuple(f.signature() if isinstance(f, Derived) else f for f in self.fields),
                tuple(s.signature() for s in self.steps))

    def cell_methods(self):
        """CF: the operations in the order applied.  A time step that is not the
        last says over which period it worked."""
        out = []
        for i, s in enumerate(self.steps):
            text = s.cell_methods() if isinstance(s, (Transform, TimeStep)) else ""
            if text and isinstance(s, TimeStep) and i != self.times[-1]:
                text += f" (comment: over {s.period.label})"
            out.append(text)
        return " ".join(t for t in out if t)


def check_unique_names(entries):
    seen = set()
    for e in entries:
        if e.name in seen:
            raise ValueError(f"two outputs are named {e.name!r}")
        seen.add(e.name)


class BoundOutput:
    """An :class:`Output` with the specs of its fields before every step.

    ``j`` counts the time steps.  The carry of time step ``j`` is, in the plan's
    carries under ``key(j)``::

        {"closed": 1 from the period's last sample to the next one's first,
         "n": the samples it holds,
         "own": the step's carry for the output's fields,
         "through": a Mean's carry for the fields later transforms read}

    A closed period's carry stays until the next sample, so its result can be
    read after it ends.  ``Sample`` has none: periods nest, so what it passes on
    is there when it fires."""

    def __init__(self, output, specs):
        self.output = output
        self.name = output.name
        # Its own PressureLevels: they remember which way this model's pressure runs.
        self.steps = tuple(copy.copy(s) if isinstance(s, PressureLevels) else s
                           for s in output.steps)
        self.times = output.times
        self._nan_from = next((i for i, s in enumerate(self.steps)
                               if isinstance(s, Transform) and s.gives_nan), None)
        stage = {n: (f.spec(specs) if isinstance(f, Derived) else _get(specs, f, self.name))
                 for n, f in zip(output.field_names, output.fields)}
        stage.update({"@" + n: _get(specs, n, self.name) for n in output.requires})
        self._stages, self._untouched = [stage], []
        for i, s in enumerate(self.steps):
            stage, untouched = self._after(i, s, stage)
            self._stages.append(stage)
            self._untouched.append(untouched)
        #: The specs of the fields after the last step.
        self.specs = stage

    def _after(self, i, step, stage):
        own = {n: s for n, s in stage.items() if not n.startswith("@")}
        through = {n: s for n, s in stage.items()
                   if n[:1] == "@" and n[1:] in self.output._required_from(i + 1)}
        untouched = set()
        if isinstance(step, TimeStep):
            own = dict(step.output_specs(own))
        elif isinstance(step, Transform):
            for n, s in own.items():
                try:
                    own[n] = step.spec(s)
                except ValueError as exc:
                    raise ValueError(f"{self.name}: field {n!r}: {exc}") from None
            for n, s in through.items():
                try:
                    new = step.spec(s)
                except ValueError:       # it lacks the dimension the step removes
                    new = s
                if new.dims == s.dims and new.shape == s.shape:
                    untouched.add(n)
                else:
                    through[n] = new
        return {**own, **through}, untouched

    def bind_pressure(self, air_pressure, spec):
        """Tell the ``PressureLevels`` which way pressure runs (a concrete array)."""
        for s in self.steps:
            if isinstance(s, PressureLevels):
                s.bind(air_pressure, spec)

    def key(self, j):
        return f"{self.name}/{j}"

    def _step(self, j):
        return self.steps[self.times[j]]

    def _stateful(self, j):
        return not isinstance(self._step(j), Sample)

    def _skip_nan(self, position):
        return self._nan_from is not None and position > self._nan_from

    def coords(self, specs):
        """The coordinates its transforms make, of the dimensions in ``specs``."""
        used = {d for s in specs.values() for d in s.dims}
        return {k: v for s in self.steps if isinstance(s, Transform)
                for k, v in s.coords().items() if k in used}

    # -- values ----------------------------------------------------------------------
    def _transform(self, values, start, stop, xp):
        """``values`` after the transforms from position ``start`` up to ``stop``."""
        for i in range(start, stop):
            step, specs = self.steps[i], self._stages[i]
            fields = {n: values["@" + n] for n in step.requires}
            fspecs = {n: specs["@" + n] for n in step.requires}
            values = {n: values[n] if n in self._untouched[i] else
                      step.transform(values[n], specs[n], fields, fspecs, xp,
                                     skip_nan=self._skip_nan(i))[0]
                      for n in self._stages[i + 1]}
        return values

    def _entering(self, j, carries, fields, xp):
        """What time step ``j`` receives; past the last one, what leaves the
        output's transforms."""
        if j == 0:
            values = {n: f.compute(xp, fields) if isinstance(f, Derived) else
                      _get(fields, f, self.name)
                      for n, f in zip(self.output.field_names, self.output.fields)}
            values.update({"@" + n: _get(fields, n, self.name) for n in self.output.requires})
            start = 0
        else:
            values = self._result(j - 1, carries, fields, xp)
            start = self.times[j - 1] + 1
        stop = self.times[j] if j < len(self.times) else (
            len(self.steps) - (self.output.host is not None))
        return self._transform(values, start, stop, xp)

    def _result(self, j, carries, fields, xp):
        """What time step ``j`` passes on at the end of its period."""
        if not self._stateful(j):
            return self._entering(j, carries, fields, xp)
        step, carry = self._step(j), carries[self.key(j)]
        specs = self._stages[self.times[j] + 1]
        out = dict(step.value(carry["own"], xp))
        expected = {n: tuple(s.shape) for n, s in specs.items() if not n.startswith("@")}
        got = {n: tuple(xp.shape(v)) for n, v in out.items()}
        if got != expected:
            raise ValueError(f"{self.name}: {type(step).__name__}.value returned arrays of "
                             f"shape {got} where its output_specs() says {expected}")
        if "through" in carry:
            through = Mean(step.period).value(carry["through"], xp)
            out.update({n: v for n, v in through.items() if n in specs})
        return out

    # -- carries ---------------------------------------------------------------------
    def _empty(self, j, xp):
        position = self.times[j]
        step, specs = self._step(j), self._stages[position]
        own = {n: s for n, s in specs.items() if not n.startswith("@")}
        through = {n: s for n, s in specs.items() if n.startswith("@")}
        skip_nan = self._skip_nan(position)
        out = {"n": xp.zeros((), dtype=xp.int64), "own": step.start(own, xp, skip_nan)}
        if through:
            out["through"] = Mean(step.period).start(through, xp, skip_nan)
        return out

    def init(self, xp):
        """``{key: carry}`` of its time steps."""
        return {self.key(j): {"closed": xp.ones((), dtype=xp.int64), **self._empty(j, xp)}
                for j in range(len(self.times)) if self._stateful(j)}

    def _add(self, j, carry, values, closes, xp):
        """``carry`` with one more sample; ``closes`` says it is the period's last."""
        step = self._step(j)
        held = {k: v for k, v in carry.items() if k != "closed"}
        held = when(carry["closed"] == 1, lambda _: self._empty(j, xp), held)
        own = {n: v for n, v in values.items() if not n.startswith("@")}
        new = {"closed": xp.asarray(closes, dtype=xp.int64), "n": held["n"] + 1,
               "own": step.update(held["own"], own, xp)}
        if "through" in held:
            through = {n: v for n, v in values.items() if n.startswith("@")}
            new["through"] = Mean(step.period).update(held["through"], through, xp)
        return new

    def advance(self, carries, fields, ends, xp):
        """``{key: carry}`` after one model step.  ``ends[j]`` says whether the
        period of time step ``j`` ends with it; the last one of an output without
        a host step ends at a cut (:meth:`emit`), so its entry is False."""
        out = dict(carries)
        feeds = True
        for j in range(len(self.times)):
            if self._stateful(j):
                key = self.key(j)

                def add(carry, j=j):
                    values = self._entering(j, out, fields, xp)
                    return self._add(j, carry, values, ends[j], xp)

                out[key] = when(feeds, add, out[key])
            feeds = ends[j]
        return out

    def _close(self, j, carries, xp):
        key = self.key(j)
        return {**carries, key: {**carries[key], "closed": xp.ones((), dtype=xp.int64)}}

    def leaving(self, carries, fields, xp):
        """Copies of the fields that leave the last device step now."""
        values = self._entering(len(self.times), carries, fields, xp)
        return {n: xp.array(v) for n, v in values.items()}

    def emit(self, carries, fields, xp):
        """``(arrays, carries)`` of an output without a host step, at the end of
        its period."""
        out = self.leaving(carries, fields, xp)
        j = len(self.times) - 1
        if self._stateful(j):
            carry = carries[self.key(j)]
            out["n_samples"] = carry["n"]
            if self.times[j] == len(self.steps) - 1:
                out.update({"n_valid_" + n: v
                            for n, v in self._step(j).n_valid(carry["own"]).items()})
            carries = self._close(j, carries, xp)
        return out, carries

    def end_open_periods(self, carries, xp):
        """``(carries, passed)``: end every period that holds samples now and hand
        its result on.  ``passed`` says whether the last time step had one.  A
        ``Sample`` passes nothing between its times."""
        passed = False
        for j in range(len(self.times)):
            if not self._stateful(j):
                passed = False
                continue
            key = self.key(j)
            if passed:
                values = self._entering(j, carries, None, xp)
                carries = {**carries, key: self._add(j, carries[key], values, False, xp)}
            passed = not int(carries[key]["closed"])
            if passed:
                carries = self._close(j, carries, xp)
        return carries, passed

    def output_specs(self):
        """The specs of everything :meth:`emit` returns."""
        out = dict(self.specs)
        j = len(self.times) - 1
        if self._stateful(j):
            out["n_samples"] = _COUNT
            position = self.times[j]
            if position == len(self.steps) - 1 and self._skip_nan(position):
                out.update({"n_valid_" + n: ArraySpec("1", s.dims, s.shape)
                            for n, s in self.specs.items()})
        return out
