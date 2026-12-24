"""``filters=``: what happens to the model's fields before an analysis sees them.

A filter is a transform (``PressureLevels``, ``ZonalMean``, ``GlobalMean`` or a
user's own; the interface is in ``climt.io.fields``) or a ``Mean`` over a window
of time.  :class:`FilterChain` runs them in the order written.  It is split at
each ``Mean``: the plan runs the transforms before it at every step the chain
reads the model, adds the result to the window's carry, and hands the mean on
when the window closes.

The model fields a filter names in ``requires`` go through the filters before
it as well, so interpolating after a ``Mean`` uses the mean pressure of the same
window.  Inside a chain such a field is keyed ``"@<name>"``, apart from the
analysis's own field of that name.  A filter is given only the fields it names.

Written against ``xp`` (numpy or ``jax.numpy``); nothing branches on an array
value.
"""
from datetime import timedelta

from climt.io.schedule import Every

_DAY = timedelta(days=1)


# -- the time mean: one implementation for TimeMean and Mean ------------------------
def mean_init(specs, skip_nan, xp):
    """The empty carry of a mean of fields with ``specs``.  With ``skip_nan`` it
    counts the valid samples of every cell."""
    carry = {"n_samples": xp.zeros((), dtype=xp.int64)}
    for n, s in specs.items():
        carry["sum:" + n] = xp.zeros(s.shape, dtype=xp.float64)
    if skip_nan:
        for n, s in specs.items():
            carry["count:" + n] = xp.zeros(s.shape, dtype=xp.float64)
    return carry


def mean_add(carry, values, skip_nan, xp):
    new = {"n_samples": carry["n_samples"] + 1}
    for n, v in values.items():
        v = xp.asarray(v, dtype=xp.float64)
        if skip_nan:
            ok = ~xp.isnan(v)
            new["sum:" + n] = carry["sum:" + n] + xp.where(ok, v, 0.0)
            new["count:" + n] = carry["count:" + n] + ok
        else:
            new["sum:" + n] = carry["sum:" + n] + v
    return new


def mean_value(carry, names, skip_nan, xp):
    """The mean of each name; NaN where there is no (valid) sample."""
    out = {}
    for n in names:
        c = carry["count:" + n] if skip_nan else carry["n_samples"]
        out[n] = xp.where(c > 0, carry["sum:" + n] / xp.where(c > 0, c, 1), xp.nan)
    return out


# -- filters ---------------------------------------------------------------------
class Mean:
    """A mean over windows of ``over`` (an ``Every``), for use in ``filters=``.

    ``Mean(Every(hours=3))`` closes a window at 03:00, 06:00 ...; what follows
    it, and the analysis itself, run once per window, at its end.  The windows
    count from 00:00 of the epoch's date, as emits do, so a run that starts
    inside a window closes a shorter first one."""

    requires = ()

    def __init__(self, over):
        if not isinstance(over, Every):
            raise TypeError(f"Mean needs an Every, such as Mean(Every(hours=3)), not {over!r}")
        self.over = over
        self.label = "mean" + over.label

    def __repr__(self):
        return f"Mean({self.over!r})"

    def signature(self):
        return ("Mean", self.over.label)

    def cell_methods(self):
        return f"time: mean (comment: over {self.over.label})"


def _get(mapping, key, who):
    try:
        return mapping[key]
    except KeyError:
        raise KeyError(f"{who!r} needs the field {key!r}, which is not available") from None


def check_filters(filters):
    """``TypeError`` unless ``filters`` is a list of transforms and ``Mean``s."""
    if not isinstance(filters, (list, tuple)):
        raise TypeError(f"filters= takes a list of filters, not {filters!r}")
    for f in filters:
        if not (isinstance(f, Mean) or (hasattr(f, "spec") and hasattr(f, "apply"))):
            raise TypeError(
                f"{f!r} is not a filter: filters= takes PressureLevels, ZonalMean, "
                "GlobalMean, Mean, or an object with their spec and apply methods")


class FilterChain:
    """The filters of one analysis, in order.

    ``windows`` holds the position of each ``Mean``.  ``nan_from`` is the
    position of the filter whose NaN means "no value here" (``PressureLevels``,
    or whatever ``levels=`` holds): everything after it ignores NaN."""

    def __init__(self, filters, nan_from=None):
        self.filters = tuple(filters)
        self.windows = tuple(i for i, f in enumerate(self.filters) if isinstance(f, Mean))
        nan = [i for i, f in enumerate(self.filters) if getattr(f, "gives_nan", False)]
        if len(nan) > 1:
            raise ValueError("filters= takes one PressureLevels: after the first there are "
                             "no model levels left; give all pressures to one")
        self.nan_from = nan_from if nan_from is not None else (nan[0] if nan else None)

    @property
    def requires(self):
        return tuple(dict.fromkeys(self._needed(0)))

    def _needed(self, position):
        """The model fields the filters from ``position`` on read."""
        return [n for f in self.filters[position:] for n in getattr(f, "requires", ())]

    def skips_nan(self, position):
        return self.nan_from is not None and position > self.nan_from

    def check_schedules(self, sample, emit):
        """Refuse schedules that do not nest: each period (``sample``, every
        window, ``emit``) must be a whole multiple of the one before it."""
        if not self.windows:
            return
        steps = [(f"sample={sample!r}", sample)] if sample is not None else []
        steps += [(repr(self.filters[i]), self.filters[i].over) for i in self.windows]
        for (_, a), (name, b) in zip(steps, steps[1:]):
            if isinstance(a, Every) and b.period % a.period != timedelta(0):
                raise ValueError(f"{name} averages over {b.label}, which is not a whole "
                                 f"multiple of the {a.label} between its samples")
        last = self.filters[self.windows[-1]].over
        # Calendar months start at 00:00, any day: the window must divide a day.
        period = emit.period if isinstance(emit, Every) else _DAY
        if period % last.period != timedelta(0):
            raise ValueError(f"windows of {last.label} do not fit in the emit period "
                             f"{emit.label}: a mean would belong to two periods")

    def coords(self):
        out = {}
        for f in self.filters:
            if hasattr(f, "coords"):
                out.update(f.coords())
        return out

    def bind(self, raw, specs):
        """The chain for fields with specs ``raw`` (by name), in a model whose
        fields have ``specs``."""
        return BoundChain(self, raw, specs)


class BoundChain:
    """A :class:`FilterChain` with the specs of its fields before every filter.

    ``specs`` are those of the fields the analysis sees.  A value set is a dict
    keyed as in the module docstring; ``run(values, start, stop, xp)`` applies
    the transforms from position ``start`` up to ``stop``."""

    def __init__(self, chain, raw, specs):
        self.chain = chain
        self._names = tuple(raw)
        # A model without a field some filter reads is refused by the plan,
        # with the analysis's name; here the filter's own error is enough.
        stage = {**raw, **{"@" + n: specs[n] for n in chain.requires if n in specs}}
        self._stages, self._unchanged = [stage], []
        for i, f in enumerate(chain.filters):
            keep = set(raw) | {"@" + n for n in chain._needed(i + 1)}
            given = self._given(f, stage)
            nxt, unchanged = {}, set()
            for key, spec in stage.items():
                if key not in keep:
                    continue
                if not isinstance(f, Mean):
                    try:
                        spec = f.spec(spec, given)
                    except ValueError as exc:
                        if key in raw:
                            raise ValueError(f"field {key!r}: {exc}") from None
                        unchanged.add(key)      # a field only a later filter reads
                nxt[key] = spec
            self._unchanged.append(unchanged)
            self._stages.append(nxt)
            stage = nxt
        self.specs = {n: stage[n] for n in raw}

    @staticmethod
    def _given(f, mapping):
        """What a filter names in ``requires``, under the model's names."""
        return {n: mapping["@" + n] for n in getattr(f, "requires", ()) if "@" + n in mapping}

    def source(self, raw, fields):
        """The values entering the chain: the analysis's raw values and the model
        fields its filters read."""
        out = dict(raw)
        for i, f in enumerate(self.chain.filters):
            for n in getattr(f, "requires", ()):
                out["@" + n] = _get(fields, n, f.label)
        return out

    def run(self, values, start, stop, xp):
        for i in range(start, stop):
            f = self.chain.filters[i]
            specs = self._stages[i]
            given, given_specs = self._given(f, values), self._given(f, specs)
            # A filter that takes no skip_nan (the five-argument form) is given
            # it only when it is True.
            extra = {"skip_nan": True} if self.chain.skips_nan(i) else {}
            out = {}
            for key in self._stages[i + 1]:
                v = values[key]
                if key not in self._unchanged[i]:
                    v, _ = f.apply(v, specs[key], given, given_specs, xp, **extra)
                out[key] = v
            values = out
        return values

    # -- windows: ``i`` counts the chain's Means ------------------------------------
    def segment(self, i):
        """``(start, stop)`` of the transforms that feed window ``i``; for ``i``
        past the last window, of those the analysis itself applies."""
        w = self.chain.windows
        return (w[i - 1] + 1 if i else 0,
                w[i] if i < len(w) else len(self.chain.filters))

    def window_init(self, i, xp):
        """``closed`` is 1 from a window's last sample to the next one's first.
        The sums stay until then, so the mean can be read after it closed.

        The sums are of departures from the window's first sample (0 where that
        is NaN), so a field that does not change, such as a coordinate a tracker
        reads, keeps its exact value."""
        position = self.chain.windows[i]
        specs = self._stages[position]
        return {"closed": xp.ones((), dtype=xp.int64),
                **{"first:" + n: xp.zeros(s.shape, dtype=xp.float64) for n, s in specs.items()},
                **mean_init(specs, self.chain.skips_nan(position), xp)}

    def window_add(self, i, carry, values, closes, xp):
        """Add one sample; ``closes`` says it is the window's last."""
        fresh = carry["closed"] == 1
        new = {"closed": xp.asarray(closes, dtype=xp.int64)}
        departures = {}
        for n, v in values.items():
            v = xp.asarray(v, dtype=xp.float64)
            first = xp.where(fresh, xp.where(xp.isnan(v), 0.0, v), carry["first:" + n])
            new["first:" + n], departures[n] = first, v - first
        sums = {k: xp.where(fresh, xp.zeros_like(v), v) for k, v in carry.items()
                if k != "closed" and not k.startswith("first:")}
        skip_nan = self.chain.skips_nan(self.chain.windows[i])
        return {**new, **mean_add(sums, departures, skip_nan, xp)}

    def window_mean(self, i, carry, xp):
        position = self.chain.windows[i]
        mean = mean_value(carry, self._stages[position], self.chain.skips_nan(position), xp)
        return {n: carry["first:" + n] + v for n, v in mean.items()}
