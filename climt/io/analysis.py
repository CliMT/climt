"""Analyses: what an output plan computes from the model's fields.

A device analysis is written once against ``xp`` (numpy or ``jax.numpy``) and keeps
its running state in a *carry*, a dict of arrays, so that it can live in a scan
carry.  Nothing here branches on an array value.

The emit schedule is stored as ``emit_schedule``, because ``emit`` is the method
that closes a period.  ``levels`` and ``reduce`` are stored and enter the name and
the signature; applying them is done elsewhere.
"""
from climt._core.compile import ArraySpec


class Derived:
    """A field computed from others: ``fn(xp, **arrays)``; usable wherever a field name is."""

    def __init__(self, name, units, dims, inputs, fn):
        self.name, self.units, self.dims = name, units, tuple(dims)
        self.inputs, self.fn = tuple(inputs), fn

    def compute(self, xp, fields):
        return self.fn(xp, **{i: _get(fields, i, self.name) for i in self.inputs})

    def spec(self, specs):
        sizes = {}
        for i in self.inputs:
            s = _get(specs, i, self.name)
            sizes.update(zip(s.dims, s.shape))
        return ArraySpec(self.units, self.dims, tuple(sizes[d] for d in self.dims))

    def signature(self):
        return ("Derived", self.name, self.units, self.dims, self.inputs,
                getattr(self.fn, "__qualname__", repr(self.fn)))


def _get(mapping, key, who):
    try:
        return mapping[key]
    except KeyError:
        raise KeyError(f"{who!r} needs the field {key!r}, which is not available") from None


def _label(obj):
    return None if obj is None else getattr(obj, "label", type(obj).__name__)


class Analysis:
    """Common attributes: ``name``, ``fields``, ``sample``, ``emit_schedule``, ``on``."""

    kind = "analysis"
    on = "device"

    def __init__(self, fields, emit, sample=None, levels=None, reduce=None, name=None):
        self.fields = tuple(fields)
        self.emit_schedule = emit
        self.sample = sample
        self.levels, self.reduce = levels, reduce
        parts = [self.kind, emit.label]
        parts += [_label(x) for x in (reduce, levels) if x is not None]
        self.name = name if name is not None else "_".join(parts)

    @property
    def field_names(self):
        return tuple(f.name if isinstance(f, Derived) else f for f in self.fields)

    def signature(self):
        fields = tuple(f.signature() if isinstance(f, Derived) else f for f in self.fields)
        return (type(self).__name__, fields, _label(self.sample), self.emit_schedule.label,
                _label(self.reduce), _label(self.levels))


class DeviceAnalysis(Analysis):
    def _values(self, fields, xp):
        return {n: (f.compute(xp, fields) if isinstance(f, Derived)
                    else _get(fields, f, self.name))
                for n, f in zip(self.field_names, self.fields)}

    def _specs(self, specs):
        return {n: (f.spec(specs) if isinstance(f, Derived) else _get(specs, f, self.name))
                for n, f in zip(self.field_names, self.fields)}

    def output_specs(self, specs):
        return dict(self._specs(specs))

    def cell_methods(self):
        return ""

    def init(self, specs, xp):
        return {}

    def update(self, carry, fields, xp):
        return carry

    def emit(self, carry, fields, xp):
        raise NotImplementedError


class Snapshot(DeviceAnalysis):
    kind = "snapshot"

    def __init__(self, fields, emit, levels=None, reduce=None, name=None):
        super().__init__(fields, emit, None, levels, reduce, name)

    def emit(self, carry, fields, xp):
        return {n: xp.asarray(v) + 0 for n, v in self._values(fields, xp).items()}, carry


class _TimeAccumulator(DeviceAnalysis):
    def __init__(self, fields, emit, sample=None, levels=None, reduce=None, name=None):
        super().__init__(fields, emit, sample, levels, reduce, name)

    def output_specs(self, specs):
        out = dict(self._specs(specs))
        out["n_samples"] = ArraySpec("1", (), ())
        if self.levels is not None:
            out["n_valid"] = ArraySpec("1", out[self.field_names[0]].dims,
                                       out[self.field_names[0]].shape)
        return out

    def _fresh(self, carry, xp):
        return {k: xp.zeros_like(v) for k, v in carry.items()}

    def _outputs(self, carry, xp):
        raise NotImplementedError

    def emit(self, carry, fields, xp):
        out = self._outputs(carry, xp)
        out["n_samples"] = carry["n_samples"]
        return out, self._fresh(carry, xp)


class TimeMean(_TimeAccumulator):
    kind = "time_mean"

    def cell_methods(self):
        return "time: mean"

    def init(self, specs, xp):
        carry = {"n_samples": xp.zeros((), dtype=xp.int64)}
        for n, s in self._specs(specs).items():
            carry["sum:" + n] = xp.zeros(s.shape, dtype=xp.float64)
            carry["count:" + n] = xp.zeros(s.shape, dtype=xp.float64)
        return carry

    def update(self, carry, fields, xp):
        new = {"n_samples": carry["n_samples"] + 1}
        for n, v in self._values(fields, xp).items():
            v = xp.asarray(v, dtype=xp.float64)
            ok = ~xp.isnan(v)
            new["sum:" + n] = carry["sum:" + n] + xp.where(ok, v, 0.0)
            new["count:" + n] = carry["count:" + n] + ok
        return new

    def _outputs(self, carry, xp):
        out = {}
        for n in self.field_names:
            c = carry["count:" + n]
            out[n] = xp.where(c > 0, carry["sum:" + n] / xp.where(c > 0, c, 1.0), xp.nan)
        if self.levels is not None:
            out["n_valid"] = carry["count:" + self.field_names[0]]
        return out


class _Extreme(_TimeAccumulator):
    _combine = None

    def init(self, specs, xp):
        carry = {"n_samples": xp.zeros((), dtype=xp.int64)}
        for n, s in self._specs(specs).items():
            carry["ext:" + n] = xp.full(s.shape, xp.nan, dtype=xp.float64)
        return carry

    def update(self, carry, fields, xp):
        f = getattr(xp, self._combine)
        new = {"n_samples": carry["n_samples"] + 1}
        for n, v in self._values(fields, xp).items():
            new["ext:" + n] = f(carry["ext:" + n], xp.asarray(v, dtype=xp.float64))
        return new

    def _fresh(self, carry, xp):
        return {k: (xp.zeros_like(v) if k == "n_samples" else xp.full_like(v, xp.nan))
                for k, v in carry.items()}

    def _outputs(self, carry, xp):
        out = {n: carry["ext:" + n] for n in self.field_names}
        if self.levels is not None:
            out["n_valid"] = (~xp.isnan(out[self.field_names[0]])).astype(xp.float64)
        return out


class TimeMin(_Extreme):
    kind = "time_min"
    _combine = "fmin"

    def cell_methods(self):
        return "time: minimum"


class TimeMax(_Extreme):
    kind = "time_max"
    _combine = "fmax"

    def cell_methods(self):
        return "time: maximum"


def check_unique_names(analyses):
    seen = {}
    for a in analyses:
        if a.name in seen:
            raise ValueError(f"two analyses are named {a.name!r}; give one a name=")
        seen[a.name] = a
