"""Analyses: what an output plan computes from the model's fields.

A device analysis is written once against ``xp`` (numpy or ``jax.numpy``) and keeps
its running state in a *carry*, a dict of arrays, so that it can live in a scan
carry.  Nothing here branches on an array value.

The emit schedule is stored as ``emit_schedule``, because ``emit`` is the method
that closes a period.  ``levels`` and ``reduce`` are stored and enter the name and
the signature; they are applied in ``_values`` (levels, then reduce).
"""
import hashlib
import types

from climt._core.compile import ArraySpec


def _const_repr(value):
    """``repr`` of a code constant that is the same in every process: nested code
    objects by their digest, frozensets sorted (their order follows the
    per-process string hash)."""
    if isinstance(value, types.CodeType):
        return "code:" + _code_digest(value)
    if isinstance(value, frozenset):
        return "frozenset(" + repr(sorted(_const_repr(v) for v in value)) + ")"
    if isinstance(value, tuple):
        return "(" + ", ".join(_const_repr(v) for v in value) + ",)"
    return repr(value)


def _code_digest(code):
    h = hashlib.sha256(code.co_code)
    h.update(_const_repr(code.co_consts).encode())
    h.update(repr(code.co_names).encode())
    return h.hexdigest()


_SIMPLE = (int, float, complex, str, bytes, bool, type(None))


def _value_repr(value):
    """Simple values (numbers, strings, tuples of them) by ``repr``; anything else
    by its type, since its ``repr`` may hold a memory address."""
    if isinstance(value, _SIMPLE):
        return repr(value)
    if isinstance(value, tuple):
        return "(" + ", ".join(_value_repr(v) for v in value) + ",)"
    return "<" + type(value).__qualname__ + ">"


def _fn_signature(fn):
    """``(module, qualname, digest)``: the digest covers the bytecode, constants
    and names, and the simple values of defaults and closure cells, so two
    functions defined in the same place with different bodies differ, and the
    same function gives the same value in every process."""
    code = getattr(fn, "__code__", None)
    if code is None:
        digest = None
    else:
        h = hashlib.sha256(_code_digest(code).encode())
        h.update(_value_repr(tuple(getattr(fn, "__defaults__", None) or ())).encode())
        cells = []
        for cell in getattr(fn, "__closure__", None) or ():
            try:
                cells.append(cell.cell_contents)
            except ValueError:   # an empty cell
                cells.append(None)
        h.update(_value_repr(tuple(cells)).encode())
        digest = h.hexdigest()
    return (getattr(fn, "__module__", None), getattr(fn, "__qualname__", repr(fn)), digest)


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
        return ("Derived", self.name, self.units, self.dims, self.inputs) + _fn_signature(self.fn)


def _get(mapping, key, who):
    try:
        return mapping[key]
    except KeyError:
        raise KeyError(f"{who!r} needs the field {key!r}, which is not available") from None


def _label(obj):
    return None if obj is None else getattr(obj, "label", type(obj).__name__)


def _sig(obj):
    if obj is None:
        return None
    return obj.signature() if hasattr(obj, "signature") else _label(obj)


def _spec_of(value, name):
    raise KeyError(f"{name!r}: output_specs must be called before values are transformed")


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
                _sig(self.reduce), _sig(self.levels))


class DeviceAnalysis(Analysis):
    def _raw_specs(self, specs):
        return {n: (f.spec(specs) if isinstance(f, Derived) else _get(specs, f, self.name))
                for n, f in zip(self.field_names, self.fields)}

    def _values(self, fields, xp):
        """Field values after ``levels`` then ``reduce``."""
        specs = getattr(self, "_bound_specs", None)
        raw = self._raw_specs(specs) if specs is not None else None
        out = {}
        for n, f in zip(self.field_names, self.fields):
            v = f.compute(xp, fields) if isinstance(f, Derived) else _get(fields, f, self.name)
            if self.levels is not None or self.reduce is not None:
                spec = raw[n] if raw is not None else _spec_of(v, n)
                for t in (self.levels, self.reduce):
                    if t is not None:
                        v, spec = t.apply(v, spec, fields, specs or {}, xp)
            out[n] = v
        return out

    def _specs(self, specs):
        self._bound_specs = specs
        out = {}
        for n, s in self._raw_specs(specs).items():
            for t in (self.levels, self.reduce):
                if t is not None:
                    s = t.spec(s, specs)
            out[n] = s
        return out

    def output_specs(self, specs):
        return dict(self._specs(specs))

    def _cell_methods(self, base):
        extra = self.reduce.cell_methods() if self.reduce is not None else ""
        return " ".join(x for x in (base, extra) if x)

    def cell_methods(self):
        return self._cell_methods("")

    def init(self, specs, xp):
        self._specs(specs)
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
            first = out[self.field_names[0]]
            out["n_valid"] = ArraySpec("1", first.dims, first.shape)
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
        return self._cell_methods("time: mean")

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
        return self._cell_methods("time: minimum")


class TimeMax(_Extreme):
    kind = "time_max"
    _combine = "fmax"

    def cell_methods(self):
        return self._cell_methods("time: maximum")


def check_unique_names(analyses):
    seen = {}
    for a in analyses:
        if a.name in seen:
            raise ValueError(f"two analyses are named {a.name!r}; give one a name=")
        seen[a.name] = a
