"""The steps an ``Output`` is made of.

A :class:`Transform` acts at one time: ``PressureLevels``, ``ZonalMean``,
``GlobalMean``, ``BoxMean``.  A :class:`TimeStep` takes a period and passes one result on at
its end: ``Sample``, ``Mean``, ``Min``, ``Max``.  Both run where the model runs,
written against ``xp`` (numpy or ``jax.numpy``), and never branch on an array
value, so they can be traced.  A :class:`HostStep` is Python on numpy copies
(a tracker) and can only come last.

NaN propagates, so a column that blows up shows in every output that reads it.
The exception is what follows ``PressureLevels``: a pressure outside a column's
range is NaN by design, so later steps ignore NaN (``skip_nan``)."""
import numpy as np

from climt._core.compile import ArraySpec
from climt.io.schedule import Every, Monthly
from climt.io.signature import value_repr

_DEGREES = ("degrees_north", "degree_north", "degrees", "degree", "deg", "degrees_N", "degN")
_DEGREES_EAST = ("degrees_east", "degree_east", "degrees", "degree", "deg", "degrees_E", "degE")
_RADIANS = ("radian", "radians", "rad")


def _drop(spec, dims):
    keep = [i for i, d in enumerate(spec.dims) if d not in dims]
    return ArraySpec(spec.units, tuple(spec.dims[i] for i in keep),
                     tuple(spec.shape[i] for i in keep))


def _need_dims(who, spec, dims):
    missing = [d for d in dims if d not in spec.dims]
    if missing:
        raise ValueError(f"{who} averages over {missing[0]!r}, which this field does not "
                         f"have (dims {tuple(spec.dims)})")


def _masked_mean(xp, v, w, axes, skip_nan):
    """Mean of ``v`` over ``axes`` with weights ``w``.  With ``skip_nan`` NaN is
    ignored (NaN where none is valid); otherwise any NaN makes the mean NaN."""
    v = xp.asarray(v, dtype=xp.float64)
    w = xp.broadcast_to(xp.asarray(w, dtype=xp.float64), v.shape)
    if not skip_nan:
        return xp.sum(v * w, axis=axes) / xp.sum(w, axis=axes)
    ok = ~xp.isnan(v)
    num = xp.sum(xp.where(ok, v * w, 0.0), axis=axes)
    den = xp.sum(xp.where(ok, w, 0.0), axis=axes)
    return xp.where(den > 0, num / xp.where(den > 0, den, 1.0), xp.nan)


class Step:
    """What the steps share.  ``signature()`` tells a step from another of its
    class when a run resumes: its simple attributes (numbers, strings, tuples of
    them) count by value, others by type, and names that start with ``_`` not at
    all."""

    def signature(self):
        return (type(self).__qualname__,) + tuple(
            (k, v.label if isinstance(v, (Every, Monthly)) else value_repr(v))
            for k, v in sorted(vars(self).items()) if not k.startswith("_"))

    def __repr__(self):
        return type(self).__name__


# -- transforms ------------------------------------------------------------------
class Transform(Step):
    """A step that acts on each field at one time.

    To write your own, define ``apply(self, field, xp)``.  If it needs other
    model fields, name them in ``requires`` and take them as keywords:
    ``requires = ("air_pressure",)`` with ``apply(self, field, xp,
    air_pressure)``.  If it changes the dimensions or the units, also define
    ``spec(self, spec)``, from the field's ``ArraySpec`` to the result's.
    ``cell_methods()`` may give the CF description of the operation, and
    ``coords()`` the coordinates of new dimensions, ``{dim: values}``.

    The built-in transforms override ``transform``, which also gets the specs
    and whether to ignore NaN."""

    requires = ()
    gives_nan = False     # True if its NaN means "no value here"

    def spec(self, spec):
        return spec

    def cell_methods(self):
        return ""

    def coords(self):
        return {}

    def apply(self, field, xp, **fields):
        raise NotImplementedError(f"{type(self).__name__} needs an apply(field, xp) method")

    def transform(self, array, spec, fields, specs, xp, skip_nan=False):
        """``(result, its spec)`` of ``array`` with ``spec``; ``fields`` and
        ``specs`` hold what ``requires`` names."""
        out, expected = self.apply(array, xp, **fields), self.spec(spec)
        if tuple(xp.shape(out)) != tuple(expected.shape):
            raise ValueError(
                f"{type(self).__name__}.apply returned the shape {tuple(xp.shape(out))} where "
                f"its spec() says {tuple(expected.shape)} (dims {tuple(expected.dims)}); a "
                "transform that changes the dimensions must say so in spec()")
        return out, expected


class PressureLevels(Transform):
    """Interpolate to fixed pressures (Pa), linear in log pressure.

    Replaces ``mid_levels`` with ``plev``; NaN where a target lies outside a column's
    range.  The direction of pressure along ``mid_levels`` is fixed by ``bind``."""

    requires = ("air_pressure",)
    gives_nan = True

    def __init__(self, pressures_pa):
        self.pressures_pa = tuple(float(p) for p in pressures_pa)
        self._decreasing = None

    def signature(self):
        return ("PressureLevels", self.pressures_pa)

    def coords(self):
        return {"plev": np.array(self.pressures_pa)}

    def bind(self, air_pressure, spec=None, axis=None):
        """Record whether pressure decreases or increases along ``mid_levels``.

        Call with a concrete array before tracing, giving the level axis either as
        ``bind(air_pressure, specs["air_pressure"])`` (an ArraySpec; the axis is
        ``spec.dims.index("mid_levels")``) or as ``bind(air_pressure, axis=n)``."""
        if axis is None:
            axis = spec.dims.index("mid_levels") if spec is not None else 0
        d = np.diff(np.log(np.asarray(air_pressure, dtype=float)), axis=axis)
        if np.all(d < 0):
            self._decreasing = True
        elif np.all(d > 0):
            self._decreasing = False
        else:
            raise ValueError("air_pressure is not monotonic along mid_levels in every column")

    def spec(self, spec):
        if "mid_levels" not in spec.dims:
            return spec
        i = spec.dims.index("mid_levels")
        dims = spec.dims[:i] + ("plev",) + spec.dims[i + 1:]
        shape = spec.shape[:i] + (len(self.pressures_pa),) + spec.shape[i + 1:]
        return ArraySpec(spec.units, dims, shape)

    def transform(self, array, spec, fields, specs, xp, skip_nan=False):
        if "mid_levels" not in spec.dims:
            return array, spec
        if "air_pressure" not in specs:
            raise KeyError("PressureLevels needs the spec of air_pressure in specs")
        pdims = tuple(specs["air_pressure"].dims)
        if self._decreasing is None:
            self.bind(fields["air_pressure"], specs["air_pressure"])
        axis = spec.dims.index("mid_levels")
        # log p and the field are aligned by position once the level axis is
        # first, so their other dims must come in the same order.
        others = tuple(d for d in spec.dims if d != "mid_levels")
        pothers = tuple(d for d in pdims if d != "mid_levels")
        if others != pothers:
            raise ValueError(
                f"PressureLevels: the field's dims {tuple(spec.dims)} and air_pressure's "
                f"{pdims} must have their non-level dims in the same order")
        v = xp.moveaxis(xp.asarray(array, dtype=xp.float64), axis, 0)
        lp = xp.moveaxis(xp.log(xp.asarray(fields["air_pressure"], dtype=xp.float64)),
                         pdims.index("mid_levels"), 0)
        if self._decreasing:
            lp, v = xp.flip(lp, axis=0), xp.flip(v, axis=0)
        n = lp.shape[0]
        out = []
        for target in self.pressures_pa:
            lt = float(np.log(target))
            k = xp.clip(xp.sum(lp < lt, axis=0), 1, n - 1)[None]
            p0 = xp.take_along_axis(lp, k - 1, axis=0)[0]
            p1 = xp.take_along_axis(lp, k, axis=0)[0]
            v0 = xp.take_along_axis(v, k - 1, axis=0)[0]
            v1 = xp.take_along_axis(v, k, axis=0)[0]
            val = v0 + (lt - p0) / (p1 - p0) * (v1 - v0)
            inside = (lt >= lp[0]) & (lt <= lp[-1])
            out.append(xp.where(inside, val, xp.nan))
        return xp.moveaxis(xp.stack(out), 0, axis), self.spec(spec)


class GlobalMean(Transform):
    """Area-weighted mean over ``lat`` and ``lon``, weights cos(latitude).

    NaN propagates, unless ``skip_nan``."""

    requires = ("latitude",)

    def cell_methods(self):
        return "area: mean"

    def spec(self, spec):
        _need_dims("GlobalMean", spec, ("lat", "lon"))
        return _drop(spec, ("lat", "lon"))

    def transform(self, array, spec, fields, specs, xp, skip_nan=False):
        lat = xp.asarray(fields["latitude"], dtype=xp.float64)
        units = specs["latitude"].units if "latitude" in specs else "degrees_north"
        if units in _DEGREES:
            lat = xp.deg2rad(lat)
        elif units not in _RADIANS:
            raise ValueError(f"latitude has units {units!r}; expected degrees or radians")
        _need_dims("GlobalMean", spec, ("lat", "lon"))
        w = xp.cos(lat)
        ia, io = spec.dims.index("lat"), spec.dims.index("lon")
        shape = [1] * len(spec.dims)
        shape[ia] = lat.shape[0]
        if lat.ndim == 2:
            shape[io] = lat.shape[1]
            if ia > io:
                w = w.T
        w = w.reshape(shape)
        return _masked_mean(xp, array, w, (ia, io), skip_nan), self.spec(spec)


def _degrees(name, fields, specs, dim, degrees, xp):
    """The coordinate ``name`` along ``dim`` alone, in degrees; one with both
    horizontal dims is taken to be the same along the other."""
    value = xp.asarray(fields[name], dtype=xp.float64)
    units = specs[name].units
    if value.ndim == 2:
        value = xp.moveaxis(value, specs[name].dims.index(dim), 0)[:, 0]
    if units in _RADIANS:
        return xp.rad2deg(value)
    if units not in degrees:
        raise ValueError(f"{name} has units {units!r}; expected degrees or radians")
    return value


class BoxMean(Transform):
    """Area-weighted mean over the box ``lat=(south, north)``, ``lon=(west, east)``, degrees.

    A cell's weight is the area of its overlap with the box: (difference of
    sin latitude) x (difference of longitude). So a box of a few cells keeps
    its edges, instead of taking or leaving whole cells.

    The grid is a global one of latitudes and longitudes. Cell edges lie midway
    between cell centres, and at the poles. Longitudes count modulo 360: with
    ``west > east`` the box crosses the date line or Greenwich, so
    ``lon=(350, 10)`` is 20 degrees wide and ``lon=(0, 360)`` goes all the way
    round.

    NaN in the box propagates, unless ``skip_nan``; outside it is not read."""

    requires = ("latitude", "longitude")

    def __init__(self, lat, lon):
        south, north = (float(x) for x in lat)
        west, east = (float(x) for x in lon)
        if not -90.0 <= south < north <= 90.0:
            raise ValueError(f"BoxMean needs lat=(south, north) with -90 <= south < north <= 90, "
                             f"not {lat!r}")
        if not 0.0 < abs(east - west) <= 360.0:
            raise ValueError(f"BoxMean needs lon=(west, east), two longitudes that differ by at "
                             f"most 360 degrees, not {lon!r}")
        self.lat = (south, north)
        self.lon = (west, east)

    def __repr__(self):
        return f"BoxMean(lat={self.lat}, lon={self.lon})"

    def cell_methods(self):
        return "area: mean"

    def spec(self, spec):
        _need_dims("BoxMean", spec, ("lat", "lon"))
        return _drop(spec, ("lat", "lon"))

    def _latitude_weights(self, centres, xp):
        """Difference of sin latitude over the part of each cell in the box."""
        first = xp.where(centres[0] > centres[-1], 90.0, -90.0)
        edges = xp.concatenate([first[None], 0.5 * (centres[1:] + centres[:-1]), -first[None]])
        low = xp.maximum(xp.minimum(edges[1:], edges[:-1]), self.lat[0])
        high = xp.minimum(xp.maximum(edges[1:], edges[:-1]), self.lat[1])
        return xp.where(high > low, xp.sin(xp.deg2rad(high)) - xp.sin(xp.deg2rad(low)), 0.0)

    def _longitude_weights(self, centres, xp):
        """Degrees of longitude of the part of each cell in the box."""
        west, box = self.lon[0], (self.lon[1] - self.lon[0]) % 360.0 or 360.0
        if centres.shape[0] == 1:
            return xp.full((1,), box)
        # To the next centre, the short way round: negative where longitude decreases.
        after = (xp.roll(centres, -1) - centres + 180.0) % 360.0 - 180.0
        before = xp.roll(after, 1)
        width = 0.5 * xp.abs(before + after)
        start = (centres - 0.5 * xp.where(after > 0, before, -after) - west) % 360.0
        # Degrees east of the box's western edge: the cell is [start, start + width],
        # the box [0, box] and, once round, [360, 360 + box].
        end = start + width
        return (xp.maximum(xp.minimum(end, box) - start, 0.0)
                + xp.maximum(xp.minimum(end, 360.0 + box) - 360.0, 0.0))

    def transform(self, array, spec, fields, specs, xp, skip_nan=False):
        _need_dims("BoxMean", spec, ("lat", "lon"))
        lat = self._latitude_weights(
            _degrees("latitude", fields, specs, "lat", _DEGREES, xp), xp)
        lon = self._longitude_weights(
            _degrees("longitude", fields, specs, "lon", _DEGREES_EAST, xp), xp)
        ia, io = spec.dims.index("lat"), spec.dims.index("lon")
        w = lat[:, None] * lon[None, :]
        if ia > io:
            w = w.T
        shape = [1] * len(spec.dims)
        shape[ia], shape[io] = lat.shape[0], lon.shape[0]
        w = w.reshape(shape)
        inside = xp.where(w > 0, xp.asarray(array, dtype=xp.float64), 0.0)
        return _masked_mean(xp, inside, w, (ia, io), skip_nan), self.spec(spec)


class ZonalMean(Transform):
    """Unweighted mean over ``lon``.  NaN propagates, unless ``skip_nan``."""

    def cell_methods(self):
        return "longitude: mean"

    def spec(self, spec):
        _need_dims("ZonalMean", spec, ("lon",))
        return _drop(spec, ("lon",))

    def transform(self, array, spec, fields, specs, xp, skip_nan=False):
        _need_dims("ZonalMean", spec, ("lon",))
        i = spec.dims.index("lon")
        return _masked_mean(xp, array, 1.0, (i,), skip_nan), self.spec(spec)


# -- time steps ------------------------------------------------------------------
class _Periodic(Step):
    def __init__(self, period):
        if not isinstance(period, (Every, Monthly)):
            raise TypeError(f"{type(self).__name__} needs a period, such as Every(hours=3) or "
                            f"Monthly(), not {period!r}")
        self.period = period

    def __repr__(self):
        return f"{type(self).__name__}({self.period!r})"


class TimeStep(_Periodic):
    """A step that gathers samples over ``period`` and passes one result on.

    Periods end on the calendar: ``Every(hours=3)`` at 03:00, 06:00 ..., counted
    from 00:00 of the day the run starts.  A run that starts inside a period has
    a shorter first one.

    To write your own, define

    - ``init(self, specs, xp)``: the empty carry, a dict of arrays;
    - ``update(self, carry, fields, xp)``: the carry with one more sample;
    - ``value(self, carry, xp)``: ``{name: array}``, the period's result;
    - ``output_specs(self, specs)``, if names, dimensions or units change.

    The carry goes back to ``init`` by itself after each period.  ``__init__``
    must pass the period on: ``super().__init__(period)``."""

    def output_specs(self, specs):
        return specs

    def cell_methods(self):
        return ""

    def init(self, specs, xp):
        raise NotImplementedError(f"{type(self).__name__} needs an init(specs, xp) method")

    def update(self, carry, fields, xp):
        raise NotImplementedError(
            f"{type(self).__name__} needs an update(carry, fields, xp) method")

    def value(self, carry, xp):
        raise NotImplementedError(f"{type(self).__name__} needs a value(carry, xp) method")

    def start(self, specs, xp, skip_nan):
        """``init`` for the plan, which also says whether to ignore NaN."""
        return self.init(specs, xp)

    def n_valid(self, carry):
        """``{field: number of valid samples}`` for a step that ignores NaN."""
        return {}


class Sample(TimeStep):
    """The value at the end of each period.  It is passed on as it is, so with a
    ``Sample`` first the steps after it run only then."""


class _Aggregate(TimeStep):
    """The carry holds ``n``, and ``count:<field>`` (valid samples per cell) when
    NaN is ignored."""

    def init(self, specs, xp):
        return self.start(specs, xp, False)

    def start(self, specs, xp, skip_nan):
        carry = {"n": xp.zeros((), dtype=xp.int64), **self._empty(specs, xp)}
        if skip_nan:
            for name, s in specs.items():
                carry["count:" + name] = xp.zeros(s.shape, dtype=xp.float64)
        return carry

    def update(self, carry, fields, xp):
        new = {"n": carry["n"] + 1}
        for name, v in fields.items():
            v = xp.asarray(v, dtype=xp.float64)
            count = "count:" + name
            if count in carry:
                new[count] = carry[count] + ~xp.isnan(v)
            self._add(name, v, carry, new, xp)
        return new

    def n_valid(self, carry):
        return {k[len("count:"):]: v for k, v in carry.items() if k.startswith("count:")}


class Mean(_Aggregate):
    """The mean over each period.

    The sums are of departures from the period's first sample (from 0 where that
    is NaN), so a field that does not change keeps its exact value."""

    def cell_methods(self):
        return "time: mean"

    def _empty(self, specs, xp):
        return {k + name: xp.zeros(s.shape, dtype=xp.float64)
                for k in ("first:", "sum:") for name, s in specs.items()}

    def _add(self, name, v, carry, new, xp):
        first = xp.where(carry["n"] == 0, xp.where(xp.isnan(v), 0.0, v), carry["first:" + name])
        departure = v - first
        if "count:" + name in carry:
            departure = xp.where(xp.isnan(v), 0.0, departure)
        new["first:" + name] = first
        new["sum:" + name] = carry["sum:" + name] + departure

    def value(self, carry, xp):
        out = {}
        for key, first in carry.items():
            if key.startswith("first:"):
                name = key[len("first:"):]
                n = carry.get("count:" + name, carry["n"])
                out[name] = xp.where(n > 0, first + carry["sum:" + name] / xp.where(n > 0, n, 1),
                                     xp.nan)
        return out


class _Extreme(_Aggregate):
    """``_combine`` propagates NaN (``minimum``/``maximum``); ``_skip`` ignores it
    (``fmin``/``fmax``)."""

    _combine = None
    _skip = None

    def _empty(self, specs, xp):
        return {"ext:" + name: xp.full(s.shape, xp.nan, dtype=xp.float64)
                for name, s in specs.items()}

    def _add(self, name, v, carry, new, xp):
        old = carry["ext:" + name]
        if "count:" + name in carry:
            new["ext:" + name] = getattr(xp, self._skip)(old, v)
        else:
            # The empty carry is NaN, which the NaN-propagating combine would
            # keep: the first sample replaces it.
            new["ext:" + name] = xp.where(carry["n"] == 0, v, getattr(xp, self._combine)(old, v))

    def value(self, carry, xp):
        return {k[len("ext:"):]: v for k, v in carry.items() if k.startswith("ext:")}


class Min(_Extreme):
    """The minimum over each period."""

    _combine, _skip = "minimum", "fmin"

    def cell_methods(self):
        return "time: minimum"


class Max(_Extreme):
    """The maximum over each period."""

    _combine, _skip = "maximum", "fmax"

    def cell_methods(self):
        return "time: maximum"


# -- the host ----------------------------------------------------------------------
class HostStep(_Periodic):
    """Python code on numpy copies of the fields, such as a tracker.  It comes
    last, and runs on a worker thread; the model waits if it falls behind.

    - ``init(self, specs)``: the empty carry, any picklable object;
    - ``update(self, carry, fields, time)``: the carry with one more result of
      the step before; ``time`` is the end of that step's period;
    - ``emit(self, carry, time)``: ``(output, carry)`` at the end of each
      ``period``.  A ``pandas.DataFrame`` becomes a parquet part, a dict of
      arrays one time of a zarr group, None nothing.

    An array named as one of the output's fields, with that field's shape after
    the steps, takes its dimensions and units.  Any other array needs an
    ``ArraySpec`` from ``output_specs(self, specs)``; ``ValueError`` without one.

    Only the class enters the plan's signature.  Override ``signature()`` to
    refuse resuming a run with other settings."""

    def signature(self):
        return (type(self).__qualname__, self.period.label)

    def output_specs(self, specs):
        """``{array name: ArraySpec}`` for emitted arrays not named as a field."""
        return {}

    def init(self, specs):
        return None

    def update(self, carry, fields, time):
        return carry

    def emit(self, carry, time):
        return None, carry
