"""Transforms applied to a field before it is accumulated: pressure levels and
space reductions.  Each is written against ``xp`` (numpy or ``jax.numpy``) and
does not branch on array values, so it can be traced.  ``requires`` names the
model fields a transform reads besides the field itself.

A space reduction propagates NaN unless ``apply`` is given ``skip_nan=True``,
which the filters after ``PressureLevels`` are (see ``climt.io.filters``).

The interface of a transform, for a user's own entry in ``filters=`` (or for
``reduce=`` and ``levels=``):

- ``label`` (str, enters the analysis's default name), ``requires`` (tuple of
  model field names), and optionally ``signature()`` and ``cell_methods()``;
- ``spec(spec, specs) -> ArraySpec``: the output spec of a field with ``spec``;
- ``apply(array, spec, fields, specs, xp) -> (array, spec)``, where ``fields``
  and ``specs`` hold the fields named in ``requires``, after the filters before
  this one.  ``apply`` may also take a ``skip_nan`` keyword; ``skip_nan=True`` is
  passed only after ``PressureLevels`` (or ``levels=``), so a five-argument
  ``apply`` works everywhere else."""
import numpy as np

from climt._core.compile import ArraySpec

_DEGREES = ("degrees_north", "degree_north", "degrees", "degree", "deg", "degrees_N", "degN")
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


def _hpa(p):
    """``850`` for 85000 Pa, ``850p4`` for 85040 Pa."""
    v = p / 100.0
    return str(int(v)) if v == int(v) else repr(v).replace(".", "p")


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


class PressureLevels:
    """Interpolate to fixed pressures (Pa), linear in log pressure.

    Replaces ``mid_levels`` with ``plev``; NaN where a target lies outside a column's
    range.  The direction of pressure along ``mid_levels`` is fixed by ``bind``."""

    requires = ("air_pressure",)
    gives_nan = True      # NaN means "no value here": later filters ignore it

    def __init__(self, pressures_pa):
        self.pressures_pa = tuple(float(p) for p in pressures_pa)
        self.label = "plev" + "_".join(_hpa(p) for p in self.pressures_pa)
        self._decreasing = None

    def signature(self):
        return ("PressureLevels", self.pressures_pa)

    def coords(self):
        return {"plev": np.array(self.pressures_pa)}

    def cell_methods(self):
        return ""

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

    def spec(self, spec, specs=None):
        if "mid_levels" not in spec.dims:
            return spec
        i = spec.dims.index("mid_levels")
        dims = spec.dims[:i] + ("plev",) + spec.dims[i + 1:]
        shape = spec.shape[:i] + (len(self.pressures_pa),) + spec.shape[i + 1:]
        return ArraySpec(spec.units, dims, shape)

    def apply(self, array, spec, fields, specs, xp):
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


class GlobalMean:
    """Area-weighted mean over ``lat`` and ``lon``, weights cos(latitude).

    NaN propagates, unless ``apply(..., skip_nan=True)``."""

    label = "global_mean"
    requires = ("latitude",)

    def signature(self):
        return ("GlobalMean",)

    def cell_methods(self):
        return "area: mean"

    def spec(self, spec, specs=None):
        _need_dims("GlobalMean", spec, ("lat", "lon"))
        return _drop(spec, ("lat", "lon"))

    def apply(self, array, spec, fields, specs, xp, skip_nan=False):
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


class ZonalMean:
    """Unweighted mean over ``lon``.  NaN propagates, unless ``apply(..., skip_nan=True)``."""

    label = "zonal_mean"
    requires = ()

    def signature(self):
        return ("ZonalMean",)

    def cell_methods(self):
        return "longitude: mean"

    def spec(self, spec, specs=None):
        _need_dims("ZonalMean", spec, ("lon",))
        return _drop(spec, ("lon",))

    def apply(self, array, spec, fields, specs, xp, skip_nan=False):
        _need_dims("ZonalMean", spec, ("lon",))
        i = spec.dims.index("lon")
        return _masked_mean(xp, array, 1.0, (i,), skip_nan), self.spec(spec)
