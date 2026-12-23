"""Couple a surface ``Stepper`` to an atmosphere with one call per atmosphere step.

``CoupledSurface`` gives any surface ``Stepper`` (for example ``CodronOcean``)
the call ``DataOcean`` has, ``state.update(ocean(state))``, so that switching
the ocean of a run changes only the line that builds ``ocean``.
``MonthlyClimatology`` supplies a prescribed input of the wrapped component
from a monthly file.
"""
from datetime import timedelta

import numpy as np
import sympl
import xarray as xr

from .._core.column_model import build_column_model
from .._core.planet_time import epoch_for
from .codron_ocean.coupling import SurfaceForcingAccumulator
from .data_ocean._sst_interpolation import _DAYS, interp_time, mid_month_values

__all__ = ("CoupledSurface", "MonthlyClimatology")


class MonthlyClimatology(object):
    """A monthly climatology on the model grid, interpolated in time.

    The file holds ``variable`` with dims ``(month, lat, lon)``, 12 months, on
    the model's own latitudes and longitudes. Calling it at a time returns the
    field at that time as an array ``(lat, lon)`` in ``units``.

    The interpolation is ``DataOcean``'s mid-month method (Taylor, Williamson
    and Zwiers 2000): a curve linear between mid-month values, which are
    solved for so that its mean over each month is the file's value. Here the
    solve uses the calendar's month lengths (``DataOcean`` treats the months as
    equal), so the monthly means are kept exactly in a 365-day year; the curve
    is continuous from December into January.

    Cells that are not finite in any month stay not finite; ``CoupledSurface``
    uses the field only on its own area type and raises if one of those cells
    is not finite.

    Args:
        path (str or xarray.Dataset): The netCDF file (or an open dataset).
        variable (str): Name of the variable in the file.
        field_name (str): The quantity it supplies, e.g.
            ``"ocean_heat_transport_convergence"``; used in messages.
        units (str): Units of the values returned. The file's ``units``
            attribute, if present, is converted to these.
    """

    def __init__(self, path, variable, field_name, units):
        if isinstance(path, xr.Dataset):
            self._read(path, variable, field_name, units)
        else:
            with xr.open_dataset(path) as ds:
                self._read(ds, variable, field_name, units)
        self._grid_checked = False

    def _read(self, ds, variable, field_name, units):
        data = ds[variable]
        if set(data.dims) != {"month", "lat", "lon"} or data.sizes["month"] != 12:
            raise ValueError(
                "MonthlyClimatology: {} must have dims (month=12, lat, lon), got {}".format(
                    variable, dict(data.sizes)))
        data = data.transpose("month", "lat", "lon")
        raw = np.asarray(data.values, dtype=float)
        file_units = data.attrs.get("units", units)
        if file_units != units:
            raw = np.asarray(sympl.DataArray(
                raw, dims=["month", "lat", "lon"], attrs={"units": file_units}
            ).to_units(units).values, dtype=float)
        self.field_name = field_name
        self.units = units
        self.latitude = np.asarray(ds["lat"].values, dtype=float)
        self.longitude = np.asarray(ds["lon"].values, dtype=float)
        finite = np.all(np.isfinite(raw), axis=0)
        # Each cell is solved on its own; a cell with no data is kept not finite.
        mid = mid_month_values(np.where(finite, raw, 0.0), month_lengths=_DAYS)
        self._mid = np.where(finite, mid, np.nan)

    def check_grid(self, state):
        """Raise ValueError unless the file's lat/lon are the state's grid."""
        lat, lon = _grid_axes(state)
        same = (lat.shape == self.latitude.shape and lon.shape == self.longitude.shape
                and np.allclose(lat, self.latitude, rtol=0, atol=1e-4)
                and np.allclose(np.mod(lon, 360.0), np.mod(self.longitude, 360.0),
                                rtol=0, atol=1e-4))
        if not same:
            raise ValueError(
                "MonthlyClimatology ({}): the file's grid ({} lat x {} lon) is not the "
                "model grid ({} lat x {} lon); regrid the file first".format(
                    self.field_name, self.latitude.size, self.longitude.size,
                    lat.size, lon.size))
        self._grid_checked = True

    def __call__(self, time, state=None):
        """The field at ``time``, shape ``(lat, lon)``.

        With ``state``, the first such call checks the grid (``check_grid``).
        """
        if state is not None and not self._grid_checked:
            self.check_grid(state)
        return interp_time(self._mid, time)


def _grid_axes(state):
    """1-D latitude and longitude of the state's (lat, lon) grid."""
    backend = sympl.get_backend()
    axes = []
    for name, dim, units in (("latitude", "lat", "degrees_north"),
                             ("longitude", "lon", "degrees_east")):
        quantity = state[name]
        dims = list(backend.get_dims(quantity))
        array = np.asarray(backend.get_array(
            quantity, name, units, dims, dict(zip(dims, backend.get_shape(quantity)))),
            dtype=float)
        if dim not in dims:
            raise ValueError("{} has no {} dimension: {}".format(name, dim, dims))
        array = np.moveaxis(array, dims.index(dim), 0)
        axes.append(array.reshape(array.shape[0], -1)[:, 0])
    return axes


class CoupledSurface(object):
    """Step a surface ``Stepper`` from an atmosphere's state, one interval at a time.

    ``CoupledSurface([Surface(...), ...])``, given a list, is another form: it owns
    every surface of a run (sea, land, land ice, sea ice over an ocean), each
    ``Surface`` with its own cells, ``interval`` and source of turbulent fluxes. It
    also computes those fluxes, steps the models with them and returns them for the
    boundary layer to apply over the next step. Call ``prime(state)`` once before the
    loop; ``interface_residual`` and ``last_closure`` (one value per surface) check
    the budgets. See ``Surface`` and the user guide's "Coupling every surface". The
    list form also takes ``diagnostics=`` (the components that make the drag of the
    bulk fluxes) and ``surface_humidity``: ``"saturation"`` (default) returns
    ``surface_specific_humidity`` as ``q_sat``; ``"evaporation_efficiency"`` returns
    ``β q_sat + (1 - β) q_1``, with β ``surface_evaporation_efficiency`` from the state.
    ``minimum_wind_speed`` (m s^-1, default 0: none) is the least wind the bulk fluxes use;
    give a ``fluxes="model"`` surface the same value.
    ``air_response=True`` makes the bulk fluxes (``fluxes="bulk"`` and ``"implicit"``)
    use the state's ``air_response_resistance_to_surface_flux`` R, reported by a boundary
    layer built with ``report_air_response=True``, as a resistance in series, and the
    no-flux air values T1* = T1 - ``air_temperature_response_to_surface_flux`` and
    q1* = q1 - ``specific_humidity_response_to_surface_flux`` (also the boundary layer's),
    since the state's T1, q1 already hold the response to the flux it last applied; the
    default holds the air fixed. With ``surface_humidity="evaporation_efficiency"`` and R,
    β is in series with R, E = β g (q_sat - q1*) / (1 + β g R), and the returned humidity
    is the mix with the state's q1. It refuses a ``fluxes="model"`` surface that does not
    take R itself (``BucketHydrology``), for which ``air_response`` would do nothing.
    ``Surface(..., fluxes="implicit")`` gives a surface that solves with a given flux
    (``SeaIce``, ``LandIce``, ``ThicknessDistributionSeaIce`` with
    ``implicit_surface_flux=True``) the flux and its slopes in the surface temperature,
    and returns the flux it applied.
    The rest of this docstring is about the one-surface form.

    ``state.update(ocean(state))``, called once per atmosphere step after
    ``state["time"]`` has advanced, is all a driver does.

    - Each call adds the state's surface forcing to a running sum
      (``SurfaceForcingAccumulator``: the net downward heat flux from the
      surface radiative and turbulent fluxes, and the wind stress).
    - When ``state["time"]`` reaches a coupling boundary (boundaries fall on
      multiples of ``interval`` after 2000-01-01 00:00), the wrapped component
      takes one step of
      length ``interval`` on a ``build_column_model`` built on first use. Its
      inputs are the mean forcing of the interval, each ``prescribed`` field
      at the middle of the interval, and every other input as it is in the
      state. Then the sum is reset.
    - The call returns the component's outputs and diagnostics, plus the mean
      forcing it was last stepped with. On cells whose ``area_type`` is not
      ``area_type`` the values are copied from the state (0 for a field the
      state does not have); the component also sees 0 forcing there. Between
      steps the last values are returned.

    A call adds nothing, and so never steps, if a forcing field is missing
    from the state or every radiative flux is exactly 0 (the first call of a
    fresh run). The forcing is averaged over the calls, so the atmosphere's
    timestep must be constant and divide ``interval``; a call that passes a
    boundary without landing on it raises ``ValueError``. A run that starts
    between boundaries steps its first, partial interval with the mean of the
    calls it has.

    The component's prognostics live in the state, so the only thing a
    checkpoint can lose is the running sum. On a boundary it is empty
    (``state_on_boundary()``), and a wrapper built fresh on the restored state
    continues bit for bit.

    After each step ``last_closure`` holds, in W m^-2, the area-weighted mean
    over ``area_type`` cells of
    ``ρc (H1 ΔT1 + H2 ΔT2)/Δt − (F̄ + Q + floor)``: the layers' heat change less
    the mean forcing ``F̄``, the prescribed heat convergence ``Q`` (if any) and
    ``ocean_freezing_floor_heat_flux`` (if reported). It is None for a
    component without ``_params`` (density, heat capacity, layer depths).

    Args:
        component (sympl.Stepper): The surface model, e.g. ``CodronOcean()``.
        interval (datetime.timedelta): Coupling interval; boundaries fall on
            multiples of ``interval`` after 2000-01-01 00:00.
        area_type (str): The cells the component owns.
        prescribed (dict): ``{input name: MonthlyClimatology}`` for inputs of
            the component taken from a file rather than from the state.
    """

    def __new__(cls, *args, **kwargs):
        """``CoupledSurface([Surface(...), ...])``, a list or tuple, builds the list
        form (``climt._components.surfaces``), which owns every surface type; any
        other first argument builds this one-surface wrapper."""
        if cls is CoupledSurface and args and isinstance(args[0], (list, tuple)):
            from .surfaces import _MultiSurface
            return _MultiSurface(*args, **kwargs)
        return super(CoupledSurface, cls).__new__(cls)

    def __init__(self, component, interval=timedelta(hours=1), area_type="sea",
                 prescribed=None):
        if not isinstance(interval, timedelta) or interval <= timedelta(0):
            raise ValueError(
                "CoupledSurface: interval must be a positive timedelta, "
                "got {!r}".format(interval))
        inputs = component.input_properties
        prescribed = dict(prescribed or {})
        for name in prescribed:
            if name not in inputs:
                raise ValueError(
                    "CoupledSurface: prescribed field {} is not an input of {}".format(
                        name, type(component).__name__))
        self.component = component
        self.interval = interval
        self.area_type = area_type
        self.prescribed = prescribed
        self._forcing = SurfaceForcingAccumulator()
        self._forcing_names = tuple(
            name for name in SurfaceForcingAccumulator.mean_units if name in inputs)
        self._model = None
        self._names = None
        self._last = {}
        self._window_end = None
        self._last_added = None
        #: Energy closure of the last step, W m^-2 (None before the first step,
        #: or when the component does not expose its heat capacity).
        self.last_closure = None

    def state_on_boundary(self):
        """True when no forcing is held: a checkpoint now restarts exactly."""
        return self._forcing.count == 0

    def __call__(self, state):
        if self._model is None:
            self._build(state)
        if self._has_forcing(state):
            self._add(state)
        return self._returned(state)

    # --- accumulation and stepping ---------------------------------------------------

    def _has_forcing(self, state):
        if any(name not in state for name in self._forcing.required_fields()):
            return False
        for name in self._forcing.radiative_fields:
            flux = np.asarray(state[name], dtype=float)
            if np.any(flux[np.isfinite(flux)] != 0.0):
                return True
        return False

    def _add(self, state):
        time = state["time"]
        if self._last_added is not None and time <= self._last_added:
            raise ValueError(
                "CoupledSurface: state time {} did not advance since the last call "
                "({})".format(time, self._last_added))
        if self._forcing.count == 0:
            self._window_end = self._boundary_at_or_after(time)
        elif time > self._window_end:
            raise ValueError(
                "CoupledSurface: time {} passed the coupling boundary {} without a call "
                "on it; the atmosphere timestep must divide interval={}".format(
                    time, self._window_end, self.interval))
        self._forcing.add(state)
        self._last_added = time
        if time == self._window_end:
            self._step(state)
            self._forcing.reset()

    def _boundary_at_or_after(self, time):
        return _boundary_at_or_after(time, self.interval)

    def _step(self, state):
        backend = sympl.get_backend()
        model = self._model
        area, area_dims = self._area(state)
        start = self._window_end - self.interval
        middle = start + self.interval / 2

        mean = self._forcing.mean()
        mean_dims = backend.get_dims(state[SurfaceForcingAccumulator.reference_field])
        for name in self.component.input_properties:
            spec = model.specs[name]
            if name in self._forcing_names:
                value = self._fed(name, mean[name], mean_dims,
                                  SurfaceForcingAccumulator.mean_units[name], spec,
                                  area, area_dims)
            elif name in self.prescribed:
                climatology = self.prescribed[name]
                value = self._fed(name, climatology(middle, state), ("lat", "lon"),
                                  climatology.units, spec, area, area_dims)
            else:
                value = _canonical(state, name, spec)
            model.state[name] = value
        model.time = start
        before = {name: np.array(model.state[name], dtype=np.float64)
                  for name in ("surface_temperature", "deep_ocean_temperature")
                  if name in model.state}
        model.step()
        self._last = {name: np.array(model.state[name]) for name in self._names}
        self.last_closure = self._closure(state, before, area, area_dims)

    def _closure(self, state, before, area, area_dims):
        """Area-mean energy residual of the step just taken, W m^-2 (float64)."""
        params = getattr(self.component, "_params", None)
        names = ("surface_temperature", "deep_ocean_temperature")
        if params is None or any(name not in before for name in names):
            return None
        model = self._model
        dims = model.specs["surface_temperature"].dims
        mask = _mask_for(area, area_dims, dims)
        shape = before["surface_temperature"].shape
        mask = np.ones(shape, bool) if mask is None else np.broadcast_to(mask, shape)
        weights = self._cell_areas(state, dims, shape)

        def after(name):
            if name not in model.state:
                return None
            return np.asarray(model.state[name], dtype=np.float64)

        return _layer_closure(params, before, after, mask, weights,
                              self.interval.total_seconds())

    def _cell_areas(self, state, dims, shape):
        """Cell areas on ``dims``: the component's own grid areas if it has them
        (the measure its transports conserve), else the state's ``cell_area``,
        else cos(latitude)."""
        return _cell_areas(self.component, state, dims, shape)

    def _fed(self, name, array, dims, units, spec, area, area_dims):
        """A forcing or prescribed field in canonical form, 0 off the area type."""
        value = _convert(name, array, dims, units, spec)
        mask = _mask_for(area, area_dims, spec.dims)
        if mask is None:
            return value
        mask = np.broadcast_to(mask, value.shape)
        bad = mask & ~np.isfinite(value)
        if bad.any():
            raise ValueError(
                "CoupledSurface: {} is not finite on {} {} cells".format(
                    name, int(bad.sum()), self.area_type))
        return np.where(mask, value, 0.0)

    # --- what a call returns -------------------------------------------------------

    def _build(self, state):
        backend = sympl.get_backend()
        for climatology in self.prescribed.values():
            check = getattr(climatology, "check_grid", None)
            if check is not None:
                check(state)
        example = dict(state)
        reference = state["area_type"]
        dims = list(backend.get_dims(reference))
        shape = tuple(backend.get_shape(reference))
        for name in self._forcing_names + tuple(self.prescribed):
            if name not in example:
                example[name] = backend.create_quantity(
                    np.zeros(shape), name, self.component.input_properties[name]["units"],
                    dims)
        self._model = build_column_model(example, timestep=self.interval,
                                         steppers=[self.component])
        produced = (list(self.component.output_properties)
                    + list(self.component.diagnostic_properties))
        names = [name for name in produced if name in self._model.specs]
        # The forcing is returned too, except a field read from the state under
        # its own name (the stresses): its window mean would overwrite the
        # atmosphere's value.
        read = set(SurfaceForcingAccumulator().required_fields())
        names += [name for name in self._forcing_names
                  if name not in names and name not in read]
        self._names = tuple(names)

    def _area(self, state):
        backend = sympl.get_backend()
        quantity = state["area_type"]
        area = np.asarray(quantity).astype(str) == self.area_type
        return area, tuple(backend.get_dims(quantity))

    def _returned(self, state):
        backend = sympl.get_backend()
        area, area_dims = self._area(state)
        out = {}
        for name in self._names:
            spec = self._model.specs[name]
            if name in state:
                given = _canonical(state, name, spec)
            else:
                given = np.zeros(spec.shape)
            new = self._last.get(name, given)
            mask = _mask_for(area, area_dims, spec.dims)
            # np.where and np.array always build a new array: nothing returned
            # aliases the state or the values held here.
            value = np.array(new) if mask is None else np.where(mask, new, given)
            out[name] = backend.create_quantity(value, name=name, units=spec.units,
                                                dims=spec.dims)
        return out


def _boundary_at_or_after(time, interval):
    """The first coupling boundary at or after ``time``; boundaries fall on
    multiples of ``interval`` after 2000-01-01 00:00."""
    epoch = epoch_for(time)
    delta = time - epoch
    k = -((-delta) // interval)
    return epoch + k * interval


def _layer_closure(params, before, after, mask, weights, dt):
    """Area-mean energy residual of a two-layer ocean step, W m^-2 (float64).

    ``ρc (H1 ΔT1 + H2 ΔT2)/Δt − (F + Q + floor)`` averaged over ``mask`` with
    ``weights``. ``before`` holds ``surface_temperature`` and
    ``deep_ocean_temperature`` before the step (float64); ``after(name)``
    returns a field after the step as float64 (the step's inputs included),
    or None if the step has no such field. ``F`` is
    ``surface_net_downward_heat_flux``; ``Q`` (``ocean_heat_transport_
    convergence``, the prescribed q-flux) and the floor (``ocean_freezing_floor_heat_flux``) are
    added if present. ``params`` gives density, heat capacity and layer
    depths (``CodronOcean._params``).
    """
    rho_c = float(params.sea_water_density) * float(params.sea_water_heat_capacity)
    storage = rho_c * (
        float(params.mixed_layer_depth)
        * (after("surface_temperature") - before["surface_temperature"])
        + float(params.deep_layer_depth)
        * (after("deep_ocean_temperature") - before["deep_ocean_temperature"])) / dt
    supplied = after("surface_net_downward_heat_flux")
    for name in ("ocean_heat_transport_convergence", "ocean_freezing_floor_heat_flux"):
        value = after(name)
        if value is not None:
            supplied = supplied + value
    w = np.where(mask, weights, 0.0)
    # np.where, not w * residual: off-area cells may hold NaN (0 * NaN = NaN).
    residual = np.where(mask, storage - supplied, 0.0)
    return float(np.sum(w * residual) / np.sum(w))


def _cell_areas(component, state, dims, shape):
    """Cell areas on ``dims``: ``component``'s own grid areas if it has them
    (the measure its transports conserve), else the state's ``cell_area``,
    else cos(latitude)."""
    grid = getattr(component, "_grid", None)
    if grid is not None and getattr(grid, "area", None) is not None and \
            tuple(dims) == ("lat", "lon"):
        area = np.asarray(grid.area, dtype=np.float64)
        area = area[::-1] if getattr(grid, "flipped", False) else area
        if area.shape == shape:
            return area
    if "cell_area" in state:
        return np.asarray(_canonical(state, "cell_area", _Spec(dims, shape, "m^2")),
                          dtype=np.float64)
    lat, _ = _grid_axes(state)
    coslat = np.cos(np.radians(lat))
    index = list(dims).index("lat")
    reshape = [1] * len(shape)
    reshape[index] = coslat.size
    return np.broadcast_to(coslat.reshape(reshape), shape).astype(np.float64)


class _Spec(object):
    def __init__(self, dims, shape, units):
        self.dims, self.shape, self.units = tuple(dims), tuple(shape), units


def _canonical(state, name, spec):
    """A copy of ``state[name]`` in the units and dimension order of ``spec``."""
    backend = sympl.get_backend()
    return np.array(backend.get_array(state[name], name, spec.units, list(spec.dims),
                                      dict(zip(spec.dims, spec.shape))))


def _convert(name, array, dims, units, spec):
    """``array`` (on ``dims``, in ``units``) in the canonical form of ``spec``."""
    backend = sympl.get_backend()
    quantity = backend.create_quantity(np.array(array, dtype=float), name, units, list(dims))
    return np.array(backend.get_array(quantity, name, spec.units, list(spec.dims),
                                      dict(zip(spec.dims, spec.shape))), dtype=float)


def _mask_for(area, area_dims, dims):
    """The area mask arranged to broadcast against an array on ``dims``.

    None if ``dims`` does not hold every dim of ``area_type``.
    """
    dims = tuple(dims)
    if not all(d in dims for d in area_dims):
        return None
    ordered = [d for d in dims if d in area_dims]
    mask = np.transpose(area, [area_dims.index(d) for d in ordered])
    return mask.reshape([area.shape[area_dims.index(d)] if d in area_dims else 1
                         for d in dims])
