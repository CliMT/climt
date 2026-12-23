from datetime import datetime

import numpy as np
import xarray as xr
from sympl import DiagnosticComponent
# scipy is imported lazily inside the methods that need it so that
# ``import climt`` stays scipy-free for the Pyodide/pure-wheel target
# (see tests/test_no_scipy_import.py).
from ._sst_interpolation import mid_month_values, interp_time, interp_weights
from ..._core.jax_support import is_jax_array, require_x64
from ..._core.planet_time import day_of_year, seconds_since_epoch
from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..surface_layer_diagnostics.drag import ConstantDrag
from ..._core.surface_fluxes import bulk_fluxes, lowest_level_wind_speed


class DataOcean(DiagnosticComponent):
    """Prescribe observed SSTs on ``area_type == 'sea'`` cells (AMIP-style).

    Loads a (time, lat, lon) sea-surface-temperature dataset (e.g. an AMIP
    boundary-condition file), fills any masked/NaN source points via
    nearest-valid lookup, optionally converts monthly means to mid-month
    values (Taylor/Williamson/Zwiers-style piecewise-linear reconstruction,
    see :mod:`._sst_interpolation`), and on every call time-interpolates and
    spatially interpolates the field onto the model grid. ``sea_surface_
    temperature`` is set everywhere (diagnostic, for coupling to sea-ice
    components); ``surface_temperature`` is overwritten only on
    ``area_type == "sea"`` cells, leaving land/ice cells untouched.

    Runs on JAX when a state value is a ``jax.Array``, for
    ``time_interpolation="mid_month"`` and ``compute_fluxes=False`` (64-bit
    required). There ``latitude``, ``longitude`` and ``area_type`` stay NumPy,
    and ``time`` may be seconds since 2000-01-01, traced, read in the
    Gregorian calendar.
    """

    has_jax_kernel = True
    #: Inputs read host-side, as NumPy, to interpolate the fields onto the grid.
    #: Compiled builders pass them as static arrays and never trace them.
    host_inputs = ("latitude", "longitude", "area_type")

    input_properties = {
        "latitude": {"dims": ["*"], "units": "degrees_north"},
        "longitude": {"dims": ["*"], "units": "degrees_east"},
        "area_type": {"dims": ["*"], "units": "dimensionless"},
        "surface_temperature": {"dims": ["*"], "units": "degK"},
    }
    diagnostic_properties = {
        "sea_surface_temperature": {"dims": ["*"], "units": "degK"},
        "surface_temperature": {"dims": ["*"], "units": "degK"},
    }

    def __init__(self, sst_dataset, sst_variable="tos",
                 time_interpolation="mid_month", relaxation_timescale=None,
                 compute_fluxes=False, diagnostics=None, minimum_wind_speed=0.0, **kwargs):
        self._compute_fluxes = compute_fluxes
        # The least wind (m s^-1) the bulk fluxes of compute_fluxes=True use; 0: none.
        self._min_wind = float(minimum_wind_speed)
        self._diagnostics = [ConstantDrag()] if diagnostics is None else list(diagnostics)
        if compute_fluxes:
            self.input_properties = dict(self.input_properties)
            self.input_properties.update({
                "eastward_wind": {"dims": ["*"], "units": "m/s"},
                "northward_wind": {"dims": ["*"], "units": "m/s"},
                "air_temperature": {"dims": ["*"], "units": "degK"},
                "specific_humidity": {"dims": ["*"], "units": "kg/kg"},
                "surface_specific_humidity": {"dims": ["*"], "units": "kg/kg"},
                "air_density": {"dims": ["*"], "units": "kg/m^3"},
                "surface_drag_coefficient_for_heat_in_air": {
                    "dims": ["*"], "units": "dimensionless"},
            })
            self.diagnostic_properties = dict(self.diagnostic_properties)
            self.diagnostic_properties.update({
                "surface_upward_sensible_heat_flux": {
                    "dims": ["*"], "units": "W m^-2"},
                "surface_upward_latent_heat_flux": {
                    "dims": ["*"], "units": "W m^-2"},
            })
            self.input_properties, _ = merge_diagnostic_properties(
                self.input_properties, self._diagnostics,
                parent_outputs=self.diagnostic_properties,
                list_supplied=LIST_SUPPLIED_QUANTITIES, parent_name="DataOcean")
        elif diagnostics is not None:
            raise ValueError(
                "DataOcean: diagnostics= makes the drag coefficient of the fluxes it computes "
                "(compute_fluxes=True); the list would be ignored")

        ds = sst_dataset if isinstance(sst_dataset, xr.Dataset) else \
            xr.open_dataset(sst_dataset, engine="scipy")
        sst = ds[sst_variable]
        units = sst.attrs.get("units", "K").strip().lower()
        if units in ("degc", "c", "celsius", "degrees_c", "degrees c",
                     "degrees celsius", "deg_c"):
            sst = sst + 273.15
        self._src_lat = np.asarray(ds["lat"].values, float)
        self._src_lon = np.asarray(ds["lon"].values, float)
        raw = np.asarray(sst.values, float)                 # (12, nlat, nlon)
        self._filled = self._fill_source(raw)               # no NaNs in source
        self._time_interp = time_interpolation
        self._mid = mid_month_values(self._filled) if time_interpolation == \
            "mid_month" else self._filled
        self._relaxation_timescale = relaxation_timescale
        self._grid_fields = None    # (latitude, longitude, (12, ncol) fields)
        super(DataOcean, self).__init__(**kwargs)

    def _fill_source(self, raw):
        # nearest-valid fill of masked/NaN source points, per month
        from scipy.spatial import cKDTree
        out = raw.copy()
        for t in range(out.shape[0]):
            layer = out[t]
            mask = ~np.isfinite(layer)
            if not mask.any():
                continue
            LON, LAT = np.meshgrid(self._src_lon, self._src_lat)
            good = ~mask
            tree = cKDTree(np.c_[LAT[good], LON[good]])
            _, idx = tree.query(np.c_[LAT[mask], LON[mask]])
            layer[mask] = layer[good][idx]
        return out

    def _to_grid(self, field, latitude, longitude):
        """``field`` (source lat, lon) at the points ``latitude``, ``longitude``."""
        from scipy.interpolate import RegularGridInterpolator
        lat = np.reshape(np.asarray(latitude), (-1,)).astype(float)
        lon = np.mod(np.reshape(np.asarray(longitude), (-1,)).astype(float), 360.0)
        interp = RegularGridInterpolator(
            (self._src_lat, self._src_lon), field,
            bounds_error=False, fill_value=None)   # None -> linear extrapolation beyond
        # the source grid edges (finite, still bounded in practice since climt's
        # Gaussian model grids stay within ~87 deg of the poles, inside the usual
        # +/-88 deg extent of AMIP-style SST source grids).
        return interp(np.c_[lat, lon])

    def fields_on_grid(self, latitude, longitude):
        """The twelve fields interpolated in time (the mid-month values) on the
        model's points, shape ``(12, ncol)``; built once per grid."""
        cached = self._grid_fields
        if (cached is None or not np.array_equal(cached[0], latitude)
                or not np.array_equal(cached[1], longitude)):
            fields = np.stack([self._to_grid(f, latitude, longitude) for f in self._mid])
            cached = (np.array(latitude), np.array(longitude), fields)
            self._grid_fields = cached
        return cached[2]

    def check_jax_time(self, time):
        """Refuse a model time whose calendar the JAX path cannot read.

        It takes seconds since 2000-01-01 and finds the date in the Gregorian
        calendar. The JAX builders call this with the start time.
        """
        if isinstance(time, datetime):
            return
        calendar = getattr(time, "calendar", None)
        if calendar not in ("standard", "gregorian", "proleptic_gregorian"):
            raise ValueError(
                "DataOcean: the JAX path reads the date in the Gregorian calendar, "
                "and cannot run with a {} time of calendar {!r}; start from a "
                "datetime, or use the NumPy path".format(type(time).__name__, calendar))

    def array_call(self, state):
        if any(is_jax_array(value) for value in state.values()):
            return self._array_call_jax(state)
        lat = np.asarray(state["latitude"])
        shape = lat.shape
        # time-interpolated source field (nlat, nlon)
        if self._time_interp == "mid_month":
            field = interp_time(self._mid, state["time"])
        else:
            field = self._mid[state["time"].month - 1]
        sst_flat = self._to_grid(field, lat, state["longitude"])
        area = np.reshape(np.asarray(state["area_type"]).astype(str), (-1,))
        sea = area == "sea"
        surf = np.reshape(np.asarray(state["surface_temperature"]), (-1,)).astype(float).copy()
        surf[sea] = sst_flat[sea]
        assert np.all(np.isfinite(sst_flat[sea]))   # full-sea-coverage guarantee
        diagnostics = {
            "sea_surface_temperature": np.reshape(sst_flat, shape),
            "surface_temperature": np.reshape(surf, shape),
        }
        if self._compute_fluxes:
            list_out = run_diagnostics(self._diagnostics, state)
            source = list_out if "surface_drag_coefficient_for_heat_in_air" in list_out else state
            drag = source["surface_drag_coefficient_for_heat_in_air"]
            fluxes = bulk_fluxes(
                wind_speed=lowest_level_wind_speed(
                    np.asarray(state["northward_wind"]),
                    np.asarray(state["eastward_wind"]),
                    minimum=self._min_wind,
                ),
                surface_temperature=np.reshape(surf, shape),
                air_temperature=np.asarray(state["air_temperature"]),
                surface_specific_humidity=np.asarray(state["surface_specific_humidity"]),
                air_specific_humidity=np.asarray(state["specific_humidity"]),
                air_density=np.asarray(state["air_density"]),
                bulk_coefficient=np.asarray(drag),
            )
            diagnostics["surface_upward_sensible_heat_flux"] = fluxes["sensible_heat_flux"]
            diagnostics["surface_upward_latent_heat_flux"] = fluxes["latent_heat_flux"]
        return diagnostics

    def _array_call_jax(self, state):
        if self._time_interp != "mid_month":
            raise NotImplementedError(
                "DataOcean: time_interpolation={!r} has no JAX path; use "
                "'mid_month'".format(self._time_interp))
        if self._compute_fluxes:
            raise NotImplementedError(
                "DataOcean: compute_fluxes=True has no JAX path")
        require_x64(*state.values())
        import jax.numpy as jnp

        shape = np.shape(state["latitude"])
        fields = self.fields_on_grid(state["latitude"], state["longitude"])
        sea = np.reshape(np.asarray(state["area_type"]).astype(str), (-1,)) == "sea"
        assert np.all(np.isfinite(fields[:, sea]))   # full-sea-coverage guarantee
        time = state["time"]
        if hasattr(time, "year"):
            self.check_jax_time(time)
            time = seconds_since_epoch(time)
        m0, m1, frac = interp_weights(day_of_year(time, xp=jnp), xp=jnp)
        fields = jnp.asarray(fields)
        sst = (1 - frac) * fields[m0] + frac * fields[m1]
        surface = jnp.where(sea, sst, jnp.reshape(state["surface_temperature"], (-1,)))
        return {
            "sea_surface_temperature": jnp.reshape(sst, shape),
            "surface_temperature": jnp.reshape(surface, shape),
        }
