"""Prescribe the four RRTMG surface albedos from a monthly climatology."""

import numpy as np
import xarray as xr
from sympl import DiagnosticComponent

from .coupled_surface import MonthlyClimatology


class MonthlyAlbedo(DiagnosticComponent):
    """Prescribe direct and diffuse shortwave and near-infrared surface albedos.

    Reads four ``(month, lat, lon)`` variables (e.g. MODIS black-sky and
    white-sky visible and near-infrared albedos) from a monthly climatology
    file using :class:`~climt.MonthlyClimatology` (mid-month linear
    interpolation preserving monthly means on a 365-day calendar).

    Args:
        path (str, os.PathLike, or xarray.Dataset): Monthly climatology netCDF
            file or an open dataset with coordinates ``(month, lat, lon)``
            matching the model grid.
        variables (dict): Mapping from each of the four diagnostic albedo names
            (``surface_albedo_for_direct_shortwave``,
            ``surface_albedo_for_diffuse_shortwave``,
            ``surface_albedo_for_direct_near_infrared``,
            ``surface_albedo_for_diffuse_near_infrared``) to its variable name
            in ``path``.
    """

    input_properties = {
        "latitude": {"dims": ["*"], "units": "degrees_north"},
        "longitude": {"dims": ["*"], "units": "degrees_east"},
    }

    diagnostic_properties = {
        "surface_albedo_for_direct_shortwave": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_albedo_for_diffuse_shortwave": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_albedo_for_direct_near_infrared": {
            "dims": ["*"],
            "units": "dimensionless",
        },
        "surface_albedo_for_diffuse_near_infrared": {
            "dims": ["*"],
            "units": "dimensionless",
        },
    }

    def __init__(self, path, variables, **kwargs):
        expected = set(self.diagnostic_properties.keys())
        got = set(variables.keys())
        if got != expected:
            missing = sorted(expected - got)
            extra = sorted(got - expected)
            parts = []
            if missing:
                parts.append("missing {}".format(missing))
            if extra:
                parts.append("unexpected {}".format(extra))
            raise ValueError(
                "MonthlyAlbedo: variables keys must match diagnostic_properties "
                "({})".format("; ".join(parts))
            )

        if isinstance(path, xr.Dataset):
            self._climatologies = {
                field_name: MonthlyClimatology(
                    path, variables[field_name], field_name, "dimensionless"
                )
                for field_name in self.diagnostic_properties
            }
        else:
            with xr.open_dataset(path) as ds:
                self._climatologies = {
                    field_name: MonthlyClimatology(
                        ds, variables[field_name], field_name, "dimensionless"
                    )
                    for field_name in self.diagnostic_properties
                }
        self._grid_checked = False
        super(MonthlyAlbedo, self).__init__(**kwargs)

    def _check_grid(self, state):
        ref = next(iter(self._climatologies.values()))
        expected_lon, expected_lat = np.meshgrid(ref.longitude, ref.latitude)
        lat = np.asarray(state["latitude"], dtype=float)
        lon = np.asarray(state["longitude"], dtype=float)

        shape_ok = (
            (lat.shape == expected_lat.shape and lon.shape == expected_lon.shape)
            or (
                lat.ndim == 1
                and lon.ndim == 1
                and lat.size == expected_lat.size
                and lon.size == expected_lon.size
            )
        )
        same = shape_ok and (
            np.allclose(lat.ravel(), expected_lat.ravel(), rtol=0, atol=1e-4)
            and np.allclose(
                np.mod(lon.ravel(), 360.0),
                np.mod(expected_lon.ravel(), 360.0),
                rtol=0,
                atol=1e-4,
            )
        )

        if not same:
            raise ValueError(
                "MonthlyAlbedo: the file's grid ({} lat x {} lon) does not match "
                "the model grid; regrid the file first".format(
                    ref.latitude.size, ref.longitude.size
                )
            )
        self._grid_checked = True

    def array_call(self, state):
        if not self._grid_checked:
            self._check_grid(state)
        shape = state["latitude"].shape
        time = state["time"]
        return {
            name: clim(time).reshape(shape)
            for name, clim in self._climatologies.items()
        }
