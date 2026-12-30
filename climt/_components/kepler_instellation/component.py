"""Keplerian instellation component driven by the active planet profile."""
import numpy as np
from sympl import DiagnosticComponent, get_constant

from ..._core.jax_support import is_jax_array, require_x64
from ..._core.planet_time import Orbit, seconds_since_epoch, star_position


def _extract_time_seconds(time):
    """Validate ``state['time']`` and return elapsed seconds (or JAX/NumPy scalar)."""
    if time is None:
        raise ValueError(
            "KeplerInstellation requires state['time'] as a datetime, "
            "cftime datetime, or scalar real seconds since epoch (2000-01-01)."
        )
    if isinstance(time, np.ndarray) or is_jax_array(time):
        if time.ndim != 0:
            raise ValueError(
                "KeplerInstellation requires scalar state['time'] (ndim == 0), "
                f"got shape {time.shape}."
            )
        if not (
            np.issubdtype(time.dtype, np.integer)
            or np.issubdtype(time.dtype, np.floating)
        ):
            raise ValueError(
                "KeplerInstellation requires real numeric state['time'], "
                f"got dtype {time.dtype}."
            )
        return time
    if isinstance(time, (bool, complex, np.bool_, np.complexfloating)):
        raise ValueError(
            "KeplerInstellation requires real numeric state['time'], "
            f"got {type(time).__name__}."
        )
    if isinstance(time, (int, float, np.integer, np.floating)):
        return time
    return seconds_since_epoch(time)


class KeplerInstellation(DiagnosticComponent):
    """Solar geometry and insolation for any planet with an ``[orbit]`` profile.

    Reads the active planet's orbital and rotational elements
    (:meth:`climt._core.planet_time.Orbit.from_registry`) and
    ``stellar_irradiance`` when constructed, holding both fixed for the run.
    Computes the host star's declination, subsolar longitude, and inverse-square
    distance factor ``(a / r)**2`` via
    :func:`climt._core.planet_time.star_position`, including the equation of
    time and synchronous tidal locking when ``synchronous_rotation = true``.

    ``state["time"]`` may be a ``datetime``, a ``cftime`` datetime, or seconds
    since the planet-time epoch (``2000-01-01 00:00``) as a float, NumPy array, or 0-d JAX
    array. Dispatches to ``jax.numpy`` (requiring 64-bit precision) when
    ``latitude``, ``longitude``, or ``state["time"]`` is a JAX array.
    """

    has_jax_kernel = True

    input_properties = {
        "latitude": {
            "dims": ["*"],
            "units": "degrees_north",
        },
        "longitude": {
            "dims": ["*"],
            "units": "degrees_east",
        },
    }

    diagnostic_properties = {
        "solar_zenith_angle": {
            "dims": ["*"],
            "units": "radians",
        },
        "flux_adjustment_for_earth_sun_distance": {
            "dims": [],
            "units": "dimensionless",
        },
        "solar_insolation": {
            "dims": ["*"],
            "units": "W m^-2",
        },
    }

    def __init__(self, **kwargs):
        self._orbit = Orbit.from_registry()
        self._stellar_irradiance = float(get_constant("stellar_irradiance", "W/m^2"))
        super().__init__(**kwargs)

    def array_call(self, state):
        """Compute zenith angle, distance factor, and TOA solar insolation.

        Args:
            state (dict): State dictionary containing ``latitude``,
                ``longitude``, and ``time``.
        """
        latitude = state["latitude"]
        longitude = state["longitude"]
        time = state.get("time")
        t = _extract_time_seconds(time)

        if is_jax_array(latitude) or is_jax_array(longitude) or is_jax_array(time):
            require_x64(latitude, longitude, time)
            import jax.numpy as jnp

            xp = jnp
        else:
            xp = np

        declination, subsolar_longitude, _, distance_factor = star_position(
            t, self._orbit, xp=xp
        )
        lat_rad = xp.deg2rad(latitude)
        lon_rad = xp.deg2rad(longitude)
        hour_angle = lon_rad - subsolar_longitude
        cos_z = (
            xp.sin(lat_rad) * xp.sin(declination)
            + xp.cos(lat_rad) * xp.cos(declination) * xp.cos(hour_angle)
        )
        # Clamp night side to 0 (zenith pi/2) and guard arccos against >1 round-off.
        cos_z_pos = xp.clip(cos_z, 0.0, 1.0)
        solar_zenith_angle = xp.arccos(cos_z_pos)
        flux_adjustment = xp.asarray(distance_factor, dtype=xp.float64)
        solar_insolation = self._stellar_irradiance * flux_adjustment * cos_z_pos

        return {
            "solar_zenith_angle": solar_zenith_angle,
            "flux_adjustment_for_earth_sun_distance": flux_adjustment,
            "solar_insolation": solar_insolation,
        }
