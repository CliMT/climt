"""Planet-time calendar helpers and shared Keplerian star-position solver."""
from dataclasses import dataclass
from datetime import timedelta
import math

import numpy as np
from sympl import get_constant

from .atmospheric_properties import (
    _active_profile,
    active_orbit_defined,
    active_rotation_is_synchronous,
)

_TWO_PI = 2.0 * math.pi


def epoch_for(time):
    """Return the planet-time epoch (2000-01-01 00:00) in the same datetime type as ``time``."""
    return type(time)(2000, 1, 1)


def seconds_since_epoch(time) -> float:
    """Return elapsed seconds from ``epoch_for(time)`` to ``time``."""
    return float((time - epoch_for(time)).total_seconds())


def day_of_year(seconds, xp=np):
    """Day of the Gregorian year, from 0, at ``seconds`` since 2000-01-01.

    The days and the year are found with integer arithmetic, so it can be
    traced (64-bit under JAX).
    """
    days = xp.asarray(seconds // 86400.0).astype(np.int64)

    def january_first(year):
        # days from 2000-01-01 to 1 January of ``year``
        before = year - 1
        leaps = before // 4 - before // 100 + before // 400
        return 365 * (year - 2000) + leaps - (1999 // 4 - 1999 // 100 + 1999 // 400)

    # the mean Gregorian year is 146097 / 400 days; the estimate is at most one year off
    year = 2000 + (days * 400) // 146097
    year = year - (days < january_first(year))
    year = year + (days >= january_first(year + 1))
    return (days - january_first(year)) + (seconds - days * 86400.0) / 86400.0


class OrbitNotDefinedError(ValueError):
    """Raised when an orbit-dependent calculation runs without an active ``[orbit]``."""


@dataclass(frozen=True)
class Orbit:
    """Orbital and rotational parameters loaded from sympl's active registry.

    Angles are stored in radians, ``period`` in seconds, and ``rotation_rate``
    in s^-1 (negative for retrograde rotation).
    """

    period: float
    obliquity: float
    eccentricity: float
    perihelion: float
    solar_longitude_epoch: float
    subsolar_longitude_epoch: float
    rotation_rate: float
    synchronous: bool

    def __post_init__(self) -> None:
        if not math.isfinite(self.period) or self.period <= 0.0:
            raise ValueError(
                f"Orbit.period must be finite and > 0, got {self.period!r}"
            )
        if not math.isfinite(self.eccentricity) or not (0.0 <= self.eccentricity < 1.0):
            raise ValueError(
                "Orbit.eccentricity must be finite and satisfy 0 <= e < 1, "
                f"got {self.eccentricity!r}"
            )
        for name in (
            "obliquity",
            "perihelion",
            "solar_longitude_epoch",
            "subsolar_longitude_epoch",
            "rotation_rate",
        ):
            val = getattr(self, name)
            if not math.isfinite(val):
                raise ValueError(f"Orbit.{name} must be finite, got {val!r}")

    @classmethod
    def from_registry(cls) -> "Orbit":
        """Build an ``Orbit`` from the active profile's registered constants."""
        if not active_orbit_defined():
            profile = _active_profile["name"] or "default"
            raise OrbitNotDefinedError(
                f"No [orbit] section is defined for the active atmospheric profile "
                f"{profile!r}. Load a profile containing [orbit] with orbital_period, "
                "obliquity, eccentricity, longitude_of_perihelion, "
                "solar_longitude_at_epoch, and subsolar_longitude_at_epoch."
            )
        return cls(
            period=float(get_constant("orbital_period", "s")),
            obliquity=float(get_constant("obliquity", "radians")),
            eccentricity=float(get_constant("eccentricity", "dimensionless")),
            perihelion=float(get_constant("longitude_of_perihelion", "radians")),
            solar_longitude_epoch=float(
                get_constant("solar_longitude_at_epoch", "radians")
            ),
            subsolar_longitude_epoch=float(
                get_constant("subsolar_longitude_at_epoch", "radians")
            ),
            rotation_rate=float(get_constant("planetary_rotation_rate", "s^-1")),
            synchronous=bool(active_rotation_is_synchronous()),
        )


def star_position(t, orbit: Orbit, xp=np):
    """Compute the star's position at ``t`` seconds since the epoch.

    Returns ``(declination, subsolar_longitude, solar_longitude, distance_factor)``
    with angles in radians and ``distance_factor = (a / r)**2``. Uses only ``xp``
    array operations with a fixed 8-step Newton solve so the same implementation
    works with NumPy and JAX (including under ``jax.jit``).

    Angle ranges and branch cuts: ``declination`` lies in ``[-pi/2, pi/2]``;
    ``solar_longitude = nu + orbit.perihelion`` lies in
    ``(-pi + L_p, pi + L_p]`` because mean anomaly ``M`` is reduced to
    ``(-pi, pi]`` before solving for ``E`` and ``nu``; and
    ``subsolar_longitude`` stays unwrapped along ``-orbit.rotation_rate * t``
    except for ``2*pi`` jumps whenever right ascension
    ``alpha = atan2(cos(obliquity) * sin(solar_longitude), cos(solar_longitude))``
    crosses ``+-pi``.
    """
    e = orbit.eccentricity
    eps = orbit.obliquity
    L_p = orbit.perihelion
    L_s_epoch = orbit.solar_longitude_epoch
    n = _TWO_PI / orbit.period

    sqrt_1_minus_e = math.sqrt(1.0 - e)
    sqrt_1_plus_e = math.sqrt(1.0 + e)
    cos_eps = math.cos(eps)
    sin_eps = math.sin(eps)

    nu_0 = L_s_epoch - L_p
    E_0 = 2.0 * math.atan2(
        sqrt_1_minus_e * math.sin(0.5 * nu_0),
        sqrt_1_plus_e * math.cos(0.5 * nu_0),
    )
    M_0 = E_0 - e * math.sin(E_0)
    alpha_0 = math.atan2(cos_eps * math.sin(L_s_epoch), math.cos(L_s_epoch))

    # Reduce M to (-pi, pi] so E - M stays well-conditioned for large |t|
    # and nu_0 = +pi maps to M = +pi instead of wrapping to -pi.
    M = math.pi - (math.pi - (M_0 + n * t)) % _TWO_PI

    E = M + e * xp.sin(M)
    for _ in range(8):
        E = E - (E - e * xp.sin(E) - M) / (1.0 - e * xp.cos(E))

    nu = 2.0 * xp.arctan2(
        sqrt_1_plus_e * xp.sin(0.5 * E),
        sqrt_1_minus_e * xp.cos(0.5 * E),
    )
    solar_longitude = nu + L_p
    r_over_a = 1.0 - e * xp.cos(E)
    distance_factor = 1.0 / (r_over_a * r_over_a)

    sin_dec = xp.clip(sin_eps * xp.sin(solar_longitude), -1.0, 1.0)
    declination = xp.arcsin(sin_dec)
    alpha = xp.arctan2(
        cos_eps * xp.sin(solar_longitude),
        xp.cos(solar_longitude),
    )
    subsolar_longitude = (
        orbit.subsolar_longitude_epoch - orbit.rotation_rate * t + (alpha - alpha_0)
    )
    return declination, subsolar_longitude, solar_longitude, distance_factor


def _solar_day_seconds(orbit: Orbit) -> float:
    """Return the exact unrounded mean solar day length in seconds."""
    if orbit.synchronous:
        denom = abs(orbit.rotation_rate)
        if denom == 0.0:
            raise ValueError(
                "Mean solar day is undefined for a synchronous orbit with "
                "planetary_rotation_rate == 0."
            )
        return _TWO_PI / denom
    n = _TWO_PI / orbit.period
    denom = abs(orbit.rotation_rate - n)
    if denom == 0.0:
        raise ValueError(
            "Mean solar day is undefined when planetary_rotation_rate equals "
            "the orbital mean motion (2*pi / orbital_period); set "
            "synchronous_rotation = true in [orbit] for a tidally locked planet."
        )
    return _TWO_PI / denom


def planet_day() -> timedelta:
    """Return the active planet's mean solar day rounded to whole seconds."""
    orbit = Orbit.from_registry()
    return timedelta(seconds=round(_solar_day_seconds(orbit)))


def planet_year() -> timedelta:
    """Return the active planet's orbital period rounded to whole seconds."""
    orbit = Orbit.from_registry()
    return timedelta(seconds=round(orbit.period))


@dataclass(frozen=True)
class PlanetDate:
    """A timestamp expressed in the active planet's year, solar day, and Ls (degrees)."""

    year: int
    day: float
    solar_longitude: float

    def __str__(self) -> str:
        return f"year {self.year}, day {self.day:.1f}, Ls {round(self.solar_longitude) % 360}°"


def planet_date(time) -> PlanetDate:
    """Convert a ``datetime`` or cftime datetime into a ``PlanetDate``."""
    orbit = Orbit.from_registry()
    t = seconds_since_epoch(time)
    year = math.floor(t / orbit.period)
    day = (t - year * orbit.period) / _solar_day_seconds(orbit)
    _, _, solar_longitude, _ = star_position(t, orbit)
    ls_deg = math.degrees(float(solar_longitude)) % 360.0
    if ls_deg >= 360.0:
        ls_deg = 0.0
    return PlanetDate(year=year, day=day, solar_longitude=ls_deg)
