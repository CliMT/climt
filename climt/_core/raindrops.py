"""Single raindrops of any condensible: shape, fall speed and evaporation, and sums
over a spectrum of drops.

Weight balances drag on a flattened drop, after Loftus and Wordsworth (2021, JGR
Planets 126, e2020JE006653), whose equations are cited below. For drops of 0.5 to 5 mm
on Earth it gives 1 to 6 % less than was measured (Gunn and Kinzer 1949). Each fall speed needs a
root, so none of this belongs in a time step: ``climt._core.cloud_physics`` fits the
sums once per planet. SI units.
"""
from typing import NamedTuple

import numpy as np
from sympl import get_constant

from .atmospheric_properties import dry_air_transport_properties
from .condensibles import condensible_constant, get_condensible_params

_ATMOSPHERE = 101325.0          # Pa, unit of pressure in Fuller's formula
_ROUND = 0.999999               # axis ratio from which a drop counts as a sphere
_FLATTEST = 0.05                # least axis ratio that is looked for
_SMALLEST_DIAMETER = 20e-6      # m, where cloud drops end


class DropConstants(NamedTuple):
    """What falling drops need beside the density of the air and the diffusivity in it."""
    gravity: float
    liquid_density: float
    surface_tension: float
    viscosity: float                    # of the air, dynamic, Pa s
    conductivity: float                 # of the air, W/m/K
    r_vap: float
    volume_vapour: float                # diffusion volumes, cm^3/mol
    volume_air: float
    molar_mass_vapour: float            # g/mol
    molar_mass_air: float


def drop_constants() -> DropConstants:
    """``DropConstants`` of the active planet and condensible. Raises
    ``ConstantNotFoundError`` if the planet's profile lacks a property of its air."""
    viscosity, conductivity, volume_air = dry_air_transport_properties()
    cond = get_condensible_params()
    return DropConstants(
        gravity=float(get_constant("gravitational_acceleration", "m s^-2")),
        liquid_density=float(cond.ROWL),
        surface_tension=float(condensible_constant("surface_tension_of_liquid")),
        viscosity=viscosity, conductivity=conductivity, r_vap=float(cond.RV),
        volume_vapour=float(condensible_constant("diffusion_volume")), volume_air=volume_air,
        molar_mass_vapour=float(condensible_constant("molar_mass")),
        molar_mass_air=float(get_constant("molar_mass_of_dry_air", "g/mol")))


def capillary_length(air_density, constants):
    """m; the largest drops are pi times as wide."""
    c = constants
    return np.sqrt(c.surface_tension / (c.gravity * (c.liquid_density - air_density)))


def _root(function, low, high):
    """Where ``function`` is 0. scipy is imported here, so that ``import climt`` does not need it."""
    from scipy.optimize import brentq
    return brentq(function, low, high)


def axis_ratio(radius, length):
    """Height over width of a drop of volume 4/3 pi ``radius``^3 (eq 2); ``length`` is
    the capillary length."""
    def misfit(x):
        return length * x ** (-1 / 6) * np.sqrt(x ** -2 - 2 * x ** (-1 / 3) + 1) - radius

    if misfit(_ROUND) >= 0:
        return 1.0
    return _root(misfit, _FLATTEST, _ROUND)


def _surface(x):
    """Surface of a drop of axis ratio ``x`` over that of the sphere of its volume."""
    if x >= _ROUND:
        return 1.0
    e = np.sqrt(1 - x * x)
    return 0.5 * x ** (-2 / 3) * (1 + (1 - e * e) / e * np.arctanh(e))


def terminal_speed(radius, air_density, constants):
    """Fall speed, m/s, at which drag balances weight (eqs 6 to 8)."""
    c = constants
    x = axis_ratio(radius, capillary_length(air_density, c))
    shape = 1 + 1.5 * (_surface(x) - 1) ** 0.5 + 6.7 * (_surface(x) - 1)

    def misfit(v):
        Re = v * 2 * radius * air_density / c.viscosity
        drag = (24 / Re * (1 + 0.15 * Re ** 0.687) + 0.42 / (1 + 4.25e4 * Re ** -1.16)) * shape
        return np.sqrt(8 / 3 * (c.liquid_density - air_density) / air_density * c.gravity / drag
                       * x ** (2 / 3) * radius) - v

    return _root(misfit, 1e-8, 50.0)


def ventilation(radius, speed, air_density, diffusivity, constants):
    """How many times faster a drop evaporates because it falls (Beard and Pruppacher
    1971; eq 12)."""
    viscosity = constants.viscosity
    schmidt = viscosity / (diffusivity * air_density)
    X = np.sqrt(speed * 2 * radius * air_density / viscosity) * schmidt ** (1 / 3)
    return 1 + 0.108 * X * X if X < 1.4 else 0.78 + 0.308 * X


def diffusivity(p, T, constants):
    """Of the vapour in the air, m2/s, after Fuller, Schettler and Giddings (1966).
    Takes NumPy and JAX arrays."""
    c = constants
    volumes = c.volume_vapour ** (1 / 3) + c.volume_air ** (1 / 3)
    masses = (1 / c.molar_mass_vapour + 1 / c.molar_mass_air) ** 0.5
    return 1e-7 * T ** 1.75 * masses / (p / _ATMOSPHERE * volumes ** 2)


def heat_resistance(T, latent_heat, constants):
    """How the conduction of heat to the drop holds evaporation back, m s/kg. Takes
    NumPy and JAX arrays."""
    c = constants
    return (latent_heat / (c.r_vap * T) - 1) * latent_heat / (c.conductivity * T)


def vapour_resistance(T, saturation_pressure, diffusivity, constants):
    """How the diffusion of vapour away from the drop holds evaporation back, m s/kg.
    Takes NumPy and JAX arrays."""
    return constants.r_vap * T / (diffusivity * saturation_pressure)


class Drops(NamedTuple):
    """Drops of all sizes in one kind of air."""
    diameter: np.ndarray
    mass: np.ndarray
    speed: np.ndarray
    ventilation: np.ndarray


def drops_of_all_sizes(air_density, diffusivity, constants, sizes=600) -> Drops:
    """From 20 micrometres to about twice the largest that holds together, so that the end
    does not matter: a spectrum has next to no drops there."""
    c = constants
    D = np.geomspace(_SMALLEST_DIAMETER, 2.2 * np.pi * capillary_length(air_density, c), sizes)
    v = np.array([terminal_speed(d / 2, air_density, c) for d in D])
    f = np.array([ventilation(d / 2, vi, air_density, diffusivity, c) for d, vi in zip(D, v)])
    return Drops(D, np.pi / 6 * c.liquid_density * D ** 3, v, f)


class RainSums(NamedTuple):
    """Rain with ``number`` exp(-slope D) drops per volume and diameter."""
    slope: float            # 1/m
    content: float          # kg/m3
    fall_speed: float       # of the mass, m/s
    evaporation: float      # kg/m3/s, times the two resistances, per unit of subsaturation
    unventilated: float     # the same if the drops did not fall
    swept: float            # share of the cloud in their way that all drops sweep up, 1/s


def rain_sums(rain_flux, number, drops) -> RainSums:
    """Sums over the exponential spectrum (Marshall and Palmer 1948) of ``number`` per
    m^4 at size 0 that carries ``rain_flux``, kg/m2/s."""
    D, m, v, f = drops

    def total(y, slope):
        return np.trapezoid(y * number * np.exp(-slope * D), D)

    slope = _root(lambda s: total(m * v, s) - rain_flux, 50.0, 1e6)
    content = total(m, slope)
    return RainSums(slope, content, rain_flux / content, total(2 * np.pi * D * f, slope),
                    total(2 * np.pi * D, slope), total(np.pi / 4 * D ** 2 * v, slope))
