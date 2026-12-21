"""Shared bulk aerodynamic surface-flux and stress formulae.

One home for the bulk formula used across climt's boundary layers,
SimplePhysics, BucketHydrology, SecondBEST, and surface coupling paths.
The floating-point operation order matches BucketHydrology bit for bit.
"""
import numpy as np
from sympl import get_constant

from .condensibles import get_condensible_constants

#: d(sensible upward heat flux)/d(surface temperature), W m^-2 K^-1: one half
#: of the linearised surface coupling coefficient used by snow/ice/soil columns
#: that couple their skin implicitly (:class:`climt._core.snow_ice_column.Flux`
#: ``coefficient``).
SENSIBLE_FLUX_DERIVATIVE = "surface_upward_sensible_heat_flux_derivative"
#: d(latent upward heat flux)/d(surface temperature), W m^-2 K^-1: the other
#: half of the linearised surface coupling coefficient (paired with
#: ``SENSIBLE_FLUX_DERIVATIVE``).
LATENT_FLUX_DERIVATIVE = "surface_upward_latent_heat_flux_derivative"
#: Correction to the upward sensible heat flux applied by the surface,
#: ``F_up_applied - F_up_given``, W m^-2 (upward positive). Added to the
#: lowest model level's heat budget so the air receives the flux the surface
#: actually applied.
SENSIBLE_FLUX_CORRECTION = "surface_upward_sensible_heat_flux_correction"
#: Correction to the upward latent heat flux applied by the surface,
#: ``F_up_applied - F_up_given``, W m^-2 (upward positive). Added to the
#: lowest model level's moisture budget so the air receives the flux the
#: surface actually applied.
LATENT_FLUX_CORRECTION = "surface_upward_latent_heat_flux_correction"


def lowest_level_wind_speed(northward_wind, eastward_wind):
    """Wind speed |v| from lowest-level wind components, m s^-1."""
    return np.sqrt(np.power(northward_wind, 2) + np.power(eastward_wind, 2))


def lowest_level_air_density(air_pressure, air_temperature, gas_constant=None):
    """Air density p / (Rd T) at the lowest model level, kg m^-3.

    ``gas_constant=None`` reads ``gas_constant_of_dry_air`` from the registry;
    pass it to avoid a lookup at call time.
    """
    rd = (
        get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
        if gas_constant is None
        else gas_constant
    )
    return air_pressure / (rd * air_temperature)


def bulk_conductance(air_density, bulk_coefficient, wind_speed):
    """Bulk aerodynamic conductance ``rho * C * U``, kg m^-2 s^-1."""
    return air_density * bulk_coefficient * wind_speed


def bulk_stress(wind_speed, eastward_wind, northward_wind,
                air_density, momentum_coefficient):
    """Downward bulk surface stress ``(eastward, northward)``, Pa.

    Returns ``(rho * C_m * U * u, rho * C_m * U * v)``.
    """
    conductance = bulk_conductance(
        air_density, momentum_coefficient, wind_speed)
    return conductance * eastward_wind, conductance * northward_wind


def bulk_fluxes(wind_speed, surface_temperature, air_temperature,
                surface_specific_humidity, air_specific_humidity,
                air_density, bulk_coefficient, latent_heat=None,
                beta=1.0, heat_capacity=None, liquid_density=None):
    """Bulk sensible/latent heat fluxes and evaporation.

    Returns a dict with ``sensible_heat_flux`` and ``latent_heat_flux``
    (W m^-2), ``evaporative_mass_flux`` (kg m^-2 s^-1) and
    ``evaporation_rate`` (m s^-1 of liquid condensate). ``bulk_coefficient``
    has no default and may be a scalar or an array (NumPy or JAX).
    ``latent_heat=None`` uses climt's ``latent_heat_of_condensation`` for
    water and the active condensible's latent heat otherwise.
    ``heat_capacity=None`` uses ``heat_capacity_of_dry_air_at_constant_pressure``.
    ``liquid_density=None`` uses ``density_of_liquid_water`` for water and
    the active condensible's liquid density otherwise. Passing all three
    avoids any registry lookup at call time.
    """
    cc = None
    if latent_heat is None or liquid_density is None:
        cc = get_condensible_constants()
    if latent_heat is None:
        latent_heat = (
            get_constant("latent_heat_of_condensation", "J kg^-1")
            if cc.is_water
            else cc.Lv
        )
    cp = (
        get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
        if heat_capacity is None
        else heat_capacity
    )
    if liquid_density is None:
        liquid_density = (
            get_constant("density_of_liquid_water", "kg m^-3")
            if cc.is_water
            else cc.rho_l
        )
    potential_evaporation = (
        bulk_conductance(air_density, bulk_coefficient, wind_speed)
        * (surface_specific_humidity - air_specific_humidity)
    )
    evaporative_mass_flux = beta * potential_evaporation
    evaporation_rate = evaporative_mass_flux / liquid_density
    latent = latent_heat * evaporative_mass_flux
    sensible = (
        air_density
        * cp
        * bulk_coefficient
        * wind_speed
        * (surface_temperature - air_temperature)
    )
    return {
        "sensible_heat_flux": sensible,
        "latent_heat_flux": latent,
        "evaporative_mass_flux": evaporative_mass_flux,
        "evaporation_rate": evaporation_rate,
    }


def bulk_flux_derivatives(wind_speed, air_density, saturation_humidity_derivative,
                          bulk_coefficient, latent_heat=None, beta=1.0,
                          heat_capacity=None):
    """d/d(surface temperature) of ``bulk_fluxes``' sensible and latent heat fluxes.

    Same arguments and defaults as ``bulk_fluxes``, with
    ``saturation_humidity_derivative`` = d(surface specific humidity)/dT in
    kg kg^-1 K^-1 (the surface humidity being saturation at the surface
    temperature). Returns ``(d sensible/dT, d latent/dT)`` in W m^-2 K^-1: the
    bulk formula is linear in the surface temperature and in the surface
    humidity, so these are exact for the sensible flux and first order for the
    latent one.
    """
    if latent_heat is None:
        cc = get_condensible_constants()
        latent_heat = (
            get_constant("latent_heat_of_condensation", "J kg^-1")
            if cc.is_water
            else cc.Lv
        )
    cp = (
        get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
        if heat_capacity is None
        else heat_capacity
    )
    exchange = bulk_conductance(air_density, bulk_coefficient, wind_speed)
    return exchange * cp, latent_heat * beta * exchange * saturation_humidity_derivative
