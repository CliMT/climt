"""Shared bulk aerodynamic surface-flux formulae.

One home for the bulk formula used by BucketHydrology and the surface
coupling paths, so land, sea and data-ocean fluxes agree bit for bit. The
floating-point operation order matches BucketHydrology exactly.
"""
import numpy as np
from sympl import get_constant


def lowest_level_wind_speed(northward_wind, eastward_wind):
    """Wind speed |v| from lowest-level wind components, m s^-1."""
    return np.sqrt(np.power(northward_wind, 2) + np.power(eastward_wind, 2))


def lowest_level_air_density(air_pressure, air_temperature):
    """Air density p / (Rd T) at the lowest model level, kg m^-3."""
    rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
    return air_pressure / (rd * air_temperature)


def bulk_fluxes(wind_speed, surface_temperature, air_temperature,
                surface_specific_humidity, air_specific_humidity,
                air_density, bulk_coefficient=0.0011, latent_heat=None,
                beta=1.0):
    """Bulk sensible/latent heat fluxes and evaporation.

    Returns a dict with ``sensible_heat_flux`` and ``latent_heat_flux``
    (W m^-2), ``evaporative_mass_flux`` (kg m^-2 s^-1) and
    ``evaporation_rate`` (m s^-1 of liquid water). ``latent_heat=None``
    uses climt's ``latent_heat_of_condensation``.
    """
    if latent_heat is None:
        latent_heat = get_constant("latent_heat_of_condensation", "J kg^-1")
    cp = get_constant(
        "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    rho_water = get_constant("density_of_liquid_water", "kg m^-3")
    potential_evaporation = (
        air_density
        * bulk_coefficient
        * wind_speed
        * (surface_specific_humidity - air_specific_humidity)
    )
    evaporative_mass_flux = beta * potential_evaporation
    evaporation_rate = evaporative_mass_flux / rho_water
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
