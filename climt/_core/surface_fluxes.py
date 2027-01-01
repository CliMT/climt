"""Shared bulk aerodynamic surface-flux and stress formulae.

One home for the bulk formula used across climt's boundary layers,
SimplePhysics, BucketHydrology, SecondBEST, and surface coupling paths.
The floating-point operation order matches BucketHydrology bit for bit.
"""
import numpy as np
from climt_fv import SurfaceEnd
from sympl import get_constant

from .condensibles import get_condensible_constants

#: d(sensible upward heat flux)/d(surface temperature), W m^-2 K^-1: one half
#: of the linearised surface coupling coefficient used by snow/ice/soil columns
#: that couple their skin implicitly (the ``coefficient`` of
#: :func:`climt._core.ice_column.ice_step`).
SENSIBLE_FLUX_DERIVATIVE = "surface_upward_sensible_heat_flux_derivative"
#: d(latent upward heat flux)/d(surface temperature), W m^-2 K^-1: the other
#: half of the linearised surface coupling coefficient (paired with
#: ``SENSIBLE_FLUX_DERIVATIVE``).
LATENT_FLUX_DERIVATIVE = "surface_upward_latent_heat_flux_derivative"
#: Correction to the upward sensible heat flux applied by the surface,
#: ``F_up_applied - F_up_given``, W m^-2 (upward positive). ``CoupledSurface`` adds it
#: to the given flux, so the air receives the flux the surface actually applied.
SENSIBLE_FLUX_CORRECTION = "surface_upward_sensible_heat_flux_correction"
#: Correction to the upward latent heat flux applied by the surface,
#: ``F_up_applied - F_up_given``, W m^-2 (upward positive). ``CoupledSurface`` adds it
#: to the given flux, so the air receives the flux the surface actually applied.
LATENT_FLUX_CORRECTION = "surface_upward_latent_heat_flux_correction"
#: R (m^2 s kg^-1): what an upward surface flux of 1 kg m^-2 s^-1 adds to a passive amount
#: per mass in the lowest layer over the step, mixing included.
AIR_RESPONSE = "air_response_resistance_to_surface_flux"
#: The lowest layer's temperature rise ``R H / cp`` (K) and humidity rise ``R E`` (kg kg^-1)
#: from the surface flux the boundary layer applied in its last call, R being its
#: ``air_response_resistance_to_surface_flux``. The state's lowest-layer values minus these
#: are the values the layer would have had without that flux, the T1* and q1* of the bulk
#: formula with the air's response (``bulk_fluxes(..., air_response=R)``).
AIR_TEMPERATURE_RESPONSE = "air_temperature_response_to_surface_flux"
AIR_HUMIDITY_RESPONSE = "specific_humidity_response_to_surface_flux"
#: What ``report_air_response=True`` adds to a boundary layer's diagnostics.
AIR_RESPONSE_PROPERTIES = {
    AIR_RESPONSE: {'dims': ['*'], 'units': 'm^2 s kg^-1'},
    AIR_TEMPERATURE_RESPONSE: {'dims': ['*'], 'units': 'K'},
    AIR_HUMIDITY_RESPONSE: {'dims': ['*'], 'units': 'kg kg^-1'},
}


def air_response_increments(air_response, sensible_heat_flux, latent_heat_flux,
                            heat_capacity, latent_heat):
    """``(R H / cp, R E)``: what the applied surface flux added to the lowest layer's
    temperature (K) and specific humidity (kg kg^-1), with ``E = LE / latent_heat``.
    NumPy or JAX arrays. Used by the boundary layers, with their own ``cp`` and ``Lv``."""
    return (air_response * sensible_heat_flux / heat_capacity,
            air_response * latent_heat_flux / latent_heat)


def surface_ends(surface_fluxes, field, exchange, latent_heat):
    """``(heat, vapour)``, the ``climt_fv.SurfaceEnd`` of a boundary layer's mixing in the mode ``surface_fluxes``.

    ``'bulk'``: exchange with the surface at the conductance ``exchange`` (kg m^-2 s^-1), implicit in the lowest
    layer. ``'external'``: the state's two fluxes. ``None``: nothing. ``field(name)`` gives an input.
    """
    if surface_fluxes == 'bulk':
        return (SurfaceEnd(exchange=exchange, target=field('surface_temperature')),
                SurfaceEnd(exchange=exchange, target=field('surface_specific_humidity')))
    if surface_fluxes == 'external':
        return (SurfaceEnd(field('surface_upward_sensible_heat_flux')),
                SurfaceEnd(field('surface_upward_latent_heat_flux') / latent_heat))
    return SurfaceEnd(), SurfaceEnd()


def air_response_diagnostics(response, field, heat_capacity, latent_heat):
    """The diagnostics of ``AIR_RESPONSE_PROPERTIES`` for the response R of the lowest layer and the state's fluxes."""
    warming, moistening = air_response_increments(
        response, field('surface_upward_sensible_heat_flux'), field('surface_upward_latent_heat_flux'),
        heat_capacity, latent_heat)
    return {AIR_RESPONSE: response, AIR_TEMPERATURE_RESPONSE: warming, AIR_HUMIDITY_RESPONSE: moistening}


def condensate_latent_heat_and_density():
    """``(latent heat of condensation J kg^-1, liquid density kg m^-3)`` of the active
    condensible: climt's water constants for water, the condensible's own otherwise. The
    defaults ``bulk_fluxes`` uses, so the water a latent flux stands for is the same
    everywhere."""
    cc = get_condensible_constants()
    if cc.is_water:
        return (get_constant("latent_heat_of_condensation", "J kg^-1"),
                get_constant("density_of_liquid_water", "kg m^-3"))
    return cc.Lv, cc.rho_l


def lowest_level_wind_speed(northward_wind, eastward_wind, xp=np, minimum=0.0):
    """Wind speed |v| from lowest-level wind components, m s^-1, not below ``minimum``.

    A ``minimum`` (a component's ``minimum_wind_speed``) keeps the air coupled to the
    surface in calm air. The default 0.0 is |v| itself. ``xp`` is the array module
    (``numpy`` or ``jax.numpy``)."""
    squared = xp.power(northward_wind, 2) + xp.power(eastward_wind, 2)
    if minimum != 0.0:      # inside the root, so the JAX derivative is finite at rest
        squared = xp.maximum(squared, minimum * minimum)
    return xp.sqrt(squared)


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


def _is_zero(air_response):
    """True for the default R, a Python or NumPy scalar 0: nothing is divided then. An
    array (or a traced JAX value) is always used, and R = 0 in it divides by exactly 1."""
    return isinstance(air_response, (int, float, np.integer, np.floating)) and air_response == 0


def bulk_fluxes(wind_speed, surface_temperature, air_temperature,
                surface_specific_humidity, air_specific_humidity,
                air_density, bulk_coefficient, latent_heat=None,
                beta=1.0, heat_capacity=None, liquid_density=None,
                air_response=0.0):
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

    ``air_response`` is R, the lowest model level's implicit response to a
    surface flux (m^2 s kg^-1, scalar or array, NumPy or JAX;
    ``air_response_resistance_to_surface_flux``). It is a resistance in series
    with the aerodynamic one: with g = rho C U, the sensible flux becomes
    ``cp g (Ts - T1) / (1 + g R)`` and the evaporation
    ``beta g (q_s - q1) / (1 + beta g R)``. The default 0.0 is the bulk formula
    with the air held fixed, and takes exactly the same floating-point steps as
    before R existed.
    """
    if latent_heat is None or liquid_density is None:
        default_latent_heat, default_liquid_density = condensate_latent_heat_and_density()
        if latent_heat is None:
            latent_heat = default_latent_heat
        if liquid_density is None:
            liquid_density = default_liquid_density
    cp = (
        get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
        if heat_capacity is None
        else heat_capacity
    )
    potential_evaporation = (
        bulk_conductance(air_density, bulk_coefficient, wind_speed)
        * (surface_specific_humidity - air_specific_humidity)
    )
    evaporative_mass_flux = beta * potential_evaporation
    if not _is_zero(air_response):
        evaporative_mass_flux = evaporative_mass_flux / (
            1.0 + beta * bulk_conductance(air_density, bulk_coefficient, wind_speed)
            * air_response)
    evaporation_rate = evaporative_mass_flux / liquid_density
    latent = latent_heat * evaporative_mass_flux
    sensible = (
        air_density
        * cp
        * bulk_coefficient
        * wind_speed
        * (surface_temperature - air_temperature)
    )
    if not _is_zero(air_response):
        sensible = sensible / (
            1.0 + bulk_conductance(air_density, bulk_coefficient, wind_speed) * air_response)
    return {
        "sensible_heat_flux": sensible,
        "latent_heat_flux": latent,
        "evaporative_mass_flux": evaporative_mass_flux,
        "evaporation_rate": evaporation_rate,
    }


def bulk_flux_derivatives(wind_speed, air_density, saturation_humidity_derivative,
                          bulk_coefficient, latent_heat=None, beta=1.0,
                          heat_capacity=None, air_response=0.0):
    """d/d(surface temperature) of ``bulk_fluxes``' sensible and latent heat fluxes.

    Same arguments and defaults as ``bulk_fluxes``, with
    ``saturation_humidity_derivative`` = d(surface specific humidity)/dT in
    kg kg^-1 K^-1 (the surface humidity being saturation at the surface
    temperature). Returns ``(d sensible/dT, d latent/dT)`` in W m^-2 K^-1: the
    bulk formula is linear in the surface temperature and in the surface
    humidity, so these are exact for the sensible flux and first order for the
    latent one. ``air_response`` is R as in ``bulk_fluxes``: with g = rho C U the
    derivatives are ``cp g / (1 + g R)`` and ``L beta g (dq_s/dT) / (1 + beta g R)``.
    """
    if latent_heat is None:
        latent_heat = condensate_latent_heat_and_density()[0]
    cp = (
        get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
        if heat_capacity is None
        else heat_capacity
    )
    exchange = bulk_conductance(air_density, bulk_coefficient, wind_speed)
    sensible = exchange * cp
    latent = latent_heat * beta * exchange * saturation_humidity_derivative
    if not _is_zero(air_response):
        sensible = sensible / (1.0 + exchange * air_response)
        latent = latent / (1.0 + beta * exchange * air_response)
    return sensible, latent
