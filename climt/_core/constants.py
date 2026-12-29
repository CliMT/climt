from sympl import set_constant, get_constants_string

#: climt's own constants, {name: (value, units)}: the single source of truth for
#: them. ``climt`` registers them on import (``register_climt_constants``);
#: ``sympl.reset_constants()`` drops them, so call that function again after it.
CLIMT_CONSTANTS = {
    "von_karman_constant": (0.4, "dimensionless"),
    # Sea water: TEOS-10's cp0, a reference density and the freezing point of
    # sea water of salinity ~34 g/kg (as Generic-PCM and CodronOcean use).
    "heat_capacity_of_sea_water": (3991.87, "J/kg/degK"),
    "density_of_sea_water": (1026.0, "kg/m^3"),
    "freezing_temperature_of_sea_water": (271.35, "degK"),
    # Vallis (2017), Atmospheric and Oceanic Fluid Dynamics, Table 1.2: a mean value.
    # The real one falls several-fold towards the freezing point.
    "thermal_expansion_coefficient_of_sea_water": (1.67e-4, "degK^-1"),
    # Pure water melts at 273.15 K (sympl's default is 273.0). Set on the water
    # entry itself, so every alias of it (freezing_temperature_of_liquid_phase
    # while water is the condensible) reads 273.15.
    "freezing_temperature_of_liquid_water": (273.15, "degK"),
    # Snow on sea ice is a wind-packed snowpack, unlike the fresh snow of
    # density_of_solid_phase_as_snow (100 kg/m^3) and
    # thermal_conductivity_of_solid_phase_as_snow (0.2 W/m/K) used by LandIce.
    # Values of Generic-PCM's sea ice.
    "density_of_snow_on_sea_ice": (300.0, "kg/m^3"),
    "thermal_conductivity_of_snow_on_sea_ice": (0.31, "W/m/degK"),
    # Water's condensible constants that sympl has no entry for (sympl holds the
    # rest: heat capacities, latent heats, densities). Another condensible's
    # come from its profile, under its own name (climt._core.condensibles).
    "latent_heat_reference_temperature_of_water": (273.15, "degK"),
    "homogeneous_freezing_temperature_of_water": (233.15, "degK"),
    "triple_point_pressure_of_water": (611.657, "Pa"),
    # A point on the saturation curve (water's triple point); used only by the
    # Rankine-Kirchhoff formula, not by water's empirical fits.
    "saturation_reference_temperature_of_water": (273.16, "degK"),
    "saturation_reference_pressure_of_water": (611.657, "Pa"),
    "surface_tension_of_liquid_water": (0.0735, "N/m"),
    # Earth's near-surface air temperature (sympl's default is 300 K, which no
    # component read). With reference_air_pressure it sets the reference air
    # density that carries Emanuel's fall speeds to other planets.
    "reference_air_temperature": (288.15, "degK"),
    # Molar masses of the gases: the same on every planet, so no profile
    # restates them. A profile states its own dry air's (Earth's here).
    "molar_mass_of_dry_air": (28.970, "g/mol"),
    # Earth's air at 285 K; its thermal conductivity is sympl's. Every other
    # profile states its own (dry_air_transport_properties refuses one without).
    "dynamic_viscosity_of_dry_air": (1.77e-5, "Pa s"),
    # Diffusion volumes: Fuller, Schettler and Giddings (1966), for the diffusion
    # of one gas through another. A vapour's is the same on every planet.
    "diffusion_volume_of_dry_air": (19.7, "cm^3/mol"),
    "diffusion_volume_of_water_vapor": (13.1, "cm^3/mol"),
    "diffusion_volume_of_methane": (25.14, "cm^3/mol"),
    "molar_mass_of_water_vapor": (18.015, "g/mol"),
    "molar_mass_of_carbon_dioxide": (44.010, "g/mol"),
    "molar_mass_of_ozone": (47.998, "g/mol"),
    "molar_mass_of_methane": (16.043, "g/mol"),
    "molar_mass_of_nitrous_oxide": (44.013, "g/mol"),
    "molar_mass_of_oxygen": (31.998, "g/mol"),
    # Earth's orbit (mirrors climt/_data/atmospheric_properties/earth.toml so
    # Earth's orbit is available before any profile is loaded).
    # Epoch: 2000-01-01 00:00 UTC (julian_centuries = -0.5 / 36525.0).
    # Source: mean tropical year at J2000 (Meeus 1998, Astronomical Algorithms).
    "orbital_period": (365.24219, "day"),
    # Source: Instellation._obliquity_star_jit(-0.5 / 36525.0) = 23.4392796 deg (IAU 2000).
    "obliquity": (23.43928, "degrees"),
    # Source: J2000 mean orbital eccentricity (Simon et al. 1994; Meeus 1998).
    "eccentricity": (0.0167086, "dimensionless"),
    # Source: solar longitude of perihelion L_s = 180 + varpi (J2000;
    # Astronomical Almanac; matches Instellation mean longitude - mean anomaly).
    "longitude_of_perihelion": (282.93735, "degrees"),
    # Source: Instellation._sun_ecliptic_longitude_jit(-0.5 / 36525.0) mod 360.
    "solar_longitude_at_epoch": (279.8725257879992, "degrees"),
    # Source: (right_ascension - Instellation._gmst_jit(-0.5 / 36525.0)) mod 360.
    "subsolar_longitude_at_epoch": (180.7728279285288, "degrees"),
}


def register_climt_constants():
    """Set every constant of ``CLIMT_CONSTANTS`` in sympl's registry."""
    for name, (value, units) in CLIMT_CONSTANTS.items():
        set_constant(name, value, units)


def list_available_constants():
    """
    Prints all the constants currently registered with sympl.
    """
    print(get_constants_string())


def set_constants_from_dict(constant_descriptions):
    """
    Modify/Add constants in the library.

    Args:

       constant_descriptions (dict):
           Dictionary containing the description of the constants.
           The key should be the name of the constant, and the value
           should be a dictionary containing the following keys:

           * value (float):
               The value assigned.

           * units (string):
                   The units of the value, e.g, m/s, J/kg.

    """

    for name in constant_descriptions.keys():

        value = constant_descriptions[name]["value"]
        units = constant_descriptions[name]["units"]

        set_constant(name, value, units)
