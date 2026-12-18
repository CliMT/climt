from sympl import set_constant, get_constants_string

#: climt's own constants, {name: (value, units)}: the single source of truth for
#: them. ``climt`` registers them on import (``register_climt_constants``);
#: ``sympl.reset_constants()`` drops them, so call that function again after it.
CLIMT_CONSTANTS = {
    "top_of_model_pressure": (20.0, "Pa"),
    "von_karman_constant": (0.4, "dimensionless"),
    # Sea water: TEOS-10's cp0, a reference density and the freezing point of
    # sea water of salinity ~34 g/kg (as Generic-PCM and CodronOcean use).
    "heat_capacity_of_sea_water": (3991.87, "J/kg/degK"),
    "density_of_sea_water": (1026.0, "kg/m^3"),
    "freezing_temperature_of_sea_water": (271.35, "degK"),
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
