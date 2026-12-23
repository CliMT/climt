from sympl import get_constant, get_constants_string, set_constant


def list_available_constants():
    """
    Prints all the constants currently registered with sympl.
    """
    print(get_constants_string())


def dry_air_molar_mass():
    """Molar mass of dry air, g/mol: the planet's ``molar_mass_of_dry_air``, or, where
    no profile has set it, the one its gas constant of dry air gives.

    Earth's default gas constant, 287 J/kg/K, is itself rounded: with it the
    value is 28.97 g/mol, as in Earth's profile, not 28.9702.
    """
    try:
        return float(get_constant("molar_mass_of_dry_air", "g/mol"))
    except KeyError:
        gas_constant = float(get_constant("gas_constant_of_dry_air", "J/kg/K"))
        if abs(gas_constant - 287.0) < 1e-6:
            return 28.970
        return float(get_constant("universal_gas_constant", "J/mol/K")) / gas_constant * 1000.0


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
