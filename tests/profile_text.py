"""The text of a planet profile for a test that is about a part of one."""
#: A value for each constant that every profile must state.
REST_OF_THE_PLANET = {
    "gravitational_acceleration": (9.0, "m/s^2"),
    "planetary_radius": (6.0e6, "m"),
    "planetary_rotation_rate": (1.0e-5, "s^-1"),
    "molar_mass_of_dry_air": (28.0, "g/mol"),
    "gas_constant_of_dry_air": (296.9, "J/kg/K"),
    "heat_capacity_of_dry_air_at_constant_pressure": (1040.0, "J/kg/K"),
    "reference_air_pressure": (2.0e5, "Pa"),
    "reference_air_temperature": (250.0, "degK"),
}


def complete(text, leave_out=()):
    """``text`` with the constants of ``REST_OF_THE_PLANET`` that it does not state, but for ``leave_out``."""
    return text + "\n[rest_of_the_planet]\n" + "".join(
        '%s = { value = %r, units = "%s" }\n' % (name, value, units)
        for name, (value, units) in REST_OF_THE_PLANET.items()
        if name not in text and name not in leave_out)
