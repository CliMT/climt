"""A shower through one column with ``BulkMicrophysics``, at several lengths of the step: the table of
docs/user-guide/cloud_physics.qmd. Takes about 20 s.

Vapour is supplied at 10 mm/h between 0.4 and 0.7 of the surface pressure, in saturated air that is cooled by as much as
the supply will warm it when it condenses. The air below is relaxed to 60 % humidity and its first temperature within
an hour. Printed are the rain that reached the ground and the rain that evaporated below 0.7 of the surface pressure,
kg/m2.

    python scripts/experiments/column_bulk_microphysics.py
"""
from datetime import timedelta

import numpy as np
from sympl import get_constant

import climt
from climt._core.atmospheric_properties import reference_air
from climt._core.condensibles import get_condensible_constants

#: Pressure at the top as a share of that at the ground, exponent of the temperature, hours, lengths of the step (s).
CASES = {"earth": (.2, .19, 2, (20, 300, 600, 1800)), "titan": (.2, .15, 12, (60, 300, 600, 1800))}
VAPOUR, CLOUD, RAIN = ("specific_humidity", "cloud_liquid_water_mixing_ratio",
                       "mass_fraction_of_liquid_precipitation_in_air")


def saturation(T, p):
    """kg/kg, on the curve over liquid that the component uses."""
    c = get_condensible_constants()
    e_s = c.sat_p_ref * (T / c.sat_T_ref)**c.sat_a * np.exp(c.sat_b * (1 / c.sat_T_ref - 1 / T))
    ratio = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1") / c.Rv
    return ratio * e_s / (p - (1 - ratio) * e_s)


def shower(component, top, exponent, hours, seconds, nlev=30):
    """(on the ground, evaporated), kg/m2, on the active planet."""
    ps, Ts = reference_air()
    p_int = np.linspace(1., top, nlev + 1)[:, None] * ps
    p = .5 * (p_int[1:] + p_int[:-1])
    T = np.maximum(Ts * (p / ps)**exponent, .6 * Ts)
    supplied, below = (p > .4 * ps) & (p < .7 * ps), p >= .7 * ps
    q = np.where(below, .6, 1.) * saturation(T, p)
    mass = -np.diff(p_int, axis=0) / get_constant("gravitational_acceleration", "m/s^2")
    supply = 10. / 3600. * seconds * supplied / (mass * supplied).sum()
    warming = get_condensible_constants().Lv / get_constant(
        "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    back = np.where(below, seconds / 3600. / (1. + seconds / 3600.), 0.)
    state = {"air_temperature": T, VAPOUR: q, CLOUD: 0 * p, RAIN: 0 * p, "air_pressure": p,
             "air_pressure_on_interface_levels": p_int}
    ground = evaporated = 0.
    for _ in range(int(hours * 3600 / seconds)):
        state[VAPOUR] = state[VAPOUR] + supply + back * (q - state[VAPOUR])
        state["air_temperature"] = (state["air_temperature"] - warming * supply
                                    + back * (T - state["air_temperature"]))
        diagnostics, new = component.array_call(state, timedelta(seconds=seconds))
        ground += diagnostics["precipitation_amount"][0]
        evaporated += (mass * (new[VAPOUR] - state[VAPOUR]))[below].sum()
        state.update(new)
    return ground, evaporated


def table(profile):
    """{length of the step: (on the ground, evaporated)}"""
    top, exponent, hours, steps = CASES[profile]
    climt.load_atmospheric_properties(profile)
    try:
        component = climt.BulkMicrophysics()
        return {seconds: shower(component, top, exponent, hours, seconds) for seconds in steps}
    finally:
        climt.reset_atmospheric_properties()


if __name__ == "__main__":
    for profile, (_, _, hours, _) in CASES.items():
        for seconds, (ground, evaporated) in table(profile).items():
            print(f"{profile}, {hours} h, steps of {seconds:4d} s: on the ground {ground:6.2f}, "
                  f"evaporated {evaporated:6.2f} kg/m2", flush=True)
