"""A shower through one column with ``BulkMicrophysics``, at several lengths of the step: the table of
docs/user-guide/cloud_physics.qmd. Takes about 20 s.

Vapour is supplied at 10 mm/h between 0.4 and 0.7 of the surface pressure, in air held at its temperature. The air
below starts at 60 % humidity and is left alone. Printed are the rain that reached the ground and the rain that
evaporated below 0.7 of the surface pressure, kg/m2.

    python scripts/experiments/column_bulk_microphysics.py
"""
from datetime import timedelta

import numpy as np
from sympl import get_constant

import climt
from climt._core.condensibles import get_condensible_constants

#: Surface pressure (Pa) and temperature (K), hours, and the lengths of the step (s).
CASES = {"earth": (1e5, 295., 2, (20, 300, 600, 1800)), "titan": (1.467e5, 93.5, 12, (60, 300, 600, 1800))}
VAPOUR, CLOUD, RAIN = ("specific_humidity", "cloud_liquid_water_mixing_ratio",
                       "mass_fraction_of_liquid_precipitation_in_air")


def saturation(T, p):
    """kg/kg, on the curve over liquid that the component uses."""
    c = get_condensible_constants()
    e_s = c.sat_p_ref * (T / c.sat_T_ref)**c.sat_a * np.exp(c.sat_b * (1 / c.sat_T_ref - 1 / T))
    ratio = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1") / c.Rv
    return ratio * e_s / (p - (1 - ratio) * e_s)


def shower(component, surface_pressure, surface_temperature, hours, seconds, nlev=30):
    p_int = np.linspace(1., .1, nlev + 1)[:, None] * surface_pressure
    p = .5 * (p_int[1:] + p_int[:-1])
    T = surface_temperature * (p / surface_pressure)**.19
    supplied, below = (p > .4 * surface_pressure) & (p < .7 * surface_pressure), p >= .7 * surface_pressure
    mass = -np.diff(p_int, axis=0) / get_constant("gravitational_acceleration", "m/s^2")
    supply = 10. / 3600. * supplied / (mass * supplied).sum()
    state = {"air_temperature": T, VAPOUR: np.where(below, .6, 1.) * saturation(T, p), CLOUD: 0 * p, RAIN: 0 * p,
             "air_pressure": p, "air_pressure_on_interface_levels": p_int}
    ground = evaporated = 0.
    for _ in range(int(hours * 3600 / seconds)):
        state[VAPOUR] = state[VAPOUR] + supply * seconds
        diagnostics, new = component.array_call(state, timedelta(seconds=seconds))
        ground += diagnostics["precipitation_amount"][0]
        evaporated += (mass * (new[VAPOUR] - state[VAPOUR]))[below].sum()
        new["air_temperature"] = np.where(below, new["air_temperature"], T)
        state.update(new)
    return ground, evaporated


if __name__ == "__main__":
    for profile, (pressure, temperature, hours, steps) in CASES.items():
        climt.load_atmospheric_properties(profile)
        component = climt.BulkMicrophysics()
        for seconds in steps:
            ground, evaporated = shower(component, pressure, temperature, hours, seconds)
            print(f"{profile}, {hours} h, steps of {seconds:4d} s: on the ground {ground:6.2f}, "
                  f"evaporated {evaporated:6.2f} kg/m2", flush=True)
        climt.reset_atmospheric_properties()
