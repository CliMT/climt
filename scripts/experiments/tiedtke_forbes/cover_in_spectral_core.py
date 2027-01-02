"""How the spectral core carries the cloud cover of TiedtkeForbesClouds: 6 h of a cloudy region in a wind of 25 m/s, 64 x 32 cells and 28
levels, in steps of 10 minutes. TiedtkeForbesClouds steps itself after the core. Takes about 15 s.

    python scripts/experiments/tiedtke_forbes/cover_in_spectral_core.py            # the cover is a tracer, beside the four species
    python scripts/experiments/tiedtke_forbes/cover_in_spectral_core.py --bare     # it is not

Printed are the cover that the core leaves behind, the cloud in the air, and the cloud that had arrived without cover so far,
which the scheme turned into vapour. Cloud and losses are means over the globe.
"""
import sys
from datetime import timedelta

import gfs_dynamical_core
import numpy as np
from sympl import DataArrayBackend, get_constant, register_tracer, set_backend

import climt
from climt._core.saturation import huang_q_sat, saturation_params

LIQUID, ICE = CLOUD = ("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio")
FALLING = ("mass_fraction_of_liquid_precipitation_in_air", "mass_fraction_of_snow_in_air")
COVER = "cloud_area_fraction_in_atmosphere_layer"


def main(carried):
    set_backend(DataArrayBackend())
    for name in CLOUD + FALLING:
        register_tracer(name, "kg/kg")
    if carried:
        register_tracer(COVER, "dimensionless")
    core, clouds = gfs_dynamical_core.GFSDynamicalCore(), climt.TiedtkeForbesClouds()
    state = {}
    for component in (clouds, core):                    # the core last: it needs the shape of the grid
        state.update(climt.get_default_state([component], grid_state=climt.get_grid(nx=64, ny=32, nz=28)))

    p = state["air_pressure"].values
    latitude, longitude = (np.deg2rad(state[name].values) for name in ("latitude", "longitude"))
    temperature = np.maximum((302 - 40 * np.sin(latitude)**2) * (p / 1e5)**.19, 200.)
    cloudy = (np.cos(longitude) > .3) & (np.abs(latitude) < 1.2) & (p > 3e4) & (p < 9e4)
    humidity = np.where(cloudy, 1.02, .6) * (p > 1e4)
    for name, value in {"air_temperature": temperature, "eastward_wind": 25 * np.cos(latitude), COVER: 1. * cloudy,
                        "specific_humidity": humidity * huang_q_sat(temperature, p, saturation_params())}.items():
        state[name].values[:] = value
    weight = np.cos(latitude) / np.cos(latitude).sum()
    mass = -np.diff(state["air_pressure_on_interface_levels"].values, axis=0) / get_constant(
        "gravitational_acceleration", "m/s^2")
    path = lambda field: 1e3 * np.sum(weight * mass * field)                                     # noqa: E731, g/m2

    lost, dt = 0., timedelta(minutes=10)
    for n in range(37):
        if n > 0:
            diagnostics, state = core(state, dt)
            state.update(diagnostics)
        cover, cloud = state[COVER].values, sum(np.maximum(state[name].values, 0.) for name in CLOUD)
        lost += path(cloud * (cover < 1e-8))
        least, most = cover.min(), cover.max()
        diagnostics, new = clouds(state, dt)
        state.update(new)
        state.update(diagnostics)
        if n in (1, 6, 36):
            print(f"{n / 6:4.1f} h: cover from {least:.2f} to {most:.2f}, liquid {path(state[LIQUID].values):.0f} and ice "
                  f"{path(state[ICE].values):.0f} g/m2, lost so far {lost:.0f} g/m2")


if __name__ == "__main__":
    main("--bare" not in sys.argv)
