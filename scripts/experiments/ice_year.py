"""A second year of ``SeaIce`` near 80 N and of ``LandIceSurface`` over Greenland, each a column of ``CoupledSurface``.

The atmosphere is a smooth seasonal and daily cycle that the script prescribes: round numbers for the two places, not
observations. The surfaces compute their turbulent fluxes, their emitted longwave (every step, 1 h) and their albedo.
Prints the means of the second year. Backs the numbers of the commit that gave the ice climt-fv's column diffusion.

    PYTHONPATH=$PWD python -W ignore scripts/experiments/ice_year.py [sea10] [sea40] [land2000] [land200]
"""
import sys
from datetime import datetime, timedelta

import numpy as np
from sympl import DataArray

import climt
from climt import CoupledSurface, LandIceSurface, SeaIce, Surface

YEARS = 2
HOUR = timedelta(hours=1)
SIGMA = 5.670374e-8
# latitude, mean and half range over the year of the air (K) and of the downwelling longwave (W m^-2), wind (m/s), Pa
PLACES = {"sea": (80.0, 257.0, 16.0, 230.0, 70.0, 5.0, 1.0e5), "land": (72.0, 244.0, 15.0, 170.0, 45.0, 6.0, 6.9e4)}


def sunshine(latitude, day, hour):
    declination = np.radians(23.44) * np.sin(2 * np.pi * (day - 80.0) / 365.0)
    phi = np.radians(latitude)
    height = np.sin(phi) * np.sin(declination) + np.cos(phi) * np.cos(declination) * np.cos(np.pi * (hour - 12) / 12)
    return 1361.0 * 0.6 * max(height, 0.0)


def build(kind, levels):
    grid = climt.get_grid(nx=1, ny=1, nz=5, n_ice_interface_levels=levels if kind == "sea" else 10)
    if kind == "sea":
        ice = SeaIce(implicit_surface_flux=True)
        surface = CoupledSurface([Surface(ice, "sea_ice", fluxes="implicit")])
    else:
        ice = LandIceSurface(implicit_fluxes=True, levels=levels)
        surface = CoupledSurface([Surface(ice, "land_ice", fluxes="model")])
    state = {}
    for components in ([climt.RRTMGShortwave(), climt.RRTMGLongwave()], [climt.BucketHydrology()],
                       [ice] if kind == "sea" else []):
        for name, value in climt.get_default_state(components, grid_state=grid).items():
            state.setdefault(name, value)
    state["time"] = datetime(2001, 1, 1)
    area = state["area_type"]
    state["area_type"] = DataArray(np.full(area.shape, "sea_ice" if kind == "sea" else "land_ice"), dims=area.dims,
                                   attrs={"units": "dimensionless"})
    if kind == "sea":
        # SeaIce has these heights per column, so the coupler needs them on the horizontal dims too
        state["height_on_ice_interface_levels"] = DataArray(
            np.zeros((levels, 1, 1)), dims=("ice_interface_levels", "lat", "lon"), attrs={"units": "m"})
        # frozen on at the base by a steady 12 W m^-2 out of the ice, 1.2 m in a year
        fill(state, sea_ice_thickness=3.0, surface_snow_thickness=0.2, snow_and_ice_temperature=262.0,
             heat_flux_into_sea_water_due_to_sea_ice=-12.0, surface_temperature=250.0)
    else:
        state.update(ice.initial_fields(state))
    return surface, state


def fill(state, **values):
    for name, value in values.items():
        state[name].values[...] = value


def run(kind, levels):
    latitude, air, air_range, longwave, longwave_range, wind, pressure = PLACES[kind]
    surface, state = build(kind, levels)
    fill(state, eastward_wind=wind, northward_wind=0.0, surface_air_pressure=pressure)
    fill(state, air_pressure=0.997 * pressure)
    state.update(surface.prime(state, recompute=True))
    rows = []
    for step in range(YEARS * 365 * 24):
        day, hour = step / 24.0, step % 24
        season = -np.cos(2 * np.pi * (day - 20.0) / 365.0)
        temperature = air + air_range * season
        skin = state["surface_temperature"].values.item()
        shortwave = sunshine(latitude, day % 365.0, hour)
        saturated = 0.622 * 611.0 * np.exp(6139.0 * (1 / 273.15 - 1 / temperature)) / pressure
        fill(state, air_temperature=temperature, specific_humidity=0.8 * saturated,
             downwelling_shortwave_flux_in_air=shortwave,
             upwelling_shortwave_flux_in_air=shortwave * state["surface_albedo_for_direct_shortwave"].values.item(),
             downwelling_longwave_flux_in_air=longwave + longwave_range * season,
             upwelling_longwave_flux_in_air=SIGMA * skin ** 4)
        state["time"] = state["time"] + HOUR
        state.update(surface(state))
        if kind == "sea":
            thickness = (state["sea_ice_thickness"], state["surface_snow_thickness"])
            below = -state["surface_downward_heat_flux_in_sea_ice"].values.item()
        else:
            thickness = (state["land_ice_thickness"],)
            below = state["land_ice_ground_heat_flux"].values.item()
        rows.append([state["surface_temperature"].values.item(), below,
                     state["surface_upward_sensible_heat_flux"].values.item()]
                    + [np.ravel(t.values)[0] for t in thickness])
    rows = np.array(rows)
    year = rows[-365 * 24:]
    skin = year[:, 0].reshape(365, 24)
    winter, summer = np.r_[skin[:59], skin[334:]], skin[151:243]
    print("%-5s %4s: skin %.2f K, winter %.2f, summer %.2f, daily range in summer %.2f K; conducted up to the skin %.2f, "
          "sensible %.2f W m-2; ice at the end of year 1 %.3f m, of year 2 %.3f m"
          % (kind, levels, skin.mean(), winter.mean(), summer.mean(),
             np.ptp(summer, axis=1).mean(), year[:, 1].mean(), year[:, 2].mean(), rows[365 * 24 - 1, 3], rows[-1, 3]),
          flush=True)


if __name__ == "__main__":
    for what in sys.argv[1:] or ("sea10", "sea40", "land2000", "land200"):
        kind = what.rstrip("0123456789")
        run(kind, int(what[len(kind):]))
