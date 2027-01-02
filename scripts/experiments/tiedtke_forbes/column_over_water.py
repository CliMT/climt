"""One column of climt's components with TiedtkeForbesClouds over a slab of water: what it takes to keep a cloud when a boundary layer or
convection moves the air.

    python scripts/experiments/tiedtke_forbes/column_over_water.py

prints how much cloud is lost when the cover is not carried with it, the table of docs/user-guide/tiedtke_forbes_clouds.qmd. Takes about
20 s. tests/test_tiedtke_forbes.py uses the column too.
"""
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta
from multiprocessing import get_context

import numpy as np
from sympl import register_tracer

import climt
from climt import TiedtkeForbesClouds
from climt._components.tiedtke_forbes.params import tiedtke_forbes_constants, huang_curves

T, Q, LIQUID, ICE, RAIN, SNOW, COVER = (
    "air_temperature", "specific_humidity", "cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio",
    "mass_fraction_of_liquid_precipitation_in_air", "mass_fraction_of_snow_in_air", "cloud_area_fraction_in_atmosphere_layer")
SPECIES = (LIQUID, ICE, RAIN, SNOW)
LONGWAVE = "air_temperature_tendency_from_longwave"


def register_tracers(cover=True):
    """The four species and the cover, to be called before a component that moves tracers is built."""
    for name in SPECIES:
        register_tracer(name, "kg/kg")
    if cover:
        register_tracer(COVER, "dimensionless")


def start_state(components, surface, levels=20, cloud_from=.85, cloud_to=.4):
    """Air of 70 % humidity with an overcast, saturated cloud between two values of p / p_s."""
    c = tiedtke_forbes_constants()
    state = climt.get_default_state(components, grid_state=climt.get_grid(nx=1, ny=1, nz=levels))
    p = state["air_pressure"].values
    temperature = np.maximum(surface * (p / 1e5)**.19, 210.)
    cold = temperature < c.melting
    ratio = np.where(cold, *huang_curves(temperature, np)[1::-1]) * c.r_dry / c.r_vap / p
    cloudy = (p < cloud_from * 1e5) & (p > cloud_to * 1e5)
    values = {T: temperature, Q: np.where(cloudy, 1.02, .7) * ratio / (1 - (c.r_vap / c.r_dry - 1) * ratio),
              LIQUID: 4e-4 * (cloudy & ~cold), ICE: 1e-4 * (cloudy & cold), COVER: 1. * cloudy, "eastward_wind": 5.,
              "surface_temperature": surface, "deep_ocean_temperature": surface - 1., "area_type": "sea"}
    for name, value in values.items():
        if name in state:
            state[name].values[...] = value
    state["time"] = datetime(2000, 1, 1)
    return state


class Column:
    """Boundary layer, TiedtkeForbesClouds and a slab of water with prescribed cooling of the air, in steps of 10 minutes."""

    def __init__(self, surface, cooling=2., convection=None, **start):
        self.layer, self.clouds, self.convection = climt.StableBoundaryLayer(surface_fluxes="external"), TiedtkeForbesClouds(), convection
        slab = climt.CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False)
        self.surface = climt.CoupledSurface([climt.Surface(slab, "sea")])
        self.state = start_state([self.layer, self.clouds, slab] + ([convection] if convection else []), surface, **start)
        self.c = tiedtke_forbes_constants()
        interfaces = self.state["air_pressure_on_interface_levels"]
        for name, value in {"downwelling_shortwave": 10., "upwelling_shortwave": 1., "downwelling_longwave": 0.,
                            "upwelling_longwave": 0.}.items():                              # seen by the slab only
            self.state[name + "_flux_in_air"] = interfaces.copy(data=np.full(interfaces.shape, value)).assign_attrs(
                units="W m^-2")
        self.state.update(self.surface.prime(self.state, recompute=True))
        self.mass = -np.diff(interfaces.values, axis=0) / self.c.gravity
        self.cooling = cooling                                                              # K/day, in every layer
        self.state[LONGWAVE] = self.state[T].copy(data=np.full(self.mass.shape, -cooling)).assign_attrs(units="degK day^-1")
        self.first = self.content()
        self.heat = self.water = self.rained = self.snowed = self.uncovered = self.seconds = 0.
        self.convective_rain = 0.

    def content(self):
        """Heat, J/m2, and water, kg/m2, of the air."""
        value = {name: self.state[name].values for name in (T, Q, *SPECIES)}
        return (np.sum(self.mass * (self.c.cp_dry * value[T] + self.c.latent_vapour * value[Q]
                                    - self.c.latent_fusion * (value[ICE] + value[SNOW]))),
                np.sum(self.mass * sum(value[name] for name in (Q, *SPECIES))))

    def path(self, name):
        """kg/m2 of a species."""
        return float(np.sum(self.mass * self.state[name].values))

    def run(self, steps):
        dt, seconds = timedelta(minutes=10), 600.
        for _ in range(steps):
            state = self.state
            sensible, latent = (state[f"surface_upward_{kind}_heat_flux"].values.item() for kind in ("sensible", "latent"))
            state[T].values[...] -= self.cooling / 86400 * seconds
            if self.convection is not None:
                tendencies, diagnostics = self.convection(state, dt)
                for name, tendency in tendencies.items():
                    change = tendency.to_units(state[name].attrs["units"] + " s^-1").transpose(*state[name].dims)
                    state[name].values[...] += seconds * change.values
                state.update(diagnostics)
                rain = state["convective_precipitation_rate"].to_units("m s^-1").values.item() * 1000. * seconds
                self.water, self.convective_rain = self.water - rain, self.convective_rain + rain
            for component in (self.layer, self.clouds):
                if component is self.clouds:                                                # cloud that is about to go
                    bare = state[COVER].values < 1e-8
                    self.uncovered += np.sum((self.mass * (state[LIQUID].values + state[ICE].values))[bare])
                diagnostics, new = component(state, dt)
                state.update(new)
                state.update(diagnostics)
            fallen, snow = (state[name].values.item() for name in ("precipitation_amount", "snowfall_amount"))
            self.heat += (sensible + latent - self.c.cp_dry * self.cooling / 86400 * self.mass.sum()) * seconds
            self.heat += self.c.latent_fusion * snow
            self.water += latent / self.c.latent_vapour * seconds - fallen
            self.rained, self.snowed, self.seconds = self.rained + fallen, self.snowed + snow, self.seconds + seconds
            state["time"] += dt
            state.update(self.surface(state))
        return self


CASES = [(label, convects, cloud, carried)
         for label, convects, cloud in (
             ("boundary layer, cloud at 600 to 850 hPa", False, dict(cloud_from=.85, cloud_to=.6)),
             ("boundary layer, cloud at 850 to 970 hPa", False, dict(cloud_from=.97, cloud_to=.85)),
             ("the same with EmanuelConvectionPython", True, dict(cloud_from=.97, cloud_to=.85)))
         for carried in (True, False)]


def one_day(case):
    label, convects, cloud, carried = case
    register_tracers(cover=carried)
    column = Column(288., convection=climt.EmanuelConvectionPython() if convects else None, **cloud)
    paths = []
    for _ in range(144):
        column.run(1)
        paths.append((1e3 * column.path(LIQUID), 1e3 * column.path(ICE), column.state[COVER].values.max()))
    after, mean = (' | '.join(f'{x:.1f}' for x in values[:2]) for values in (paths[-1], np.mean(paths, axis=0)))
    carried = "yes" if carried else "no"
    return (f"| {label} | {carried} | {1e3 * column.uncovered:.1f} | {after}"
            f" | {paths[-1][2]:.2f} | {mean} | {column.rained:.2f} |")


def main():
    print("Surface at 288 K, cooling of 2 K a day. Lost: cloud that arrives in layers without cover, "
          "and becomes vapour.\n")
    print("| | Cover carried | Lost, g/m2 in a day | Liquid after a day, g/m2 | Ice | Largest cover | Liquid, mean "
          "| Ice, mean | Rain of TiedtkeForbesClouds, kg/m2 |")
    print("|---|---|---|---|---|---|---|---|---|")
    # A process for each, because the registered tracers are global.
    with ProcessPoolExecutor(3, mp_context=get_context("spawn"), max_tasks_per_child=1) as pool:
        for line in pool.map(one_day, CASES):
            print(line)


if __name__ == "__main__":
    main()
