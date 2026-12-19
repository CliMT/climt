"""TRAPPIST-1e night-side column: does the boundary layer keep the surface coupled?

A 1 x 1 grid column of the THAI Hab1 atmosphere (1 bar N2, 400 ppm CO2) with no
sunlight. Heat reaches it only from above: the temperature above 700 hPa is
relaxed toward 250 K with a 5-day timescale, standing for the heat the
circulation carries over from the day side. The surface is a 1 m slab
(``CodronOcean``, transports off, floor at 150 K so it can get cold), stepped by
``CoupledSurface`` on the fluxes the boundary layer applied (``fluxes="state"``).
A large-scale forcing relaxes the wind toward ``--wind`` m/s at every level with a
1-day timescale, so surface drag can build the shear near the ground. (Holding
the wind fixed at every level each step removes that shear, and the diffusivity
aloft then comes from the minimum shear alone; that was the first version.)

Components: SocratesLongwave (THAI 17-band file), GridScaleCondensation, the
boundary layer under test (bulk surface fluxes), the relaxation.

    conda run -n climt-dev python scripts/experiments/stable_boundary_layer/night_side_column.py \
        --scheme long_tail --wind 5 --days 300

Writes ``{out}/{scheme}_u{wind}.nc`` (daily means, and the lowest-level
temperature of every step of the last day).
"""
import argparse
import os
from datetime import timedelta

import numpy as np
import xarray as xr
from sympl import AdamsBashforth, TendencyComponent, UpdateFrequencyWrapper, get_constant

import climt
from climt import (CodronOcean, CoupledSurface, GridScaleCondensation, SimpleBoundaryLayer,
                   SocratesLongwave, StableBoundaryLayer, Surface, get_default_state, get_grid)

NZ = 30
TIMESTEP = timedelta(minutes=30)
RADIATION_INTERVAL = timedelta(hours=1)
RELAXATION_TOP_PRESSURE = 7.0e4     # Pa: relax above this level
RELAXATION_TEMPERATURE = 250.0      # K
RELAXATION_TIME = 5 * 86400.0       # s
WIND_RELAXATION_TIME = 86400.0      # s

SCHEMES = {
    "simple": lambda: SimpleBoundaryLayer(surface_fluxes="bulk"),
    "long_tail": lambda: StableBoundaryLayer(),
    "louis1979": lambda: StableBoundaryLayer(stable_function="louis1979"),
    # Shijil's surface value b = 1 (b' = 0.5), applied to the whole scheme.
    "b1_louis1979": lambda: StableBoundaryLayer(stable_function="louis1979",
                                                stability_constant=1.0),
}


class DayToNightForcing(TendencyComponent):
    """What the circulation supplies: T relaxed toward a fixed value above a
    pressure level (heat from the day side), and the wind relaxed toward a
    large-scale value at every level."""
    input_properties = {
        "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
        "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
        "eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
        "northward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"},
    }
    tendency_properties = {
        "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK s^-1"},
        "eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-2"},
        "northward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-2"},
    }
    diagnostic_properties = {}

    def __init__(self, wind, **kwargs):
        self._wind = wind
        super().__init__(**kwargs)

    def array_call(self, state):
        above = state["air_pressure"] < RELAXATION_TOP_PRESSURE
        heating = np.where(above, (RELAXATION_TEMPERATURE - state["air_temperature"])
                           / RELAXATION_TIME, 0.0)
        return {"air_temperature": heating,
                "eastward_wind": (self._wind - state["eastward_wind"]) / WIND_RELAXATION_TIME,
                "northward_wind": -state["northward_wind"] / WIND_RELAXATION_TIME}, {}


def build(scheme, wind, overrides):
    climt.load_atmospheric_properties("trappist1e")
    longwave = SocratesLongwave(spectral_file="sp_lw_17_trappist1e")
    condensation = GridScaleCondensation()
    boundary_layer = SCHEMES[scheme]() if not overrides else StableBoundaryLayer(**overrides)
    slab = CodronOcean(mixed_layer_depth=1.0, ekman=False, gent_mcwilliams=False,
                       diffusion=False, convective_adjustment=False, minimum_temperature=150.0)
    surface = CoupledSurface([Surface(slab, where="sea", fluxes="state")])
    heating = DayToNightForcing(wind)

    grid = get_grid(nx=1, ny=1, nz=NZ, p_surf_in_Pa=1.0e5)
    state = get_default_state([longwave, condensation, boundary_layer, heating], grid_state=grid)
    for name, field in get_default_state([slab], grid_state=grid).items():
        state.setdefault(name, field)
    state["area_type"].values[...] = "sea"
    state["surface_longwave_emissivity"].values[...] = 1.0
    state["mole_fraction_of_carbon_dioxide_in_air"].values[...] = 400e-6
    state["mole_fraction_of_nitrogen_in_air"].values[...] = 1.0 - 400e-6
    state["air_temperature"].values[...] = 250.0
    state["surface_temperature"].values[...] = 250.0
    state["deep_ocean_temperature"].values[...] = 250.0
    state["specific_humidity"].values[...] = 1e-5
    state["eastward_wind"].values[...] = wind
    state["northward_wind"].values[...] = 0.0
    # Night side: the coupler still reads the shortwave fluxes, which are zero.
    for name in ("downwelling_shortwave_flux_in_air", "upwelling_shortwave_flux_in_air"):
        zero = state["air_pressure_on_interface_levels"].copy(deep=True)
        zero.values[...] = 0.0
        zero.attrs["units"] = "W m^-2"
        state[name] = zero
    components = dict(
        physics=AdamsBashforth([UpdateFrequencyWrapper(longwave, RADIATION_INTERVAL), heating]),
        condensation=condensation, boundary_layer=boundary_layer, surface=surface)
    return state, components


def step(state, components, wind):
    for name in ("physics", "condensation", "boundary_layer"):
        diagnostics, new_state = components[name](state, TIMESTEP)
        state.update(new_state)
        state.update(diagnostics)
    state["time"] = state["time"] + TIMESTEP
    state.update(components["surface"](state))


DAILY = ("air_temperature", "surface_temperature", "surface_upward_sensible_heat_flux",
         "surface_upward_latent_heat_flux", "upwelling_longwave_flux_in_air",
         "downwelling_longwave_flux_in_air", "specific_humidity", "eastward_wind")


def run(scheme, wind, days, out, overrides=None, tag=None):
    state, components = build(scheme, wind, overrides)
    state.update(components["surface"].prime(state, recompute=True))
    steps = int(timedelta(days=1) / TIMESTEP)
    daily = {name: [] for name in DAILY}
    last_day_T0 = []
    for day in range(days):
        sums = {name: 0.0 for name in DAILY}
        for s in range(steps):
            step(state, components, wind)
            for name in DAILY:
                sums[name] = sums[name] + np.squeeze(state[name].values) / steps
            if day == days - 1:
                last_day_T0.append(float(np.squeeze(state["air_temperature"].values)[0]))
        for name in DAILY:
            daily[name].append(sums[name])
    p = np.squeeze(state["air_pressure"].values)
    pi = np.squeeze(state["air_pressure_on_interface_levels"].values)
    ds = xr.Dataset(
        {name: (("day", "level") if np.ndim(daily[name][0]) and len(daily[name][0]) == NZ
                else ("day", "interface") if np.ndim(daily[name][0]) else ("day",),
                np.array(daily[name])) for name in DAILY},
        coords={"day": np.arange(1, days + 1), "level": p, "interface": pi})
    ds["last_day_lowest_level_temperature"] = (("step",), np.array(last_day_T0))
    ds.attrs.update(scheme=scheme, wind_m_s=wind, days=days, overrides=str(overrides or {}),
                    g=get_constant("gravitational_acceleration", "m s^-2"))
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, "{}_u{:g}.nc".format(tag or scheme, wind))
    ds.to_netcdf(path)
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--scheme", choices=sorted(SCHEMES), default="long_tail")
    parser.add_argument("--wind", type=float, default=5.0)
    parser.add_argument("--days", type=int, default=300)
    parser.add_argument("--minimum-shear", type=float, default=None)
    parser.add_argument("--gustiness", type=float, default=None)
    parser.add_argument("--out", default=os.path.join("debug_data", "stable_boundary_layer"))
    args = parser.parse_args()
    overrides = {}
    if args.minimum_shear is not None:
        overrides["minimum_shear"] = args.minimum_shear
    if args.gustiness is not None:
        overrides["gustiness"] = args.gustiness
    tag = None
    if overrides:
        tag = args.scheme + "".join("_{}{:g}".format(k, v) for k, v in sorted(overrides.items()))
        if args.scheme != "long_tail":
            raise SystemExit("overrides apply to the long_tail scheme only")
    print(run(args.scheme, args.wind, args.days, args.out, overrides or None, tag))
