"""Stability of the ice skin with the emitted longwave held between radiation calls: one
``SeaIce`` column of 1 m of ice under 0.3 m of snow, longwave updated every 1 or 3 hours, the bulk
sensible heat flux and its slope every 10 minutes, for several winds and drag coefficients.

Backs "What is implicit at the skin, and calm air" in docs/user-guide/sea_land_ice.qmd.

    PYTHONPATH=$PWD python -W ignore scripts/experiments/skin_longwave_stability.py
"""
from datetime import timedelta

import numpy as np
import sympl

import climt

SIGMA = 5.670374e-8
STEP, STEPS_PER_HOUR, DAYS = timedelta(minutes=10), 6, 4
START = 250.0                       # K, of the ice and of the air
ICE, SNOW, LONGWAVE_DOWN = 1.0, 0.3, 180.0
CP, R_DRY, PRESSURE = 1004.64, 287.04, 1e5


def column():
    ice = climt.SeaIce(implicit_surface_flux=True)
    grid = climt.get_grid(nx=1, ny=1, nz=10)
    state = climt.get_default_state([climt.RRTMGShortwave(), climt.RRTMGLongwave()], grid_state=grid)
    for name, field in climt.get_default_state([ice], grid_state=grid).items():
        state.setdefault(name, field)
    area = state['area_type']
    state['area_type'] = sympl.DataArray(np.full(area.shape, 'sea_ice'), dims=area.dims,
                                         attrs={'units': 'dimensionless'})
    put(state, surface_temperature=START, snow_and_ice_temperature=START, sea_ice_thickness=ICE,
        surface_snow_thickness=SNOW, downwelling_longwave_flux_in_air=LONGWAVE_DOWN,
        downwelling_shortwave_flux_in_air=0.0, upwelling_shortwave_flux_in_air=0.0,
        surface_upward_latent_heat_flux=0.0, surface_upward_latent_heat_flux_derivative=0.0)
    return ice, state


def put(state, **values):
    for name, value in values.items():
        state[name].values[...] = value


def run(wind, drag, hours):
    ice, state = column()
    skins = []
    for step in range(DAYS * 24 * STEPS_PER_HOUR):
        skin = float(np.ravel(state['surface_temperature'].values)[0])
        if not 150.0 < skin < 400.0:
            return f'blows up after {step / STEPS_PER_HOUR:.0f} h'
        if step % (hours * STEPS_PER_HOUR) == 0:
            put(state, upwelling_longwave_flux_in_air=SIGMA * skin ** 4)
        slope = PRESSURE / (R_DRY * START) * CP * drag * wind
        put(state, surface_upward_sensible_heat_flux=slope * (skin - START),
            surface_upward_sensible_heat_flux_derivative=slope)
        state.update(ice(state, STEP)[1])
        skins.append(float(np.ravel(state['surface_temperature'].values)[0]))
    last = np.array(skins[-24 * STEPS_PER_HOUR:])
    return f'skin {last.mean():.1f} K, range on the last day {np.ptp(last):.2f} K'


if __name__ == '__main__':
    for hours in (1, 3):
        for drag in (1.1e-3, 1.1e-4):
            for wind in (0.0, 0.5, 1.0, 2.0, 5.0):
                print(f'every {hours} h, drag {drag:g}, wind {wind:4.1f} m/s: {run(wind, drag, hours)}', flush=True)
