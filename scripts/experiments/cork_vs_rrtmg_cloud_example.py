"""The column and ice cloud of ``examples/radiative_heating_rrtmg_clouds.py`` (10-15 km,
cloud fraction 0 to 1) through RRTMG and through CORK's NumPy path with ``CorkCloudOptics``.

RRTMG samples partial clouds at random (McICA), so it is averaged over ``SAMPLES`` calls and
its standard error is printed. CORK is deterministic.

    PYTHONPATH=$PWD python scripts/experiments/cork_vs_rrtmg_cloud_example.py
"""
import numpy as np
from sympl import get_constant

import climt

SAMPLES = 1000
ICE_DENSITY = 0.5e-3                # kg m^-3, as in the example
CLOUD_BASE, CLOUD_TOP = 10.0, 15.0  # km
FRACTIONS = (0.0, 0.25, 0.5, 0.75, 1.0)
UP_LW, UP_SW = 'upwelling_longwave_flux_in_air', 'upwelling_shortwave_flux_in_air'
DOWN_SW = 'downwelling_shortwave_flux_in_air'
HEAT_SW = 'air_temperature_tendency_from_shortwave'
HEAT_LW = 'air_temperature_tendency_from_longwave'
MASS = 'mass_content_of_cloud_ice_in_atmosphere_layer'
COVER = 'cloud_area_fraction_in_atmosphere_layer'


def cloud(state):
    """Layer depths (m) and the cloud's levels, from the example's hydrostatic heights."""
    pressure = np.ravel(state['air_pressure'].values)
    interfaces = np.ravel(state['air_pressure_on_interface_levels'].values)
    density = pressure / (get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
                          * np.ravel(state['air_temperature'].values))
    depth = -np.diff(interfaces) / (density * get_constant('gravitational_acceleration', 'm s^-2'))
    height = np.cumsum(depth) * 1e-3
    return depth, (height > CLOUD_BASE) & (height < CLOUD_TOP)


def numbers(shortwave, longwave, inside):
    return np.array([
        np.ravel(longwave[UP_LW].values)[-1], np.ravel(shortwave[UP_SW].values)[-1],
        np.ravel(shortwave[DOWN_SW].values)[0],
        np.ravel(shortwave[HEAT_SW].values)[inside].mean(),
        np.ravel(longwave[HEAT_LW].values)[inside].mean()])


def main():
    rrtmg = climt.RRTMGShortwave(mcica=True), climt.RRTMGLongwave(mcica=True)
    optics = climt.CorkCloudOptics()
    cork = (climt.CorkShortwaveRadiation(optics='correlated_k', table='earth_low_res_sw'),
            climt.CorkLongwaveRadiation(optics='correlated_k', table='earth_low_res_lw'))
    states = [climt.get_default_state([c]) for c in rrtmg]
    cork_state = climt.get_default_state([optics, *cork])
    depth, inside = cloud(states[1])

    results = []
    for fraction in FRACTIONS:
        for state in (*states, cork_state):
            state[MASS].values[...] = (fraction * ICE_DENSITY * depth).reshape(state[MASS].shape)
            state[COVER].values[...] = np.where(inside, fraction, 0.0).reshape(state[COVER].shape)
        samples = np.array([numbers(rrtmg[0](states[0])[1], rrtmg[1](states[1])[1], inside)
                            for _ in range(SAMPLES if 0 < fraction < 1 else 1)])
        cork_state.update(optics(cork_state))
        ours = numbers(cork[0](cork_state)[1], cork[1](cork_state)[1], inside)
        results.append((samples.mean(0), samples.std(0) / np.sqrt(len(samples)), ours))

    names = ('OLR', 'reflected SW', 'surface SW down', 'in-cloud SW heating', 'in-cloud LW heating')
    units = ('W m-2',) * 3 + ('K/day',) * 2
    for i, (name, unit) in enumerate(zip(names, units)):
        print(f'{name} ({unit}); effect of the cloud in brackets')
        for fraction, (mean, error, ours) in zip(FRACTIONS, results):
            clear_rrtmg, clear_cork = results[0][0][i], results[0][2][i]
            print(f'  f={fraction:4.2f}  RRTMG {mean[i]:8.2f} ± {error[i]:5.2f} ({mean[i] - clear_rrtmg:8.2f})'
                  f'   CORK {ours[i]:8.2f} ({ours[i] - clear_cork:8.2f})')


if __name__ == '__main__':
    main()
