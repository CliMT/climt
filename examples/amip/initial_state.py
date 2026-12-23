"""Parts of the initial state shared by the two Earth AMIP drivers."""
import numpy as np
from sympl import get_constant

from .settings import ALBEDO_VALUES, GAS_MOLE_FRACTIONS

SURFACE_ALBEDO_BANDS = ('direct_shortwave', 'diffuse_shortwave',
                        'direct_near_infrared', 'diffuse_near_infrared')


def set_gases(state):
    """The frozen GAS_MOLE_FRACTIONS, everywhere in the column, for the gases the
    state holds (grey radiation has none)."""
    for name, value in GAS_MOLE_FRACTIONS.items():
        if name in state:
            state[name].values[...] = value


def set_surface_albedo(state):
    """The four surface albedos from ALBEDO_VALUES (those the state holds)."""
    area = state['area_type'].values.astype(str)
    albedo = np.vectorize(ALBEDO_VALUES.get)(area)
    for band in SURFACE_ALBEDO_BANDS:
        name = f'surface_albedo_for_{band}'
        if name in state:
            state[name].values[:] = albedo


def set_balanced_pressure(state, mean_pressure=None):
    """Surface pressure in hydrostatic balance with the topography, and the level
    pressures that follow from it.

    climt's default is 1013 hPa everywhere, a full atmosphere on top of Tibet:
    a violent first-day adjustment (notes, finding 10). Here ps comes from an
    isothermal 288 K atmosphere with 1013.25 hPa at sea level, and the level
    pressures are computed exactly as the dycore does (it checks): hybrid
    interfaces a + b (ps - p_top), Phillips mid-levels.

    ``mean_pressure`` (Pa) scales ps so that its global mean, on a (lat, lon)
    Gaussian grid, is this value; the balance is unchanged by a uniform factor.
    """
    phi = state['surface_geopotential'].values
    ps = 101325.0 * np.exp(-phi / (287.04 * 288.0))
    if mean_pressure is not None:
        weights = np.polynomial.legendre.leggauss(ps.shape[0])[1]
        ps = ps * (mean_pressure / np.average(ps.mean(axis=1), weights=weights))

    a = state['atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels'].values
    b = state['atmosphere_hybrid_sigma_pressure_b_coordinate_on_interface_levels'].values
    p_top = a[-1]
    column = (-1,) + (1,) * ps.ndim          # reshape a and b (levels,) to broadcast against ps
    p_int = a.reshape(column) + b.reshape(column) * (ps - p_top)

    kappa = (get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
             / get_constant('heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1'))
    p_below, p_above = p_int[:-1], p_int[1:]
    p_mid = ((p_below ** (kappa + 1) - p_above ** (kappa + 1))
             / ((kappa + 1) * (p_below - p_above))) ** (1 / kappa)

    state['surface_air_pressure'].values[:] = ps
    state['air_pressure_on_interface_levels'].values[:] = p_int
    state['air_pressure'].values[:] = p_mid
