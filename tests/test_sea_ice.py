from datetime import timedelta

import numpy as np
from sympl import get_constant

from climt import SeaIce, get_default_state, get_grid


def _sea_ice_state():
    ice = SeaIce()
    state = get_default_state([ice], grid_state=get_grid(nx=1, ny=1, nz=10))
    state["area_type"].values[:] = "sea_ice"
    state["sea_ice_thickness"].values[:] = 1.0
    state["surface_snow_thickness"].values[:] = 0.0
    state["snow_and_ice_temperature"].values[:] = 260.0
    return ice, state


def test_sea_ice_grows_when_cold():
    ice, state = _sea_ice_state()
    # strong upward (cooling) surface flux, no ocean heat flux
    state["downwelling_longwave_flux_in_air"].values[:] = 100.0
    state["upwelling_longwave_flux_in_air"].values[:] = 320.0
    diag, new = ice(state, timedelta(seconds=3600))
    assert new["sea_ice_thickness"].values[0] >= state["sea_ice_thickness"].values[0]
    assert not np.any(np.isnan(new["snow_and_ice_temperature"].values))


def test_sea_ice_thickness_never_negative_under_strong_melt():
    ice, state = _sea_ice_state()
    state["sea_ice_thickness"].values[:] = 0.05
    state["snow_and_ice_temperature"].values[:] = 273.0
    state["downwelling_shortwave_flux_in_air"].values[:] = 800.0
    state["downwelling_longwave_flux_in_air"].values[:] = 400.0
    diag, new = ice(state, timedelta(seconds=6 * 3600))
    assert new["sea_ice_thickness"].values[0] >= 0.0  # defect 6 fix


def test_sea_ice_basal_ocean_heat_flux_direction():
    # "heat_flux_into_sea_water_due_to_sea_ice" is positive from the ice into the sea, and
    # thins the ice; a negative one thickens it. Near-neutral at the top, so the base decides.
    ice_base, state_base = _sea_ice_state()
    state_base["downwelling_longwave_flux_in_air"].values[:] = 200.0
    state_base["upwelling_longwave_flux_in_air"].values[:] = 200.0
    state_base["heat_flux_into_sea_water_due_to_sea_ice"].values[:] = 0.0
    _, new_base = ice_base(state_base, timedelta(seconds=3600))

    ice_melt, state_melt = _sea_ice_state()
    state_melt["downwelling_longwave_flux_in_air"].values[:] = 200.0
    state_melt["upwelling_longwave_flux_in_air"].values[:] = 200.0
    state_melt["heat_flux_into_sea_water_due_to_sea_ice"].values[:] = 500.0
    _, new_melt = ice_melt(state_melt, timedelta(seconds=3600))

    ice_grow, state_grow = _sea_ice_state()
    state_grow["downwelling_longwave_flux_in_air"].values[:] = 200.0
    state_grow["upwelling_longwave_flux_in_air"].values[:] = 200.0
    state_grow["heat_flux_into_sea_water_due_to_sea_ice"].values[:] = -500.0
    _, new_grow = ice_grow(state_grow, timedelta(seconds=3600))

    assert new_melt["sea_ice_thickness"].values[0] < new_base["sea_ice_thickness"].values[0]
    assert new_grow["sea_ice_thickness"].values[0] > new_base["sea_ice_thickness"].values[0]
    assert not np.any(np.isnan(new_melt["snow_and_ice_temperature"].values))
    assert not np.any(np.isnan(new_grow["snow_and_ice_temperature"].values))


def test_sea_ice_surface_energy_forcing_direction():
    freezing = get_constant("freezing_temperature_of_liquid_phase", "degK")

    ice_base, state_base = _sea_ice_state()
    assert state_base["snow_and_ice_temperature"].values[0, 0] < freezing
    _, new_base = ice_base(state_base, timedelta(seconds=3600))
    base_mean_temperature = new_base["snow_and_ice_temperature"].values.mean()

    # Strong net cooling: upwelling longwave far exceeds downwelling.
    ice_cool, state_cool = _sea_ice_state()
    state_cool["upwelling_longwave_flux_in_air"].values[:] = 400.0
    state_cool["downwelling_longwave_flux_in_air"].values[:] = 50.0
    _, new_cool = ice_cool(state_cool, timedelta(seconds=3600))
    cool_mean_temperature = new_cool["snow_and_ice_temperature"].values.mean()

    # Strong net warming: downwelling longwave far exceeds upwelling.
    ice_warm, state_warm = _sea_ice_state()
    state_warm["downwelling_longwave_flux_in_air"].values[:] = 400.0
    state_warm["upwelling_longwave_flux_in_air"].values[:] = 50.0
    _, new_warm = ice_warm(state_warm, timedelta(seconds=3600))
    warm_mean_temperature = new_warm["snow_and_ice_temperature"].values.mean()

    assert cool_mean_temperature < base_mean_temperature
    assert warm_mean_temperature > base_mean_temperature
    assert not np.any(np.isnan(new_cool["snow_and_ice_temperature"].values))
    assert not np.any(np.isnan(new_warm["snow_and_ice_temperature"].values))
