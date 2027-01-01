"""The levels of n ice temperatures lie H / (n - 1) apart: the first at the base, the last at the skin."""
from datetime import timedelta

import numpy as np
import pytest
from sympl import get_constant

import climt

H, BASE, SKIN = 1.0, 260.0, 240.0     # m, K, K


def _step(component, thickness, levels, area_type):
    """One hour of ice that carries, through both its ends, what a linear profile conducts."""
    conducted = get_constant("thermal_conductivity_of_solid_phase_as_ice", "W/m/degK") * (BASE - SKIN) / H
    state = climt.get_default_state(
        [component], grid_state=climt.get_grid(nx=1, ny=1, nz=10, n_ice_interface_levels=levels))
    state["area_type"].values[:] = area_type
    state[thickness].values[:] = H
    state["surface_snow_thickness"].values[:] = 0.0
    profile = np.linspace(BASE, SKIN, levels)
    state["snow_and_ice_temperature"].values[:] = profile[:, None, None]
    for name in ("downwelling_shortwave_flux_in_air", "upwelling_shortwave_flux_in_air",
                 "downwelling_longwave_flux_in_air", "surface_upward_sensible_heat_flux",
                 "surface_upward_latent_heat_flux"):
        state[name].values[:] = 0.0
    state["upwelling_longwave_flux_in_air"].values[:] = conducted
    if area_type == "sea_ice":
        state["heat_flux_into_sea_water_due_to_sea_ice"].values[:] = -conducted
    else:
        state["soil_surface_temperature"].values[:] = BASE
    diagnostics, new = component(state, timedelta(hours=1))
    return diagnostics, new["snow_and_ice_temperature"].values.ravel(), profile, conducted


@pytest.mark.parametrize("levels", (5, 10, 30))
@pytest.mark.parametrize("name, thickness, area_type", (
    ("SeaIce", "sea_ice_thickness", "sea_ice"), ("LandIce", "land_ice_thickness", "land_ice")))
def test_a_steady_profile_stays(name, thickness, area_type, levels):
    _, new, profile, _ = _step(getattr(climt, name)(), thickness, levels, area_type)
    np.testing.assert_allclose(new, profile, atol=1e-6)


@pytest.mark.parametrize("levels", (5, 10, 30))
def test_the_ground_gives_what_the_ice_conducts(levels):
    """44.4 W m-2 through 1 m of ice with 20 K across it; with 10 levels it was once 49.3."""
    diagnostics, _, _, conducted = _step(climt.LandIce(), "land_ice_thickness", levels, "land_ice")
    assert diagnostics["upward_heat_flux_at_ground_level_in_soil"].values.item() == pytest.approx(conducted, abs=1e-4)
