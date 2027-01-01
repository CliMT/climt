"""How much heat SeaIce and LandIce make or lose where they do not conserve it (see their docstrings).

``ice_step`` closes its budget (test_ice_column.py). The components do not when the thickness changes, because the
levels are stretched over the new depth, nor at the base of SeaIce. These tests hold the size of both.
"""
from datetime import timedelta

import numpy as np
import pytest

import climt
from climt._core.ice_column import read_ice_constants

HALF_HOUR = timedelta(minutes=30)


def heat(T, ice, snow):
    """J m^-2 above that of liquid water at the melting point. A layer is all snow or all ice, as in the step."""
    c = read_ice_constants()
    n = T.size
    is_snow = np.arange(n - 1) > int((1.0 - snow / (ice + snow)) * n) - 1
    rho_c = np.where(is_snow, c.rho_snow * c.c_snow, c.rho_ice * c.c_ice)
    sensible = np.sum(0.5 * (ice + snow) / (n - 1) * rho_c * (T[1:] + T[:-1] - 2.0 * c.T_melt))
    return sensible - c.fusion * (c.rho_ice * ice + c.rho_snow * snow)


def heat_made(name, ice, snow, levels, flux, top=None, into_sea=0.0):
    """W m^-2 over a day of ``flux`` (W m^-2) into the surface, the base at 255 K at the start."""
    component = getattr(climt, name)()
    area, thickness = {"LandIce": ("land_ice", "land_ice_thickness"), "SeaIce": ("sea_ice", "sea_ice_thickness")}[name]
    state = climt.get_default_state(
        [component], grid_state=climt.get_grid(nx=1, ny=1, nz=10, n_ice_interface_levels=levels))
    top = read_ice_constants().T_melt if top is None else top
    given = {"area_type": area, thickness: ice, "surface_snow_thickness": snow,
             "snow_and_ice_temperature": np.linspace(255.0, top, levels).reshape(-1, 1, 1),
             "downwelling_longwave_flux_in_air": max(flux, 0.0), "upwelling_longwave_flux_in_air": max(-flux, 0.0),
             "soil_surface_temperature": 255.0, "heat_flux_into_sea_water_due_to_sea_ice": into_sea}
    for key, value in given.items():
        if key in state:
            state[key].values[...] = value

    def content():
        return heat(state["snow_and_ice_temperature"].values.ravel(), state[thickness].values.item(),
                    state["surface_snow_thickness"].values.item())

    start, received = content(), 0.0
    for _ in range(48):
        diagnostics, new = component(state, HALF_HOUR)
        state.update(new)
        state.update(diagnostics)
        base = (diagnostics["upward_heat_flux_at_ground_level_in_soil"].values.item() if name == "LandIce"
                else -into_sea)
        received += (flux + base) * HALF_HOUR.total_seconds()
    return (content() - start - received) / 86400.0


@pytest.mark.parametrize("name", ["LandIce", "SeaIce"])
def test_heat_is_conserved_while_the_thickness_does_not_change(name):
    assert abs(heat_made(name, 3.0, 0.2, 10, -30.0, top=250.0)) < 1e-6


@pytest.mark.parametrize("name, ice, snow, levels, made", [
    ("LandIce", 3.0, 0.0, 10, 16.4), ("SeaIce", 3.0, 0.0, 10, 16.2),
    ("LandIce", 1.0, 0.3, 10, -134.8), ("LandIce", 1.0, 0.3, 40, -2.8)])
def test_heat_made_by_a_day_of_melting(name, ice, snow, levels, made):
    """300 W m^-2 into the surface. With snow a layer turns from snow into ice, which loses more the thicker it is."""
    assert heat_made(name, ice, snow, levels, 300.0) == pytest.approx(made, abs=0.2)


@pytest.mark.parametrize("into_sea, made", [(20.0, 22.6), (-20.0, -22.6)])
def test_heat_made_at_the_base_of_sea_ice(into_sea, made):
    """The flux into the sea cools the ice and also thins it."""
    assert heat_made("SeaIce", 3.0, 0.0, 10, -20.0, top=250.0, into_sea=into_sea) == pytest.approx(made, abs=0.1)
