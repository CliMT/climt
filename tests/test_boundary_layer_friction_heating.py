"""``friction_heating`` of the boundary layers whose default is without it (``YSUBoundaryLayer`` has its own tests)."""
from datetime import timedelta

import numpy as np
import pytest
from sympl import get_constant

import climt
from tests.jax_cases import PLANETS, planet, planet_column

STEP = timedelta(minutes=15)
SENSIBLE = "surface_upward_sensible_heat_flux"
LATENT = "surface_upward_latent_heat_flux"
WINDS = ("eastward_wind", "northward_wind")


def _columns(planet_name):
    state = planet_column(planet_name)
    state["eastward_wind"] = 3.0 * state["eastward_wind"]
    state["surface_roughness_length"] = np.full(3, 1e-3)
    state[SENSIBLE], state[LATENT] = np.full(3, 20.0), np.full(3, 5.0)
    return state


@pytest.mark.parametrize("mode", ("bulk", "external", None))
@pytest.mark.parametrize("scheme", (climt.SimpleBoundaryLayer, climt.StableBoundaryLayer))
@pytest.mark.parametrize("planet_name", PLANETS)
def test_the_wind_s_lost_energy_becomes_heat(planet_name, scheme, mode):
    """W m^-2: the column's enthalpy and kinetic energy change by the sensible heat flux. By default
    the kinetic energy that the wind loses is missing."""
    with planet(planet_name):
        state = _columns(planet_name)
        cp = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
        mass = (-np.diff(state["air_pressure_on_interface_levels"], axis=0)
                / get_constant("gravitational_acceleration", "m s^-2"))
        results = {heat: scheme(surface_fluxes=mode, friction_heating=heat).array_call(state, STEP)
                   for heat in (False, True)}
        default = scheme(surface_fluxes=mode).array_call(state, STEP)

    def gains(heat):
        diagnostics, new = results[heat]
        warming = cp * np.sum(mass * (new["air_temperature"] - state["air_temperature"]), axis=0) / 900.0
        kinetic = sum(np.sum(mass * (new[name] ** 2 - state[name] ** 2), axis=0) for name in WINDS) / 1800.0
        flux = {"bulk": diagnostics, "external": state, None: {SENSIBLE: 0.0}}[mode][SENSIBLE]
        return warming - flux, kinetic

    enthalpy, kinetic = gains(True)
    assert np.all(kinetic < -1e-3)
    np.testing.assert_allclose(enthalpy, -kinetic, rtol=0, atol=1e-6)
    np.testing.assert_allclose(gains(False)[0], 0.0, rtol=0, atol=1e-6)
    for name in (*WINDS, "specific_humidity"):
        np.testing.assert_array_equal(results[True][1][name], results[False][1][name])
    for name, field in default[1].items():
        np.testing.assert_array_equal(field, results[False][1][name])
