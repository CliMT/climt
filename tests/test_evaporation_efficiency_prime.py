"""``CoupledSurface.prime`` sets ``surface_evaporation_efficiency`` (beta) from the models, so a coupled
boundary layer's first call does not evaporate at the potential rate from dry soil."""
from datetime import timedelta

import numpy as np
import pytest
import sympl

from climt import (BucketHydrology, CoupledSurface, SecondBEST, SimpleBoundaryLayer, StableBoundaryLayer,
                   Surface, get_default_state, get_grid)

from .test_surfaces import DT, Recorder, earth_state, values

BETA = "surface_evaporation_efficiency"
HOUR = timedelta(hours=1)


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def test_bucket_beta_after_prime_is_what_its_step_reports():
    state, sea, land, ice = earth_state()
    state.pop(BETA, None)
    assert (values(state["lwe_thickness_of_soil_moisture_content"])[land] < 0.75 * 0.15).any()
    surface = CoupledSurface([Surface(Recorder(), "sea"),
                              Surface(BucketHydrology(), "land", fluxes="model"),
                              Surface(Recorder(), "land_ice")])
    primed = surface.prime(state, recompute=True, timestep=DT)
    reported, _ = BucketHydrology()(state_with_area(state, land), DT)
    np.testing.assert_array_equal(values(primed[BETA])[land], values(reported[BETA])[land])
    np.testing.assert_array_equal(values(primed[BETA])[sea | ice], 1.0)
    assert (values(primed[BETA])[land] < 1.0).any()


def state_with_area(state, land):
    from .test_surfaces import view_like
    return view_like(state, land, "land")


def _soil_column(boundary_layer, liquid, interval=None):
    soil = SecondBEST(surface_fluxes="state")
    surface = CoupledSurface([Surface(soil, where="land", fluxes="state", interval=interval)])
    grid = get_grid(nx=1, ny=1, nz=40, n_soil_interface_levels=8)
    state = get_default_state([boundary_layer, soil], grid_state=grid)
    state["area_type"].values[...] = "land"
    for name, value in (("specific_humidity", 0.0), ("soil_liquid_water_content", liquid),
                        ("soil_ice_content", 0.0), ("air_temperature", 250.0),
                        ("surface_temperature", 250.0), ("soil_temperature", 250.0),
                        ("eastward_wind", 5.0)):
        state[name].values[...] = value
    return soil, surface, state


@pytest.mark.parametrize("liquid", [0.0, 0.1, 0.25])
def test_second_best_beta_after_prime_is_what_its_step_reports(liquid):
    soil, surface, state = _soil_column(SimpleBoundaryLayer(surface_fluxes="coupled"), liquid)
    state["air_temperature"].values[...] = 270.0
    state["surface_temperature"].values[...] = 280.0
    state["soil_temperature"].values[...] = 280.0
    primed = surface.prime(state, recompute=True, timestep=HOUR)
    reported, _ = SecondBEST(surface_fluxes="state")(state, HOUR)
    np.testing.assert_array_equal(primed[BETA].values, reported[BETA].values)
    # the method itself, with and without a step length
    np.testing.assert_array_equal(soil.surface_evaporation_efficiency(state, HOUR).values,
                                  reported[BETA].values)
    lower = soil.surface_evaporation_efficiency(state).values
    assert np.all(lower <= reported[BETA].values + 1e-15)


@pytest.mark.parametrize("boundary_layer", [SimpleBoundaryLayer, StableBoundaryLayer])
def test_coupled_column_over_dry_soil_stays_dry(boundary_layer):
    """Dry soil, q = 0: a layer that evaporated on its first call (beta = 1 from the registry)
    put 0.0096 kg m^-2 of water in the column; with beta primed it puts none."""
    layer = boundary_layer(surface_fluxes="coupled")
    soil, surface, state = _soil_column(layer, 0.0)
    state.update(surface.prime(state, recompute=True, timestep=HOUR))
    for _ in range(48):
        diagnostics, new = layer(state, HOUR)
        state.update(new)
        state.update(diagnostics)
        state["time"] = state["time"] + HOUR
        state.update(surface(state))
        assert float(np.max(np.abs(state["specific_humidity"].values))) < 1e-12
