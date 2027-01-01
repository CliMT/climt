"""``minimum_wind_speed`` of the surfaces that compute bulk fluxes: a light wind under a minimum
of 2 m/s gives what a wind of 2 m/s gives, and the default 0 leaves the wind as it is."""
from datetime import timedelta

import numpy as np
import pytest

import climt
from climt import BucketHydrology, CodronOcean, CoupledSurface, DataOcean, LandIceSurface, Surface
from climt._core.surface_fluxes import lowest_level_wind_speed

from . import test_sea_ice_itd_component as sea_ice
from . import test_surface_coupler as coupler
from .test_constant_drag_state import sst_dataset
from .test_surfaces import earth_state

MINIMUM = 2.0
HOUR = timedelta(hours=1)
DT = timedelta(minutes=10)
FLUXES = ("surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux")


def set_wind(state, eastward, northward=0.0):
    state["eastward_wind"].values[...] = eastward
    state["northward_wind"].values[...] = northward
    return state


def test_wind_speed():
    v, u = np.array([0.0, 0.3, 3.0]), np.array([0.0, 0.4, 4.0])
    np.testing.assert_array_equal(lowest_level_wind_speed(v, u), np.sqrt(v ** 2 + u ** 2))
    np.testing.assert_array_equal(lowest_level_wind_speed(v, u, minimum=1.7), [1.7, 1.7, 5.0])


@pytest.mark.jax
def test_derivative_is_finite_at_rest():
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    slope = jax.grad(lambda u: lowest_level_wind_speed(0.0 * u, u, xp=jnp, minimum=MINIMUM))
    assert float(slope(0.0)) == 0.0
    assert float(slope(3.0)) == pytest.approx(1.0)


def coupled(minimum):
    surface = CoupledSurface([
        Surface(CodronOcean(), "sea", fluxes="bulk", interval=HOUR),
        Surface(BucketHydrology(minimum_wind_speed=minimum), "land", fluxes="model"),
        Surface(LandIceSurface(implicit_fluxes=True, albedo_names=(),
                               minimum_wind_speed=minimum), "land_ice", fluxes="model"),
    ], minimum_wind_speed=minimum)

    def step(state):
        state.update(surface._entries[2].surface.model.initial_fields(state))
        surface.prime(state)
        state["time"] = state["time"] + DT
        return surface(state)
    return step


def data_ocean(minimum):
    ocean = DataOcean(sst_dataset(), compute_fluxes=True, minimum_wind_speed=minimum)

    def step(state):
        temperature = state["surface_temperature"]
        state["air_density"] = temperature.copy(data=np.full(temperature.shape, 1.2))
        state["air_density"].attrs["units"] = "kg/m^3"
        state["surface_specific_humidity"] = temperature.copy(
            data=np.full(temperature.shape, 0.02))
        state["surface_specific_humidity"].attrs["units"] = "kg/kg"
        return ocean(state)
    return step


@pytest.mark.parametrize("make", [coupled, data_ocean])
def test_light_wind_gives_the_fluxes_of_the_minimum(make):
    def fluxes(minimum, *wind):
        out = make(minimum)(set_wind(earth_state()[0], *wind))
        return np.array([out[name].values for name in FLUXES])

    raised = fluxes(MINIMUM, 0.3, 0.4)
    np.testing.assert_array_equal(raised, fluxes(0.0, MINIMUM))
    light = fluxes(0.0, 0.3, 0.4)
    flux = light[0] != 0.0      # 0 where the surface is at the air temperature
    assert flux.any() and np.all(np.abs(raised[0][flux]) > np.abs(light[0][flux]))
    np.testing.assert_array_equal(fluxes(MINIMUM, 3.0, 4.0), fluxes(0.0, 3.0, 4.0))


def test_sea_ice_flux_derivative():
    def step(minimum, *wind):
        ice = climt.ThicknessDistributionSeaIce(minimum_wind_speed=minimum)
        diagnostics, new_state = ice(set_wind(sea_ice._state(), *wind), DT)
        return new_state["surface_temperature"].values

    raised = step(MINIMUM, 0.3, 0.4)
    np.testing.assert_array_equal(raised, step(0.0, MINIMUM))
    assert np.any(raised != step(0.0, 0.3, 0.4))


def test_compiled_coupler_matches():
    def surfaces():
        return CoupledSurface([
            Surface(coupler._slab_ocean("earth"), where="sea", fluxes="bulk", interval=HOUR,
                    name="sea"),
            Surface(coupler._FixedSkin(), where="land", fluxes="bulk", interval=None, name="land"),
        ], minimum_wind_speed=MINIMUM)

    def state():
        return set_wind(coupler._bulk_state(), 0.3, 0.4)

    with coupler.planet_context("earth"):
        _, raw, _ = coupler._compare_with_multisurface(surfaces, state, n_steps=8)
        assert np.all(raw[FLUXES[0]] != 0.0)


@pytest.mark.jax
def test_bucket_jax_matches_numpy():
    pytest.importorskip("jax")
    from . import test_bucket_hydrology_jax as bucket_jax
    bucket, state = BucketHydrology(minimum_wind_speed=MINIMUM), bucket_jax.make_state(1)
    state["northward_wind"] *= 0.1
    state["eastward_wind"] *= 0.1
    for expected, actual in zip(bucket.array_call(state, bucket_jax.DT),
                                bucket_jax.jitted_call(bucket, state)):
        for name in expected:
            np.testing.assert_allclose(np.asarray(actual[name]), expected[name], rtol=1e-10,
                                       err_msg=name)


def test_calm_air_over_thick_ice_layers_stays_bounded():
    """9 m of ice in 10 levels, longwave held for an hour: settles in calm air, with a minimum wind and
    without. It diverged without one while the skin had no heat capacity (factor -1.44 per call)."""
    sigma = 5.670374e-8

    def swing(minimum):
        ice = LandIceSurface(thickness=9.0, levels=10, implicit_fluxes=True, albedo_names=(),
                             minimum_wind_speed=minimum)
        state = set_wind(earth_state()[0], 0.0)
        for name in ("downwelling_shortwave_flux_in_air", "upwelling_shortwave_flux_in_air"):
            state[name].values[...] = 0.0
        state["downwelling_longwave_flux_in_air"].values[...] = 180.0
        state["air_temperature"].values[...] = 250.0
        state.update(ice.initial_fields(state))
        cell = tuple(np.argwhere(state["area_type"].values.astype(str) == "land_ice")[0])
        skins = []
        for step in range(6 * 24):
            if step % 6 == 0:
                state["upwelling_longwave_flux_in_air"].values[...] = (
                    sigma * state["surface_temperature"].values ** 4)
            diagnostics, new_state = ice(state, DT)
            state.update(new_state)
            skins.append(float(state["surface_temperature"].values[cell]))
            if not 150.0 < skins[-1] < 350.0:
                return np.inf
        return np.ptp(skins[-36:])

    assert swing(0.0) < 1.0
    assert swing(MINIMUM) < 1.0


def test_explicit_land_ice_refuses_a_minimum():
    with pytest.raises(ValueError, match="implicit_fluxes=True"):
        LandIceSurface(minimum_wind_speed=MINIMUM)
