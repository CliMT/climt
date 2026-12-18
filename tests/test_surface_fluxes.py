from datetime import timedelta

import numpy as np
import sympl
from sympl import get_constant
from sympl._core.backend import DataArrayBackend

from climt import BucketHydrology, get_default_state, get_grid
from climt._core.surface_fluxes import (
    bulk_fluxes, lowest_level_air_density, lowest_level_wind_speed)


def _cp():
    return get_constant("heat_capacity_of_dry_air_at_constant_pressure",
                        "J kg^-1 K^-1")


def test_bulk_sensible_heat_matches_reference():
    c = 0.0011
    U = 5.0
    Ts, Ta = 300.0, 295.0
    out = bulk_fluxes(np.array([U]), np.array([Ts]), np.array([Ta]),
                      np.array([0.02]), np.array([0.01]),
                      air_density=np.array([1.2]), bulk_coefficient=c)
    expected_shf = 1.2 * _cp() * c * U * (Ts - Ta)  # rho*cp*c*U*dT
    assert np.isclose(out["sensible_heat_flux"][0], expected_shf)
    assert out["latent_heat_flux"][0] > 0.0
    expected_mass = 1.2 * c * U * (0.02 - 0.01)
    assert np.isclose(out["evaporative_mass_flux"][0], expected_mass)
    rho_w = get_constant("density_of_liquid_water", "kg m^-3")
    assert np.isclose(out["evaporation_rate"][0], expected_mass / rho_w)


def test_sensible_heat_zero_when_no_gradient():
    out = bulk_fluxes(np.array([5.0]), np.array([300.0]), np.array([300.0]),
                      np.array([0.01]), np.array([0.01]),
                      air_density=np.array([1.2]))
    assert np.isclose(out["sensible_heat_flux"][0], 0.0)
    assert np.isclose(out["latent_heat_flux"][0], 0.0)
    assert np.isclose(out["evaporation_rate"][0], 0.0)


def _lowest(state, name, dims):
    return np.asarray(state[name].isel(mid_levels=0).transpose(*dims).values)


def test_bulk_fluxes_equal_bucket_on_sea_bit_for_bit():
    # Another test module may leave a non-xarray backend set at import time;
    # conftest restores the backend after this test.
    sympl.set_backend(DataArrayBackend())
    comp = BucketHydrology()
    state = get_default_state([comp], grid_state=get_grid(nx=32, ny=16, nz=10))
    state["area_type"].values[:] = "sea"
    rng = np.random.default_rng(42)
    for name, lo, hi in [("northward_wind", -10, 10), ("eastward_wind", -10, 10),
                         ("air_temperature", 260, 300),
                         ("specific_humidity", 0.0, 0.015)]:
        state[name].values[:] = rng.uniform(lo, hi, state[name].shape)
    state["surface_temperature"].values[:] = rng.uniform(
        260, 305, state["surface_temperature"].shape)
    state["surface_specific_humidity"].values[:] = rng.uniform(
        0.0, 0.02, state["surface_specific_humidity"].shape)
    diags, _ = comp(state, timedelta(minutes=30))

    dims = state["surface_temperature"].dims
    v0 = _lowest(state, "northward_wind", dims)
    u0 = _lowest(state, "eastward_wind", dims)
    t0 = _lowest(state, "air_temperature", dims)
    q0 = _lowest(state, "specific_humidity", dims)
    p0 = _lowest(state, "air_pressure", dims)
    ts = np.asarray(state["surface_temperature"].values)
    qs = np.asarray(state["surface_specific_humidity"].values)
    out = bulk_fluxes(lowest_level_wind_speed(v0, u0), ts, t0, qs, q0,
                      lowest_level_air_density(p0, t0), latent_heat=2260000.0)

    def b(name):
        return np.asarray(diags[name].transpose(*dims).values)
    assert np.array_equal(out["sensible_heat_flux"],
                          b("surface_upward_sensible_heat_flux"))
    assert np.array_equal(out["latent_heat_flux"],
                          b("surface_upward_latent_heat_flux"))
    assert np.array_equal(out["evaporation_rate"], b("evaporation_rate"))


def test_latent_heat_and_evaporation_consistent():
    L = get_constant("latent_heat_of_condensation", "J kg^-1")
    rho_w = get_constant("density_of_liquid_water", "kg m^-3")
    rng = np.random.default_rng(0)
    out = bulk_fluxes(rng.uniform(1, 10, 50), 300.0, 295.0,
                      rng.uniform(0.01, 0.02, 50), 0.005, 1.2)
    np.testing.assert_allclose(L * out["evaporation_rate"] * rho_w,
                               out["latent_heat_flux"], rtol=1e-15)


def test_default_constants_are_climt_constants():
    L = get_constant("latent_heat_of_condensation", "J kg^-1")
    out = bulk_fluxes(np.array([5.0]), np.array([300.0]), np.array([290.0]),
                      np.array([0.02]), np.array([0.01]), np.array([1.2]))
    mass = 1.2 * 0.0011 * 5.0 * (0.02 - 0.01)
    assert out["latent_heat_flux"][0] == L * mass
    assert out["sensible_heat_flux"][0] == 1.2 * _cp() * 0.0011 * 5.0 * 10.0
