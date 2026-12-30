"""Offline Codron tools: per-layer convergence and the deep-layer steady state."""
import pytest

jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402
import numpy as np  # noqa: E402
from sympl import get_constant  # noqa: E402

import climt  # noqa: E402
from climt._components.codron_ocean.geometry import build_ocean_grid, to_ocean_order  # noqa: E402
from climt._components.codron_ocean.kernels import OceanParameters  # noqa: E402
from climt._components.codron_ocean.kernels_jax import (  # noqa: E402
    _GridArrays, _ocean_step, grid_to_jax, split_parameters)
from climt._components.codron_ocean.offline import (  # noqa: E402
    deep_steady_state, layer_convergence)

A = get_constant("planetary_radius", "m")
OMEGA = get_constant("planetary_rotation_rate", "s^-1")


def _grid():
    """8 x 16 sea grid (Case 7b numbers come from OceanParameters defaults)."""
    g = climt.get_grid(nx=16, ny=8)
    lat = np.asarray(g["latitude"].values)
    lon = np.asarray(g["longitude"].values)
    area_type = np.full(lat.shape, "sea", dtype=object)
    return grid_to_jax(build_ocean_grid(lat, lon, area_type, A, OMEGA))


def _fields(grid, month=0):
    """Ocean-order Ts, Td, trade-wind stress, with a small zonal wave."""
    lat = np.asarray(grid.lat)[:, None]
    lon = np.linspace(0, 2 * np.pi, 16, endpoint=False)[None, :]
    season = np.cos(2 * np.pi * month / 12.0)
    ts = 300.0 - 25.0 * np.sin(lat) ** 2 + 2.0 * season * np.sin(lat) \
        + 0.5 * np.cos(lon) * np.cos(lat)
    td = 290.0 - 15.0 * np.sin(lat) ** 2 + 0.2 * np.sin(lon) * np.cos(lat)
    tau_x = -0.08 * np.cos(3 * lat) * (1 + 0.1 * season) + 0.0 * lon
    tau_y = 0.01 * np.sin(lat) + 0.0 * lon
    return (jnp.asarray(ts), jnp.asarray(td), jnp.asarray(tau_x), jnp.asarray(tau_y))


def _numbers_switches(**kw):
    switches, numbers = split_parameters(OceanParameters(**kw))
    return numbers, switches


def test_layer_convergence_conserves_heat():
    grid = _grid()
    numbers, switches = _numbers_switches()
    ts, td, tx, ty = _fields(grid)
    c1, c2 = layer_convergence(ts, td, tx, ty, grid, numbers, switches)
    area = np.asarray(grid.area)
    total = np.sum(area * (np.asarray(c1) + np.asarray(c2)))
    assert abs(total) <= 1e-9 * np.sum(area * np.abs(np.asarray(c1)))
    assert np.max(np.abs(np.asarray(c1))) > 1.0, "transports must act"


def test_layer_convergence_matches_step():
    grid = _grid()
    numbers, switches = _numbers_switches(convective_adjustment=False)
    switches = switches._replace(substep_seconds=60.0)
    ts, td, tx, ty = _fields(grid)
    dt = 60.0
    arrays = _GridArrays(**{n: getattr(grid, n) for n in _GridArrays._fields})
    ts1, td1, _ = _ocean_step(ts, td, tx, ty, jnp.zeros_like(ts), None, arrays, numbers,
                              switches, dt)
    rho_c = numbers.sea_water_density * numbers.sea_water_heat_capacity
    step1 = rho_c * numbers.mixed_layer_depth * (np.asarray(ts1) - np.asarray(ts)) / dt
    step2 = rho_c * numbers.deep_layer_depth * (np.asarray(td1) - np.asarray(td)) / dt
    c1, c2 = layer_convergence(ts, td, tx, ty, grid, numbers, switches)
    np.testing.assert_allclose(np.asarray(c1), step1, rtol=1e-6,
                               atol=1e-6 * np.max(np.abs(step1)))
    np.testing.assert_allclose(np.asarray(c2), step2, rtol=1e-6,
                               atol=1e-6 * np.max(np.abs(step2)))


def _monthly(grid):
    fields = [_fields(grid, m) for m in range(12)]
    t_obs = jnp.stack([f[0] for f in fields])
    tau_x = jnp.stack([f[2] for f in fields])
    tau_y = jnp.stack([f[3] for f in fields])
    return t_obs, tau_x, tau_y


def test_steady_state_zero_residual():
    grid = _grid()
    numbers, switches = _numbers_switches()
    t_obs, tau_x, tau_y = _monthly(grid)
    guess = (2.0 / 3.0) * t_obs.mean(axis=0) + (1.0 / 3.0) * 271.35
    td = deep_steady_state(t_obs, tau_x, tau_y, grid, numbers, switches, guess)
    assert np.all(np.isfinite(np.asarray(td)))
    residual = sum(layer_convergence(t_obs[m], td, tau_x[m], tau_y[m], grid, numbers,
                                     switches)[1] for m in range(12))
    assert np.max(np.abs(np.asarray(residual))) < 1e-6


def test_steady_state_implicit_grad():
    grid = _grid()
    numbers, switches = _numbers_switches()
    t_obs, tau_x, tau_y = _monthly(grid)
    guess = (2.0 / 3.0) * t_obs.mean(axis=0) + (1.0 / 3.0) * 271.35
    area = jnp.asarray(grid.area)

    def total(kgm):
        nums = numbers._replace(gm_diffusivity=kgm)
        td = deep_steady_state(t_obs, tau_x, tau_y, grid, nums, switches, guess)
        return jnp.sum(area * td) / jnp.sum(area)

    k0 = numbers.gm_diffusivity
    grad = jax.grad(total)(k0)
    h = 1e-4 * k0
    fd = (total(k0 + h) - total(k0 - h)) / (2 * h)
    assert abs(float(grad)) > 0.0
    assert abs(float(grad) - float(fd)) <= 1e-4 * abs(float(fd))
