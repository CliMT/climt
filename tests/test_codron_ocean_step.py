import numpy as np
from climt import get_grid
from sympl import get_constant

from climt._components.codron_ocean import kernels
from climt._components.codron_ocean.geometry import build_ocean_grid
from climt._components.codron_ocean.kernels import (
    OceanParameters, diffusion_tendencies, convective_adjustment, ocean_step)

A = get_constant("planetary_radius", "m")
OMEGA = get_constant("planetary_rotation_rate", "s^-1")
P = OceanParameters()
OFF = dict(ekman=False, gent_mcwilliams=False, diffusion=False,
           convective_adjustment=False)


def _grid(nx=32, ny=16, land=False, **kw):
    g = get_grid(nx=nx, ny=ny, **kw)
    lat = np.asarray(g["latitude"].values)
    lon = np.asarray(g["longitude"].values)
    area_type = np.full(lat.shape, "sea", dtype=object)
    if land:
        area_type[5:8, 10:13] = "land"
    return build_ocean_grid(lat, lon, area_type, A, OMEGA)


def _checker(shape):
    i, j = np.indices(shape)
    return np.where((i + j) % 2 == 0, 1.0, -1.0)


def _forcing(shape, rng, scale=1.0):
    return {"net_downward_heat_flux": 100 * rng.standard_normal(shape) * scale,
            "tau_x": 0.1 * rng.standard_normal(shape) * scale,
            "tau_y": 0.1 * rng.standard_normal(shape) * scale}


def test_diffusion_conserves_each_layer():
    grid = _grid(land=True)
    rng = np.random.default_rng(0)
    shape = grid.area.shape
    ts = 280 + 20 * rng.random(shape)
    td = 270 + 10 * rng.random(shape)
    dts, dtd = diffusion_tendencies(ts, td, grid, P)
    for d in (dts, dtd):
        assert np.all(np.isfinite(d))
        assert abs(np.sum(grid.area * d)) / np.sum(grid.area * np.abs(d)) < 1e-12
        assert np.all(d[grid.sea == 0] == 0)


def test_diffusion_smooths_checkerboard():
    grid = _grid()
    shape = grid.area.shape
    ts = 290 + _checker(shape)
    td = 280 + _checker(shape)
    p = P._replace(**{**OFF, "diffusion": True})
    zero = np.zeros(shape)
    ts1, td1, _ = ocean_step(ts, td, {"net_downward_heat_flux": zero,
                                       "tau_x": zero, "tau_y": zero},
                             grid, p, 3600.0)
    assert np.max(np.abs(ts1 - ts1.mean())) < np.max(np.abs(ts - ts.mean()))
    assert np.max(np.abs(td1 - td1.mean())) < np.max(np.abs(td - td.mean()))


def test_convective_adjustment_conserves_and_stabilises():
    grid = _grid(land=True)
    rng = np.random.default_rng(1)
    shape = grid.area.shape
    ts = 280 + 10 * rng.random(shape)
    td = 280 + 10 * rng.random(shape)
    ts0, td0 = ts.copy(), td.copy()
    hs, hd = P.mixed_layer_depth, P.deep_layer_depth
    ts1, td1 = convective_adjustment(ts, td, grid.sea, P)
    np.testing.assert_array_equal(ts, ts0)
    unstable = (td0 > ts0) & (grid.sea > 0)
    mix = (hs * ts0 + hd * td0) / (hs + hd)
    np.testing.assert_allclose(ts1[unstable], mix[unstable], rtol=1e-14)
    np.testing.assert_allclose(td1[unstable], mix[unstable], rtol=1e-14)
    np.testing.assert_array_equal(ts1[~unstable], ts0[~unstable])
    np.testing.assert_array_equal(td1[~unstable], td0[~unstable])
    np.testing.assert_allclose(np.sum(grid.area * (hs * ts1 + hd * td1)),
                               np.sum(grid.area * (hs * ts0 + hd * td0)),
                               rtol=1e-14)


def test_step_energy_budget():
    grid = _grid(land=True)
    rng = np.random.default_rng(2)
    shape = grid.area.shape
    ts = 280 + 20 * rng.random(shape)
    td = ts - 0.5 - 10 * rng.random(shape)
    flip = rng.random(shape) < 0.1
    td[flip] = ts[flip] + 2.0
    forcing = _forcing(shape, rng)
    # non-zero mean so the global net is not itself a near-cancellation
    forcing["net_downward_heat_flux"] += 150.0
    dt = 3 * 3600.0
    ts1, td1, diag = ocean_step(ts, td, forcing, grid, P, dt)
    assert np.any(flip & (grid.sea > 0))
    rho, c = P.sea_water_density, P.sea_water_heat_capacity
    hs, hd = P.mixed_layer_depth, P.deep_layer_depth
    lhs = np.sum(grid.area * rho * c * (hs * (ts1 - ts) + hd * (td1 - td)))
    rhs = dt * np.sum(grid.area * grid.sea * forcing["net_downward_heat_flux"])
    np.testing.assert_allclose(lhs, rhs, rtol=1e-12)
    land = grid.sea == 0
    np.testing.assert_array_equal(ts1[land], ts[land])
    np.testing.assert_array_equal(td1[land], td[land])
    for k in ("ekman", "gent_mcwilliams", "diffusion", "upward_mass_flux"):
        assert np.all(np.isfinite(diag[k]))


def test_pure_slab_step():
    grid = _grid(land=True)
    rng = np.random.default_rng(3)
    shape = grid.area.shape
    ts = 280 + 20 * rng.random(shape)
    td = ts - 5
    forcing = _forcing(shape, rng)
    dt = 86400.0
    ts1, td1, diag = ocean_step(ts, td, forcing, grid, P._replace(**OFF), dt)
    rho, c, hs = P.sea_water_density, P.sea_water_heat_capacity, P.mixed_layer_depth
    expected = ts + grid.sea * dt * forcing["net_downward_heat_flux"] / (rho * c * hs)
    np.testing.assert_allclose(ts1, expected, rtol=1e-14)
    np.testing.assert_array_equal(td1, td)
    for k in ("ekman", "gent_mcwilliams", "diffusion", "upward_mass_flux"):
        np.testing.assert_array_equal(diag[k], 0)


def test_long_step_is_substepped_and_stable(monkeypatch):
    grid = _grid(nx=128, ny=62)
    shape = grid.area.shape
    ts = np.full(shape, 290.0)
    td = np.full(shape, 280.0)
    chk = _checker(shape)
    for row in (0, -1):
        ts[row] += chk[row]
        td[row] += chk[row]
    calls = []
    real = kernels.diffusion_tendencies

    def counted(*a, **k):
        calls.append(1)
        return real(*a, **k)

    monkeypatch.setattr(kernels, "diffusion_tendencies", counted)
    p = P._replace(**{**OFF, "diffusion": True})
    zero = np.zeros(shape)
    forcing = {"net_downward_heat_flux": zero, "tau_x": zero, "tau_y": zero}

    def anomaly(t):
        return np.max(np.abs(t - t.mean(axis=1, keepdims=True)))

    prev = anomaly(ts)
    for step in range(10):
        ts, td, _ = ocean_step(ts, td, forcing, grid, p, 86400.0)
        if step == 0:
            assert len(calls) == 24
        assert np.all(np.isfinite(ts)) and np.all(np.isfinite(td))
        a = anomaly(ts)
        assert a <= prev
        prev = a
