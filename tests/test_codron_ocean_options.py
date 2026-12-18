"""CodronOcean options: freezing floor, prescribed convergence, mixed-layer diagnostic."""
from datetime import timedelta

import numpy as np
import pytest
from sympl import get_constant

import climt
from climt import CodronOcean
from climt._components.codron_ocean.geometry import build_ocean_grid
from climt._components.codron_ocean.kernels import (
    OceanParameters, convective_adjustment, diffusion_tendencies, ocean_step,
    transport_tendencies)

A = get_constant("planetary_radius", "m")
OMEGA = get_constant("planetary_rotation_rate", "s^-1")
CASE_7B = OceanParameters()
# rho and c from the registry (OceanParameters' defaults), not typed copies.
RHO, C = CASE_7B.sea_water_density, CASE_7B.sea_water_heat_capacity
H1, H2 = 50.0, 150.0
DT = 3600.0
SLAB = CASE_7B._replace(ekman=False, gent_mcwilliams=False, diffusion=False,
                        convective_adjustment=False)
OLD_DIAGS = ("ekman", "gent_mcwilliams", "diffusion", "upward_mass_flux")


def _old_ocean_step(ts, td, forcing, grid, params, dt):
    """Frozen copy of ocean_step at 5098d6a8: the bit-identity oracle."""
    ts0 = np.array(ts, dtype=float, copy=True)
    td0 = np.array(td, dtype=float, copy=True)
    sea_cell = grid.sea > 0
    ts = np.where(sea_cell, ts0, 0.0)
    td = np.where(sea_cell, td0, 0.0)
    tau_x = np.where(sea_cell, np.asarray(forcing["tau_x"], dtype=float), 0.0)
    tau_y = np.where(sea_cell, np.asarray(forcing["tau_y"], dtype=float), 0.0)
    heat_flux = np.where(sea_cell,
                         np.asarray(forcing["net_downward_heat_flux"], dtype=float), 0.0)
    rho, c = params.sea_water_density, params.sea_water_heat_capacity
    hs, hd = params.mixed_layer_depth, params.deep_layer_depth

    n = max(int(np.ceil(dt / params.substep_seconds)), 1)
    sub = dt / n
    acc = {k: np.zeros_like(ts) for k in
           ("ekman", "gent_mcwilliams", "diffusion", "upward_mass_flux")}
    transport = params.ekman or params.gent_mcwilliams
    for _ in range(n):
        if transport:
            out = transport_tendencies(ts, td, tau_x, tau_y, grid, params)
            for key in ("ekman", "gent_mcwilliams"):
                dts, dtd = out[key]
                ts = ts + sub * dts
                td = td + sub * dtd
                acc[key] += hs * dts + hd * dtd
            acc["upward_mass_flux"] += out["upward_mass_flux"]
        if params.diffusion:
            dts, dtd = diffusion_tendencies(ts, td, grid, params)
            ts = ts + sub * dts
            td = td + sub * dtd
            acc["diffusion"] += hs * dts + hd * dtd

    ts = ts + grid.sea * dt * heat_flux / (rho * c * hs)
    if params.convective_adjustment:
        ts, td = convective_adjustment(ts, td, grid.sea, params)

    land = grid.sea == 0
    ts = np.where(land, ts0, ts)
    td = np.where(land, td0, td)

    diagnostics = {k: rho * c * acc[k] / n
                   for k in ("ekman", "gent_mcwilliams", "diffusion")}
    diagnostics["upward_mass_flux"] = acc["upward_mass_flux"] / n
    return ts, td, diagnostics


def _grid(nx=16, ny=8):
    """8 x 16 grid with a 2 x 3 land block."""
    g = climt.get_grid(nx=nx, ny=ny)
    lat = np.asarray(g["latitude"].values)
    lon = np.asarray(g["longitude"].values)
    area_type = np.full(lat.shape, "sea", dtype=object)
    area_type[2:4, 5:8] = "land"
    return build_ocean_grid(lat, lon, area_type, A, OMEGA)


def _random(grid, seed=0):
    rng = np.random.default_rng(seed)
    shape = grid.area.shape
    ts = 275 + 20 * rng.random(shape)
    td = 270 + 15 * rng.random(shape)
    forcing = {"net_downward_heat_flux": 100 * rng.standard_normal(shape),
               "tau_x": 0.1 * rng.standard_normal(shape),
               "tau_y": 0.1 * rng.standard_normal(shape)}
    return ts, td, forcing


def test_defaults_bit_identical():
    assert CodronOcean()._params == CASE_7B
    grid = _grid()
    ts, td, forcing = _random(grid)
    for dt in (DT, 6 * DT):
        new = ocean_step(ts, td, forcing, grid, CASE_7B, dt)
        old = _old_ocean_step(ts, td, forcing, grid, CASE_7B, dt)
        np.testing.assert_array_equal(new[0], old[0])
        np.testing.assert_array_equal(new[1], old[1])
        for key in OLD_DIAGS:
            np.testing.assert_array_equal(new[2][key], old[2][key])


@pytest.mark.parametrize("t1_start", [271.5, 271.36])
def test_floor_clips_and_reports_heat(t1_start):
    # From 271.5 K, -2000 W m-2 for an hour cools T1 by only 0.035 K, so the
    # floor does not bind; 271.36 K makes it bind.
    grid = _grid()
    shape = grid.area.shape
    ts = np.full(shape, t1_start)
    td = np.full(shape, 271.5)
    forcing = {"net_downward_heat_flux": np.full(shape, -2000.0),
               "tau_x": np.zeros(shape), "tau_y": np.zeros(shape)}
    params = SLAB._replace(minimum_temperature=271.35)
    ts1, td1, d = ocean_step(ts, td, forcing, grid, params, DT)
    sea = grid.sea > 0
    assert np.all(ts1[sea] >= 271.35) and np.all(td1[sea] >= 271.35)
    if t1_start < 271.4:
        assert np.all(d["floor"][sea] > 0)
    lhs = RHO * C * (H1 * (ts1 - ts) + H2 * (td1 - td)) / DT
    # T ~ 271 K is stored to one ulp, 5.7e-14 K, so each layer's change carries that
    # round-off: rho c (H1 + H2) ulp / DT = 1.3e-8 W m-2, up to 6e-12 of the 569 W m-2
    # left when the floor binds. rtol 1e-12 passed with c = 3994 by luck; compare to
    # an absolute bound of that round-off instead.
    np.testing.assert_allclose(lhs[sea], (-2000.0 + d["floor"])[sea], rtol=0, atol=2e-8)
    assert np.all(d["floor"][~sea] == 0)


def test_floor_none_reports_zero():
    assert CodronOcean(minimum_temperature=None)._params.minimum_temperature == float("-inf")
    grid = _grid()
    ts, td, forcing = _random(grid)
    forcing["net_downward_heat_flux"][:] = -5000.0
    _, _, d = ocean_step(ts, td, forcing, grid, CASE_7B, DT)
    assert np.all(d["floor"] == 0)


def test_prescribed_convergence_slab():
    grid = _grid()
    shape = grid.area.shape
    ts, td, _ = _random(grid)
    forcing = {"net_downward_heat_flux": np.full(shape, -10.0),
               "prescribed_heat_convergence": np.full(shape, 30.0),
               "tau_x": np.zeros(shape), "tau_y": np.zeros(shape)}
    ts1, td1, d = ocean_step(ts, td, forcing, grid, SLAB, DT)
    sea = grid.sea > 0
    # dT1 is 3.5e-4 K on T1 ~ 285 K (ulp 5.7e-14 K), so rtol 1e-12 fails on
    # round-off alone; compare the change to an absolute 1e-12 K instead.
    np.testing.assert_allclose((ts1 - ts)[sea], 20.0 * DT / (RHO * C * H1),
                               rtol=0, atol=1e-12)
    np.testing.assert_array_equal(td1, td)
    np.testing.assert_allclose(d["mixed_layer"][sea], 30.0, rtol=1e-9)


def test_mixed_layer_diagnostic_closes_layer1():
    grid = _grid()
    sea = grid.sea > 0
    for seed in range(3):
        ts, td, forcing = _random(grid, seed)
        ts1, _, d = ocean_step(ts, td, forcing, grid, CASE_7B, DT)
        lhs = RHO * C * H1 * (ts1 - ts) / DT
        rhs = forcing["net_downward_heat_flux"] + d["mixed_layer"]
        np.testing.assert_allclose(lhs[sea], rhs[sea], rtol=0, atol=1e-9)


@pytest.mark.parametrize("bad", [np.nan, 1e30])
def test_land_values_do_not_leak(bad):
    grid = _grid()
    land = grid.sea == 0
    ts, td, forcing = _random(grid)
    forcing["prescribed_heat_convergence"] = np.full(ts.shape, 25.0)
    params = CASE_7B._replace(minimum_temperature=280.0)
    clean = {k: np.where(land, 0.0, v) for k, v in forcing.items()}
    dirty = {k: np.where(land, bad, v) for k, v in forcing.items()}
    ref = ocean_step(ts, td, clean, grid, params, DT)
    out = ocean_step(ts, td, dirty, grid, params, DT)
    for a, b in ((ref[0], out[0]), (ref[1], out[1])):
        assert np.all(np.isfinite(b[~land]))
        np.testing.assert_array_equal(a[~land], b[~land])
    for key in ("mixed_layer", "floor"):
        assert np.all(out[2][key][land] == 0)
        np.testing.assert_array_equal(ref[2][key], out[2][key])


def test_component_prescribed_input_and_diagnostics():
    ocean = CodronOcean(prescribed_heat_convergence=True, minimum_temperature=271.35)
    assert "prescribed_ocean_heat_convergence" in ocean.input_properties
    assert "prescribed_ocean_heat_convergence" not in CodronOcean().input_properties
    state = climt.get_default_state([ocean], grid_state=climt.get_grid(nx=16, ny=8))
    state["prescribed_ocean_heat_convergence"].values[:] = 30.0
    diags, _ = ocean(state, timedelta(hours=1))
    assert "ocean_mixed_layer_heat_convergence" in diags
    assert "ocean_freezing_floor_heat_flux" in diags


def test_jax_options_parity():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from climt._components.codron_ocean.kernels_jax import ocean_step_jax

    grid = _grid()
    ts, td, forcing = _random(grid)
    forcing["prescribed_heat_convergence"] = 30 * np.ones(ts.shape)
    cases = [(CASE_7B, forcing, ts, td),
             (SLAB._replace(minimum_temperature=271.35),
              dict(forcing, net_downward_heat_flux=np.full(ts.shape, -2000.0)),
              np.full(ts.shape, 271.5), np.full(ts.shape, 271.5))]
    for params, f, t1, t2 in cases:
        ref = ocean_step(t1, t2, f, grid, params, DT)
        out = ocean_step_jax(jnp.asarray(t1), jnp.asarray(t2),
                             {k: jnp.asarray(v) for k, v in f.items()},
                             grid, params, DT)
        for i in (0, 1):
            assert np.max(np.abs(np.asarray(out[i]) - ref[i])) <= 1e-10
        for key in ref[2]:
            assert np.max(np.abs(np.asarray(out[2][key]) - ref[2][key])) <= 1e-8


def _slab_component_state(q):
    ocean = CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False,
                        convective_adjustment=False, prescribed_heat_convergence=True)
    state = climt.get_default_state([ocean], grid_state=climt.get_grid(nx=16, ny=8))
    area = np.full(state["area_type"].values.shape, "sea", dtype=object)
    area[1:3, 4:7] = "land"
    state["area_type"].values[:] = area
    state["surface_net_downward_heat_flux"].values[:] = 0.0
    state["surface_temperature"].values[:] = 285.0
    state["deep_ocean_temperature"].values[:] = 280.0
    state["prescribed_ocean_heat_convergence"].values[:] = q(state)
    return ocean, state, area == "sea"


def _component_step(ocean, state):
    t0 = np.array(state["surface_temperature"].values, dtype=float)
    diags, out = ocean(state, timedelta(hours=1))
    return np.asarray(out["surface_temperature"].values) - t0, diags, out


def test_component_prescribed_uniform_response():
    ocean, state, sea = _slab_component_state(lambda s: 30.0)
    dts, diags, out = _component_step(ocean, state)
    np.testing.assert_allclose(dts[sea], 30.0 * DT / (RHO * C * H1), rtol=0, atol=1e-12)
    assert np.all(dts[~sea] == 0)
    np.testing.assert_array_equal(out["deep_ocean_temperature"].values, 280.0)
    np.testing.assert_allclose(
        np.asarray(diags["ocean_mixed_layer_heat_convergence"].values)[sea], 30.0,
        rtol=1e-9)


def test_component_prescribed_follows_latitude():
    # q = +30 north of the equator, -30 south: the response must keep that
    # sign cell by cell, so a flipped or transposed field fails.
    def q(state):
        return 30.0 * np.sign(np.asarray(state["latitude"].values, dtype=float))

    ocean, state, sea = _slab_component_state(q)
    lat = np.asarray(state["latitude"].values, dtype=float)
    dts, _, _ = _component_step(ocean, state)
    np.testing.assert_allclose(dts[sea], (q(state) * DT / (RHO * C * H1))[sea],
                               rtol=0, atol=1e-12)
    assert np.all(dts[sea & (lat > 0)] > 0) and np.all(dts[sea & (lat < 0)] < 0)


@pytest.mark.parametrize("bad", [np.nan, 1e30])
def test_component_prescribed_land_values_do_not_leak(bad):
    ocean, state, sea = _slab_component_state(lambda s: 30.0)
    ref, _, _ = _component_step(ocean, state)
    ocean, state, sea = _slab_component_state(lambda s: 30.0)
    values = state["prescribed_ocean_heat_convergence"].values
    values[~sea] = bad
    dts, diags, _ = _component_step(ocean, state)
    assert np.all(np.isfinite(dts[sea]))
    np.testing.assert_array_equal(dts[sea], ref[sea])
    for name in ("ocean_mixed_layer_heat_convergence", "ocean_freezing_floor_heat_flux"):
        assert np.all(np.asarray(diags[name].values)[~sea] == 0)
