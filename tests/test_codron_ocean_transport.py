import numpy as np
from climt import get_grid
from sympl import get_constant

from climt._components.codron_ocean.geometry import build_ocean_grid
from climt._components.codron_ocean.kernels import (
    OceanParameters, wind_mass_fluxes, gm_mass_flux, mass_fluxes, transport_rates)

A = get_constant("planetary_radius", "m")
OMEGA = get_constant("planetary_rotation_rate", "s^-1")
P = OceanParameters()


def _grid(nx=32, ny=16, land=False, **kw):
    g = get_grid(nx=nx, ny=ny, **kw)
    lat = np.asarray(g["latitude"].values)
    lon = np.asarray(g["longitude"].values)
    area_type = np.full(lat.shape, "sea", dtype=object)
    if land:
        area_type[5:8, 10:13] = "land"
    return build_ocean_grid(lat, lon, area_type, A, OMEGA)


def _phi(grid):
    return np.repeat(grid.lat[:, None], grid.area.shape[1], axis=1)


def _default_temps(grid):
    ts = 300 - 30 * np.sin(_phi(grid))**2
    return ts, ts - 5


def transport_tendencies(ts, td, tau_x, tau_y, grid, params):
    """``transport_rates`` by name: the (mixed-layer, deep-layer) tendencies of each process, and the upward flux."""
    rates, upward = transport_rates(np.stack([ts, td]), wind_mass_fluxes(tau_x, tau_y, grid, params), grid, params)
    return {"ekman": tuple(rates[0]), "gent_mcwilliams": tuple(rates[1]), "upward_mass_flux": upward}


def _all_tendencies(out):
    return [out["ekman"][0], out["ekman"][1],
            out["gent_mcwilliams"][0], out["gent_mcwilliams"][1]]


def test_uniform_temperature_gives_no_tendency():
    grid = _grid()
    rng = np.random.default_rng(0)
    shape = grid.area.shape
    ts = np.full(shape, 290.0)
    out = transport_tendencies(ts, ts.copy(), 0.1 * rng.standard_normal(shape),
                               0.1 * rng.standard_normal(shape), grid, P)
    for t in _all_tendencies(out):
        np.testing.assert_allclose(t, 0, atol=1e-15)


def test_transport_conserves_heat():
    grid = _grid(land=True)
    rng = np.random.default_rng(1)
    shape = grid.area.shape
    ts = 280 + 20 * rng.random(shape)
    td = ts - 0.5 - 10 * rng.random(shape)
    out = transport_tendencies(ts, td, 0.1 * rng.standard_normal(shape),
                               0.1 * rng.standard_normal(shape), grid, P)
    hs, hd, rho = P.mixed_layer_depth, P.deep_layer_depth, P.sea_water_density
    for key in ("ekman", "gent_mcwilliams"):
        dts, dtd = out[key]
        num = np.sum(grid.area * rho * (hs * dts + hd * dtd))
        den = np.sum(grid.area * rho * (hs * np.abs(dts) + hd * np.abs(dtd)))
        assert den > 0
        assert abs(num) / den < 1e-12


def test_sverdrup_off_matches_codron_eq3():
    grid = _grid()
    p = P._replace(sverdrup=False)
    shape = grid.area.shape
    tx, ty = 0.05, 0.02
    m_m, m_z = wind_mass_fluxes(np.full(shape, tx), np.full(shape, ty), grid, p)
    eps = p.ekman_friction
    f = grid.f_c[:, None]
    np.testing.assert_allclose(
        m_z, (eps * tx + f * ty) / (eps**2 + f**2) * np.ones(shape), rtol=1e-12)
    f = grid.f_m[1:-1, None]
    np.testing.assert_allclose(
        m_m[1:-1], (eps * ty - f * tx) / (eps**2 + f**2) * np.ones((shape[0] - 1, shape[1])),
        rtol=1e-12)


def test_easterlies_drive_poleward_flow_and_equatorial_cooling():
    grid = _grid()
    shape = grid.area.shape
    phi = _phi(grid)
    tx = -0.07 * np.cos(3 * phi)
    m_m, _ = wind_mass_fluxes(tx, np.zeros(shape), grid, P)
    lat_m = np.rad2deg(np.arcsin(grid.f_m / (2 * OMEGA)))
    north = (lat_m > 5) & (lat_m < 25)
    south = (lat_m < -5) & (lat_m > -25)
    assert north.any() and south.any()
    assert np.all(m_m[north] > 0)
    assert np.all(m_m[south] < 0)
    ts, td = _default_temps(grid)
    out = transport_tendencies(ts, td, tx, np.zeros(shape), grid, P)
    nearest = np.argsort(np.abs(grid.lat))[:2]
    assert np.all(out["ekman"][0][nearest] < 0)


def test_upstream_vertical_exchange():
    grid = _grid()
    shape = grid.area.shape
    ts = np.full(shape, 300.0)
    td = np.full(shape, 295.0)
    tx = -0.07 * np.cos(3 * _phi(grid))
    out = transport_tendencies(ts, td, tx, np.zeros(shape), grid, P)
    w = out["upward_mass_flux"]
    dts = out["ekman"][0]
    down, up = w < 0, w > 0
    assert down.any() and up.any()
    np.testing.assert_allclose(dts[down], 0, atol=1e-15)
    expected = w * (td - ts) / (P.sea_water_density * P.mixed_layer_depth)
    np.testing.assert_allclose(dts[up], expected[up], rtol=1e-12)


def test_gm_is_downgradient_diffusion_when_uncapped():
    grid = _grid()
    shape = grid.area.shape
    phi = _phi(grid)
    ts = 290 + 0.5 * np.sin(phi)
    td = ts - 2 - 1.0 * np.cos(phi)**2
    out = transport_tendencies(ts, td, np.zeros(shape), np.zeros(shape), grid, P)
    dts, dtd = out["gent_mcwilliams"]
    rho, hs, hd = P.sea_water_density, P.mixed_layer_depth, P.deep_layer_depth
    row_heat = np.sum(grid.area * rho * (hs * dts + hd * dtd), axis=1)
    f_k = -np.cumsum(row_heat)[:-1]          # across interior faces 1..nlat-1
    tbar = 0.5 * (ts + td)
    k = np.arange(1, shape[0])
    expected = np.sum(-rho * P.gm_diffusivity * P.gm_vertical_scale
                      * (tbar[k] - tbar[k - 1]) / grid.dy_m[k, None]
                      * grid.len_m[k, None], axis=1)
    # the cap is not reached
    slope = np.abs((tbar[k] - tbar[k - 1]) / grid.dy_m[k, None]
                   * P.gm_vertical_scale / 2.0)
    assert slope.max() < P.gm_max_slope
    np.testing.assert_allclose(f_k, expected, rtol=1e-12)


def test_gm_slope_cap():
    grid = _grid()
    shape = grid.area.shape
    ts = np.full(shape, 290.0)
    ts[8:] += 20.0
    td = ts - 1.0
    m = gm_mass_flux(ts, td, grid, P)
    np.testing.assert_allclose(
        np.abs(m[8]), P.sea_water_density * P.gm_diffusivity * 2e-3, rtol=1e-12)
    m[8] = 0
    np.testing.assert_allclose(m, 0, atol=0)


def test_regular_grid_with_equator_row():
    grid = _grid(nx=16, ny=9, latitude_grid="regular")
    assert np.any(grid.lat == 0)
    shape = grid.area.shape
    ts, td = _default_temps(grid)
    phi = _phi(grid)
    tx, ty = -0.07 * np.cos(3 * phi), 0.02 * np.sin(phi)
    for p in (P, P._replace(sverdrup=False)):
        for arr in wind_mass_fluxes(tx, ty, grid, p):
            assert np.all(np.isfinite(arr))
        assert np.all(np.isfinite(gm_mass_flux(ts, td, grid, p)))
        out = transport_tendencies(ts, td, tx, ty, grid, p)
        for t in _all_tendencies(out) + [out["upward_mass_flux"]]:
            assert np.all(np.isfinite(t))


def test_land_cells_unchanged_and_faces_closed():
    grid = _grid(land=True)
    shape = grid.area.shape
    ts, td = _default_temps(grid)
    rng = np.random.default_rng(2)
    tx, ty = 0.1 * rng.standard_normal(shape), 0.1 * rng.standard_normal(shape)
    land = grid.sea == 0
    assert land.sum() == 9
    out = transport_tendencies(ts, td, tx, ty, grid, P)
    for t in _all_tendencies(out) + [out["upward_mass_flux"]]:
        assert np.all(np.isfinite(t))
        assert np.all(t[land] == 0)
    m_m, m_z = wind_mass_fluxes(tx, ty, grid, P)
    m_gm = gm_mass_flux(ts, td, grid, P)
    closed_m = grid.open_m == 0
    assert np.all(m_m[closed_m] == 0) and np.all(m_gm[closed_m] == 0)
    assert np.all(m_z[grid.open_z == 0] == 0)
    # faces touching land are among the closed ones
    land_m = np.zeros(closed_m.shape, bool)
    land_m[:-1] |= land
    land_m[1:] |= land
    assert np.all(closed_m[land_m])


def test_meridional_flux_uses_area_weighted_stress_and_curl_term():
    grid = _grid()
    shape = grid.area.shape
    rng = np.random.default_rng(3)
    tx, ty = 0.1 * rng.standard_normal(shape), 0.1 * rng.standard_normal(shape)
    m_m, _ = wind_mass_fluxes(tx, ty, grid, P)
    eps = P.ekman_friction
    for k, i in [(1, 0), (4, 7), (8, 15), (9, 3), (12, 30), (15, 21)]:
        a_s, a_n = grid.area[k - 1, i], grid.area[k, i]
        txb = (a_s * tx[k - 1, i] + a_n * tx[k, i]) / (a_s + a_n)
        tyb = (a_s * ty[k - 1, i] + a_n * ty[k, i]) / (a_s + a_n)
        f = grid.f_m[k]
        # Same sign convention as the kernel: f = 0 (the equator face) counts
        # as positive, so fs stays finite and (1 - w) * (-txb / fs) is 0, not nan.
        fs = (1.0 if f >= 0 else -1.0) * max(abs(f), eps / 100)
        w = np.exp(-(f / eps)**2)
        expected = ((1 - w) * (-txb / fs) + w * tyb / eps
                    - w * (tx[k, i] - tx[k - 1, i]) / (grid.dy_m[k] * grid.beta_m[k]))
        np.testing.assert_allclose(m_m[k, i], expected, rtol=1e-12)


def test_mass_fluxes_go_through_whole_faces_and_return_in_the_deep_layer():
    grid = _grid(land=True)
    rng = np.random.default_rng(4)
    ts, td = _default_temps(grid)
    north, east = wind_mass_fluxes(*(0.1 * rng.standard_normal((2, *ts.shape))), grid, P)
    flux_x, flux_y = mass_fluxes(ts, td, (north, east), grid, P)
    assert flux_x.shape == (2, 2, 16, 32) and flux_y.shape == (2, 2, 17, 32)
    np.testing.assert_array_equal(flux_x[0, 0], east * grid.len_z[:, None])
    np.testing.assert_array_equal(flux_y[0, 0], north * grid.len_m[:, None])
    np.testing.assert_array_equal(flux_y[1, 0], gm_mass_flux(ts, td, grid, P) * grid.len_m[:, None])
    assert not flux_x[1].any()
    for flux in (flux_x, flux_y):
        np.testing.assert_array_equal(flux[:, 1], -flux[:, 0])


def test_a_process_that_is_off_moves_no_mass():
    grid = _grid()
    ts, td = _default_temps(grid)
    wind = (np.ones((17, 32)), np.ones((16, 32)))
    flux_x, flux_y = mass_fluxes(ts, td, None, grid, P)
    assert not flux_x.any() and not flux_y[0].any() and flux_y[1].any()
    assert not mass_fluxes(ts, td, wind, grid, P._replace(gent_mcwilliams=False))[1][1].any()
