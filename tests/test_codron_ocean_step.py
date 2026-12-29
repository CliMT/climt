import numpy as np
import pytest
from climt import get_grid
from climt_fv.layers import max_stable_dt
from sympl import get_constant

from climt._components.codron_ocean import kernels
from climt._components.codron_ocean.geometry import build_ocean_grid
from climt._components.codron_ocean.kernels import (
    OceanParameters, conductances, convective_adjustment, diffusion_rates, ocean_step)
from tests.golden import make_codron_ocean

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
    dts, dtd = diffusion_rates(np.stack([ts, td]), conductances(grid, P), grid)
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
    dt = 3 * 3600.0
    ts1, td1, diag = ocean_step(ts, td, forcing, grid, P, dt)
    assert np.any(flip & (grid.sea > 0))
    rho, c = P.sea_water_density, P.sea_water_heat_capacity
    hs, hd = P.mixed_layer_depth, P.deep_layer_depth
    lhs = np.sum(grid.area * rho * c * (hs * (ts1 - ts) + hd * (td1 - td)))
    rhs = dt * np.sum(grid.area * grid.sea * forcing["net_downward_heat_flux"])
    # Each delta-T is a difference of ~280 K values, so the round-off scale is
    # eps * sum(A rho c (Hs|Ts| + Hd|Td|)), not the (near-zero) net flux; an
    # rtol of 1e-12 against dt*sum(A F) is unreachable for zero-mean F. This
    # bound still catches a single-face heat leak by ~5 orders of magnitude.
    scale = np.sum(grid.area * rho * c * (hs * np.abs(ts) + hd * np.abs(td)))
    assert abs(lhs - rhs) <= 1e-15 * scale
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
    real = kernels.diffusion_rates

    def counted(*a, **k):
        calls.append(1)
        return real(*a, **k)

    monkeypatch.setattr(kernels, "diffusion_rates", counted)
    p = P._replace(**{**OFF, "diffusion": True})
    zero = np.zeros(shape)
    forcing = {"net_downward_heat_flux": zero, "tau_x": zero, "tau_y": zero}

    def anomaly(t):
        return np.max(np.abs(t - t.mean(axis=1, keepdims=True)))

    prev = anomaly(ts)
    prev_d = anomaly(td)
    for step in range(10):
        ts, td, _ = ocean_step(ts, td, forcing, grid, p, 86400.0)
        if step == 0:
            assert len(calls) == 24
        assert np.all(np.isfinite(ts)) and np.all(np.isfinite(td))
        a = anomaly(ts)
        assert a <= prev
        prev = a
        b = anomaly(td)
        assert b <= prev_d
        prev_d = b


def test_diagnostics_close_the_column_budget():
    grid = _grid(land=True)
    rng = np.random.default_rng(4)
    shape = grid.area.shape
    ts = 280 + 20 * rng.random(shape)
    td = ts - 0.5 - 10 * rng.random(shape)
    forcing = _forcing(shape, rng)
    dt = 3 * 3600.0
    p = P._replace(convective_adjustment=False)
    ts1, td1, diag = ocean_step(ts, td, forcing, grid, p, dt)
    rho, c = P.sea_water_density, P.sea_water_heat_capacity
    hs, hd = P.mixed_layer_depth, P.deep_layer_depth
    lhs = rho * c * (hs * (ts1 - ts) + hd * (td1 - td)) / dt
    rhs = (diag["ekman"] + diag["gent_mcwilliams"] + diag["diffusion"]
           + grid.sea * forcing["net_downward_heat_flux"])
    # Round-off scale: eps * rho c (Hs + Hd) * 300 K / dt ~ 3e-9 W m^-2 per
    # operation; a few dozen operations per step give ~1e-7. A wrong factor
    # (missing /n, missing rho c, sub*dts) is off by O(1) of ~1e3 W m^-2.
    np.testing.assert_allclose(lhs, rhs, rtol=0, atol=1e-6)
    assert np.max(np.abs(diag["ekman"])) > 1.0


def test_upward_mass_flux_single_substep():
    grid = _grid(land=True)
    rng = np.random.default_rng(5)
    shape = grid.area.shape
    ts = 280 + 20 * rng.random(shape)
    td = ts - 0.5 - 10 * rng.random(shape)
    forcing = _forcing(shape, rng)
    _, _, diag = ocean_step(ts, td, forcing, grid, P, P.substep_seconds)
    wind = kernels.wind_mass_fluxes(forcing["tau_x"], forcing["tau_y"], grid, P)
    _, upward = kernels.transport_rates(np.stack([ts, td]), wind, grid, P)
    np.testing.assert_allclose(diag["upward_mass_flux"], upward, rtol=1e-14, atol=0)


def test_non_finite_land_values_do_not_leak():
    grid = _grid(land=True)
    rng = np.random.default_rng(7)
    shape = grid.area.shape
    land = grid.sea == 0
    ts = 285 + 10 * rng.random(shape)
    td = 275 + 5 * rng.random(shape)
    forcing = _forcing(shape, rng)
    ref = ocean_step(ts, td, forcing, grid, P, 6 * 3600.0)
    bad = {}
    for k, v in (("ts", ts), ("td", td), *forcing.items()):
        v = v.copy()
        vals = v[land]
        vals[::2] = np.nan
        vals[1::2] = np.inf
        v[land] = vals
        bad[k] = v
    bad_forcing = {k: bad[k] for k in forcing}
    out = ocean_step(bad["ts"], bad["td"], bad_forcing, grid, P, 6 * 3600.0)
    sea = grid.sea > 0
    for r, o in zip(ref[:2], out[:2]):
        assert np.all(np.isfinite(o[sea]))
        np.testing.assert_array_equal(o[sea], r[sea])
    for k in ref[2]:
        assert np.all(np.isfinite(out[2][k][sea])), k
        np.testing.assert_array_equal(out[2][k][sea], ref[2][k][sea])
    np.testing.assert_array_equal(out[0][land], bad["ts"][land])
    np.testing.assert_array_equal(out[1][land], bad["td"][land])


def _longest_substep(grid, params):
    return max_stable_dt(grid.area, *conductances(grid, params))


def test_max_stable_substep_bounds():
    assert _longest_substep(_grid(128, 62), P) >= 3600.0
    assert _longest_substep(_grid(192, 94), P) >= 3600.0
    assert _longest_substep(_grid(256, 128), P) < 3600.0


def _grid_with_rows_on_the_poles(land_on="both"):
    lat = np.arange(-90.0, 91.0, 10.0)
    lat, lon = np.meshgrid(lat, np.arange(0.0, 360.0, 22.5), indexing="ij")
    area_type = np.full(lat.shape, "sea", dtype=object)
    area_type[0] = "land"
    if land_on == "both":
        area_type[-1] = "land"
    return build_ocean_grid(lat, lon, area_type, A, OMEGA)


@pytest.mark.filterwarnings("error")
@pytest.mark.parametrize("path", ["numpy", pytest.param("jax", marks=pytest.mark.jax)])
def test_rows_on_the_poles_run_if_they_are_land(path):
    """The length of the polar faces and the distance across them are both 0."""
    convert = np.asarray
    if path == "jax":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
        convert = jax.numpy.asarray
    grid = _grid_with_rows_on_the_poles()
    # The value of the ocean's own kernels, before climt-fv moved the heat.
    np.testing.assert_allclose(_longest_substep(grid, P), 42312750.09103, rtol=1e-12)
    rng = np.random.default_rng(8)
    ts = 285 + 10 * rng.random(grid.area.shape)
    forcing = {name: convert(x) for name, x in _forcing(ts.shape, rng).items()}
    ts1, td1, diag = ocean_step(convert(ts), convert(ts - 5), forcing, grid, P, 6 * 3600.0)
    for x in (ts1, td1, *diag.values()):
        assert np.all(np.isfinite(np.asarray(x)))
    assert np.abs(np.asarray(diag["diffusion"])).max() > 0


def test_sea_on_a_pole_allows_no_useful_substep():
    assert _longest_substep(_grid_with_rows_on_the_poles(land_on="south"), P) < 1e-6


def test_max_stable_substep_no_open_faces():
    g = _grid()
    g = g._replace(open_m=np.zeros_like(g.open_m), open_z=np.zeros_like(g.open_z))
    assert _longest_substep(g, P) == np.inf


def test_max_stable_substep_is_stable_on_polar_checkerboard():
    grid = _grid(256, 128)
    bound = _longest_substep(grid, P)
    dt = 0.99 * bound
    p = P._replace(**{**OFF, "diffusion": True}, substep_seconds=dt)
    shape = grid.area.shape
    anom = np.zeros(shape)
    anom[:3] = _checker((3, shape[1]))
    anom[-3:] = _checker((3, shape[1]))
    zero = np.zeros(shape)
    ts1, td1, _ = ocean_step(290 + anom, 280 + anom,
                             {"net_downward_heat_flux": zero, "tau_x": zero,
                              "tau_y": zero}, grid, p, dt)
    assert np.max(np.abs(ts1 - 290)) <= 1.0
    assert np.max(np.abs(td1 - 280)) <= 1.0


with np.load(make_codron_ocean.FILE) as _data:
    GOLDEN = {key: _data[key] for key in _data.files}


@pytest.mark.parametrize("path", ["numpy", pytest.param("jax", marks=pytest.mark.jax)])
@pytest.mark.parametrize("case", make_codron_ocean.CASES)
def test_a_day_is_that_of_the_ocean_before_climt_fv(case, path):
    convert = np.asarray
    if path == "jax":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
        convert = jax.numpy.asarray
    given = {key[3:]: value for key, value in GOLDEN.items() if key.startswith("in.")}
    out = make_codron_ocean.run(given, case, convert)
    assert {f"{case}.{name}" for name in out} == {key for key in GOLDEN if key.startswith(case + ".")}
    for name, value in out.items():
        old = GOLDEN[f"{case}.{name}"]
        assert isinstance(value, np.ndarray) is (path == "numpy")
        np.testing.assert_allclose(value, old, rtol=1e-12, atol=1e-12 * np.max(np.abs(old)), err_msg=name)
