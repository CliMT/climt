"""The currents of the Codron mixed layer: their limits, and what must not break them."""
import math

import numpy as np
import pytest
from climt import get_grid

from climt._components.codron_ocean import currents
from climt._components.codron_ocean.geometry import build_ocean_grid
from climt._components.codron_ocean.kernels import OceanParameters, ocean_step, wind_mass_fluxes

DAY = 86400.0
EARTH = (6.371e6, 7.292e-5)
TRAPPIST_1E = (5.804e6, 2 * math.pi / (6.1 * DAY))
CURRENTS_ONLY = dict(shallow_water=True, gent_mcwilliams=False, diffusion=False, convective_adjustment=False)
LINEAR = dict(CURRENTS_ONLY, momentum_advection=False, current_viscosity=0.0)


def _grid(nlat, planet=EARTH, land=False, latitudes=None):
    nlon = 2 * nlat
    if latitudes is None:
        latitudes = np.asarray(get_grid(nx=nlon, ny=nlat)["latitude"].values)[:, 0]
    lat, lon = np.meshgrid(latitudes, np.arange(nlon) * 360.0 / nlon, indexing="ij")
    area_type = np.full(lat.shape, "sea", dtype=object)
    if land:
        area_type[nlat // 4:3 * nlat // 4, nlon // 3:nlon // 2] = "land"
    return build_ocean_grid(lat, lon, area_type, *planet)


def _angles(grid):
    nlon = grid.sea.shape[1]
    return np.meshgrid(grid.lat, 2 * np.pi * np.arange(nlon) / nlon, indexing="ij")


def _forcing(grid, tau_x=0.0, tau_y=0.0):
    zero = np.zeros(grid.sea.shape)
    return {"net_downward_heat_flux": zero, "tau_x": zero + tau_x, "tau_y": zero + tau_y}


def _rest(grid):
    return np.zeros_like(grid.open_z), np.zeros_like(grid.open_m)


def _heat(ts, td, grid, params):
    column = params.mixed_layer_depth * ts + params.deep_layer_depth * td
    return np.sum(grid.area * np.where(grid.sea > 0, column, 0.0))


def _error_against_codron(nlat):
    """Largest difference from Codron's Eq. 3 over the largest flux, 60 days from rest without pressure."""
    grid = _grid(nlat, TRAPPIST_1E)
    phi, lam = _angles(grid)
    tau_x, tau_y = 0.05 * np.cos(phi) * (1 + 0.3 * np.cos(lam)), 0.03 * np.sin(2 * phi) * np.cos(lam)
    params = OceanParameters(thermal_expansion=0.0, current_friction=1e-5, sverdrup=False, **LINEAR)
    ts, td = np.full(phi.shape, 290.0), np.full(phi.shape, 280.0)
    _, _, out = ocean_step(ts, td, _forcing(grid, tau_x, tau_y), grid, params, 60 * DAY, currents=_rest(grid))
    east, north = out["currents"]
    codron_north, codron_east = wind_mass_fluxes(tau_x, tau_y, grid, params)
    largest = max(np.abs(codron_north).max(), np.abs(codron_east).max())
    return max(np.abs(north - codron_north).max(), np.abs(east - codron_east).max()) / largest


def test_without_pressure_the_steady_current_is_codrons_eq_3():
    coarse, fine = _error_against_codron(32), _error_against_codron(64)
    assert fine < 0.02
    assert fine < 0.6 * coarse


def test_rotation_does_no_work():
    grid = _grid(32, land=True)
    rng = np.random.default_rng(0)
    m_x = rng.standard_normal(grid.open_z.shape) * grid.open_z
    m_y = rng.standard_normal(grid.open_m.shape) * grid.open_m
    a_y = (grid.len_m * grid.dy_m)[:, None]
    zonal = grid.area * m_x * currents.rotate_zonal(m_y, grid)
    meridional = a_y * m_y * currents.rotate_meridional(m_x, grid)
    assert abs(zonal.sum() - meridional.sum()) < 1e-12 * np.abs(zonal).sum()


def test_gravest_wave_has_the_speed_of_theory():
    grid = _grid(16, (EARTH[0], 0.0))
    phi, lam = _angles(grid)
    shape = np.cos(phi) * np.cos(lam)
    params = OceanParameters(current_friction=0.0, **LINEAR)
    ts, td, m = np.full(phi.shape, 290.0), 280.0 + 1e-3 * shape, _rest(grid)
    speed = math.sqrt(params.gravity * params.thermal_expansion * 10.0 * params.mixed_layer_depth / 2)
    half_period = math.pi * EARTH[0] / (math.sqrt(2) * speed)
    series = []
    for _ in range(int(1.7 * half_period / DAY)):
        ts, td, out = ocean_step(ts, td, _forcing(grid), grid, params, DAY, currents=m)
        m = out["currents"]
        series.append(np.sum(grid.area * shape * currents.pressure(np.stack([ts, td]), params)))
    turns = np.flatnonzero(np.diff(np.sign(series)))
    assert len(turns) == 2
    assert (turns[1] - turns[0]) * DAY == pytest.approx(half_period, rel=0.10)


def test_random_wind_and_a_continent_stay_bounded_and_keep_heat():
    grid = _grid(32, land=True)
    phi, _ = _angles(grid)
    rng = np.random.default_rng(1)
    params = OceanParameters(**CURRENTS_ONLY)
    ts, td, m = 275 + 25 * np.cos(phi)**2, np.full(phi.shape, 275.0), _rest(grid)
    before = _heat(ts, td, grid, params)
    tau = 0.2 * rng.standard_normal((2,) + phi.shape)
    for _ in range(9):
        ts, td, out = ocean_step(ts, td, _forcing(grid, *tau), grid, params, 10 * DAY, currents=m)
        m = out["currents"]
    sea = grid.sea > 0
    assert 200 < ts[sea].min() and ts[sea].max() < 350
    assert max(np.abs(x).max() for x in m) / (params.sea_water_density * params.mixed_layer_depth) < 20  # m s^-1
    assert abs(_heat(ts, td, grid, params) / before - 1) < 1e-12


def test_nan_on_land_does_not_reach_the_sea():
    grid = _grid(16, land=True)
    phi, lam = _angles(grid)
    params = OceanParameters(shallow_water=True)
    sea = grid.sea > 0

    def run(on_land):
        ts, td, tau_x, tau_y = (np.where(sea, x, on_land) for x in (
            290 + 5 * np.cos(lam), 280 + np.sin(phi), 0.1 * np.cos(phi), 0.05 * np.sin(lam)))
        ts, td, out = ocean_step(ts, td, _forcing(grid, tau_x, tau_y), grid, params, 5 * DAY, currents=_rest(grid))
        return ts[sea], td[sea], *out["currents"]

    for with_nan, with_number in zip(run(np.nan), run(300.0)):
        np.testing.assert_array_equal(with_nan, with_number)


def test_rows_on_the_poles_run():
    grid = _grid(17, latitudes=np.linspace(-90, 90, 17))
    phi, lam = _angles(grid)
    params = OceanParameters(**CURRENTS_ONLY)
    ts, td = 290 + 5 * np.cos(lam), np.full(phi.shape, 280.0)
    ts, td, out = ocean_step(ts, td, _forcing(grid, 0.1), grid, params, 10 * 3600.0, currents=_rest(grid))
    assert all(np.isfinite(x).all() for x in (ts, td, *out["currents"]))
    assert max(np.abs(x).max() for x in out["currents"]) / (params.sea_water_density * params.mixed_layer_depth) < 1.0
    assert currents.max_stable_substep(grid, params) > 60.0


@pytest.mark.parametrize("planet", [EARTH, (EARTH[0], 0.0)], ids=["rotating", "not rotating"])
def test_max_stable_substep_is_a_limit(planet):
    grid = _grid(32, planet)
    params = OceanParameters(current_friction=0.0, **LINEAR)
    noise = 1e-6 * np.random.default_rng(2).standard_normal((2,) + grid.sea.shape)

    def largest(dt, steps):
        ts, td = 310.0 + noise[0], 270.0 + noise[1]
        with np.errstate(all="ignore"):
            _, _, out = ocean_step(ts, td, _forcing(grid), grid, params._replace(substep_seconds=dt), steps * dt,
                                   currents=_rest(grid))
        return max(np.abs(x).max() for x in out["currents"])

    limit = currents.max_stable_substep(grid, params, temperature_difference=40.0)
    early = largest(limit, 20)
    assert largest(limit, 2000) < 10 * early
    try:
        grown = largest(1.5 * limit, 300)
    except ValueError as blown_up:  # climt-fv refuses fluxes that are not finite
        assert "finite" in str(blown_up)
    else:
        assert not grown < 1e3 * early


def test_max_stable_substep_counts_the_current_and_the_viscosity():
    grid = _grid(32)
    linear = OceanParameters(**LINEAR)

    def limit(largest_current=3.0, **changes):
        return currents.max_stable_substep(grid, linear._replace(**changes), largest_current=largest_current)

    assert limit(largest_current=30.0) == limit()  # nothing carries momentum
    assert limit(momentum_advection=True, largest_current=30.0) < limit(momentum_advection=True) < limit()
    assert limit(current_viscosity=1e5) < limit()
