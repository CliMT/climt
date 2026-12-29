"""The currents of the Codron mixed layer carry their own momentum."""
import numpy as np
import pytest

from climt._components.codron_ocean import currents
from climt._components.codron_ocean.kernels import OceanParameters, ocean_step
from tests.codron_basin import basin, spin_up
from tests.test_codron_currents import CURRENTS_ONLY, DAY, EARTH, _angles, _forcing, _grid, _rest

RADIUS = EARTH[0]
INVISCID = OceanParameters(current_viscosity=0.0, **CURRENTS_ONLY)
VISCOUS = OceanParameters(momentum_advection=False, **CURRENTS_ONLY)


def _random_currents(grid):
    rng = np.random.default_rng(0)
    return (rng.standard_normal(grid.open_z.shape) * grid.open_z, rng.standard_normal(grid.open_m.shape) * grid.open_m)


def _work(u, v, du, dv, grid):
    """The terms of the energy change, with each face's own area."""
    return ((grid.dx_z * grid.len_z)[:, None] * u * du, (grid.dy_m * grid.len_m)[:, None] * v * dv)


def _face_latitudes(grid):
    return np.concatenate([[-np.pi / 2], np.arcsin(grid.f_m[1:-1] / (2 * EARTH[1])), [np.pi / 2]])


def test_vorticity_flux_does_no_work():
    grid = _grid(32, land=True)
    u, v = _random_currents(grid)
    flux = currents.vorticity_flux(u, v, currents.corner_vorticity(u, v, grid), grid)
    zonal, meridional = _work(u, v, *flux, grid)
    assert np.abs(zonal).sum() > 0
    assert abs(zonal.sum() + meridional.sum()) < 1e-12 * np.abs(zonal).sum()


def test_solid_body_flow_feels_its_curvature():
    def error(nlat):
        grid = _grid(nlat)
        phi, _ = _angles(grid)
        du, dv = currents.advection(np.cos(phi), np.zeros_like(grid.open_m), grid, INVISCID)
        assert np.abs(du).max() < 1e-20
        lat = _face_latitudes(grid)
        exact = -np.cos(lat) * np.sin(lat) / RADIUS  # -u^2 tan(phi) / a
        near = np.abs(lat) < np.radians(80)
        return np.abs(dv - exact[:, None])[near].max() / np.abs(exact).max()

    fine = error(64)
    assert fine < 0.004
    assert error(128) < 0.35 * fine


def test_water_that_rises_brings_no_momentum():
    # Angular momentum changes only by what sinks out of the layer.
    grid = _grid(64)
    phi, lam = _angles(grid)
    nlon = lam.shape[1]
    west = lam - np.pi / nlon
    lat = _face_latitudes(grid)[:, None]
    u = np.cos(phi) - np.cos(phi)**2 * np.sin(west)
    v = -3 * np.cos(lat)**2 * np.sin(lat) * np.cos(lam[:1])
    du, _ = currents.advection(u, v, grid, INVISCID)
    divergence = currents.divergence(u, v, grid)
    at_centre = 0.5 * (u + np.roll(u, -1, axis=1))
    sinks = np.sum(grid.area * np.cos(phi) * np.maximum(-divergence, 0) * at_centre)
    assert sinks > 0
    assert np.sum(grid.area * np.cos(phi) * du) == pytest.approx(-sinks, rel=0.01)


def test_viscosity_removes_energy():
    grid = _grid(32, land=True)
    u, v = _random_currents(grid)
    zonal, meridional = _work(u, v, *currents.advection(u, v, grid, VISCOUS), grid)
    assert zonal.sum() + meridional.sum() < 0


def test_viscosity_nearly_leaves_solid_body_rotation_alone():
    # The operator lacks the sphere's 2A/a^2, so solid-body flow decays at that rate: 300 years here.
    grid = _grid(64)
    phi, _ = _angles(grid)
    du, dv = currents.advection(np.cos(phi), np.zeros_like(grid.open_m), grid, VISCOUS)
    near = np.abs(grid.lat) < np.radians(80)
    np.testing.assert_allclose(du[near], (-2 * VISCOUS.current_viscosity / RADIUS**2 * np.cos(phi))[near], rtol=0.02)
    assert np.abs(dv).max() < 1e-20


def test_nothing_crosses_or_pulls_at_a_coast():
    grid = _grid(32, land=True)
    u, v = _random_currents(grid)
    du, dv = currents.advection(u, v, grid, OceanParameters(**CURRENTS_ONLY))
    assert np.all(du[grid.open_z == 0] == 0) and np.all(dv[grid.open_m == 0] == 0)
    west = np.roll(grid.sea, 1, axis=1)
    open_sea = grid.sea[1:] * grid.sea[:-1] * west[1:] * west[:-1] > 0
    vorticity = currents.corner_vorticity(u, v, grid)
    assert np.all(vorticity[1:-1][~open_sea] == 0) and np.all(vorticity[1:-1][open_sea] != 0)
    assert np.all(vorticity[[0, -1]] == 0)


def test_advection_changes_a_strong_current_and_not_a_weak_one():
    grid = _grid(16, land=True)
    phi, _ = _angles(grid)

    def change(stress):
        outs = []
        for on in (True, False):
            params = OceanParameters(momentum_advection=on, **CURRENTS_ONLY)
            ts, td = np.full(phi.shape, 290.0), np.full(phi.shape, 280.0)
            _, _, out = ocean_step(ts, td, _forcing(grid, stress * np.cos(phi)), grid, params, 30 * DAY,
                                   currents=_rest(grid))
            outs.append(out["currents"][0])
        return np.abs(outs[0] - outs[1]).max() / np.abs(outs[1]).max()

    assert change(0.2) > 0.01
    assert change(2e-5) < 1e-4


def test_a_weak_gyre_does_not_notice_advection():
    b = basin(friction=1e-5)
    linear = spin_up(b, years=3).north[-1]
    full = b._replace(params=b.params._replace(momentum_advection=True, current_viscosity=2000.0))
    carried = spin_up(full, years=3).north[-1]
    assert not np.array_equal(carried, linear)
    assert np.sqrt(np.mean((carried - linear)**2) / np.mean(linear**2)) < 0.02
