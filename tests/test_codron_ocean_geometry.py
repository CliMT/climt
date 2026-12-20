import numpy as np
import pytest
from climt import get_grid
from sympl import get_constant

from climt._components.codron_ocean.geometry import build_ocean_grid

A = get_constant("planetary_radius", "m")
OMEGA = get_constant("planetary_rotation_rate", "s^-1")


def _grid(nx, ny, area_type=None, **kw):
    g = get_grid(nx=nx, ny=ny, **kw)
    lat = np.asarray(g["latitude"].values)
    lon = np.asarray(g["longitude"].values)
    if area_type is None:
        area_type = np.full(lat.shape, "sea")
    return build_ocean_grid(lat, lon, area_type, A, OMEGA), lat, lon


@pytest.mark.parametrize("kw", [dict(nx=128, ny=62),
                                dict(nx=16, ny=9, latitude_grid="regular")])
def test_area_sums_to_sphere(kw):
    grid, _, _ = _grid(**kw)
    np.testing.assert_allclose(grid.area.sum(), 4 * np.pi * A**2, rtol=1e-12)


def test_gaussian_areas_match_quadrature_weights():
    grid, _, _ = _grid(128, 62)
    _, w = np.polynomial.legendre.leggauss(62)
    np.testing.assert_allclose(grid.area.sum(axis=1) / (2 * np.pi * A**2), w,
                               rtol=1e-12)


def test_polar_faces_closed():
    grid, _, _ = _grid(16, 8)
    assert np.all(grid.open_m[0] == 0)
    assert np.all(grid.open_m[-1] == 0)


def test_land_closes_faces():
    g = get_grid(nx=16, ny=8)
    lat = np.asarray(g["latitude"].values)
    lon = np.asarray(g["longitude"].values)
    at = np.full(lat.shape, "sea", dtype="S100")
    at[3, 5] = b"land"
    grid = build_ocean_grid(lat, lon, at, A, OMEGA)
    interior_m = grid.open_m[1:-1]
    assert (interior_m == 0).sum() == 2
    assert (grid.open_z == 0).sum() == 2
    assert (grid.sea == 0).sum() == 1
    for arr in grid:
        if isinstance(arr, np.ndarray):
            assert np.all(np.isfinite(arr))


def test_descending_and_ascending_give_same_geometry():
    grid, lat, lon = _grid(16, 8)
    at = np.full(lat.shape, "sea")
    rev = build_ocean_grid(lat[::-1], lon[::-1], at, A, OMEGA)
    assert grid.flipped != rev.flipped
    for name in grid._fields:
        if name == "flipped":
            continue
        np.testing.assert_array_equal(getattr(grid, name), getattr(rev, name))
