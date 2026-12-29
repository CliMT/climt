"""``PressureLevels``, ``GlobalMean`` and ``ZonalMean`` on their own."""
import warnings

import numpy as np
import pytest

import climt
from climt._core.compile import ArraySpec
from climt.io.steps import GlobalMean, PressureLevels, ZonalMean

GRID = climt.get_grid(nx=4, ny=3, nz=10)
DIMS = ("mid_levels", "lat", "lon")
SPEC = ArraySpec("K", DIMS, (10, 3, 4))
SPECS = {"air_pressure": ArraySpec("Pa", DIMS, (10, 3, 4)),
         "latitude": ArraySpec("degrees_north", ("lat", "lon"), (3, 4))}


def _resolve(xp):
    if xp == "jnp":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
        import jax.numpy as jnp
        return jnp
    return xp


XPS = [np, pytest.param("jnp", marks=pytest.mark.jax)]


@pytest.mark.parametrize("xp", XPS)
def test_pressure_levels_exact_for_log_linear_field(xp):
    xp = _resolve(xp)
    p = GRID["air_pressure"].values
    field = 3.0 * np.log(p) + 1.0
    levels = PressureLevels([85000.0, 30000.0])
    out, spec = levels.transform(xp.asarray(field), SPEC, {"air_pressure": xp.asarray(p)},
                                 SPECS, xp)
    expected = 3.0 * np.log([[[85000.0]], [[30000.0]]]) + 1.0 + 0 * field[:2]
    np.testing.assert_allclose(np.asarray(out), expected, rtol=1e-12)
    assert spec.dims == ("plev", "lat", "lon") and spec.shape == (2, 3, 4)
    np.testing.assert_array_equal(levels.coords()["plev"], [85000.0, 30000.0])


def test_pressure_levels_nan_outside_column():
    p = GRID["air_pressure"].values
    out, _ = PressureLevels([120000.0, 1.0]).transform(p, SPEC, {"air_pressure": p}, SPECS, np)
    assert np.isnan(out).all() and out.shape == (2, 3, 4)


def test_pressure_levels_increasing_pressure_and_binding():
    p = GRID["air_pressure"].values[::-1]
    field = np.log(p)
    levels = PressureLevels([50000.0])
    levels.bind(p)
    out, _ = levels.transform(field, SPEC, {"air_pressure": p}, SPECS, np)
    np.testing.assert_allclose(out, np.log(50000.0), rtol=1e-12)


def test_pressure_levels_non_monotonic_raises():
    p = GRID["air_pressure"].values.copy()
    p[3, 1, 2], p[4, 1, 2] = p[4, 1, 2], p[3, 1, 2]
    with pytest.raises(ValueError, match="monoton"):
        PressureLevels([50000.0]).bind(p)


def test_global_mean_is_area_weighted():
    lat = np.array([[-60.0] * 4, [0.0] * 4, [60.0] * 4])
    field = np.zeros((3, 4))
    field[1] = 1.0
    spec = ArraySpec("K", ("lat", "lon"), (3, 4))
    specs = {"latitude": ArraySpec("degrees_north", ("lat", "lon"), (3, 4))}
    out, ospec = GlobalMean().transform(field, spec, {"latitude": lat}, specs, np)
    w = np.cos(np.deg2rad([-60.0, 0.0, 60.0]))
    np.testing.assert_allclose(out, w[1] / w.sum(), rtol=1e-14)
    assert ospec.dims == () and GlobalMean().cell_methods() == "area: mean"
    lat1 = np.array([-60.0, 0.0, 60.0])
    out1, _ = GlobalMean().transform(field, spec, {"latitude": lat1},
                                     {"latitude": ArraySpec("degrees_north", ("lat",), (3,))}, np)
    np.testing.assert_allclose(out1, w[1] / w.sum(), rtol=1e-14)


def test_global_mean_with_level_axis():
    lat = GRID["latitude"].values
    out, ospec = GlobalMean().transform(np.ones((10, 3, 4)), SPEC, {"latitude": lat}, SPECS, np)
    np.testing.assert_allclose(out, np.ones(10))
    assert ospec.dims == ("mid_levels",) and ospec.shape == (10,)


def test_zonal_mean_ignores_nan_only_when_asked():
    field = np.arange(12.0).reshape(3, 4)
    field[1, 2] = np.nan
    spec = ArraySpec("K", ("lat", "lon"), (3, 4))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out, ospec = ZonalMean().transform(field, spec, {}, {}, np, skip_nan=True)
        allnan, _ = ZonalMean().transform(np.full((3, 4), np.nan), spec, {}, {}, np,
                                          skip_nan=True)
        plain, _ = ZonalMean().transform(field, spec, {}, {}, np)
    np.testing.assert_allclose(out, [1.5, (4 + 5 + 7) / 3, 9.5])
    np.testing.assert_allclose(plain, [1.5, np.nan, 9.5])
    assert np.isnan(allnan).all()
    assert ospec.dims == ("lat",) and ZonalMean().cell_methods() == "longitude: mean"


@pytest.mark.jax
def test_numpy_and_jax_agree():
    jnp = _resolve("jnp")
    p = GRID["air_pressure"].values
    lat = GRID["latitude"].values
    f = np.random.default_rng(0).normal(280, 5, p.shape)
    f[2, 0, 1] = np.nan
    for t in (PressureLevels([85000.0, 30000.0, 1.0]), GlobalMean(), ZonalMean()):
        fl = {"air_pressure": p, "latitude": lat}
        a, sa = t.transform(f, SPEC, fl, SPECS, np)
        b, sb = t.transform(jnp.asarray(f), SPEC, {k: jnp.asarray(v) for k, v in fl.items()},
                            SPECS, jnp)
        np.testing.assert_allclose(np.asarray(b), a, atol=1e-13)
        assert sa == sb


@pytest.mark.parametrize("pos", [0, 1, 2])
def test_pressure_levels_level_axis_anywhere(pos):
    p = GRID["air_pressure"].values
    field = 3.0 * np.log(p) + 1.0
    base = np.moveaxis(field, 0, pos)
    pp = np.moveaxis(p, 0, pos)
    dims = ["lat", "lon"]
    dims.insert(pos, "mid_levels")
    shape = pp.shape
    spec = ArraySpec("K", tuple(dims), shape)
    specs = {"air_pressure": ArraySpec("Pa", tuple(dims), shape)}
    out, ospec = PressureLevels([85000.0, 30000.0]).transform(
        base, spec, {"air_pressure": pp}, specs, np)
    assert ospec.dims == tuple("plev" if d == "mid_levels" else d for d in dims)
    assert out.shape == ospec.shape
    ref = 3.0 * np.log([85000.0, 30000.0]).reshape(2, 1, 1) + 1.0 + 0 * field[:2]
    np.testing.assert_allclose(out, np.moveaxis(ref, 0, pos), rtol=1e-12)
