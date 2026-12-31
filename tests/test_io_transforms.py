"""``PressureLevels``, ``GlobalMean``, ``BoxMean`` and ``ZonalMean`` on their own."""
import warnings

import numpy as np
import pytest

import climt
from climt._core.compile import ArraySpec
from climt.io.steps import BoxMean, GlobalMean, PressureLevels, ZonalMean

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


# -- BoxMean ---------------------------------------------------------------------
def _box_mean(xp, box, field, lat, lon, skip_nan=False, dims=("lat", "lon"), units=None):
    """``box`` applied to ``field`` on the grid of the 1-d ``lat`` and ``lon``."""
    xp = _resolve(xp)
    lat, lon = np.asarray(lat, dtype=float), np.asarray(lon, dtype=float)
    units = units or ("degrees_north", "degrees_east")
    fields = {"latitude": xp.asarray(lat), "longitude": xp.asarray(lon)}
    specs = {"latitude": ArraySpec(units[0], ("lat",), lat.shape),
             "longitude": ArraySpec(units[1], ("lon",), lon.shape)}
    spec = ArraySpec("K", dims, np.shape(field))
    out, ospec = box.transform(xp.asarray(field), spec, fields, specs, xp, skip_nan=skip_nan)
    assert np.shape(out) == ospec.shape
    assert ospec.dims == tuple(d for d in dims if d not in ("lat", "lon"))
    return np.asarray(out)


LON = np.arange(0.0, 360.0, 10.0)       # cells 10 degrees wide, centred on 0, 10, ...
LAT = np.arange(-85.0, 90.0, 10.0)      # cells -90 to -80, -80 to -70, ...


@pytest.mark.parametrize("xp", XPS)
def test_box_mean_of_a_constant_is_the_constant(xp):
    field = np.full((2, LAT.size, LON.size), 7.0)
    box = BoxMean(lat=(12.3, 47.1), lon=(-33.0, 71.7))
    out = _box_mean(xp, box, field, LAT, LON, dims=("mid_levels", "lat", "lon"))
    np.testing.assert_allclose(out, [7.0, 7.0], rtol=1e-14)
    assert box.cell_methods() == "area: mean"
    assert box.requires == ("latitude", "longitude")


@pytest.mark.parametrize("xp", XPS)
def test_box_mean_weights_partial_cells(xp):
    # all of the cell centred on 100 E and half of its eastern neighbour, 1 and 4: 2
    field = np.full((LAT.size, LON.size), 1e6)
    field[:, 10], field[:, 11] = 1.0, 4.0
    box = BoxMean(lat=(20.0, 30.0), lon=(95.0, 110.0))
    np.testing.assert_allclose(_box_mean(xp, box, field, LAT, LON), 2.0, rtol=1e-12)
    # all of the cell from 0 to 10 N and half (in latitude) of the next
    field = np.full((LAT.size, LON.size), 1e6)
    field[9], field[10] = 1.0, 4.0
    whole = np.sin(np.deg2rad(10.0))
    half = np.sin(np.deg2rad(15.0)) - whole
    np.testing.assert_allclose(
        _box_mean(xp, BoxMean(lat=(0.0, 15.0), lon=(95.0, 110.0)), field, LAT, LON),
        (whole + 4.0 * half) / (whole + half), rtol=1e-12)
    # a box inside one cell has that cell's value
    np.testing.assert_allclose(
        _box_mean(xp, BoxMean(lat=(2.0, 3.0), lon=(98.0, 99.0)), field, LAT, LON), 1.0)


@pytest.mark.parametrize("xp", XPS)
def test_box_mean_of_the_whole_globe_uses_exact_areas(xp):
    lat = np.rad2deg(np.arcsin(np.polynomial.legendre.leggauss(48)[0]))
    lon = np.arange(95) * 360.0 / 95
    field = np.broadcast_to(np.sin(np.deg2rad(lat))[:, None] ** 2, (48, 95))
    for ends in ((0.0, 360.0), (-180.0, 180.0)):
        out = _box_mean(xp, BoxMean(lat=(-90, 90), lon=ends), field, lat, lon)
        assert out == pytest.approx(1 / 3, abs=2e-3)


@pytest.mark.parametrize("xp", XPS)
def test_box_mean_crosses_the_date_line(xp):
    field = np.random.default_rng(1).normal(280, 5, (LAT.size, LON.size))

    def mean(west, east):
        return _box_mean(xp, BoxMean(lat=(5.0, 42.0), lon=(west, east)), field, LAT, LON)

    np.testing.assert_allclose(mean(350, 10), (mean(350, 360) + mean(0, 10)) / 2, rtol=1e-13)
    np.testing.assert_allclose(mean(350, 10), mean(-10, 10), rtol=1e-13)
    np.testing.assert_allclose(mean(170, -170), mean(170, 190), rtol=1e-13)
    # longitudes from -180 to 180, on the same cells
    shift = LON.size // 2
    np.testing.assert_allclose(
        _box_mean(xp, BoxMean(lat=(5.0, 42.0), lon=(350, 10)), np.roll(field, shift, axis=1),
                  LAT, np.roll(np.where(LON >= 180, LON - 360, LON), shift)),
        mean(350, 10), rtol=1e-13)


@pytest.mark.parametrize("xp", XPS)
def test_box_mean_works_with_either_latitude_order(xp):
    field = np.random.default_rng(2).normal(280, 5, (LAT.size, LON.size))
    box = BoxMean(lat=(25, 34), lon=(70, 76))
    expected = _box_mean(xp, box, field, LAT, LON)
    np.testing.assert_allclose(_box_mean(xp, box, field[::-1], LAT[::-1], LON), expected)
    np.testing.assert_allclose(
        _box_mean(xp, box, field.T, LAT, LON, dims=("lon", "lat")), expected)
    np.testing.assert_allclose(
        _box_mean(xp, box, field, np.deg2rad(LAT), np.deg2rad(LON), units=("radians", "radians")),
        expected, rtol=1e-12)


def test_box_mean_takes_the_two_dimensional_coordinates_of_climt():
    lat, lon = GRID["latitude"], GRID["longitude"]
    field = np.arange(12.0).reshape(3, 4)
    box = BoxMean(lat=(0, 60), lon=(300, 100))
    spec = ArraySpec("K", ("lat", "lon"), (3, 4))
    specs = {"latitude": ArraySpec(lat.attrs["units"], ("lat", "lon"), (3, 4)),
             "longitude": ArraySpec(lon.attrs["units"], ("lat", "lon"), (3, 4))}
    out, _ = box.transform(field, spec, {"latitude": lat.values, "longitude": lon.values},
                           specs, np)
    np.testing.assert_allclose(
        out, _box_mean(np, box, field, lat.values[:, 0], lon.values[0]), rtol=1e-14)


@pytest.mark.parametrize("xp", XPS)
def test_box_mean_nan_propagates_unless_skipped(xp):
    field = np.full((LAT.size, LON.size), 3.0)
    box = BoxMean(lat=(20.0, 30.0), lon=(95.0, 115.0))
    field[0, 0] = np.nan           # outside the box: not read
    assert _box_mean(xp, box, field, LAT, LON) == 3.0
    field[11, 10] = np.nan
    assert np.isnan(_box_mean(xp, box, field, LAT, LON))
    assert _box_mean(xp, box, field, LAT, LON, skip_nan=True) == 3.0


def test_box_mean_refuses_an_empty_or_inverted_box():
    for bad in (dict(lat=(34, 25), lon=(70, 76)), dict(lat=(25, 25), lon=(70, 76)),
                dict(lat=(25, 34), lon=(70, 70)), dict(lat=(25, 95), lon=(70, 76)),
                dict(lat=(25, 34), lon=(0, 400)), dict(lat=(25, float("nan")), lon=(70, 76)),
                dict(lat=(25, 34), lon=(70, float("inf")))):
        with pytest.raises(ValueError, match="BoxMean"):
            BoxMean(**bad)
    with pytest.raises(ValueError, match="lon"):
        BoxMean(lat=(25, 34), lon=(70, 76)).spec(ArraySpec("K", ("lat",), (3,)))


def test_box_mean_signature_has_both_ranges():
    import climt.io

    assert climt.io.BoxMean is BoxMean
    a = BoxMean(lat=(25, 34), lon=(70, 76))
    assert a.signature() == BoxMean(lat=(25.0, 34.0), lon=(70.0, 76.0)).signature()
    assert a.signature() != BoxMean(lat=(25, 34), lon=(70, 77)).signature()
    assert a.signature() != BoxMean(lat=(24, 34), lon=(70, 76)).signature()
