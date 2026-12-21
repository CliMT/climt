import warnings

import numpy as np
import pytest

import climt
from climt._core.compile import ArraySpec
from climt.io.analysis import TimeMean, check_unique_names
from climt.io.fields import GlobalMean, PressureLevels, ZonalMean
from climt.io.schedule import Every, Monthly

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
    out, spec = levels.apply(xp.asarray(field), SPEC, {"air_pressure": xp.asarray(p)}, SPECS, xp)
    expected = 3.0 * np.log([[[85000.0]], [[30000.0]]]) + 1.0 + 0 * field[:2]
    np.testing.assert_allclose(np.asarray(out), expected, rtol=1e-12)
    assert spec.dims == ("plev", "lat", "lon") and spec.shape == (2, 3, 4)
    assert levels.label == "plev85000_30000".replace("85000", "850").replace("30000", "300")
    np.testing.assert_array_equal(levels.coords()["plev"], [85000.0, 30000.0])


def test_pressure_levels_nan_outside_column():
    p = GRID["air_pressure"].values
    out, _ = PressureLevels([120000.0, 1.0]).apply(p, SPEC, {"air_pressure": p}, SPECS, np)
    assert np.isnan(out).all() and out.shape == (2, 3, 4)


def test_pressure_levels_increasing_pressure_and_binding():
    p = GRID["air_pressure"].values[::-1]
    field = np.log(p)
    levels = PressureLevels([50000.0])
    levels.bind(p)
    out, _ = levels.apply(field, SPEC, {"air_pressure": p}, SPECS, np)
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
    out, ospec = GlobalMean().apply(field, spec, {"latitude": lat}, specs, np)
    w = np.cos(np.deg2rad([-60.0, 0.0, 60.0]))
    np.testing.assert_allclose(out, w[1] / w.sum(), rtol=1e-14)
    assert ospec.dims == () and GlobalMean().cell_methods() == "area: mean"
    lat1 = np.array([-60.0, 0.0, 60.0])
    out1, _ = GlobalMean().apply(field, spec, {"latitude": lat1},
                                 {"latitude": ArraySpec("degrees_north", ("lat",), (3,))}, np)
    np.testing.assert_allclose(out1, w[1] / w.sum(), rtol=1e-14)


def test_global_mean_with_level_axis():
    lat = GRID["latitude"].values
    out, ospec = GlobalMean().apply(np.ones((10, 3, 4)), SPEC, {"latitude": lat}, SPECS, np)
    np.testing.assert_allclose(out, np.ones(10))
    assert ospec.dims == ("mid_levels",) and ospec.shape == (10,)


def test_zonal_mean_ignores_nan_only_when_asked():
    field = np.arange(12.0).reshape(3, 4)
    field[1, 2] = np.nan
    spec = ArraySpec("K", ("lat", "lon"), (3, 4))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out, ospec = ZonalMean().apply(field, spec, {}, {}, np, skip_nan=True)
        allnan, _ = ZonalMean().apply(np.full((3, 4), np.nan), spec, {}, {}, np,
                                      skip_nan=True)
        plain, _ = ZonalMean().apply(field, spec, {}, {}, np)
    np.testing.assert_allclose(out, [1.5, (4 + 5 + 7) / 3, 9.5])
    np.testing.assert_allclose(plain, [1.5, np.nan, 9.5])
    assert np.isnan(allnan).all()
    assert ospec.dims == ("lat",) and ZonalMean().cell_methods() == "longitude: mean"


def test_signatures_carry_class_and_parameters():
    assert PressureLevels([85000.0]).signature() != PressureLevels([30000.0]).signature()
    assert ZonalMean().signature()[0] == "ZonalMean"
    a = TimeMean(["air_temperature"], emit=Every(days=1), levels=PressureLevels([85000.0]))
    b = TimeMean(["air_temperature"], emit=Every(days=1), levels=PressureLevels([30000.0]))
    assert a.signature() != b.signature()


@pytest.mark.jax
def test_numpy_and_jax_agree():
    jnp = _resolve("jnp")
    p = GRID["air_pressure"].values
    lat = GRID["latitude"].values
    f = np.random.default_rng(0).normal(280, 5, p.shape)
    f[2, 0, 1] = np.nan
    for t in (PressureLevels([85000.0, 30000.0, 1.0]), GlobalMean(), ZonalMean()):
        fl = {"air_pressure": p, "latitude": lat}
        a, sa = t.apply(f, SPEC, fl, SPECS, np)
        b, sb = t.apply(jnp.asarray(f), SPEC, {k: jnp.asarray(v) for k, v in fl.items()},
                        SPECS, jnp)
        np.testing.assert_allclose(np.asarray(b), a, atol=1e-13)
        assert sa == sb


def test_reduced_mean_gets_its_own_default_name_and_cell_methods():
    b = TimeMean(["air_temperature"], emit=Monthly(), reduce=ZonalMean())
    assert b.name == "time_mean_monthly_zonal_mean"
    assert b.cell_methods() == "time: mean longitude: mean"
    check_unique_names([TimeMean(["air_temperature"], emit=Monthly()), b])


def test_time_mean_composes_levels_reduce_accumulate():
    specs = {"air_temperature": SPEC, **SPECS}
    p = GRID["air_pressure"].values
    a = TimeMean(["air_temperature"], emit=Every(days=1),
                 levels=PressureLevels([85000.0, 30000.0]), reduce=ZonalMean())
    os_ = a.output_specs(specs)
    assert os_["air_temperature"].dims == ("plev", "lat")
    n_valid = os_["n_valid_air_temperature"]
    assert n_valid.dims == ("plev", "lat") and n_valid.shape == (2, 3)
    assert "n_valid" not in os_
    c = a.init(specs, np)
    for k in range(3):
        fields = {"air_temperature": 3.0 * np.log(p) + k, "air_pressure": p}
        c = a.update(c, fields, np)
    out, _ = a.emit(c, {}, np)
    np.testing.assert_allclose(out["air_temperature"][:, 0],
                               3.0 * np.log([85000.0, 30000.0]) + 1.0, rtol=1e-12)
    assert int(out["n_samples"]) == 3


def test_snapshot_applies_levels_and_reduce():
    from climt.io.analysis import Snapshot
    specs = {"air_temperature": SPEC, **SPECS}
    p = GRID["air_pressure"].values
    a = Snapshot(["air_temperature"], emit=Every(days=1), reduce=GlobalMean())
    c = a.init(specs, np)
    out, _ = a.emit(c, {"air_temperature": np.full(p.shape, 7.0), "latitude": GRID["latitude"].values}, np)
    np.testing.assert_allclose(out["air_temperature"], np.full(10, 7.0))
    assert a.output_specs(specs)["air_temperature"].dims == ("mid_levels",)
    assert a.cell_methods() == "area: mean"


@pytest.mark.parametrize("pos", [0, 1, 2])
def test_pressure_levels_level_axis_anywhere(pos):
    p = GRID["air_pressure"].values
    field = 3.0 * np.log(p) + 1.0
    base = np.moveaxis(field, 0, pos)
    pp = np.moveaxis(p, 0, pos)
    dims = list(("lat", "lon")); dims.insert(pos, "mid_levels")
    shape = pp.shape
    spec = ArraySpec("K", tuple(dims), shape)
    specs = {"air_pressure": ArraySpec("Pa", tuple(dims), shape)}
    out, ospec = PressureLevels([85000.0, 30000.0]).apply(base, spec, {"air_pressure": pp}, specs, np)
    assert ospec.dims == tuple("plev" if d == "mid_levels" else d for d in dims)
    assert out.shape == ospec.shape
    ref = 3.0 * np.log([85000.0, 30000.0]).reshape(2, 1, 1) + 1.0 + 0 * field[:2]
    np.testing.assert_allclose(out, np.moveaxis(ref, 0, pos), rtol=1e-12)


def _one_nan_column(value=280.0):
    p = GRID["air_pressure"].values
    t = np.full(p.shape, value)
    t[:, 1, 2] = np.nan
    return t


def test_global_mean_with_one_nan_column_is_nan():
    """Without levels= a NaN column makes the global mean NaN, every time."""
    specs = {"air_temperature": SPEC, **SPECS}
    lat = GRID["latitude"].values
    a = TimeMean(["air_temperature"], emit=Every(hours=1), reduce=GlobalMean())
    c = a.init(specs, np)
    c = a.update(c, {"air_temperature": _one_nan_column(), "latitude": lat}, np)
    out, c = a.emit(c, {}, np)
    assert np.isnan(out["air_temperature"]).all()
    snap, _ = GlobalMean().apply(_one_nan_column(), SPEC, {"latitude": lat}, SPECS, np)
    assert np.isnan(snap).all()


def test_levels_ignore_nan_and_count_valid_per_field():
    """With levels= NaN (outside a column, or anywhere) is ignored, and each
    field gets its own count of valid samples."""
    p = GRID["air_pressure"].values
    lat = GRID["latitude"].values
    surface = ArraySpec("K", ("lat", "lon"), (3, 4))
    specs = {"air_temperature": SPEC, "surface_temperature": surface, **SPECS}
    # 1 Pa lies above the model top: NaN in every column.
    a = TimeMean(["air_temperature", "surface_temperature"], emit=Every(hours=1),
                 levels=PressureLevels([85000.0, 1.0]))
    os_ = a.output_specs(specs)
    assert os_["n_valid_air_temperature"].dims == ("plev", "lat", "lon")
    assert os_["n_valid_surface_temperature"].dims == ("lat", "lon")
    c = a.init(specs, np)
    ts = np.full((3, 4), 290.0)
    for k in range(3):
        t = 3.0 * np.log(p) + k
        if k == 1:
            t[:, 1, 2] = np.nan
        s = ts.copy()
        if k == 2:
            s[0, 0] = np.nan
        c = a.update(c, {"air_temperature": t, "surface_temperature": s,
                         "air_pressure": p}, np)
    out, _ = a.emit(c, {}, np)
    n_t = out["n_valid_air_temperature"]
    assert n_t[0, 1, 2] == 2 and n_t[0, 0, 0] == 3 and (n_t[1] == 0).all()
    np.testing.assert_allclose(out["air_temperature"][0, 1, 2],
                               3.0 * np.log(85000.0) + 1.0, rtol=1e-12)
    assert np.isnan(out["air_temperature"][1]).all()
    n_s = out["n_valid_surface_temperature"]
    assert n_s[0, 0] == 2 and n_s[1, 1] == 3
    assert out["surface_temperature"][0, 0] == 290.0


@pytest.mark.parametrize("cls", ["TimeMin", "TimeMax"])
def test_extremes_on_levels_count_valid_samples(cls):
    from climt.io import analysis
    p = GRID["air_pressure"].values
    specs = {"air_temperature": SPEC, **SPECS}
    a = getattr(analysis, cls)(["air_temperature"], emit=Every(hours=1),
                               levels=PressureLevels([85000.0]))
    c = a.init(specs, np)
    for k in range(3):
        t = 3.0 * np.log(p) + k
        if k == 2:
            t[:, 1, 2] = np.nan
        c = a.update(c, {"air_temperature": t, "air_pressure": p}, np)
    out, _ = a.emit(c, {}, np)
    n = out["n_valid_air_temperature"]
    assert n[0, 1, 2] == 2 and n[0, 0, 0] == 3
    expected = 3.0 * np.log(85000.0) + (0 if cls == "TimeMin" else 1)
    np.testing.assert_allclose(out["air_temperature"][0, 1, 2], expected, rtol=1e-12)
