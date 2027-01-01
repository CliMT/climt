"""``climt_fortran._ysu`` against recorded columns of the YSU scheme.

``fixtures/ysu.npz`` comes from a driver of the scheme outside this package
(``scripts/experiments/ysu_fixtures.py`` in the repository), with cloud-top
mixing on (``out``) and off (``off``).
"""

from pathlib import Path

import numpy as np
import pytest

from climt_fortran import available

if not available()["_ysu"]:
    pytest.skip("stub install", allow_module_level=True)

from climt_fortran._ysu import run_ysu  # noqa: E402

FIXTURES = np.load(Path(__file__).parent / "fixtures" / "ysu.npz")
CASES = ("unstable", "stable", "cloudy", "ocean", "multitracer")
# run_ysu's array arguments, in order, with the Fortran's name for each.
ARRAYS = (
    ("u", "ux"), ("v", "vx"), ("t", "tx"), ("tracers", "qx"), ("p", "p2d"), ("p_int", "p2di"),
    ("exner", "pi2d"), ("phi", "phil"), ("phi_int", "phii"), ("shortwave_heating", "swh"),
    ("longwave_heating", "hlw"), ("surface_pressure", "psfcpa"), ("stress", "stress"),
    ("roughness", "zorl"), ("psim", "psim"), ("psih", "psih"), ("heat_flux", "heat"),
    ("moisture_flux", "evap"), ("wind", "wspd"), ("richardson", "br"))
CONSTANTS = (("g", "g"), ("rd", "rd"), ("cp", "cp"), ("rv", "rv"), ("latent_heat", "xlv"),
             ("karman", "karman"), ("dt", "dt"))


def arguments(case, cloud_top_mixing=True):
    """The keyword arguments of ``run_ysu`` for a case, in climt's layout."""
    result = {name: np.ascontiguousarray(FIXTURES["%s/in/%s" % (case, fortran)].T)
              for name, fortran in ARRAYS}
    result.update({name: float(FIXTURES["%s/in/%s" % (case, fortran)][0])
                   for name, fortran in CONSTANTS})
    result["cloud_top_mixing"] = cloud_top_mixing
    return result


def assert_same(first, second):
    for name, a, b in zip(first._fields, first, second):
        np.testing.assert_array_equal(a, b, err_msg=name)


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("switch", ("out", "off"))
def test_fixture(case, switch):
    result = run_ysu(**arguments(case, cloud_top_mixing=switch == "out"))

    def expected(name):
        return FIXTURES["%s/%s/%s" % (case, switch, name)].T

    for found, name in ((result.dT, "ten_t"), (result.du, "ten_u"), (result.dv, "ten_v"),
                        (result.dtracers, "ten_q"), (result.height, "hpbl")):
        np.testing.assert_allclose(found, expected(name), rtol=1e-12, atol=1e-18, err_msg=name)
    np.testing.assert_array_equal(result.top_level, expected("kpbl1d"))
    assert result.top_level.dtype == np.int32


def test_the_switch_changes_the_cloudy_column():
    on = run_ysu(**arguments("cloudy", cloud_top_mixing=True))
    off = run_ysu(**arguments("cloudy", cloud_top_mixing=False))
    assert not np.array_equal(on.dT, off.dT)


def test_only_psim_squared_over_psih_matters():
    """The fixtures have psim == psih, so they cannot see the two swapped. The
    scheme uses them only as br * psim**2 / psih."""
    given = arguments("unstable")
    scaled = dict(given, psim=2.0 * given["psim"], psih=4.0 * given["psih"])
    assert_same(run_ysu(**given), run_ysu(**scaled))


@pytest.mark.parametrize("cloud_top_mixing", (True, False))
def test_columns_do_not_affect_each_other(cloud_top_mixing):
    cases = ("unstable", "stable", "cloudy", "multitracer")
    columns = []
    for case in cases:
        column = arguments(case, cloud_top_mixing)
        for name, _ in ARRAYS:
            column[name] = column[name][..., :1]
        columns.append(column)
    together = dict(columns[0])
    for name, _ in ARRAYS:
        together[name] = np.concatenate([column[name] for column in columns], axis=-1)
    result = run_ysu(**together)
    for index, column in enumerate(columns):
        alone = run_ysu(**column)
        for name, a, b in zip(alone._fields, result, alone):
            np.testing.assert_array_equal(a[..., index:index + 1], b, err_msg=cases[index] + " " + name)


def test_inputs_are_not_changed():
    given = arguments("cloudy")
    before = {name: given[name].copy() for name, _ in ARRAYS}
    run_ysu(**given)
    for name, _ in ARRAYS:
        np.testing.assert_array_equal(given[name], before[name], err_msg=name)


def test_strided_and_transposed_inputs_match():
    given = arguments("multitracer")
    expected = run_ysu(**given)
    transposed, strided = dict(given), dict(given)
    for name, _ in ARRAYS:
        transposed[name] = np.asfortranarray(given[name])
        strided[name] = np.repeat(given[name], 2, axis=-1)[..., ::2]
        strided[name].flags.writeable = False
    assert_same(run_ysu(**transposed), expected)
    assert_same(run_ysu(**strided), expected)


@pytest.mark.parametrize("name", [name for name, _ in ARRAYS])
def test_wrong_shape_or_float32_is_refused(name):
    given = arguments("unstable")
    with pytest.raises(ValueError, match="^%s:" % name):
        run_ysu(**dict(given, **{name: given[name][None]}))
    if name != "u":  # u gives the numbers of levels and columns
        with pytest.raises(ValueError, match="^%s:" % name):
            run_ysu(**dict(given, **{name: given[name][..., 1:]}))
    with pytest.raises(TypeError, match="^%s:" % name):
        run_ysu(**dict(given, **{name: given[name].astype(np.float32)}))


def test_fewer_than_three_tracers_is_refused():
    given = arguments("unstable")
    with pytest.raises(ValueError, match="vapour, cloud liquid.*cloud ice"):
        run_ysu(**dict(given, tracers=given["tracers"][:2]))


def test_a_single_level_is_refused():
    """The scheme reads the level below the boundary-layer top: with one level
    it would read outside its arrays."""
    given = arguments("unstable")
    for name, _ in ARRAYS:
        if given[name].ndim > 1:
            levels = 2 if name in ("p_int", "phi_int") else 1
            given[name] = given[name][..., :levels, :]
    with pytest.raises(ValueError, match="two levels"):
        run_ysu(**given)


def never_stable_columns(cloud_level):
    """Two unstable 30-level columns of one potential temperature, so that the
    boundary layer reaches the top level. The second holds cloud at
    ``cloud_level`` (from 0); the first holds none."""
    given = arguments("unstable")
    for name, _ in ARRAYS:
        given[name] = np.ascontiguousarray(given[name][..., :2])
    given["t"] = 295.0 * given["exner"]
    given["tracers"][1:] = 0.0
    given["tracers"][1, cloud_level, 1] = 1e-3
    return given


def test_reading_past_the_top_level_is_refused():
    given = never_stable_columns(cloud_level=28)
    assert given["u"].shape[0] == 30
    with pytest.raises(RuntimeError, match=r"cloud_top_mixing: in columns \[1\] .*top level"):
        run_ysu(**given)


@pytest.mark.parametrize("cloud_level, cloud_top_mixing", ((28, False), (10, True)))
def test_the_top_level_is_reached_without_reading_past_it(cloud_level, cloud_top_mixing):
    given = never_stable_columns(cloud_level)
    result = run_ysu(**dict(given, cloud_top_mixing=cloud_top_mixing))
    np.testing.assert_array_equal(result.top_level, 30)


@pytest.mark.parametrize("value", (0.0, -300.0))
def test_non_positive_dt_is_refused(value):
    with pytest.raises(ValueError, match="^dt:"):
        run_ysu(**dict(arguments("unstable"), dt=value))


@pytest.mark.parametrize("name", ("wind", "stress"))
@pytest.mark.parametrize("value", (0.0, -1.0))
def test_non_positive_wind_or_stress_is_refused(name, value):
    given = arguments("unstable")
    given[name][2] = value  # one column is enough
    with pytest.raises(ValueError, match="^%s:" % name):
        run_ysu(**given)


@pytest.mark.parametrize("value", (1, 0, "off", None))
def test_cloud_top_mixing_must_be_a_bool(value):
    with pytest.raises(TypeError, match="^cloud_top_mixing:"):
        run_ysu(**arguments("unstable", cloud_top_mixing=value))


def test_a_numpy_bool_is_a_bool():
    assert_same(run_ysu(**arguments("cloudy", cloud_top_mixing=np.False_)),
                run_ysu(**arguments("cloudy", cloud_top_mixing=False)))
