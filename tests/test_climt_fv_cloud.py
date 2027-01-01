"""climt's cloud physics inside climt-fv's cloudy box, for water on Earth and methane on Titan."""
import inspect
import subprocess
import sys

import numpy as np
import pytest

import climt
from climt._core.climt_fv_cloud import box_cloud
from climt._core.cloud_physics import RainParams, condensation_constants
from climt._core.saturation import _rk_es_and_dlnes_dT_np

cases = pytest.importorskip("climt_fv.benard.cases")
if "planet" not in inspect.signature(cases.compressible_box).parameters:
    pytest.skip("climt-fv without a cloudy box for other planets", allow_module_level=True)
from climt_fv.benard import box, earth_rain, physics  # noqa: E402
from climt_fv.dycore import thermo  # noqa: E402

AIR = {"earth": dict(t_ground=300., t_rad=200., lapse=6.5e-3, depth=8e3, width=8e3, noise=1., cells=(12, 1, 12)),
       "titan": dict(t_ground=93.65, t_rad=70., lapse=1e-3, depth=2e4, width=2e4, noise=.3, cells=(12, 1, 12))}
planets = pytest.mark.parametrize("profile", AIR)


@pytest.fixture(scope="module")
def given_by():
    """{profile: (what climt gives the box, its CondensationConstants)}"""
    made = {}
    for profile in AIR:
        climt.load_atmospheric_properties(profile)
        try:
            made[profile] = box_cloud(), condensation_constants()
        finally:
            climt.reset_atmospheric_properties()
    return made


def box_of(profile, given, **options):
    return cases.compressible_box("cloudy", limiter=(None, "monotone"),
                                  **(AIR[profile] | dict(humidity=1.) | options), **given._asdict())


@planets
def test_the_box_has_climts_saturation_curve(given_by, profile):
    given, c = given_by[profile]
    params = box_of(profile, given)[1]
    T = np.linspace(.7, 1.1, 50) * AIR[profile]["t_ground"]
    want = _rk_es_and_dlnes_dT_np(T, *c.saturation[-4:])[0]
    np.testing.assert_allclose(physics.saturation_pressure(T, "cloudy", params), want, rtol=1e-12)


@planets
@pytest.mark.parametrize("hydrostatic", (False, True))
def test_a_minute_of_the_box(given_by, profile, hydrostatic):
    config, params, column, state = box_of(profile, given_by[profile][0], hydrostatic=hydrostatic)
    steps = int(np.ceil(60. / box.max_stable_dt(state, config, params, column)))
    end = box.run(state, config, params, column, 60. / steps, steps).state
    gaps = box.budget(state, end, config, params, column, 60.)
    assert abs(gaps["mass"]) < 1e-9 and abs(gaps["water"]) < 1e-9
    air, planet = end.air, params.planet
    p, T = thermo.pressure_temperature(air.mass, air.entropy, air.water, air.z[:-1] - air.z[1:], planet)
    e = air.water[0] / air.mass * planet.r_vap / thermo.mixture(air.mass, air.water, planet)[0] * p
    H, there = e / physics.saturation_pressure(T, "cloudy", params), air.water[1] > 0
    assert there.any()
    np.testing.assert_allclose(H[there], 1., rtol=1e-11)
    assert H.max() <= 1 + 1e-11


def test_the_physics_follows_the_box_and_has_no_copy(given_by):
    """A higher saturation pressure in the box's parameters alone: less condenses, more rain evaporates."""
    given, _ = given_by["earth"]
    params = box_of("earth", given)[1]
    more = params._replace(e_ref=1.1 * params.e_ref)
    layer = (500., 8., .5, 0., 290., 8e4, 520., False)
    assert given.cloud.condense(*layer, more) < given.cloud.condense(*layer, params)
    air = (5e-3, 0., 1e-3, 290., 9e4, 1.1)
    assert given.cloud.rates(*air, more)[1] > given.cloud.rates(*air, params)[1]


def test_rain_that_falls_through_dry_air_on_earth(given_by):
    """It loses within 10 % of what climt-fv's own rain of Earth loses, per metre of fall."""
    given, _ = given_by["earth"]
    params = box_of("earth", given)[1]
    for T, p in ((298., 1e5), (285., 8.5e4), (270., 6e4)):
        density = p / (params.planet.r_dry * T)
        for content in (1e-4, 1e-3):
            args = (0., 0., content, T, p, density, params)
            _, mine, speed = given.cloud.rates(*args)
            _, theirs, their_speed = earth_rain.rates(*args)
            assert mine / speed == pytest.approx(theirs / their_speed, rel=.1)


def test_equal_boxes_are_one_compilation():
    first, second = box_cloud(), box_cloud(RainParams(merging=2e-3))
    assert first.cloud == second.cloud and hash(first.cloud) == hash(second.cloud)
    assert second.cloud_params.params.merging == 2e-3


def test_without_rain():
    given = box_cloud(rain=False)
    params = box_of("earth", given)[1]
    assert given.cloud_params == ()
    np.testing.assert_array_equal(given.cloud.rates(1e-2, 5e-3, 0., 290., 9e4, 1.1, params), 0.)


def test_climt_loads_without_the_box_and_jax():
    code = ("import sys, climt, climt._core.climt_fv_cloud, climt._core.cloud_physics\n"
            "assert not {'climt_fv.benard', 'jax'} & set(sys.modules)")
    subprocess.run([sys.executable, "-c", code], check=True)


def test_without_climt_fv_the_error_says_what_to_install(monkeypatch):
    monkeypatch.setitem(sys.modules, "climt_fv.benard.physics", None)       # as if it were not there
    with pytest.raises(ImportError, match="pip install"):
        box_cloud()
