"""Condensation straight to saturation, and rain (climt._core.cloud_physics), for water and for methane."""
import numpy as np
import pytest

import climt
from climt._core import raindrops
from climt._core.cloud_physics import (
    RainParams, budget_constants, condensation_constants, condensing_mass, fall_speed_power, fit_rain, kirchhoff_constants,
    rain_constants, rain_rates, saturating_mass)
from climt._core.condensibles import get_condensible_constants
from climt._core.exceptions import ConstantNotFoundError

RANGES = {"earth": (220., 310., 2e4, 1e5), "titan": (75., 95., 3e4, 1.5e5)}


def constants_of(profile):
    climt.load_atmospheric_properties(profile)
    try:
        return condensation_constants()
    finally:
        climt.reset_atmospheric_properties()


def curve(T, c):
    """Saturation pressure and latent heat, written out here and not taken from the code under test."""
    a = (c.cp_vap - c.cp_cond) / c.r_vap
    L0 = c.latent_heat - (c.cp_vap - c.cp_cond) * c.t_ref
    e = c.saturation.sat_p_ref * (T / c.t_ref)**a * np.exp(L0 / c.r_vap * (1 / c.t_ref - 1 / T))
    return e, L0 + (c.cp_vap - c.cp_cond) * T


def layers(profile, n=2000, seed=0):
    """Random layers: (constants, (mass, vapour, cloud, rain, T, p, depth)); humidity 0.3 to 1.3, cloud in two thirds."""
    c = constants_of(profile)
    rng = np.random.default_rng(seed)
    low, high, thin, thick = RANGES[profile]
    T, total = rng.uniform(low, high, n), rng.uniform(thin, thick, n)
    e = np.minimum(rng.uniform(.3, 1.3, n) * curve(T, c)[0], .3 * total)
    depth = rng.uniform(50., 800., n)
    dry, vapour = (total - e) * depth / (c.r_dry * T), e * depth / (c.r_vap * T)
    cloud = np.where(np.arange(n) % 3, rng.uniform(0, 5e-3, n), 0.) * dry
    rain = rng.uniform(0, 3e-3, n) * dry
    return c, (dry + vapour + cloud + rain, vapour, cloud, rain, T, total, depth)


def after(x, c, layer, fixed_pressure):
    """(temperature, vapour pressure, pressure) from the enthalpy or internal energy, solved by bisection."""
    mass, vapour, cloud, rain, T, p, depth = layer
    liquid = cloud + rain
    dry = mass - vapour - liquid

    def energy(T, vapour, liquid):
        L0 = curve(T, c)[1] - (c.cp_vap - c.cp_cond) * T
        less = 0. if fixed_pressure else 1.
        return (dry * (c.cp_dry - less * c.r_dry) * T + vapour * ((c.cp_vap - less * c.r_vap) * T + L0)
                + liquid * c.cp_cond * T)

    want, lo, hi = energy(T, vapour, liquid), .5 * T, 2. * T
    for _ in range(70):
        mid = .5 * (lo + hi)
        above = energy(mid, vapour - x, liquid + x) > want
        lo, hi = np.where(above, lo, mid), np.where(above, mid, hi)
    warm, left = .5 * (lo + hi), vapour - x
    if fixed_pressure:
        return warm, p * left * c.r_vap / (left * c.r_vap + dry * c.r_dry), p
    e = left * c.r_vap * warm / depth
    return warm, e, e + dry * c.r_dry * warm / depth


both = pytest.mark.parametrize("fixed_pressure", (False, True))
planets = pytest.mark.parametrize("profile", ("earth", "titan"))


@planets
@both
def test_air_with_cloud_is_saturated_and_air_without_is_not_above(profile, fixed_pressure):
    c, layer = layers(profile)
    mass, vapour, cloud = layer[:3]
    x = condensing_mass(*layer, fixed_pressure, c)
    assert np.all(x >= -cloud) and np.all(x <= vapour)
    warm, e, _ = after(x, c, layer, fixed_pressure)
    e_s = curve(warm, c)[0]
    left = x > -cloud
    assert .3 < left.mean() < .95                           # both kinds of layers are there
    np.testing.assert_allclose(e[left], e_s[left], rtol=1e-12)
    assert np.all(e[~left] <= e_s[~left] * (1 + 1e-12))


@planets
@both
def test_saturated_air_stays_as_it_is(profile, fixed_pressure):
    c, layer = layers(profile)
    mass, vapour, cloud, rain, T, p, depth = layer
    e = np.minimum(curve(T, c)[0], .3 * p)
    ok = curve(T, c)[0] < .3 * p
    dry = (p - e) * depth / (c.r_dry * T)
    vapour = e * depth / (c.r_vap * T)
    mass = dry + vapour + cloud + rain
    x = condensing_mass(mass, vapour, cloud, rain, T, p, depth, fixed_pressure, c)
    assert ok.sum() > 1000 and np.max(np.abs(x[ok]) / mass[ok]) < 1e-14


@planets
@both
def test_the_entropy_does_not_fall(profile, fixed_pressure):
    c, layer = layers(profile)
    mass, vapour, cloud, rain, T, p, depth = layer
    dry = mass - vapour - cloud - rain
    x = condensing_mass(*layer, fixed_pressure, c)

    def entropy(T, vapour, liquid, e, p):
        return (dry * (c.cp_dry * np.log(T / c.t_ref) - c.r_dry * np.log((p - e) / 1e5))
                + vapour * (c.cp_vap * np.log(T / c.t_ref) - c.r_vap * np.log(e / c.saturation.sat_p_ref)
                            + c.latent_heat / c.t_ref) + liquid * c.cp_cond * np.log(T / c.t_ref))

    before = entropy(T, vapour, cloud + rain, vapour * c.r_vap / (vapour * c.r_vap + dry * c.r_dry) * p, p)
    warm, e, new = after(x, c, layer, fixed_pressure)
    gain = entropy(warm, vapour - x, cloud + rain + x, e, new) - before
    size = mass * c.cp_dry
    assert np.min(gain / size) > -1e-12 and np.max(gain / size) > 1e-6

    # Where cloud is left it is at its maximum: any other amount gives less. That fixes the amount, and with it
    # the curve: saturation on another one would not be the maximum.
    left = x > -cloud
    for share in (1e-2, -1e-2, 1e-3, -1e-3):
        other = x + share * vapour
        ok = left & (other > -cloud) & (other < vapour)
        warm, e, new = after(other, c, layer, fixed_pressure)
        less = entropy(warm, vapour - other, cloud + rain + other, e, new) - before
        assert ok.sum() > 300 and np.all(less[ok] < gain[ok])


@planets
@both
def test_the_temperature_is_that_of_climt_fv(profile, fixed_pressure):
    """climt-fv turns the amount into a temperature by itself; both must mean the same latent heat."""
    thermo = pytest.importorskip("climt_fv.dycore.thermo")
    if not hasattr(thermo, "temperature_after"):
        pytest.skip("climt-fv without a cloudy box")
    from climt_fv.dycore import Planet
    c, layer = layers(profile)
    mass, vapour, cloud, rain, T = layer[:5]
    x = condensing_mass(*layer, fixed_pressure, c)
    planet = Planet(radius=1., omega=0., g0=1., p_ref=1e5, r_dry=c.r_dry, cp_dry=c.cp_dry, r_vap=c.r_vap,
                    cp_vap=c.cp_vap, cp_cond=c.cp_cond, latent_ref=c.latent_heat, t_ref=c.t_ref)
    theirs = thermo.temperature_after(x, mass, (vapour, cloud, rain), T, fixed_pressure, planet)
    np.testing.assert_allclose(theirs, after(x, c, layer, fixed_pressure)[0], rtol=1e-12)


@both
def test_no_vapour_and_no_cloud(fixed_pressure):
    c = constants_of("earth")
    zero = np.zeros(3)
    T = np.array([200., 280., 400.])
    x = condensing_mass(np.full(3, 500.), zero, zero, zero, T, np.full(3, 8e4), np.full(3, 600.), fixed_pressure, c)
    np.testing.assert_array_equal(x, 0.)


@both
def test_cloud_a_little_below_zero_counts_as_none(fixed_pressure):
    c = constants_of("earth")
    x = condensing_mass(500., 1., -1e-9, 0., 290., 8e4, 520., fixed_pressure, c)
    assert x == 0


@both
def test_so_warm_that_the_condensate_would_boil(fixed_pressure):
    """Saturation pressure above the total pressure: all cloud evaporates."""
    c = constants_of("earth")
    T = np.array([375., 400., 450., 600.])
    mass, vapour, cloud = 500., 5., 2.
    x = condensing_mass(mass, vapour, cloud, 0., T, 8e4, 700., fixed_pressure, c)
    np.testing.assert_array_equal(x, -cloud)


def test_the_curve_is_the_kirchhoff_curve_also_for_water():
    """climt-fv's box has no other, and an empirical fit would not keep its entropy."""
    for profile in RANGES:
        c = constants_of(profile)
        assert c.saturation.is_water is False
        assert c.t_ref == c.saturation.sat_T_ref
        np.testing.assert_allclose((c.cp_vap - c.cp_cond) / c.r_vap, c.saturation.sat_a, rtol=1e-14)
        L0 = c.latent_heat - (c.cp_vap - c.cp_cond) * c.t_ref
        np.testing.assert_allclose(L0 / c.r_vap, c.saturation.sat_b, rtol=1e-14)
        again = kirchhoff_constants(*c[:-1], c.saturation.sat_p_ref)
        np.testing.assert_allclose(again.saturation[2:], c.saturation[2:], rtol=1e-14)


def test_constants_are_read_once():
    """Those gathered on Earth stay Earth's after another planet is loaded."""
    c = constants_of("earth")
    args = (500., 8., .5, 0., 290., 8e4, 520., False, c)
    before = condensing_mass(*args)
    climt.load_atmospheric_properties("titan")
    try:
        assert condensing_mass(*args) == before
    finally:
        climt.reset_atmospheric_properties()


# ---- the budget c_pd T + L q of climt's column components ----

def budget_of(profile):
    """(constants, L) of climt's budget: every heat capacity is that of dry air and L is constant."""
    climt.load_atmospheric_properties(profile)
    try:
        return budget_constants(condensation_constants()), get_condensible_constants().Lv
    finally:
        climt.reset_atmospheric_properties()


def saturation_ratio(vapour, dry, T, p, c):
    """Vapour pressure over saturation pressure in a layer that keeps its pressure."""
    s = c.saturation
    e_s = s.sat_p_ref * (T / s.sat_T_ref)**s.sat_a * np.exp(s.sat_b * (1 / s.sat_T_ref - 1 / T))
    return p * vapour * c.r_vap / (vapour * c.r_vap + dry * c.r_dry) / e_s


@planets
def test_condensation_under_the_budget_of_the_column(profile):
    c, L = budget_of(profile)
    _, layer = layers(profile)
    mass, vapour, cloud, rain, T, p, _ = layer
    x = condensing_mass(*layer, True, c)
    assert c.saturation == constants_of(profile).saturation             # the curve stays
    ratio = saturation_ratio(vapour - x, mass - vapour - cloud - rain, T + L * x / (c.cp_dry * mass), p, c)
    left = x > -cloud
    assert .3 < left.mean() < .95
    np.testing.assert_allclose(ratio[left], 1., rtol=1e-12)
    assert np.all(ratio[~left] <= 1 + 1e-12)


@planets
def test_a_layer_takes_up_rain_until_it_is_saturated(profile):
    c, L = budget_of(profile)
    _, layer = layers(profile)
    mass, vapour, cloud, rain, T, p, _ = layer
    room = saturating_mass(*layer, True, c)
    dry = mass - vapour - cloud - rain
    moist = saturation_ratio(vapour, dry, T, p, c) >= 1
    assert .1 < moist.mean() < .9
    np.testing.assert_array_equal(room[moist], 0.)
    ratio = saturation_ratio(vapour + room, dry, T - L * room / (c.cp_dry * mass), p, c)
    np.testing.assert_allclose(ratio[~moist], 1., rtol=1e-12)
    assert np.any(room > cloud + rain)                                  # it does not ask how much there is


@planets
@both
def test_the_two_amounts_agree_where_the_cloud_is_enough(profile, fixed_pressure):
    """Also with the complete budget and at fixed volume."""
    c, layer = layers(profile)
    x, room = condensing_mass(*layer, fixed_pressure, c), saturating_mass(*layer, fixed_pressure, c)
    some = (x < 0) & (x > -layer[2])
    assert some.sum() > 50
    np.testing.assert_allclose(room[some], -x[some], rtol=1e-10, atol=1e-13 * layer[0][some].min())


def test_room_without_vapour_and_in_air_that_would_boil():
    c, L = budget_of("earth")
    T = np.array([200., 280., 375., 450., 600.])
    room = saturating_mass(500., 0., 0., 0., T, 8e4, 600., True, c)
    after = T - L * room / (c.cp_dry * 500.)
    assert np.all(room > 0) and np.all(after > 100.)
    assert np.all(saturation_ratio(room, 500., after, 8e4, c) <= 1 + 1e-12)
    np.testing.assert_allclose(saturation_ratio(room, 500., after, 8e4, c)[:2], 1., rtol=1e-12)


# ---- rain ------------------------------------------------------------------------

@pytest.fixture(scope="module")
def rain_of():
    """{profile: RainConstants}: the fit takes a second or two, so once for all tests."""
    made = {}

    def one(profile):
        if profile not in made:
            climt.load_atmospheric_properties(profile)
            try:
                made[profile] = rain_constants()
            finally:
                climt.reset_atmospheric_properties()
        return made[profile]

    return one


#: Pressure (Pa) and temperature (K) of layers in which rain falls: neither on the dry adiabat of the fit.
AIR = {"earth": ((1000e2, 298.), (850e2, 288.), (700e2, 280.), (500e2, 265.)),
       "titan": ((1467e2, 93.7), (1200e2, 90.), (900e2, 86.), (600e2, 81.))}


@planets
def test_the_fits_follow_the_summed_drops(rain_of, profile):
    """Within 15 %, for rain of 0.1 to 100 kg/m2/h."""
    c, r = constants_of(profile), rain_of(profile)
    for p, T in AIR[profile]:
        density = p / (c.r_dry * T)
        D = raindrops.diffusivity(p, T, r.drops)
        drops = raindrops.drops_of_all_sizes(density, D, r.drops)
        for flux in (.1, 2., 100.):
            s = raindrops.rain_sums(flux / 3600, r.fit.number, drops)
            for fitted, summed in ((r.fit.fall_speed, s.fall_speed), (r.fit.evaporation, s.evaporation),
                                   (r.fit.swept, s.swept)):
                factor, by_content, by_density = fitted
                got = factor * s.content**by_content * density**by_density
                assert got == pytest.approx(summed, rel=.15)


def test_the_number_of_drops(rain_of):
    assert rain_of("earth").fit.number == pytest.approx(8e6, rel=2e-3)             # Marshall and Palmer (1948)
    assert 4e5 < rain_of("titan").fit.number < 2e6                                  # larger drops, so fewer
    own = fit_rain(constants_of("earth"), rain_of("earth").drops, RainParams(drops_per_length=2e6), 1e5, 288.)
    assert own.number == 2e6


def test_earth_as_the_box_of_climt_fv_has_it(rain_of):
    """Its numbers are a fit to the same drops with slightly other constants."""
    theirs = pytest.importorskip("climt_fv.benard.earth_rain")
    c, r = constants_of("earth"), rain_of("earth")
    for p, T in AIR["earth"]:
        density = p / (c.r_dry * T)
        for content in (1e-4, 1e-3, 5e-3):
            _, back, speed = rain_rates(0., 0., content, T, p, density, c, r)
            assert speed == pytest.approx(theirs.fall_speed(content, density), rel=.1)
            assert back == pytest.approx(theirs.evaporation_rate(content, density, T, p, curve(T, c)[0], c.r_vap), rel=.1)


@planets
def test_evaporation_goes_with_the_deficit(rain_of, profile):
    c, r = constants_of(profile), rain_of(profile)
    p, T = AIR[profile][1]
    full = curve(T, c)[0] / (c.r_vap * T)
    back = [rain_rates(H * full, 0., 1e-3, T, p, p / (c.r_dry * T), c, r)[1] for H in (-.1, 0., .5, 1., 1.2)]
    assert back[0] == back[1] > 0 and back[3] == pytest.approx(0, abs=1e-15 * back[1]) and back[4] == 0
    assert back[2] == pytest.approx(back[1] / 2, rel=1e-12)


def test_cloud_turns_into_rain(rain_of):
    c, r = constants_of("earth"), rain_of("earth")

    def turned(cloud, rain):
        return rain_rates(0., cloud, rain, 285., 9e4, 1.1, c, r)[0]

    assert turned(1.1e-3, 0.) == 0 and turned(2.1e-3, 0.) == pytest.approx(1e-3 * 1e-3, rel=1e-12)
    # Rain sweeps up cloud below the threshold too, in proportion to the cloud.
    assert turned(1e-4, 1e-3) > 0 and turned(2e-4, 1e-3) == pytest.approx(2 * turned(1e-4, 1e-3), rel=1e-12)


def test_no_water_or_a_little_less_than_none(rain_of):
    c, r = constants_of("earth"), rain_of("earth")
    for nothing in (0., -1e-9):
        turned, back, speed = rain_rates(nothing, nothing, nothing, 285., 9e4, 1.1, c, r)
        assert turned == 0 and back == 0 and np.isfinite(speed)


@planets
def test_the_fall_speed_as_a_power(rain_of, profile):
    c, r = constants_of(profile), rain_of(profile)
    content, density = np.geomspace(1e-11, 1e-2, 9), np.linspace(.5, 5., 9)
    factor, exponent, least = fall_speed_power(density, r)
    speed = rain_rates(0., 0., content, 285., 9e4, density, c, r)[2]
    np.testing.assert_allclose(factor * np.maximum(content, least)**exponent, speed, rtol=1e-14)


def test_the_fall_speed_far_from_the_fit(rain_of):
    c, r = constants_of("earth"), rain_of("earth")
    content = np.geomspace(1e-12, .1, 60)
    speed = rain_rates(0., 0., content, 285., 9e4, 1.1, c, r)[2]
    assert np.all(np.isfinite(speed)) and np.all(np.diff(speed) >= 0) and speed[0] > 0 and speed[-1] < 20


def test_rain_constants_of_a_planet_without_gas_properties():
    climt.load_atmospheric_properties("mars")
    try:
        with pytest.raises(ConstantNotFoundError, match="viscosity"):
            rain_constants()
    finally:
        climt.reset_atmospheric_properties()
