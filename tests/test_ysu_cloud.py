"""``YSUBoundaryLayer(cloud_buoyancy=True)``: the buoyancy of cloud inside the boundary layer.

``tests/test_ysu_closure.py`` has the published scheme, ``tests/test_ysu_jax.py`` the
rest of the JAX path.
"""
import functools
import math
from datetime import datetime, timedelta

import numpy as np
import pytest
from sympl import get_constant

import climt
from climt._components.ysu_boundary_layer import closure as closure_module
from climt._components.ysu_boundary_layer import component as component_module
from climt._components.ysu_boundary_layer.cloud import (
    Cloud,
    buoyancy_coefficients,
    buoyancy_gain_and_damping,
    parcel_lift,
)
from climt._components.ysu_boundary_layer.closure import SurfaceLayer
from climt._components.ysu_boundary_layer.params import YSUParams
from climt._core.condensibles import get_condensible_constants
from climt._core.saturation import (
    huang_q_sat,
    huang_q_sat_and_slope,
    huang_q_sat_and_slope_array,
    saturation_params,
)
from tests.jax_cases import PLANETS, planet
from tests.test_ysu_boundary_layer import (
    C_H,
    C_M,
    LATENT,
    SENSIBLE,
    STEP,
    Constants,
    _assert_budgets_close,
    _assert_finite,
    _columns,
    _mass,
    _random_columns,
    _stable_columns,
)

pytest.importorskip("climt_fv.diffusion")

FRACTION = "cloud_area_fraction_in_atmosphere_layer"
LONGWAVE = "air_temperature_tendency_from_longwave"
SHORTWAVE = "air_temperature_tendency_from_shortwave"
DAY = 86400.0

pytestmark = pytest.mark.usefixtures("empty_tracer_registry")


@pytest.fixture(params=("numpy", pytest.param("jax", marks=pytest.mark.jax)))
def xp(request):
    if request.param == "numpy":
        return np
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    return jax.numpy


def _cloudy(mode="external", **options):
    return climt.YSUBoundaryLayer(surface_fluxes=mode, cloud_buoyancy=True, **options)


def _clear_sky(state):
    """``state`` with the three inputs of the cloud: no cloud and no radiative heating."""
    return {**state, **{name: np.zeros_like(state["air_temperature"]) for name in (FRACTION, LONGWAVE, SHORTWAVE)}}


def _cloud_topped(cooling=60.0, fraction=1.0, depth=800.0, base=450.0, humidity=0.010, above=2e-3, **options):
    """Raw arrays of two heated columns, moist enough to be saturated from about 400 m, with
    cloud from ``base`` to the top of the layer and ``cooling`` W m^-2 in its uppermost layer."""
    options = {"nlev": 60, "top": 0.5, "sensible": 15.0, "latent": 100.0, **options}
    state = _clear_sky({name: value[..., :2] for name, value in _columns(depth=depth, **options).items()})
    height = _height(state)
    inside = state["specific_humidity"] > 0.5 * state["specific_humidity"][0]
    state["specific_humidity"] = np.where(inside, humidity, above)
    state["surface_specific_humidity"] = np.full(2, 1.2 * humidity)
    state[FRACTION] = fraction * (inside & (height > base))
    highest = inside & ~np.concatenate([inside[1:], inside[:1] & False])
    state[LONGWAVE] = -cooling * highest / (Constants.read().cp * _mass(state))
    return state


def _height(state):
    c = Constants.read()
    return c.cp * state["air_temperature"][0] / c.g * (
        1.0 - (state["air_pressure"] / state["surface_air_pressure"]) ** (c.Rd / c.cp))


def _random_cloudy(rng, count):
    """``_random_columns`` with cloud of any cover over the upper part of the layer, or
    beyond it, cooled by up to 100 W m^-2 at its top and heated by the sun."""
    state = _clear_sky(_random_columns(rng, count))
    inside = state["specific_humidity"] >= state["specific_humidity"][0]
    height = _height(state)
    depth = np.where(inside, height, 0.0).max(axis=0)
    # not exactly neutral, or round-off decides where a parcel stops
    state["air_temperature"] = state["air_temperature"] * (1.0 - 2e-4 * inside * height / depth)
    base, top = rng.uniform(0.0, 1.0, count) * depth, rng.choice([1.0, 1.0, 1.3], count) * depth
    cloudy = (height >= base) & (height <= top)
    state[FRACTION] = rng.uniform(0.0, 1.0, count) * cloudy
    highest = cloudy & ~np.concatenate([cloudy[1:], cloudy[:1] & False])
    per_watt = 1.0 / (Constants.read().cp * _mass(state))
    state[LONGWAVE] = -rng.uniform(0.0, 100.0, count) * highest * per_watt
    state[SHORTWAVE] = rng.uniform(0.0, 30.0, count) * highest * per_watt
    state["surface_specific_humidity"] = 1.3 * state["surface_specific_humidity"]
    wind = rng.uniform(0.0, 20.0, count)
    state["eastward_wind"] = wind * np.ones_like(height)
    state["northward_wind"] = rng.uniform(-3.0, 3.0, count) * (height > depth)
    return state


def _record(monkeypatch):
    """The results of ``ysu_closure`` in the components called from now on, and its calls."""
    results, calls = [], []

    def spy(*args, **kwargs):
        calls.append((args, kwargs))
        results.append(closure_module.ysu_closure(*args, **kwargs))
        return results[-1]

    monkeypatch.setattr(component_module, "ysu_closure", spy)
    return results, calls


# ------------------------------------------------------ no cloud, no change

@pytest.mark.parametrize("mode", ("bulk", "external", None))
@pytest.mark.parametrize("planet_name", PLANETS)
def test_no_cloud_and_no_heating_is_the_published_scheme_bit_for_bit(planet_name, mode, xp):
    with planet(planet_name):
        states = [_columns(planet_name), _stable_columns(planet_name)]
        if planet_name == "earth":
            states.append(_random_columns(np.random.default_rng(1), 2000))
        for state in states:
            state = {name: xp.asarray(value) for name, value in _clear_sky(state).items()}
            published = climt.YSUBoundaryLayer(surface_fluxes=mode).array_call(state, STEP)
            for found, expected in zip(_cloudy(mode).array_call(state, STEP), published):
                assert set(found) == set(expected)
                for name in expected:
                    np.testing.assert_array_equal(found[name], expected[name], err_msg=name)


def test_without_the_switch_the_cloud_is_not_an_input():
    names = {FRACTION, LONGWAVE, SHORTWAVE}
    assert not names & set(climt.YSUBoundaryLayer().input_properties)
    assert names <= set(_cloudy().input_properties)
    state = _cloud_topped()
    expected = climt.YSUBoundaryLayer().array_call({k: v for k, v in state.items() if k not in names}, STEP)
    for found_part, expected_part in zip(climt.YSUBoundaryLayer().array_call(state, STEP), expected):
        for name, value in expected_part.items():
            np.testing.assert_array_equal(found_part[name], value, err_msg=name)


@pytest.mark.parametrize("mode", ("bulk", "external"))
def test_cloud_does_nothing_over_a_cold_surface(mode, xp):
    """The night side: overcast, with a cooling top, and still the published scheme."""
    state = _clear_sky(_stable_columns())
    state[FRACTION] = np.ones_like(state[FRACTION])
    state[LONGWAVE][3] = -100.0 / (Constants.read().cp * _mass(state)[3])
    state = {name: xp.asarray(value) for name, value in state.items()}
    published = climt.YSUBoundaryLayer(surface_fluxes=mode).array_call(state, STEP)
    for found, expected in zip(_cloudy(mode).array_call(state, STEP), published):
        for name in expected:
            np.testing.assert_array_equal(found[name], expected[name], err_msg=name)


def test_cloud_far_above_the_layer_changes_nothing():
    state = _cloud_topped(cooling=0.0, fraction=0.0)
    high = _height(state) > 2000.0
    state[FRACTION] = 1.0 * high
    state[LONGWAVE] = np.where(high, -1e-3, 0.0)
    for found, expected in zip(_cloudy().array_call(state, STEP),
                               climt.YSUBoundaryLayer(surface_fluxes="external").array_call(state, STEP)):
        for name in expected:
            np.testing.assert_array_equal(found[name], expected[name], err_msg=name)


# --------------------------------------------------------------- thermodynamics

def test_buoyancy_coefficients_at_285_K():
    """w'theta_v' = 0.5 w'theta_l' + 1000 K w'q_t' in cloud, w'theta' + 180 K w'q' outside."""
    c, T, p = Constants.read(), 285.0, 9.5e4
    theta = T * (1e5 / p) ** (c.Rd / c.cp)
    clear, cloudy = buoyancy_coefficients(
        T, theta, huang_q_sat(T, p, saturation_params()), c.eps_v, get_condensible_constants().Rv, c.Lv, c.cp)
    np.testing.assert_allclose(cloudy, (0.5, 1000.0), rtol=0.05)
    np.testing.assert_allclose(clear, (1.0, 180.0), rtol=0.05)


def _slopes_in_cloud(T, p, theta):
    """d theta_v / d(theta_l, q_t) of cloudy air by central differences, with
    theta_v = theta (1 + (1 + eps) q_sat - q_t) and nothing taken from the closure."""
    c, params = Constants.read(), saturation_params()
    exner, warming = T / theta, c.Lv / c.cp
    condensate = 1e-4
    q_sat = float(huang_q_sat(T, p, params))
    theta_l, q_t = (T - warming * condensate) / exner, q_sat + condensate

    def theta_v(theta_l, q_t):
        low, high = theta_l * exner - 5.0, theta_l * exner + 5.0
        for _ in range(60):
            middle = 0.5 * (low + high)
            if middle - theta_l * exner > warming * (q_t - float(huang_q_sat(middle, p, params))):
                high = middle
            else:
                low = middle
        return middle / exner * (1.0 + (1.0 + c.eps_v) * float(huang_q_sat(middle, p, params)) - q_t)

    return ((theta_v(theta_l + 0.01, q_t) - theta_v(theta_l - 0.01, q_t)) / 0.02,
            (theta_v(theta_l, q_t + 1e-6) - theta_v(theta_l, q_t - 1e-6)) / 2e-6)


@pytest.mark.parametrize("T, p", ((275.0, 9.0e4), (285.0, 9.5e4), (300.0, 1.0e5)))
def test_the_cloudy_coefficients_are_derivatives(T, p):
    """To 0.6%. The slope of q_sat is taken as L q_sat / (R_v T^2), which leaves out a factor
    1 + eps q_sat, and one latent heat does not give Huang's curve at every temperature."""
    c = Constants.read()
    theta = T * (1e5 / p) ** (c.Rd / c.cp)
    _, cloudy = buoyancy_coefficients(
        T, theta, huang_q_sat(T, p, saturation_params()), c.eps_v, get_condensible_constants().Rv, c.Lv, c.cp)
    np.testing.assert_allclose(cloudy, _slopes_in_cloud(T, p, theta), rtol=6e-3)


def _lift(state, xp, planet_constants):
    c = planet_constants
    exner = (state["air_pressure"] / state["surface_air_pressure"]) ** (c.Rd / c.cp)
    theta = state["air_temperature"] / exner
    arrays = [xp.asarray(x) for x in (theta[0], state["specific_humidity"][0], exner, state["air_pressure"])]
    return np.asarray(parcel_lift(*arrays, c.eps_v, c.Lv, c.cp, saturation_params(), xp)), theta, exner


def test_parcel_below_its_cloud_base_gains_nothing(xp):
    c = Constants.read()
    for state in (_cloud_topped(), _random_columns(np.random.default_rng(2), 500)):
        lift, theta, exner = _lift(state, xp, c)
        q1 = state["specific_humidity"][0]
        dry = theta[0] * exner
        saturated = q1 > huang_q_sat(dry, state["air_pressure"], saturation_params())
        assert saturated.any() and not saturated.all()
        np.testing.assert_array_equal(lift[~saturated], 0.0)
        assert (lift[saturated] > 0.0).all()
        np.testing.assert_allclose(lift, _lift(state, np, c)[0], rtol=0, atol=1e-12 * theta.max())


@pytest.mark.parametrize("planet_name", PLANETS)
def test_the_parcel_is_saturated_and_keeps_its_energy(planet_name):
    """Undo the lift: theta_v gives a temperature, whose q_sat gives the condensate, whose
    latent heat gives the warming. Up to twice the humidity of the warmest tropics."""
    with planet(planet_name):
        c, params = Constants.read(), saturation_params()
        T1 = {"earth": 305.0, "trappist1e": 290.0, "titan": 93.5}[planet_name] * np.ones(3)
        p = 1e5 * np.linspace(1.0, 0.1, 60)[:, None] * np.ones(3)
        exner = (p / 1e5) ** (c.Rd / c.cp)
        q1 = np.array([0.3, 0.9, 2.0]) * huang_q_sat(T1, p[0], params)
        lift = parcel_lift(T1, q1, exner, p, c.eps_v, c.Lv, c.cp, params, np)
        theta_v = T1 * (1.0 + c.eps_v * q1) + lift
        # theta_v = T / exner (1 + eps q_sat(T)): solve for T by bisection
        low, high = T1 * exner - 1.0, T1 * exner + 200.0
        for _ in range(60):
            middle = 0.5 * (low + high)
            too_warm = middle / exner * (1.0 + c.eps_v * np.minimum(huang_q_sat(middle, p, params), q1)) > theta_v
            low, high = np.where(too_warm, low, middle), np.where(too_warm, middle, high)
        saturated = lift > 0.0
        assert saturated.any()
        condensate = q1 - huang_q_sat(middle, p, params)
        np.testing.assert_allclose((middle - T1 * exner)[saturated], (c.Lv / c.cp * condensate)[saturated],
                                   rtol=0, atol=1e-8)


@pytest.mark.parametrize("planet_name", PLANETS)
def test_the_array_function_is_the_scalar_one(planet_name):
    with planet(planet_name):
        params = saturation_params()
        T = np.linspace(60.0, 330.0, 40)[:, None] * np.ones((1, 5))
        p = np.geomspace(1.0, 1.5e5, 5)[None, :] * np.ones((40, 1))
        found = huang_q_sat_and_slope_array(T, p, params)
        for i, j in np.ndindex(T.shape):
            expected = huang_q_sat_and_slope(T[i, j], p[i, j], params)
            assert (found[0][i, j], found[1][i, j]) == expected


# ------------------------------------------------------------------ the closure

def test_the_corrections_are_the_integrals():
    """Against a sum over interfaces written out, in a layer of four thick levels under two."""
    c, Rv = Constants.read(), get_condensible_constants().Rv
    z = np.array([0.0, 100.0, 250.0, 400.0, 600.0, 900.0, 1200.0])
    top = 4
    fraction = np.array([0.0, 0.0, 0.5, 1.0, 0.7, 0.0])
    T, theta = np.linspace(288.0, 282.0, 6), np.linspace(289.0, 291.0, 6)
    q, heating = np.linspace(9e-3, 7e-3, 6), np.array([0.0, 1e-5, -1e-5, -4e-4, -1e-3, 0.0])
    heat_flux, moisture_flux, heat_jump, vapour_jump, theta_v1 = 0.01, 5e-5, 6.0, -4e-3, 290.0
    surface = SurfaceLayer(*(np.array([value]) for value in (0.3, 5.0, -0.1, 15.0, 15.0, heat_flux, moisture_flux, 1.2)))

    def column(x):
        return x[:, None]

    gain, damping = buoyancy_gain_and_damping(
        Cloud(*map(column, (fraction, 0.0 * T, heating, T))), np.array([heat_jump]), np.array([vapour_jump]),
        column(theta), column(q), column(z), np.array([top]), surface, c.eps_v, Rv, c.Lv, c.cp,
        np.array([theta_v1]), c.g, np)

    cooling = [-sum(heating[k] * theta[k] / T[k] * (z[k + 1] - z[k]) for k in range(i)) for i in range(top + 1)]
    gains, dampings = [], []
    for i in range(top + 1):
        x = z[i] / z[top]
        layers = [0] if i == 0 else [top - 1] if i == top else [i - 1, i]
        f, Ti, theta_i, qi = (np.mean([field[k] for k in layers]) for field in (fraction, T, theta, q))
        (c0, q0), (cs, cq) = buoyancy_coefficients(Ti, theta_i, qi, c.eps_v, Rv, c.Lv, c.cp)
        c1, q1 = f * (cs - c0), f * (cq - q0)
        gains.append((c1 * heat_flux + q1 * moisture_flux) * (1 - x) - (c0 + c1) * (cooling[i] - x * cooling[top]))
        dampings.append(x * (c1 * heat_jump + q1 * vapour_jump))
    factor = 2.0 * c.g / theta_v1
    for found, terms in ((gain, gains), (damping, dampings)):
        expected = factor * sum(0.5 * (terms[i] + terms[i + 1]) * (z[i + 1] - z[i]) for i in range(top))
        assert abs(expected) > 1e-3
        np.testing.assert_allclose(found, expected, rtol=1e-12)


def test_radiation_that_warms_the_ground_layer_counts_as_sensible_heat(monkeypatch):
    """Dry, clear air does not care which of the two warms it at the ground. The rest of
    the difference is the thickness of that layer and the thermals' excess, which only a
    surface flux has."""
    def ratio(nlev):
        results, _ = _record(monkeypatch)
        state = _cloud_topped(humidity=0.0, above=0.0, fraction=0.0, cooling=0.0, sensible=60.0, latent=0.0, nlev=nlev)
        heated = np.zeros_like(state[LONGWAVE])
        heated[0] = 15.0 / (Constants.read().cp * _mass(state)[0])
        for changed in ({}, {SHORTWAVE: heated}, {SENSIBLE: state[SENSIBLE] + 15.0}):
            _cloudy().array_call({**state, **changed}, STEP)
        base, radiation, flux = (closure.entrainment_rate[0] for closure in results)
        return (radiation - base) / (flux - base)

    coarse, fine = ratio(60), ratio(200)
    assert abs(coarse - 1.0) < 0.04
    assert abs(fine - 1.0) < abs(coarse - 1.0)


def test_entrainment_under_a_cooling_cloud_top_by_hand(monkeypatch):
    """One step of a layer full of cloud, 40 W m^-2 leaving at its top, in layers of 5 m.

    The buoyancy flux of the surface's heat H and water E is c_s H + c_q E, and falls to
    the entrainment flux at the top. Cooling by F there adds c_s F x. The average over the
    layer of each is half of its largest value, and w*^3 is 2 g h / theta_v times it. So

        w_e = 0.15 (c_s H + c_q E + c_s F + 5 u*^3 theta_v / (g h))
              / ([theta_v] + 0.15 ((c_s - c_0) [s/c_p] + (c_q - q_0) [q])).
    """
    results, calls = _record(monkeypatch)
    state = _fog(jump=0.03, nlev=200, top=0.9)
    _cloudy().array_call(state, timedelta(seconds=1))
    (heat, theta, theta_v, q, _, _, z, _, surface), closure = calls[0][0][:9], results[0]
    c, h, i = Constants.read(), closure.height[0], 0
    top = int(np.argmax(z[:, i] >= h))
    middle = top // 2
    T, p = state["air_temperature"][middle, i], state["air_pressure"][middle, i]
    c_s, c_q = _slopes_in_cloud(T, p, theta[middle, i])
    c_0, q_0 = 1.0 + c.eps_v * q[0, i], c.eps_v * theta[middle, i]
    jump = {name: field[top, i] - field[top - 1, i] for name, field in (("theta_v", theta_v), ("heat", heat), ("q", q))}
    cooling = 40.0 / (c.cp * surface.rho[i])
    drive = (c_s * surface.heat_flux[i] + c_q * surface.moisture_flux[i] + c_s * cooling
             + 5.0 * surface.ustar[i] ** 3 * theta_v[0, i] / (c.g * h))
    expected = 0.15 * drive / (jump["theta_v"] + 0.15 * ((c_s - c_0) * jump["heat"] + (c_q - q_0) * jump["q"]))
    np.testing.assert_allclose(closure.entrainment_rate[i], expected, rtol=0.04)


def test_what_the_closure_is_given(monkeypatch):
    """The parcel has the potential temperature of the closure, relative to the surface
    pressure, which is not the reference pressure here."""
    _, calls = _record(monkeypatch)
    state = _cloud_topped(fraction=0.7)
    for name in ("air_pressure", "air_pressure_on_interface_levels", "surface_air_pressure"):
        state[name] = 0.8 * state[name]
    state[SHORTWAVE] = -0.25 * state[LONGWAVE]
    _cloudy().array_call(state, STEP)
    args, keywords = calls[0]
    cloud, (lift, theta, _) = keywords["cloud"], _lift(state, np, Constants.read())
    assert (lift > 0.1).any()
    np.testing.assert_allclose(cloud.lift, lift, rtol=0, atol=1e-10)
    np.testing.assert_allclose(args[1], theta, rtol=1e-13)
    np.testing.assert_array_equal(cloud.fraction, state[FRACTION])
    np.testing.assert_array_equal(cloud.T, state["air_temperature"])
    np.testing.assert_allclose(cloud.heating, 0.75 * state[LONGWAVE], rtol=1e-13)
    c = Constants.read()
    assert (keywords["Rv"], keywords["latent_heat"], keywords["cp"]) == (get_condensible_constants().Rv, c.Lv, c.cp)


def test_cloud_raises_h_and_entrainment(monkeypatch):
    results, _ = _record(monkeypatch)
    state = _cloud_topped(cooling=60.0)
    climt.YSUBoundaryLayer(surface_fluxes="external").array_call(state, STEP)
    _cloudy().array_call(state, STEP)
    published, cloudy = results
    assert published.convective.all() and cloudy.convective.all()
    assert (cloudy.height > published.height).all()
    assert (cloudy.entrainment_rate > 1.5 * published.entrainment_rate).all()
    # stirred from the top as well
    middle = np.argmax(_height(state)[:, 0] > 500.0)
    assert (cloudy.K_heat[middle] > 1.2 * published.K_heat[middle]).all()


def test_each_level_takes_its_own_cloud_fraction(monkeypatch):
    """The depth compares every level with a parcel that is saturated in proportion to that
    level's cloud fraction. Cloud over the inversion alone deepens the layer; under it, not."""
    results, _ = _record(monkeypatch)
    state = _cloud_topped(cooling=0.0, fraction=0.0)
    inside = state["specific_humidity"] > 5e-3
    first_above = ~inside & np.concatenate([inside[:1], inside[:-1]])
    for cloudy in (inside & False, inside & (_height(state) < 700.0), first_above):
        state[FRACTION] = 1.0 * cloudy
        _cloudy().array_call(state, STEP)
    clear, below, above = (closure.height for closure in results)
    np.testing.assert_array_equal(below, clear)
    assert (above > clear).all()


def test_shortwave_heating_offsets_longwave_cooling():
    state = _cloud_topped(cooling=60.0)
    with_both = _cloudy().array_call({**state, SHORTWAVE: -state[LONGWAVE]}, STEP)
    with_none = _cloudy().array_call({**state, LONGWAVE: 0.0 * state[LONGWAVE]}, STEP)
    with_one = _cloudy().array_call(state, STEP)
    for both, none in zip(with_both, with_none):
        for name in none:
            np.testing.assert_array_equal(both[name], none[name], err_msg=name)
    assert np.abs(with_one[1]["air_temperature"] - with_none[1]["air_temperature"]).max() > 1e-3


def test_the_tendencies_are_read_in_degrees_per_day():
    """As the radiation reports them. In the call with raw arrays they are K s^-1."""
    raw = _cloud_topped()
    component = _cloudy()
    state = climt.get_default_state([component], grid_state=climt.get_grid(nx=2, ny=1, nz=60))
    for name in component.input_properties:
        scale = DAY if name in (LONGWAVE, SHORTWAVE) else 1.0
        units = {LONGWAVE: "degK day^-1", SHORTWAVE: "degK day^-1"}.get(name, state[name].attrs["units"])
        assert state[name].attrs["units"] == units
        if name in raw:
            state[name].values[:] = scale * raw[name].reshape(state[name].shape)
    _, new = component(state, STEP)
    _, expected = component.array_call({**raw}, STEP)
    np.testing.assert_allclose(new["air_temperature"].values.reshape(60, 2), expected["air_temperature"], rtol=1e-13)
    _, no_radiation = component.array_call({**raw, LONGWAVE: 0.0 * raw[LONGWAVE]}, STEP)
    assert np.abs(no_radiation["air_temperature"] - expected["air_temperature"]).max() > 1e-3


def test_a_default_state_has_no_cloud_and_no_heating():
    state = climt.get_default_state([_cloudy()], grid_state=climt.get_grid(nx=1, ny=1, nz=10))
    for name in (FRACTION, LONGWAVE, SHORTWAVE):
        assert state[name].dims[0] == "mid_levels"
        np.testing.assert_array_equal(state[name].values, 0.0)


# ----------------------------------------------------------- the entrainment rate

def _fog(**options):
    """Cloud from the ground to 300 m under much drier air that is 3.2 K warmer."""
    options = {"depth": 300.0, "base": -1.0, "humidity": 0.0118, "above": 1e-3, "jump": 0.011, **options}
    return _cloud_topped(cooling=40.0, **options)


def test_the_amplification_of_entrainment_is_at_most_two(monkeypatch):
    """Dry air over cloud: what is entrained evaporates cloud, sinks and entrains more. Past
    the bound the rate is twice what the surface and the radiation drive."""
    results, calls = _record(monkeypatch)
    corrections = []

    def spy(*args):
        corrections.append(buoyancy_gain_and_damping(*args))
        return corrections[-1]

    monkeypatch.setattr(closure_module, "buoyancy_gain_and_damping", spy)
    state = _fog()
    _cloudy().array_call(state, timedelta(seconds=1))
    (gain, damping), closure = corrections[0], results[0]
    (_, theta, theta_v, *_, surface), _ = calls[0][0][:9], calls[0][1]
    g, params = calls[0][0][14], YSUParams()
    top = (calls[0][0][6] >= closure.height).argmax(axis=0)
    jump = theta_v[top, [0, 1]] - theta_v[top - 1, [0, 1]]
    assert (jump > 0.01).all() and (damping < 0.0).all()
    F = params.entrainment_ratio * theta_v[0] / (g * closure.height * jump)
    assert (1.0 + F * damping < 0.5).all()
    buoyancy_flux = surface.heat_flux + surface.moisture_flux * calls[0][0][15] * theta[0]
    first_height = closure_module._convective_layer(
        *calls[0][0][1:3], *calls[0][0][4:9], g, *calls[0][0][15:18], np).first_height
    velocity_cubed = g / theta[0] * buoyancy_flux * first_height + params.entrainment_shear * surface.ustar ** 3
    np.testing.assert_allclose(closure.entrainment_rate, 2.0 * F * (velocity_cubed + gain), rtol=1e-6)


def test_the_cap_on_entrainment_is_the_surfaces(monkeypatch):
    """w_e is at most the w_m of the surface's buoyancy flux and shear, with cloud too."""
    results, _ = _record(monkeypatch)
    state = _cloud_topped(depth=150.0, base=-1.0, wind=40.0, jump=0.0, cooling=100.0, above=0.0098)
    state["surface_roughness_length"][:] = 0.1
    state["air_temperature"][4:] -= 0.2
    state[FRACTION] *= 0.01         # too little cloud to change the depth
    climt.YSUBoundaryLayer(surface_fluxes="external").array_call(state, STEP)
    _cloudy().array_call(state, STEP)
    published, cloudy = results
    assert (published.entrainment_rate > 1.0).all()
    np.testing.assert_array_equal(cloudy.height, published.height)
    np.testing.assert_array_equal(cloudy.entrainment_rate, published.entrainment_rate)
    assert (cloudy.K_heat[1] > published.K_heat[1]).all()


def test_a_layer_warmed_at_its_top_does_not_entrain_backwards(monkeypatch):
    results, _ = _record(monkeypatch)
    _cloudy().array_call(_cloud_topped(cooling=-300.0), STEP)
    np.testing.assert_array_equal(results[0].entrainment_rate, 0.0)


# ----------------------------------------------------------------- K and momentum

def test_K_is_never_negative():
    """The interface under the top layer can lie above h, where h - z is negative."""
    state = _random_cloudy(np.random.default_rng(4), 3000)
    with pytest.MonkeyPatch.context() as patch:
        results, calls = _record(patch)
        _cloudy().array_call(state, STEP)
    closure, z_interior = results[0], calls[0][0][7][1:-1]
    height = closure.height
    assert (closure.convective & ((z_interior > height) & (closure.vapour != 0.0)).any(axis=0)).any()
    for K in (closure.K_heat, closure.K_scalar, closure.K_momentum):
        assert K.min() > 0.0


def test_the_counter_gradient_of_momentum_is_no_larger_than_the_published(monkeypatch):
    """Only eddies from the ground carry the surface's stress upwards, and cloud makes the
    velocity that it is divided by larger."""
    results, _ = _record(monkeypatch)
    state = _cloud_topped(cooling=100.0, wind=8.0)
    for component in (climt.YSUBoundaryLayer, functools.partial(climt.YSUBoundaryLayer, cloud_buoyancy=True)):
        component(surface_fluxes="external", entrainment=False).array_call(state, STEP)
    published, cloudy = (closure.momentum_u[:15] / closure.K_momentum[:15] for closure in results)
    assert (published < 0.0).all()
    assert (np.abs(cloudy) <= np.abs(published)).all() and (np.abs(cloudy) < 0.9 * np.abs(published)).any()


@pytest.mark.parametrize("drag", (1e-6, 1e-4, 1e-3))
@pytest.mark.parametrize("wind", (0.0, 0.3, 1.0))
def test_calm_air_under_a_cooling_cloud_top_keeps_its_wind(wind, drag):
    """With the cloud's w*^3 in the numerator of the counter-gradient, as in the Fortran's
    cloud-top term, u* near zero gave winds of 1e8 m/s."""
    state = _cloud_topped(cooling=100.0, wind=wind)
    state[C_M], state[C_H] = np.full(2, drag), np.full(2, 1e-3)
    for _ in range(20):
        _, new = _cloudy(diagnostics=[]).array_call(state, timedelta(minutes=30))
        for name in ("eastward_wind", "northward_wind"):
            assert np.abs(new[name] - state[name]).max() <= 1.0 * wind
        state.update(new)


# ----------------------------------------------------------------------- budgets

@pytest.mark.parametrize("seconds", (600, 3600))
def test_humidity_stays_non_negative_with_cloud(seconds):
    for state in (_random_cloudy(np.random.default_rng(0), 5000), _fog(top=0.9)):
        diagnostics, new = _cloudy().array_call(state, timedelta(seconds=seconds))
        _assert_finite(diagnostics, new)
        assert new["specific_humidity"].min() >= -1e-15


def test_the_vapour_limit_comes_after_the_cloud(monkeypatch):
    """Cloud makes entrainment fast enough to take more than there is in a step of four hours. The limit holds
    the final rate, and the eddies driven from the cloud follow from that rate."""
    results, calls = _record(monkeypatch)
    state, seconds = _fog(top=0.9), 4 * 3600.0
    _cloudy().array_call(state, timedelta(seconds=seconds))
    monkeypatch.setattr(closure_module, "_limited_by_vapour", lambda rate, *args: rate)
    _cloudy().array_call(state, timedelta(seconds=seconds))
    rho, nothing = calls[0][0][12], np.zeros((1, 2))

    def left(closure):
        """Humidity after the entrainment flux alone, before any mixing refills the layer."""
        flux = np.concatenate([nothing, rho * closure.vapour, nothing])
        return (state["specific_humidity"] - seconds * np.diff(flux, axis=0) / _mass(state)).min(axis=0)

    np.testing.assert_allclose(left(results[0]), 0.0, atol=1e-15)
    assert (left(results[1]) < -1e-3).all()
    assert (results[0].entrainment_rate < results[1].entrainment_rate).all()
    middle = np.argmax(_height(state)[:, 0] > 200.0)
    assert (results[0].K_heat[middle] < results[1].K_heat[middle]).all()


@pytest.mark.parametrize("dt", (90, 900))
@pytest.mark.parametrize("mode", ("bulk", "external", None))
def test_budgets_close_with_cloud(mode, dt):
    for state in (_cloud_topped(), _cloud_topped(cooling=100.0, fraction=0.4, wind=15.0)):
        diagnostics, new = _cloudy(mode).array_call(state, timedelta(seconds=dt))
        assert np.abs(new["air_temperature"] - state["air_temperature"]).max() > 1e-3
        _assert_budgets_close(state, diagnostics, new, dt, mode)


def test_methane_cloud_runs_and_closes():
    """Titan's cloud is on methane's own saturation curve."""
    with planet("titan"):
        T0 = 93.5
        state = _cloud_topped(planet_name="titan", cooling=1.0, depth=1500.0, base=900.0, above=0.02,
                              humidity=0.95 * huang_q_sat(T0, 1e5, saturation_params()), sensible=5.0, latent=5.0, jump=0.1)
        diagnostics, new = _cloudy().array_call(state, STEP)
        _assert_finite(diagnostics, new)
        _assert_budgets_close(state, diagnostics, new, 900.0, "external")
        published, _ = climt.YSUBoundaryLayer(surface_fluxes="external").array_call(state, STEP)
        assert (_lift(state, np, Constants.read())[0] > 0.0).any()
    height = "boundary_layer_height"
    assert (diagnostics[height] > published[height]).all()


# --------------------------------------------------------------------------- JAX

def _to_jax(state):
    return {name: pytest.importorskip("jax").numpy.asarray(value) for name, value in state.items()}


@pytest.mark.jax
@pytest.mark.parametrize("mode", ("bulk", "external"))
def test_jax_is_numpy_with_cloud(mode):
    """To 1e-12 of each value; in the random columns, where winds pass through zero, to
    1e-12 of the column's largest. The sensible heat fluxes as in ``test_ysu_jax.py``."""
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    component = _cloudy(mode)
    for state, spread in ((_cloud_topped(), False), (_cloud_topped(fraction=0.3), False),
                          (_random_cloudy(np.random.default_rng(6), 300), True)):
        expected = component.array_call(state, STEP)
        found = jax.jit(lambda state: component.array_call(state, STEP))(_to_jax(state))
        for found_part, expected_part in zip(found, expected):
            for name, values in expected_part.items():
                atol = 1e-9 if "sensible" in name else 1e-14
                size = np.abs(values).max(axis=0) if spread else np.abs(values)
                assert (np.abs(np.asarray(found_part[name]) - values) <= 1e-12 * size + atol).all(), name


def _above_only():
    state = _cloud_topped(cooling=0.0, fraction=0.0)
    return {**state, FRACTION: 1.0 * (_height(state) > 1500.0)}


#: What the gradients are taken in.
CLOUDS = {
    "no cloud": lambda: _cloud_topped(fraction=0.0),
    "no cloud, no heating": lambda: _cloud_topped(fraction=0.0, cooling=0.0),
    "overcast": _cloud_topped,
    "overcast, no heating": lambda: _cloud_topped(cooling=0.0),
    "broken": lambda: _cloud_topped(fraction=0.4),
    "above the layer only": _above_only,
    "calm": lambda: _cloud_topped(wind=0.0),
    "no surface flux": lambda: _cloud_topped(sensible=0.0, latent=0.0),
    "warmed at the top": lambda: _cloud_topped(cooling=-300.0),
    "bone dry": lambda: _cloud_topped(humidity=0.0, above=0.0),
    "past the bound on entrainment": lambda: _fog(),
    "random": lambda: _random_cloudy(np.random.default_rng(8), 2000),
}


@functools.lru_cache(maxsize=None)
def _loss():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    component = _cloudy()

    def loss(state, parameters):
        _, new = component.with_jax_parameters(parameters).array_call(state, STEP)
        weights = jax.numpy.linspace(1.0, 2.0, new["air_temperature"].shape[0])[:, None]
        return sum(scale * jax.numpy.sum(weights * new[name]) for name, scale in (
            ("air_temperature", 1.0), ("specific_humidity", 1e3), ("eastward_wind", 1.0)))

    return jax.jit(loss), jax.jit(jax.grad(loss, argnums=(0, 1))), component.jax_parameters()


@pytest.mark.jax
@pytest.mark.parametrize("cloud", CLOUDS)
def test_gradients_with_cloud_are_finite(cloud):
    _, gradient, parameters = _loss()
    in_state, in_parameters = gradient(_to_jax(CLOUDS[cloud]()), parameters)
    for name, value in {**in_state, **in_parameters}.items():
        assert np.isfinite(value).all(), name


@pytest.mark.jax
def test_gradients_with_cloud_match_finite_differences():
    loss, gradient, parameters = _loss()
    state = _cloud_topped(fraction=0.6)
    in_state, in_parameters = gradient(_to_jax(state), parameters)
    cloudy = int(np.flatnonzero(state[FRACTION][:, 0])[3])
    coldest = int(np.argmin(state[LONGWAVE][:, 0]))
    # Large enough that round-off of the loss, 5e4, does not show in the difference.
    steps = {FRACTION: (cloudy, 3e-3), LONGWAVE: (coldest, 3e-7), "specific_humidity": (0, 1e-8),
             "air_temperature": (coldest, 1e-5), LATENT: (0, 1e-2), SENSIBLE: (0, 1e-2)}
    for name, (level, step) in steps.items():
        where = (level, 0) if state[name].ndim == 2 else (0,)
        ends = []
        for sign in (1.0, -1.0):
            moved = state[name].copy()
            moved[where] += sign * step
            ends.append(float(loss(_to_jax({**state, name: moved}), parameters)))
        slope = (ends[0] - ends[1]) / (2.0 * step)
        assert slope != 0.0
        np.testing.assert_allclose(in_state[name][where], slope, rtol=1e-4, err_msg=name)
    name, x = "entrainment_ratio", parameters["entrainment_ratio"]
    ends = [float(loss(_to_jax(state), {**parameters, name: x + step})) for step in (1e-5, -1e-5)]
    np.testing.assert_allclose(in_parameters[name], (ends[0] - ends[1]) / 2e-5, rtol=1e-4)


@pytest.mark.jax
def test_a_new_gas_constant_reaches_the_saturation_curve():
    """R_d is in epsilon = R_d / R_v of the parcel's saturation humidity as well."""
    from sympl import set_constant

    name, units, new = "gas_constant_of_dry_air", "J kg^-1 K^-1", 250.0
    state, old = _cloud_topped(), get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
    found = _cloudy().with_jax_parameters(
        {"Rd": new, "eps_v": get_condensible_constants().Rv / new - 1.0}).array_call(state, STEP)
    set_constant(name, new, units)
    try:
        expected = _cloudy().array_call(state, STEP)
    finally:
        set_constant(name, old, units)
    for found_part, expected_part in zip(found, expected):
        for key in expected_part:
            np.testing.assert_array_equal(found_part[key], expected_part[key], err_msg=key)


def _cloudy_state(component, grid):
    """A default state with a cloudy layer; the radiation's tendencies are in degK day^-1."""
    state = climt.get_default_state([component], grid_state=grid)
    sigma = state["air_pressure"].values / state["surface_air_pressure"].values[None]
    state["air_temperature"].values[:] = np.maximum(289.0 * sigma ** 0.28, 289.0 * sigma ** 0.19 - 6.0)
    state["specific_humidity"].values[:] = np.where(sigma > 0.88, 0.0095, 2e-3 * sigma)
    state["eastward_wind"].values[:] = 6.0
    state["surface_temperature"].values[:] = 291.0
    state["surface_specific_humidity"].values[:] = 0.013
    state[FRACTION].values[:] = np.where((sigma > 0.88) & (sigma < 0.95), 0.8, 0.0)
    state[LONGWAVE].values[:] = np.where((sigma > 0.88) & (sigma < 0.92), -60.0, 0.0)
    state["time"] = datetime(2000, 1, 1)
    return state


@pytest.mark.jax
def test_the_column_model_builder_runs_it():
    pytest.importorskip("jax")
    models = []
    for backend, cloud in (("jax", True), ("numba", True), ("numba", False)):
        component = climt.YSUBoundaryLayer(cloud_buoyancy=cloud)
        state = _cloudy_state(_cloudy(), climt.get_grid(nx=1, ny=1, nz=40))
        models.append(climt.build_column_model(
            state, timestep=timedelta(minutes=10), steppers=[component], backend=backend))
        models[-1].run(10, outputs=["air_temperature"])
    found, expected, without = (np.asarray(model.state["air_temperature"]) for model in models)
    np.testing.assert_allclose(found, expected, rtol=1e-10)
    assert np.abs(expected - without).max() > 1e-2


@pytest.mark.jax
def test_the_gcm_builder_runs_it():
    pytest.importorskip("jax")
    pytest.importorskip("gfs_dynamical_core.jax.pure_step")
    import sympl
    from gfs_dynamical_core.component_jax import GFSDynamicsJAX

    def wrapped():
        return sympl.TimeDifferencingWrapper(climt.YSUBoundaryLayer(cloud_buoyancy=True))

    grid = climt.get_grid(nx=31, ny=16, nz=20)
    state = climt.get_default_state([GFSDynamicsJAX], grid_state=grid)
    for name, value in _cloudy_state(_cloudy("bulk"), grid).items():
        state[name] = value
    model = climt.build_gcm(state, timestep=timedelta(minutes=10), tendency_components=[wrapped()], backend="jax")
    dycore = GFSDynamicsJAX(tendency_component_list=[wrapped()])
    for _ in range(5):
        diagnostics, new = dycore(state, timedelta(minutes=10))
        state.update(new)
        state.update(diagnostics)
    model.run(5, outputs=["air_temperature"])
    spec = model.specs["air_temperature"]
    np.testing.assert_allclose(np.asarray(model.state["air_temperature"]),
                               state["air_temperature"].transpose(*spec.dims).values, rtol=1e-10)


# ------------------------------------------------------- a marine cloud deck

def _dycoms_rf01(spacing, step, hours=6, **options):
    """Entrainment rate (mm/s) of the inversion of DYCOMS-II RF01 as Stevens and Moeng (2003)
    set it up, over the last three hours: dz_i/dt + D z_i.

    A layer 840 m deep under an inversion of 10 K, given its surface fluxes, longwave cooling
    as a function of cloud water, and subsidence w = -D z. The cloud is diagnosed, as a climate
    model without cloud water has it: 0.2 g/kg wherever the air is within 5% of saturation,
    and what condenses rains out.
    """
    c, params = Constants.read(), saturation_params()
    ps, D, speed, sensible, latent, z_start = 101780.0, 3.75e-6, 7.35, 20.0, 115.0, 840.0
    q_above = 1.5e-3
    z_int = np.arange(0.0, 1600.0 + spacing, spacing)
    z, dz = 0.5 * (z_int[1:] + z_int[:-1]), np.diff(z_int)
    part_below = np.clip((z_start - z_int[:-1]) / dz, 0.0, 1.0)       # the inversion can lie inside a layer
    theta = 289.0 * part_below + (1.0 - part_below) * (299.0 + np.cbrt(np.maximum(z - z_start, 1e-6)))
    q = 9e-3 * part_below + (1.0 - part_below) * q_above
    log_p, p_int, p = math.log(ps), [ps], []
    for k in range(z.size):
        def warmth(log_pressure):
            return c.g / (c.Rd * theta[k] * (math.exp(log_pressure) / 1e5) ** (c.Rd / c.cp) * (1.0 + c.eps_v * q[k]))
        middle = log_p - 0.5 * dz[k] * warmth(log_p)
        p.append(math.exp(middle))
        log_p -= dz[k] * warmth(middle)
        p_int.append(math.exp(log_p))
    p, p_int = np.array(p)[:, None], np.array(p_int)[:, None]
    mass = -np.diff(p_int[:, 0]) / c.g
    rho1 = mass[0] / dz[0]

    def condense(T, q):
        """Temperature and humidity after all condensate has rained out."""
        q_sat, _ = huang_q_sat_and_slope_array(T[:, None], p, params)
        wet, start = q > q_sat[:, 0], T
        for _ in range(12):
            q_sat, slope = (x[:, 0] for x in huang_q_sat_and_slope_array(T[:, None], p, params))
            T = np.where(wet, T - (T - start - c.Lv / c.cp * (q - q_sat)) / (1.0 + c.Lv / c.cp * slope), T)
        return T, np.where(wet, huang_q_sat(T, p[:, 0], params), q)

    component = _cloudy(friction_heating=False, diagnostics=[], gustiness=1e-3, **options)
    T, q = condense(theta * (p[:, 0] / 1e5) ** (c.Rd / c.cp), q)
    T_top, q_top = T[-1], q[-1]
    cloud_water = np.where((z < z_start) & (q >= 0.95 * huang_q_sat(T, p[:, 0], params)), 2e-4, 0.0)
    ones, history = np.ones(1), []
    for i in range(int(hours * 3600 / step) + 1):
        middle = 0.5 * (q[0] + q_above)
        j = int(np.argmax(q < middle))
        z_i = z[j - 1] + (z[j] - z[j - 1]) * (q[j - 1] - middle) / (q[j - 1] - q[j])
        history.append((i * step, z_i))
        optical_depth = np.concatenate([[0.0], np.cumsum(85.0 * mass * cloud_water)])
        over = np.maximum(z_int - z_i, 0.0)
        net = (70.0 * np.exp(optical_depth - optical_depth[-1]) + 22.0 * np.exp(-optical_depth)
               + 1.13 * c.cp * D * (over ** (4.0 / 3.0) / 4.0 + z_i * np.cbrt(over)))
        warming = -np.diff(net) / (c.cp * mass)
        state = {
            "air_temperature": T[:, None], "specific_humidity": q[:, None],
            "eastward_wind": np.full_like(p, speed), "northward_wind": np.zeros_like(p),
            "air_pressure": p, "air_pressure_on_interface_levels": p_int, "surface_air_pressure": ps * ones,
            "surface_temperature": (T[0] + 2.1 + c.g * z[0] / c.cp) * ones, "surface_specific_humidity": q[0] * ones,
            SENSIBLE: sensible * ones, LATENT: latent * ones, C_M: 1.1e-3 * ones, C_H: 1.1e-3 * ones,
            FRACTION: 1.0 * (cloud_water > 0.0)[:, None], SHORTWAVE: np.zeros_like(p),
            LONGWAVE: np.where(z > z_i + spacing, 0.0, warming)[:, None]}
        _, new = component.array_call(state, timedelta(seconds=step))
        T, q = new["air_temperature"][:, 0] + step * warming, new["specific_humidity"][:, 0]
        for field, sinks_dry in ((T, True), (q, False)):        # upwind subsidence of c_p T + g z and q
            gradient = np.diff(field) / dz[:-1] + (c.g / c.cp if sinks_dry else 0.0)
            field[:-1] += step * D * z_int[1:-1] * gradient
        T[-1], q[-1] = T_top, q_top
        T, q = condense(T, q)
        cloud_water = np.where((z < z_i) & (q >= 0.95 * huang_q_sat(T, p[:, 0], params)), 2e-4, 0.0)
    assert rho1 == pytest.approx(1.22, abs=0.03)
    seconds, heights = np.array(history).T
    last = seconds >= seconds[-1] - 3 * 3600.0
    return 1e3 * (np.polyfit(seconds[last], heights[last], 1)[0] + D * heights[last].mean())


@pytest.mark.slow
def test_dycoms_rf01_entrainment():
    """Catches a closure that has lost what cloud adds to w*^3 (1.8 mm/s), or that thins the
    deck and lets the inversion fall or run up. It is no test of the closure's size: with
    gain and damping halved or doubled the rate stays inside these bounds. Single steps
    test the size: radiation against sensible heat, and a cooling cloud top by hand."""
    entrainment_mm_per_s = _dycoms_rf01(spacing=25.0, step=60.0)
    assert 2.6 < entrainment_mm_per_s < 3.7       # the inversion holds its height at 3.2
