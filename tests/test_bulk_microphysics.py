"""BulkMicrophysics: cloud and rain in columns, for water and for methane. Budgets, limits, step lengths, JAX."""
import importlib.util
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pytest
from sympl import get_constant, register_tracer

import climt
from climt import BulkMicrophysics
from climt._core.cloud_physics import (
    budget_constants, condensation_constants, condensing_mass, rain_constants, rain_rates)
from climt._core.condensibles import get_condensible_constants
from climt._core.exceptions import ConstantNotFoundError
from tests.test_cloud_physics import saturation_ratio

T, Q, CLOUD, RAIN = ("air_temperature", "specific_humidity", "cloud_liquid_water_mixing_ratio",
                     "mass_fraction_of_liquid_precipitation_in_air")
P, P_INT = "air_pressure", "air_pressure_on_interface_levels"
#: Surface pressure (Pa) and the range of temperature (K) of the random columns.
PLANETS = {"earth": (1e5, 225., 305.), "titan": (1.467e5, 75., 94.)}
planets = pytest.mark.parametrize("profile", PLANETS)


class Planet:
    """A component built on a planet, and what the tests need of it."""

    def __init__(self, profile, **kwargs):
        climt.load_atmospheric_properties(profile)
        try:
            self.component = BulkMicrophysics(**kwargs)
            self.c = budget_constants(condensation_constants())
            self.L = get_condensible_constants().Lv
            self.g = get_constant("gravitational_acceleration", "m/s^2")
        finally:
            climt.reset_atmospheric_properties()

    def mass(self, state):
        return -np.diff(state[P_INT], axis=0) / self.g

    def water(self, state):
        return self.mass(state) * (state[Q] + state[CLOUD] + state[RAIN])

    def heat(self, state):
        return self.mass(state) * (self.c.cp_dry * state[T] + self.L * state[Q])

    def humidity(self, state, dry):
        return saturation_ratio(self.mass(state) * state[Q], dry, state[T], state[P], self.c)

    def dry(self, state):
        return self.mass(state) - self.water(state)


@pytest.fixture(scope="module")
def planet_of():
    """{profile: Planet}: a component fits its rain when it is built, which takes a second."""
    made = {}

    def one(profile):
        if profile not in made:
            made[profile] = Planet(profile)
        return made[profile]

    return one


def random_columns(planet, profile, nlev=25, ncol=40, seed=0):
    """Humidity from 0.2 to 1.3, cloud in half the layers, rain in half, some of both a little below 0."""
    rng = np.random.default_rng(seed)
    ps, low, high = PLANETS[profile]
    p_int = np.linspace(1., .1, nlev + 1)[:, None] * ps * rng.uniform(.97, 1.03, ncol)
    p = .5 * (p_int[1:] + p_int[:-1])
    shape = p.shape
    warm = rng.uniform(low, high, shape)
    share = saturation_ratio(1e-9, 1., warm, p, planet.c) / 1e-9            # humidity per kg/kg, where it is small
    state = {T: warm, Q: np.minimum(rng.uniform(.2, 1.3, shape) / share, .1), P: p, P_INT: p_int}
    for name, most in ((CLOUD, 3e-3), (RAIN, 2e-3)):
        amount = rng.uniform(0., most, shape) * (rng.random(shape) > .5)
        state[name] = np.where(rng.random(shape) > .95, -1e-9, amount)
    return state


def step(component, state, seconds):
    diagnostics, new = component.array_call(state, timedelta(seconds=seconds))
    return diagnostics, {**state, **new}


@planets
@pytest.mark.parametrize("seconds", (1, 600, 3600))
def test_heat_and_water_close_and_nothing_is_above_saturation(planet_of, profile, seconds):
    planet = planet_of(profile)
    state = random_columns(planet, profile)
    diagnostics, new = step(planet.component, state, seconds)
    fallen = diagnostics["precipitation_amount"]
    water = planet.water(new).sum(0) + fallen - planet.water(state).sum(0)
    heat = planet.heat(new).sum(0) - planet.heat(state).sum(0)
    assert np.max(np.abs(water) / planet.water(state).sum(0)) < 1e-14
    assert np.max(np.abs(heat) / planet.heat(state).sum(0)) < 1e-14
    assert np.all(fallen >= 0) and fallen.sum() > 0
    for name in (Q, CLOUD, RAIN):
        assert np.all(new[name] >= np.minimum(state[name], 0.) * (1 + 1e-12))
    # The dry air of a layer is that of the start of the step: rain that comes in takes none away.
    ratio = planet.humidity(new, planet.dry(state))
    assert ratio.max() <= 1 + 1e-12
    assert np.any(new[CLOUD] > 0) and np.any(new[CLOUD] == 0) and np.any(new[T] < state[T])


@planets
def test_dry_air_stays_bit_for_bit(planet_of, profile):
    planet = planet_of(profile)
    state = random_columns(planet, profile)
    state[Q] = .5 * np.minimum(state[Q], .4 / saturation_ratio(1., 1e9, state[T], state[P], planet.c) / 1e9)
    state[CLOUD], state[RAIN] = np.zeros_like(state[Q]), np.zeros_like(state[Q])
    diagnostics, new = step(planet.component, state, 600)
    for name in (T, Q, CLOUD, RAIN):
        np.testing.assert_array_equal(new[name], state[name])
    assert np.all(diagnostics["precipitation_amount"] == 0)
    assert np.all(diagnostics["cloud_area_fraction_in_atmosphere_layer"] == 0)


def test_without_rain_it_is_condensing_mass():
    planet = Planet("earth", threshold=np.inf)
    state = random_columns(planet, "earth")
    state[RAIN] = np.zeros_like(state[Q])
    _, new = step(planet.component, state, 600)
    mass = planet.mass(state)
    x = condensing_mass(mass, mass * state[Q], mass * state[CLOUD], 0., state[T], state[P], 1., True, planet.c)
    np.testing.assert_allclose(new[Q], state[Q] - x / mass, rtol=1e-13)
    np.testing.assert_allclose(new[CLOUD], state[CLOUD] + x / mass, rtol=1e-12, atol=1e-18)
    np.testing.assert_allclose(new[T], state[T] + planet.L * x / (planet.c.cp_dry * mass), rtol=1e-14)
    assert np.all(new[RAIN] == 0)


def test_the_cloud_cover_is_all_or_nothing(planet_of):
    planet = planet_of("earth")
    state = random_columns(planet, "earth")
    diagnostics, new = step(planet.component, state, 600)
    np.testing.assert_array_equal(diagnostics["cloud_area_fraction_in_atmosphere_layer"], new[CLOUD] > 0)
    without = BulkMicrophysics(output_cloud_fraction=False)
    assert "cloud_area_fraction_in_atmosphere_layer" not in without.diagnostic_properties
    assert "cloud_area_fraction_in_atmosphere_layer" not in without.array_call(state, timedelta(seconds=60))[0]
    assert "cloud_area_fraction_in_atmosphere_layer" in BulkMicrophysics.diagnostic_properties


@planets
def test_cloud_that_evaporates_leaves_none(planet_of, profile):
    """Not the 1e-21 kg/kg of round-off, which would count as a cloud cover of 1 in clear air."""
    planet = planet_of(profile)
    state = random_columns(planet, profile, ncol=200)
    full = state[Q] / saturation_ratio(state[Q], 1. - state[Q], state[T], state[P], planet.c)
    state[Q], state[RAIN] = .3 * np.minimum(full, .1), 0. * full
    state[CLOUD] = np.random.default_rng(5).uniform(0., 1e-5, full.shape)
    diagnostics, new = step(planet.component, state, 600)
    gone = new[Q] >= (state[Q] + state[CLOUD]) * (1 - 1e-12)
    assert gone.mean() > .3
    assert np.all(new[CLOUD][gone] == 0)
    assert np.all(diagnostics["cloud_area_fraction_in_atmosphere_layer"][gone] == 0)


@planets
@pytest.mark.parametrize("below", (1e-9, 1e-6, 1e-5))
def test_cloud_below_zero_takes_what_condenses(planet_of, profile, below):
    """Also where that is less than what the cloud lacks: no water may go missing."""
    planet = planet_of(profile)
    state = random_columns(planet, profile, ncol=100)
    rng = np.random.default_rng(6)
    state[CLOUD], state[RAIN] = np.full_like(state[Q], -below), np.zeros_like(state[Q])
    share = state[Q] / saturation_ratio(state[Q], 1. - state[Q], state[T], state[P], planet.c)
    state[Q] = np.minimum(share, .1)
    for _ in range(20):                                             # saturated air, with the dry air there is
        state[Q] = state[Q] / saturation_ratio(state[Q], 1. - state[Q] + below, state[T], state[P], planet.c)
    state[Q] = state[Q] + rng.uniform(0., 3., state[Q].shape) * below
    diagnostics, new = step(planet.component, state, 600)
    part = (new[CLOUD] > -below) & (new[CLOUD] < 0)
    assert part.mean() > .1
    water = planet.water(new).sum(0) + diagnostics["precipitation_amount"] - planet.water(state).sum(0)
    assert np.max(np.abs(water) / planet.water(state).sum(0)) < 1e-14


def test_air_that_would_boil_and_air_without_vapour(planet_of):
    planet = planet_of("earth")
    state = random_columns(planet, "earth", ncol=4)
    state[T] = state[T] + np.array([0., 100., 200., 300.])
    state[Q][:, ::2] = 0.
    for seconds in (1, 3600):
        diagnostics, new = step(planet.component, state, seconds)
        for x in (*new.values(), *diagnostics.values()):
            assert np.all(np.isfinite(x))
        for name in (Q, CLOUD, RAIN):
            assert np.all(new[name] >= np.minimum(state[name], 0.) * (1 + 1e-12))
        change = planet.heat(new).sum(0) / planet.heat(state).sum(0) - 1
        assert np.max(np.abs(change)) < 1e-14


def test_the_rate_is_a_depth_of_liquid(planet_of):
    planet = planet_of("titan")
    diagnostics, _ = step(planet.component, random_columns(planet, "titan"), 600)
    climt.load_atmospheric_properties("titan")
    try:
        density = get_condensible_constants().rho_l
    finally:
        climt.reset_atmospheric_properties()
    np.testing.assert_allclose(diagnostics["stratiform_precipitation_rate"] * 600 * density,
                               diagnostics["precipitation_amount"], rtol=1e-14)


def test_it_keeps_the_planet_it_was_built_on(planet_of):
    planet = planet_of("earth")
    state = random_columns(planet, "earth")
    before = step(planet.component, state, 600)
    climt.load_atmospheric_properties("titan")
    try:
        after = step(planet.component, state, 600)
    finally:
        climt.reset_atmospheric_properties()
    for a, b in zip(before, after):
        for name in a:
            np.testing.assert_array_equal(a[name], b[name])


def test_a_planet_without_air_properties_is_refused():
    climt.load_atmospheric_properties("mars")
    try:
        with pytest.raises(ConstantNotFoundError, match="viscosity"):
            BulkMicrophysics()
    finally:
        climt.reset_atmospheric_properties()


def test_the_state_has_no_rain_by_default(planet_of):
    state = climt.get_default_state([planet_of("earth").component])
    assert np.all(state[RAIN].values == 0) and state[RAIN].attrs["units"] == "kg/kg"
    diagnostics, new = planet_of("earth").component(state, timedelta(seconds=600))
    assert set(new) == {T, Q, CLOUD, RAIN}
    assert set(diagnostics) == {"precipitation_amount", "stratiform_precipitation_rate",
                                "cloud_area_fraction_in_atmosphere_layer"}


@pytest.mark.parametrize("p, temperature, within", [(1e5, 298., .05), (7e4, 275., .07)])
def test_evaporation_is_the_textbook_sum_over_drops(p, temperature, within):
    """Rogers and Yau's growth of a drop with ventilation 0.78 + 0.31 Sc^(1/3) Re^(1/2) (Beard and Pruppacher 1971),
    summed over the drops of Marshall and Palmer, with the fall speed 842 D^0.8 m/s of Liu and Orville (1969). That of
    Atlas et al. (1973) changes the sum by up to 9 %, so it is not known better than that."""
    humidity = .5
    c, r = condensation_constants(), rain_constants()
    density = p / (c.r_dry * temperature)
    e_s = 611.2 * np.exp(17.67 * (temperature - 273.15) / (temperature - 29.65))
    diffusivity = 2.11e-5 * (temperature / 273.15)**1.94 * 101325. / p
    viscosity = 1.72e-5 * (393. / (temperature + 120.)) * (temperature / 273.)**1.5 / density
    conductivity = 1.414e3 * viscosity * density
    L = 2.501e6 - 2361. * (temperature - 273.15)
    resistance = ((L / (461.5 * temperature) - 1.) * L / (conductivity * temperature)
                  + 461.5 * temperature / (diffusivity * e_s))
    D = np.linspace(1e-6, 8e-3, 8001)
    for content in np.array([.01, .03, .1, .3, 1., 3.]) * 1e-3:
        number = 8e6 * np.exp(-(np.pi * 1000. * 8e6 / content)**.25 * D)
        reynolds = 842. * D**.8 * (1.2 / density)**.5 * D / viscosity
        ventilation = .78 + .31 * (viscosity / diffusivity)**(1 / 3) * np.sqrt(reynolds)
        textbook = np.trapezoid(number * 2 * np.pi * D * ventilation, D) * (1 - humidity) / resistance
        vapour = humidity * e_s / (461.5 * temperature)
        assert rain_rates(vapour, 0., content, temperature, p, density, c, r)[1] == pytest.approx(textbook, rel=within)


def test_ten_minutes_are_short_enough(planet_of):
    """The shower of the docs page, 10 mm/h on Earth: at 600 s its sums are within 5 % of those at 20 s."""
    path = Path(__file__).parents[1] / "scripts" / "experiments" / "column_bulk_microphysics.py"
    spec = importlib.util.spec_from_file_location("column_bulk_microphysics", path)
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    climt.load_atmospheric_properties("earth")
    try:
        long, short = (script.shower(planet_of("earth").component, *script.CASES["earth"][:3], s) for s in (600, 20))
    finally:
        climt.reset_atmospheric_properties()
    assert short[0] > 5 and short[1] > 3
    np.testing.assert_allclose(long, short, rtol=.05)


# ---- a column with a boundary layer over a slab ----------------------------------------

@planets
def test_a_column_over_a_slab_keeps_its_heat_and_water(profile, empty_tracer_registry):
    """Ten steps of cooling, boundary layer, cloud and rain, and surface: the air's heat changes by what the cooling
    and the surface put in, its water by evaporation less rain. The boundary layer carries the cloud and the rain."""
    ps, _, warmest = PLANETS[profile]
    climt.load_atmospheric_properties(profile)
    try:
        for name in (CLOUD, RAIN):
            register_tracer(name, "kg/kg")
        c, L = budget_constants(condensation_constants()), get_condensible_constants().Lv
        layer = climt.StableBoundaryLayer(surface_fluxes="external")
        clouds = BulkMicrophysics()
        slab = climt.CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False)
        surface = climt.CoupledSurface([climt.Surface(slab, "sea")])
        state = climt.get_default_state([layer, clouds, slab], grid_state=climt.get_grid(
            nx=1, ny=1, nz=20, p_surf_in_Pa=ps))
        assert {CLOUD, RAIN} <= set(layer.output_properties)

        p, p_int = (state[name].values for name in (P, P_INT))
        warm = np.maximum(warmest * (p / ps)**.19, .75 * warmest)
        e_s = 1. / saturation_ratio(1., 0., warm, 1., c)
        ratio = c.r_dry / c.r_vap
        high = (p < .85 * ps) & (p > .4 * ps)
        start = {T: warm, Q: np.where(high, 1.02, .7) * ratio * e_s / (p - (1 - ratio) * e_s),
                 CLOUD: np.where(high, 2e-3, 0.), RAIN: 0 * p, "eastward_wind": 5., "surface_temperature": warmest,
                 "deep_ocean_temperature": warmest - 1., "area_type": "sea"}
        for name, value in start.items():
            state[name].values[...] = value
        for name, value in {"downwelling_shortwave": 10., "upwelling_shortwave": 1., "downwelling_longwave": 0.,
                            "upwelling_longwave": 0.}.items():              # seen by the slab only
            state[name + "_flux_in_air"] = state[P_INT].copy(data=np.full(p_int.shape, value)).assign_attrs(
                units="W m^-2")
        state["time"] = datetime(2000, 1, 1)
        state.update(surface.prime(state, recompute=True))

        mass = -np.diff(p_int, axis=0) / get_constant("gravitational_acceleration", "m/s^2")

        def content():
            q = state[Q].values
            return (np.sum(mass * (c.cp_dry * state[T].values + L * q)),
                    np.sum(mass * (q + state[CLOUD].values + state[RAIN].values)))

        dt, seconds = timedelta(minutes=10), 600.
        cooling = 2. / 86400 * warmest / 300.                                   # K/s, in every layer
        first, heat, water, rained = content(), 0., 0., 0.
        for _ in range(10):
            sensible, latent = (state[f"surface_upward_{kind}_heat_flux"].values.item()
                                for kind in ("sensible", "latent"))
            state[T].values[...] -= cooling * seconds
            for component in (layer, clouds):
                diagnostics, new = component(state, dt)
                state.update(new)
                state.update(diagnostics)
            fallen = state["precipitation_amount"].values.item()
            heat += (sensible + latent - c.cp_dry * cooling * mass.sum()) * seconds
            water += latent / L * seconds - fallen
            rained += fallen
            state["time"] += dt
            state.update(surface(state))
        last = content()
    finally:
        climt.reset_atmospheric_properties()
    assert abs(latent) > 0 and state[CLOUD].values.max() > 0 and state[RAIN].values.max() > 1e-6
    assert rained > 0 or profile == "titan"                                 # there drops fall for hours
    assert last[0] - first[0] == pytest.approx(heat, abs=1e-10 * first[0])
    assert last[1] - first[1] == pytest.approx(water, abs=1e-10 * first[1])
    assert np.all(state[Q].values > 0) and np.all(state[RAIN].values >= 0)


# ---- JAX ---------------------------------------------------------------------------

def as_jax(state):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    return {name: jax.numpy.asarray(x) for name, x in state.items()}


@pytest.mark.jax
@planets
def test_jax_gives_the_numbers_of_numpy(planet_of, profile):
    planet = planet_of(profile)
    state = random_columns(planet, profile)
    for want, got in zip(step(planet.component, state, 600), step(planet.component, as_jax(state), 600)):
        for name in want:
            np.testing.assert_allclose(got[name], want[name], rtol=1e-12, atol=1e-12 * np.abs(want[name]).max(),
                                       err_msg=name)


@pytest.mark.jax
def test_the_slope_of_the_rain_by_its_parameters(planet_of):
    state = random_columns(planet_of("earth"), "earth", ncol=6)
    state[CLOUD] = np.abs(state[CLOUD]) * 2
    state = as_jax(state)
    import jax
    component = planet_of("earth").component
    assert component.jax_parameters() == {"merging": 1e-3, "threshold": 1e-3}

    def ground(name, value):
        new = component.with_jax_parameters({name: value})
        return new.array_call(state, timedelta(seconds=600))[0]["precipitation_amount"].sum()

    for name in ("merging", "threshold"):
        h = 1e-9
        centred = (ground(name, 1e-3 + h) - ground(name, 1e-3 - h)) / (2 * h)
        assert abs(centred) > 0
        assert float(jax.grad(lambda x: ground(name, x))(1e-3)) == pytest.approx(float(centred), rel=1e-6)
    with pytest.raises(ValueError, match="radius"):
        component.with_jax_parameters({"radius": 1.})


@pytest.mark.jax
def test_slopes_without_water_are_finite(planet_of):
    jax = pytest.importorskip("jax")
    state = random_columns(planet_of("earth"), "earth", ncol=3)
    for name in (Q, CLOUD, RAIN):
        state[name] = np.zeros_like(state[name])
    state = as_jax(state)

    def total(state):
        diagnostics, new = planet_of("earth").component.array_call(state, timedelta(seconds=600))
        return sum(x.sum() for x in new.values()) + diagnostics["precipitation_amount"].sum()

    assert all(np.all(np.isfinite(x)) for x in jax.grad(total)(state).values())


@pytest.mark.jax
def test_a_compiled_column_model_takes_the_steps_of_a_loop(empty_tracer_registry):
    """With a boundary layer that carries the cloud and the rain, against the same two components on NumPy."""
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    for name in (CLOUD, RAIN):
        register_tracer(name, "kg/kg")
    steppers = [climt.StableBoundaryLayer(surface_fluxes="external"), BulkMicrophysics()]

    def start():
        state = climt.get_default_state(steppers, grid_state=climt.get_grid(nx=1, ny=1, nz=20))
        for name, value in {T: 285., Q: .012, "eastward_wind": 5., "surface_upward_sensible_heat_flux": 10.,
                            "surface_upward_latent_heat_flux": 100.}.items():
            state[name].values[...] = value
        state["time"] = datetime(2000, 1, 1)
        return state

    dt = timedelta(minutes=10)
    model = climt.build_column_model(start(), timestep=dt, tendency_components=[], steppers=steppers, prescribed=[],
                                     time_stepping="euler", backend="jax")
    model.run(5, outputs=[RAIN])
    got, want = model.to_state(), start()
    for _ in range(5):
        for component in steppers:
            diagnostics, new = component(want, dt)
            want.update(new)
            want.update(diagnostics)
    assert want[RAIN].values.max() > 0 and want["precipitation_amount"].values.max() > 0
    # Rain starts at a threshold of cloud, which multiplies round-off: measured against the vapour, 0.01 kg/kg, of
    # which each layer has some 5 kg/m2.
    for name, within in {T: 1e-10, Q: 1e-12, CLOUD: 1e-12, RAIN: 1e-12, "precipitation_amount": 5e-10}.items():
        np.testing.assert_allclose(got[name].values, want[name].values, rtol=1e-12, atol=within, err_msg=name)
