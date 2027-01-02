"""TiedtkeForbesClouds, the port of ECMWF's cloud scheme: budgets, awkward states, its keywords, JAX.
The kernel against ECMWF's code is in test_tiedtke_forbes_kernel.py."""
import warnings
from datetime import timedelta

import numpy as np
import pytest
from sympl import get_constant, register_tracer, set_constant

import climt
from climt import TiedtkeForbesClouds
from climt._components.tiedtke_forbes.params import TiedtkeForbesParams, tiedtke_forbes_constants, huang_curves
from tests.test_tiedtke_forbes_kernel import both, load_jax, script

lift, many_columns = script("lifted_column").lift, script("make_reference").columns_for_climt
over_water = script("column_over_water")
Column, register_tracers, start_state = over_water.Column, over_water.register_tracers, over_water.start_state

T, Q, LIQUID, ICE, RAIN, SNOW, COVER = CHANGED = (
    "air_temperature", "specific_humidity", "cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio",
    "mass_fraction_of_liquid_precipitation_in_air", "mass_fraction_of_snow_in_air", "cloud_area_fraction_in_atmosphere_layer")
SPECIES = (LIQUID, ICE, RAIN, SNOW)
P, P_INT, OMEGA = "air_pressure", "air_pressure_on_interface_levels", "lagrangian_tendency_of_air_pressure"
LONGWAVE, SHORTWAVE = (f"air_temperature_tendency_from_{name}" for name in ("longwave", "shortwave"))
C = tiedtke_forbes_constants()
#: L_f of the snow that lands on water at 272 K in the first 100 minutes, which the ocean does not take, W/m2. Measured.
SNOW_HEAT = 6.04


def column(p_int, temperature, humidity, **water):
    """One column. ``humidity`` and ``water`` in kg/kg; a value or one per layer, the ground first."""
    p_int = np.asarray(p_int, float)[:, None]
    layers = lambda value: np.broadcast_to(np.reshape(value, (-1, 1)), (len(p_int) - 1, 1)).astype(float)   # noqa: E731
    state = {name: layers(0.) for name in (*SPECIES, COVER, OMEGA, LONGWAVE, SHORTWAVE)}
    state.update({T: layers(temperature), Q: layers(humidity), P: .5 * (p_int[1:] + p_int[:-1]), P_INT: p_int,
                  "area_type": np.array([b"sea"])})
    return {**state, **{name: layers(value) for name, value in water.items()}}


def step(component, state, seconds=600, xp="numpy"):
    """(diagnostics, the state after the step), as NumPy arrays."""
    if xp == "jax":
        state = as_jax(state)
    diagnostics, new = component.array_call(state, timedelta(seconds=seconds))
    if xp == "jax":
        assert all(isinstance(x, load_jax().Array) for x in (*new.values(), *diagnostics.values()))
    return tuple({name: np.asarray(x) for name, x in part.items()} for part in (diagnostics, {**state, **new}))


def as_jax(state):
    jax = load_jax()
    return {name: x if name == "area_type" else jax.numpy.asarray(x) for name, x in state.items()}


def mass(state):
    return (state[P_INT][:-1] - state[P_INT][1:]) / C.gravity


def leftovers(state, new, diagnostics):
    """What the budgets of water (kg/m2) and heat (J/m2) leave over."""
    change = {name: new[name] - state[name] for name in CHANGED}
    water = (mass(state) * sum(change[name] for name in (Q, *SPECIES))).sum(0) + diagnostics["precipitation_amount"]
    heat = (mass(state) * (C.cp_dry * change[T] + C.latent_vapour * change[Q]
                           - C.latent_fusion * (change[ICE] + change[SNOW]))).sum(0)
    return water, heat - C.latent_fusion * diagnostics["snowfall_amount"]


def saturation_humidity(temperature, p, phase):
    """Over liquid (phase 0) or ice (1)."""
    ratio = huang_curves(temperature, np)[phase] * C.r_dry / C.r_vap / p
    return ratio / (1 - (C.r_vap / C.r_dry - 1) * ratio)


def check(state, new, diagnostics):
    """The budgets close, all is finite, nothing is negative, and there is cover only where there is cloud."""
    assert all(np.all(np.isfinite(x)) for x in (*(new[name] for name in CHANGED), *diagnostics.values()))
    water, heat = leftovers(state, new, diagnostics)
    assert np.abs(water).max() < 1e-9 and np.abs(heat).max() < 1e-2
    assert all(new[name].min() >= 0 for name in (*SPECIES, COVER)) and new[COVER].max() <= 1
    assert np.all(new[COVER][new[LIQUID] + new[ICE] == 0] == 0)


# ---- budgets ------------------------------------------------------------------------------------------------------

@both
@pytest.mark.parametrize("seconds", (1, 600, 3600))
def test_heat_and_water_close(xp, seconds):
    """Also with traces of water below 0 and covers outside 0 to 1, as transport leaves them. The heat that the column gains
    is L_f times ``snowfall_amount``."""
    state = many_columns()
    outside = np.random.default_rng(1).random(state[COVER].shape)
    state[COVER] = np.where(outside < .1, -.1, np.where(outside > .9, 1.1, state[COVER]))
    assert min(state[name].min() for name in SPECIES) < 0
    diagnostics, new = step(TiedtkeForbesClouds(), state, seconds, xp)
    check(state, new, diagnostics)
    snow, all_of_it = diagnostics["snowfall_amount"], diagnostics["precipitation_amount"]
    assert np.all(snow >= 0) and np.all(all_of_it >= snow) and np.any(snow > 0) and np.any(all_of_it > snow)
    np.testing.assert_allclose(diagnostics["stratiform_precipitation_rate"], all_of_it / 1000. / seconds, rtol=1e-14)


def test_snow_takes_its_heat_of_fusion_to_the_ground():
    """The air keeps the L_f of snow that lands; the surface has to give it back. 1 mm of water per day is 3.9 W/m2."""
    state = column(np.linspace(1e5, 8e4, 5), 262., 1e-3, **{SNOW: 1e-4})
    diagnostics, new = step(TiedtkeForbesClouds(), state)
    snow = diagnostics["snowfall_amount"].item()
    assert snow > 0 and diagnostics["precipitation_amount"].item() == snow
    gained = (mass(state) * (C.cp_dry * (new[T] - state[T]) + C.latent_vapour * (new[Q] - state[Q])
                             - C.latent_fusion * (new[ICE] + new[SNOW] - state[ICE] - state[SNOW]))).sum()
    assert gained == pytest.approx(C.latent_fusion * snow, rel=1e-6)
    assert gained / snow / 86400 == pytest.approx(3.86, abs=.01)


# ---- awkward states -----------------------------------------------------------------------------------------------

@both
@pytest.mark.parametrize("name", SPECIES)
def test_water_slightly_below_zero_becomes_vapour(xp, name):
    state = column([1e5, 9e4, 8e4], 280., 2e-3, **{name: -1e-9})
    diagnostics, new = step(TiedtkeForbesClouds(), state, xp=xp)
    check(state, new, diagnostics)
    assert np.all(new[name] == 0) and np.all(new[COVER] == 0)
    np.testing.assert_allclose(state[Q] - new[Q], 1e-9, rtol=1e-6)


@both
@pytest.mark.parametrize("cover", (0., -.1))
def test_cloud_without_cover_becomes_vapour(xp, cover):
    state = column([5e4, 4e4, 3e4], 240., 1e-5, **{ICE: 1e-5, LIQUID: 2e-5, COVER: cover})
    diagnostics, new = step(TiedtkeForbesClouds(), state, xp=xp)
    check(state, new, diagnostics)
    assert all(np.all(new[name] == 0) for name in (*SPECIES, COVER))
    np.testing.assert_allclose(new[Q] - state[Q], 3e-5, rtol=1e-9)


@both
@pytest.mark.parametrize("state, seconds", (
    (column([1e5, 9e4], 290., .012, **{LIQUID: 1e-3, COVER: .5}), 600),
    (column([80., 40., 10.], [230., 220.], 1e-3, **{ICE: 1e-4, COVER: 1.}), 600),
    (column([1e5, 8e4, 5e4], [280., 250.], 0.), 600),
    (column([1e5, 8e4, 5e4], [345., 330.], [.3, .2]), 600),
    (column([4e4, 3e4, 2e4], [240., 225.], [4e-4, 5e-4], **{ICE: 1e-4, COVER: .4}), 21600),
    (column([1e5, 8e4, 5e4], [280., 250.], -1e-9), 600),
), ids=("one layer", "above 100 Pa", "no water", "345 K", "a step of 6 h", "vapour below 0"))
def test_awkward_columns(xp, state, seconds):
    with np.errstate(all="raise"):
        diagnostics, new = step(TiedtkeForbesClouds(), state, seconds, xp)
    check(state, new, diagnostics)


@both
def test_dry_and_clear_air_stays_bit_for_bit(xp):
    state = many_columns()
    state[Q] = .5 * np.minimum(saturation_humidity(state[T], state[P], 1), 1e-2)
    for name in (*SPECIES, COVER):
        state[name] = np.zeros_like(state[T])
    diagnostics, new = step(TiedtkeForbesClouds(), state, xp=xp)
    for name in CHANGED:
        np.testing.assert_array_equal(new[name], state[name], err_msg=name)
    assert np.all(diagnostics["precipitation_amount"] == 0)


@both
@pytest.mark.parametrize("cloud", (0., 1e-5))
@pytest.mark.parametrize("raw, tidy", ((-.1, 0.), (1.1, 1.)))
def test_a_cover_outside_0_to_1_counts_as_the_nearest(xp, cloud, raw, tidy):
    """In supersaturated air, where the cover decides how much condenses."""
    humidity = 1.45 * saturation_humidity(250., 4e4, 1)
    results = [step(TiedtkeForbesClouds(), column([4.1e4, 3.9e4], 250., humidity, **{ICE: cloud, COVER: cover}), xp=xp)
               for cover in (raw, tidy)]
    for one, other in zip(*results):
        for name in one:
            np.testing.assert_array_equal(one[name], other[name], err_msg=name)
    assert results[0][1][ICE].item() + results[0][1][LIQUID].item() > 1e-5


@both
@pytest.mark.parametrize("temperature, phase, cloud", ((285., 0, LIQUID), (245., 1, ICE)))
def test_an_overcast_layer_that_cools_condenses_evenly(xp, temperature, phase, cloud):
    """What the state holds above saturation must not condense again because of the cooling rate."""
    seconds, cooling = 600, 20. / 86400
    state = column([8.1e4, 7.9e4], temperature, saturation_humidity(temperature, 8e4, phase),
                   **{cloud: 1e-5, COVER: 1., LONGWAVE: -cooling})
    component, lost = TiedtkeForbesClouds(), []
    for _ in range(6):
        state = {**state, T: state[T] - cooling * seconds}
        before = state[Q].item()
        state = step(component, state, seconds, xp)[1]
        lost.append(before - state[Q].item())
    assert min(lost) > 0
    assert max(lost) / min(lost) < 1.2, lost


# ---- columns side by side -----------------------------------------------------------------------------------------

@both
def test_land_and_sea_cells_side_by_side(xp):
    """Droplets are more and smaller over land, so rain starts later there."""
    one = many_columns(20)
    results = {}
    for areas in ("land", "sea", "mixed"):
        kinds = np.arange(20) % 2 == 0 if areas == "mixed" else np.full(20, areas == "land")
        state = {**one, "area_type": np.where(kinds, "land", "sea").astype("S100")}
        results[areas] = {**step(TiedtkeForbesClouds(), state, xp=xp)[1]}
    for name in CHANGED:
        for areas, first in (("land", 0), ("sea", 1)):
            np.testing.assert_array_equal(results["mixed"][name][:, first::2], results[areas][name][:, first::2])
    assert np.any(results["land"][RAIN] != results["sea"][RAIN])


def test_a_grid_gives_what_its_columns_give():
    component = TiedtkeForbesClouds()
    state = climt.get_default_state([component], grid_state=climt.get_grid(nx=3, ny=2, nz=12))
    r = np.random.default_rng(0)
    temperature = np.maximum(288. * (state[P].values / 1e5)**.19, 210.) + r.normal(0, 1, state[P].shape)
    values = {T: temperature, Q: 1.1 * saturation_humidity(temperature, state[P].values, 1), COVER: .5, LIQUID: 1e-4,
              ICE: 1e-5, RAIN: 1e-5, SNOW: 1e-6}
    for name, value in values.items():
        state[name].values[...] = value
    diagnostics, new = component(state, timedelta(minutes=10))
    assert new[T].dims == state[T].dims
    given = {name: state[name].values.reshape(*state[name].shape[:-2], -1) for name in (*CHANGED, P, P_INT, OMEGA)}
    given.update({LONGWAVE: 0 * given[T], SHORTWAVE: 0 * given[T], "area_type": np.full(6, b"sea")})
    flat_diagnostics, flat = step(component, given)
    for name in CHANGED:
        np.testing.assert_allclose(new[name].values.reshape(flat[name].shape), flat[name], rtol=1e-14, err_msg=name)
    np.testing.assert_allclose(diagnostics["precipitation_amount"].values.ravel(),
                               flat_diagnostics["precipitation_amount"], rtol=1e-14)


def test_rates_missing_from_the_state_are_zero():
    """The default state has no vertical motion and no radiative heating, and the scheme runs without them."""
    component = TiedtkeForbesClouds()
    state = climt.get_default_state([component], grid_state=climt.get_grid(nx=1, ny=1, nz=10))
    assert all(np.all(state[name].values == 0) for name in (OMEGA, LONGWAVE, SHORTWAVE, SNOW, COVER))
    diagnostics, new = component(state, timedelta(minutes=10))
    assert np.all(np.isfinite(new[T].values)) and set(new) == set(CHANGED)


def test_ice_sheets_and_sea_ice_count_as_sea():
    state = many_columns(20)
    sea, land, *others = (step(TiedtkeForbesClouds(), {**state, "area_type": np.full(20, kind)})[1]
                          for kind in ("sea", "land", "land_ice", "sea_ice"))
    assert np.any(sea[RAIN] != land[RAIN])
    for other in others:
        for name in CHANGED:
            np.testing.assert_array_equal(other[name], sea[name], err_msg=name)


# ---- the planet and the keywords ----------------------------------------------------------------------------------

def test_another_condensible_is_refused():
    climt.load_atmospheric_properties("titan")
    try:
        with pytest.raises(ValueError, match="methane.*BulkMicrophysics"):
            TiedtkeForbesClouds()
    finally:
        climt.reset_atmospheric_properties()


def test_a_planet_where_ice_does_not_melt_is_refused():
    set_constant("reference_air_pressure", 500., "Pa")
    with pytest.raises(ValueError, match="TiedtkeForbesClouds melts its ice"):
        TiedtkeForbesClouds()


def test_it_keeps_the_planet_it_was_built_on():
    state, component = many_columns(20), TiedtkeForbesClouds()
    before = step(component, state)[1]
    climt.load_atmospheric_properties("titan")
    try:
        assert get_constant("gravitational_acceleration", "m/s^2") < 2
        after = step(component, state)[1]
    finally:
        climt.reset_atmospheric_properties()
    for name in CHANGED:
        np.testing.assert_array_equal(before[name], after[name])


KEYWORDS = ("critical_humidity", "erosion_rate", "snow_threshold", "rain_threshold_land", "rain_threshold_sea",
            "droplets_land", "droplets_sea", "ice_fall_speed", "snow_fall_speed", "rain_fall_speed", "least_condensate")


@pytest.mark.parametrize("name", KEYWORDS)
def test_every_keyword_changes_the_result(name):
    state = many_columns()
    default = getattr(TiedtkeForbesParams(), name)
    plain, same, changed = (step(TiedtkeForbesClouds(**kwargs), state)[1] for kwargs in ({}, {name: default}, {name: .9 * default}))
    assert all(np.array_equal(plain[field], same[field]) for field in CHANGED)
    assert any(np.abs(plain[field] - changed[field]).max() > 1e-9 for field in CHANGED)


# ---- JAX ----------------------------------------------------------------------------------------------------------

@pytest.mark.jax
def test_jax_gives_the_numbers_of_numpy():
    state = many_columns()
    (diagnostics, new), (diagnostics_jax, new_jax) = (step(TiedtkeForbesClouds(), state, xp=xp) for xp in ("numpy", "jax"))
    within = {T: 1e-10, COVER: 1e-11}
    for name in CHANGED:
        np.testing.assert_allclose(new_jax[name], new[name], rtol=0, atol=within.get(name, 1e-13), err_msg=name)
    for name in diagnostics:
        np.testing.assert_allclose(diagnostics_jax[name], diagnostics[name], rtol=0, atol=1e-10, err_msg=name)


@pytest.mark.jax
def test_the_slope_of_the_precipitation_by_the_snow_threshold():
    """``jax.grad`` against centred differences, in columns where those of two widths agree: elsewhere a limiter changes
    sides. Finite in all."""
    jax = load_jax()
    component = TiedtkeForbesClouds()
    assert tuple(component.jax_parameters()) == KEYWORDS
    state = as_jax(many_columns())

    def ground(threshold):
        changed = component.with_jax_parameters({"snow_threshold": threshold})
        return changed.array_call(state, timedelta(seconds=600))[0]["precipitation_amount"]

    slope = np.asarray(jax.jacfwd(ground)(3e-5))
    backward = float(jax.grad(lambda x: ground(x).sum())(3e-5))
    assert np.all(np.isfinite(slope)) and backward == pytest.approx(slope.sum(), rel=1e-10)
    wide, narrow = (np.asarray(ground(3e-5 + h) - ground(3e-5 - h)) / (2 * h) for h in (3e-9, 1.5e-9))
    smooth = np.abs(wide - narrow) <= 1e-6 * np.abs(wide)
    sloping = smooth & (np.abs(slope) > 1.)
    assert sloping.sum() > 50
    np.testing.assert_allclose(slope[sloping], narrow[sloping], rtol=1e-5)
    with pytest.raises(ValueError, match="radius"):
        component.with_jax_parameters({"radius": 1.})


@pytest.mark.jax
def test_slopes_by_the_state_are_finite():
    jax, state = load_jax(), many_columns()
    fields = {name: jax.numpy.asarray(state[name]) for name in state if name != "area_type"}

    def total(fields):
        diagnostics, new = TiedtkeForbesClouds().array_call({**fields, "area_type": state["area_type"]}, timedelta(seconds=600))
        return sum(x.sum() for x in new.values()) + diagnostics["precipitation_amount"].sum()

    assert all(np.all(np.isfinite(x)) for x in jax.grad(total)(fields).values())


# ---- with climt's other components -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("surface", (288., 272.))
def test_a_column_over_water_keeps_its_heat_and_water(surface, empty_tracer_registry):
    """Ten steps of cooling, boundary layer, clouds and surface. The boundary layer carries the species and the cover. Over
    water at 272 K the ocean does not take the L_f of the snow, though the air has gained it."""
    register_tracers()
    column = Column(surface)
    assert {*SPECIES, COVER} <= set(column.layer.output_properties)
    column.run(10)
    heat, water = column.content()
    assert heat - column.first[0] == pytest.approx(column.heat, abs=1e-10 * column.first[0])
    assert water - column.first[1] == pytest.approx(column.water, abs=1e-10 * column.first[1])
    assert column.path(ICE) > 0 and column.rained > 0
    temperature, liquid, ice = (column.state[name].values for name in (T, LIQUID, ICE))
    assert np.all(liquid[temperature < 235.] == 0) and np.all(ice[temperature > C.melting + 5.] == 0)
    not_taken = C.latent_fusion * column.snowed / column.seconds                            # W/m2
    if surface == 288.:
        assert column.snowed == 0 and column.path(LIQUID) > 0
    else:
        assert column.snowed == column.rained
        assert not_taken == pytest.approx(SNOW_HEAT, rel=.01)


def test_radiation_sees_the_cloud():
    """The in-cloud paths times the cover are the cloud of the column, and less heat leaves when the ice doubles. What the
    radiation does not see is ice that fell into clear air in this step: it has no cover, and is vapour after the next."""
    clouds, water_path, optics = TiedtkeForbesClouds(), climt.InCloudWaterPath(), climt.CorkCloudOptics(table="earth_default_cloud_optics")
    radiation = climt.CorkLongwaveRadiation(optics="correlated_k", table="earth_low_res_lw")
    state = start_state([clouds, water_path, optics, radiation], 288., levels=30, cloud_from=.45, cloud_to=.25)
    state.update(clouds(state, timedelta(minutes=10))[1])
    layer_mass = -np.diff(state[P_INT].values, axis=0) / C.gravity
    unseen = (layer_mass * (state[LIQUID].values + state[ICE].values))[state[COVER].values == 0].sum()
    assert unseen > 0
    leaving = []
    for factor in (1., 2.):
        state[ICE].values[...] *= factor
        state.update(water_path(state))
        seen = sum(np.sum(state[f"mass_content_of_cloud_{phase}_in_atmosphere_layer"].values * state[COVER].values)
                   for phase in ("liquid_water", "ice"))
        total = np.sum(layer_mass * (state[LIQUID].values + state[ICE].values))
        assert seen > 1e-3 and total - seen == pytest.approx(factor * unseen, rel=1e-9)
        assert state["radiatively_ignored_condensate_path"].values.item() == pytest.approx(factor * unseen, rel=1e-9)
        state.update(optics(state))
        leaving.append(radiation(state)[1]["upwelling_longwave_flux_in_air"].values[-1].item())
    assert leaving[1] < leaving[0] - 1.


@pytest.mark.jax
@pytest.mark.parametrize("surface", (288., 272.))
def test_a_compiled_column_model_takes_the_steps_of_a_loop(surface, empty_tracer_registry):
    """Two NumPy loops whose vapour differs by 1e-15 of itself are apart by 5e-13 K, 2e-16 kg/kg of water, 5e-14 of cover and
    4e-15 kg/m2 of precipitation after 20 steps. The compiled model is as close to the loop as that."""
    load_jax()
    register_tracers()
    steppers = [climt.StableBoundaryLayer(surface_fluxes="external"), TiedtkeForbesClouds()]

    def start():
        state = start_state(steppers, surface)
        for name, value in {LONGWAVE: -20., "surface_upward_sensible_heat_flux": 10.,
                            "surface_upward_latent_heat_flux": 100.}.items():
            state[name].values[...] = value
        return state

    dt = timedelta(minutes=10)
    model = climt.build_column_model(start(), timestep=dt, tendency_components=[], steppers=steppers, prescribed=[],
                                     time_stepping="euler", backend="jax")
    model.run(20, outputs=[SNOW])
    got, want = model.to_state(), start()
    for _ in range(20):
        for component in steppers:
            diagnostics, new = component(want, dt)
            want.update(new)
            want.update(diagnostics)
    assert want["precipitation_amount"].values.item() > 1e-3 and want[ICE].values.max() > 1e-5
    within = {T: 1e-11, COVER: 1e-12, "precipitation_amount": 1e-13}
    for name in (*CHANGED, "precipitation_amount"):
        np.testing.assert_allclose(got[name].values, want[name].values, rtol=0, atol=within.get(name, 1e-14), err_msg=name)


@pytest.mark.jax
def test_the_first_cloud_of_a_lifted_column_does_not_depend_on_the_step():
    """Within 10 minutes. Steps of 60 s need a lower limit for condensate: with ECMWF's the cloud comes hours later."""
    load_jax()
    usual, low = TiedtkeForbesClouds(), TiedtkeForbesClouds(least_condensate=1e-13)
    first = [lift(component, seconds, hours=4)["first"] for component, seconds in ((usual, 600), (usual, 300), (low, 60))]
    assert 60 * (max(first) - min(first)) <= 10.001, first
    assert lift(usual, 60, hours=4)["first"] > max(first) + 1


def test_cloud_that_travels_without_its_cover_is_reported(empty_tracer_registry):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        TiedtkeForbesClouds()                                                   # nothing travels
        register_tracer(RAIN, "kg/kg")
        TiedtkeForbesClouds()
    register_tracer(ICE, "kg/kg")
    with pytest.warns(UserWarning, match=f"{ICE} is registered as tracer and {COVER} is not"):
        TiedtkeForbesClouds()
    register_tracer(COVER, "dimensionless")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        TiedtkeForbesClouds()


def test_a_boundary_layer_built_before_the_tracers_raises(empty_tracer_registry):
    layer = climt.StableBoundaryLayer(surface_fluxes="external")
    register_tracers()
    with pytest.raises(RuntimeError, match="register tracers"):
        layer(start_state([layer, TiedtkeForbesClouds()], 288.), timedelta(minutes=10))


@pytest.mark.jax
@pytest.mark.parametrize("surface", (288., 262.))
def test_the_vapour_taken_from_a_lifted_column_is_what_fell_and_what_is_left(surface):
    load_jax()
    result = lift(TiedtkeForbesClouds(), 600, surface=surface, hours=12)
    assert result["ground"] > .05
    assert sum(result["taken"]) == pytest.approx(result["ground"] + result["left"], abs=1e-9)
