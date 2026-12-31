"""The water of SecondBEST's soil: the step of the kernel, then the component that uses it."""
from datetime import timedelta
import functools
from pathlib import Path

import numpy as np
import pytest
import sympl

import climt
from climt import SecondBEST
from climt._components.second_best.kernels import evaporation_efficiency, soil_water_step, take_evaporation
from climt._components.soil_properties import SOIL_TYPES

SOILS = ("clay", "sand")
GRIDS = {1: 0.5, 4: 2.0 / 3.0, 20: 0.1}      # layers: their thickness, m
STEPS = (600.0, 3600.0)
DAY = 86400.0

every_soil = pytest.mark.parametrize("soil", SOILS)
every_grid = pytest.mark.parametrize("n", GRIDS)
every_step = pytest.mark.parametrize("dt", STEPS)


def hydraulics(soil, ncol=1):
    """Porosity, retention exponent, saturated conductivity (m/s) and suction head (m) of ``ncol`` columns."""
    table = SOIL_TYPES[soil]
    head = table["soil_suction_at_saturation"] / (1000.0 * 9.80665)
    return tuple(np.full(ncol, value) for value in (
        table["soil_porosity"], table["soil_water_retention_exponent"],
        table["soil_hydraulic_conductivity_at_saturation"], head))


@functools.lru_cache(maxsize=None)
def month(n, dt, days=30):
    """``days`` with a shower of 18 mm/h for 5 hours every 5 days and evaporation of 2.6 mm/day while the top is wet,
    in four columns: clay, sand, and both with ice in a sixth and a third of the pores."""
    porosity, *rest = (np.tile(np.concatenate(pair), 2) for pair in zip(hydraulics("clay"), hydraulics("sand")))
    dz, X_w, X_i = GRIDS[n], np.full((n, 4), 0.2), np.zeros((n, 4))
    X_i[:, 2:] = 0.1
    residual, low, high, totals = 0.0, np.inf, -np.inf, np.zeros((3, 4))
    for step in range(int(round(days * DAY / dt))):
        rain = np.full(4, 5e-6 if step * dt % (5 * DAY) < 5 * 3600 else 0.0)
        evaporation = np.where(X_w[-1] > 0.02, 3e-8, 0.0)
        new, runoff, drainage = soil_water_step(X_w, X_i, dz, dt, rain, evaporation, porosity, *rest)
        stored = (new - X_w).sum(axis=0) * dz
        residual = max(residual, np.abs(stored - (rain - evaporation - runoff - drainage) * dt).max())
        low, high = min(low, new.min()), max(high, (new + X_i - porosity).max())
        assert runoff.min() >= 0 and drainage.min() >= 0
        totals += np.array([rain, runoff, drainage]) * dt
        X_w = new
    return residual, low, high, X_w.sum(axis=0) * dz, totals


@every_grid
@every_step
def test_water_closes_in_every_step(n, dt):
    residual, *_, totals = month(n, dt)
    assert residual < 1e-12
    assert totals[2].max() > 0.1 and (n == 1 or totals[1].max() > 0.1)        # m: sand drains, clay sheds rain


@every_grid
@every_step
def test_liquid_stays_between_zero_and_the_pores(n, dt):
    _, low, high, *_ = month(n, dt)
    assert low >= 0.0
    assert high <= 1e-15


@every_soil
@every_grid
@every_step
def test_rain_on_frozen_saturated_soil_runs_off(soil, n, dt):
    porosity, *rest = hydraulics(soil)
    rain = np.array([5e-6])
    ice = np.full((n, 1), porosity)
    new, runoff, drainage = soil_water_step(np.zeros((n, 1)), ice, GRIDS[n], dt, rain, 0 * rain, porosity, *rest)
    np.testing.assert_allclose(runoff, rain, rtol=1e-12)
    np.testing.assert_allclose(new, 0.0, atol=1e-15)
    np.testing.assert_array_equal(drainage, 0.0)


@every_soil
@every_step
def test_a_frozen_top_does_not_draw_water_out_of_the_soil_below(soil, dt):
    """Diffusion evens out the wetness of the free pores, so a layer without any takes no water from the one below."""
    porosity, *rest = hydraulics(soil)
    ice, X_w = np.zeros((4, 1)), np.full((4, 1), 0.3)
    ice[-1], X_w[-1] = porosity, 0.0
    for _ in range(100):
        X_w, runoff, _ = soil_water_step(X_w, ice, 0.1, dt, np.zeros(1), np.zeros(1), porosity, *rest)
        assert runoff == 0.0 and X_w[-1] == 0.0


@every_soil
@every_grid
def test_dry_soil_without_rain_does_not_change(soil, n):
    none = np.zeros(1)
    new, runoff, drainage = soil_water_step(np.zeros((n, 1)), np.zeros((n, 1)), GRIDS[n], 3600.0, none, none,
                                            *hydraulics(soil))
    np.testing.assert_array_equal(new, 0.0)
    assert runoff == 0.0 and drainage == 0.0


@every_soil
@every_grid
@every_step
def test_drained_soil_only_loses_water_downward(soil, n, dt):
    none = np.zeros(1)
    porosity, *rest = hydraulics(soil)
    X_w = np.full((n, 1), porosity)
    total = X_w.sum()
    for _ in range(200):
        X_w, runoff, drainage = soil_water_step(X_w, np.zeros((n, 1)), GRIDS[n], dt, none, none, porosity, *rest)
        assert X_w.sum() < total and drainage > 0.0
        assert runoff * dt < 1e-15          # round-off of a full column
        assert drainage <= rest[1] * (1 + 1e-9)       # no faster than a full layer lets it through
        total = X_w.sum()


@every_soil
@every_grid
def test_no_drainage_when_closed(soil, n):
    none = np.zeros(1)
    X_w = start = np.full((n, 1), 0.3)
    for _ in range(200):
        X_w, runoff, drainage = soil_water_step(X_w, 0 * X_w, GRIDS[n], 3600.0, none, none, *hydraulics(soil),
                                                drains=False)
        assert runoff == 0.0 and drainage == 0.0
    np.testing.assert_allclose(X_w.sum() * GRIDS[n], start.sum() * GRIDS[n], rtol=0, atol=200 * 1e-14)
    assert n == 1 or X_w[0, 0] > X_w[-1, 0]             # it has sunk


@every_grid
@every_step
def test_halving_the_step_changes_little(n, dt):
    """The water left after a month moves by less than 2 %, but for clay in layers of 10 cm at a step of an hour: 2.4 %.
    There the rain that enters is limited by the wetness at the start of the step, which one step of this shower
    raises by half of the pores."""
    coarse, fine = month(n, dt)[3], month(n, dt / 2)[3]
    change = np.abs(coarse - fine) / fine
    if (n, dt) == (20, 3600.0):
        assert 0.02 < change[0] < 0.025
        change = change[1:]
    assert change.max() < 0.02


def test_columns_do_not_see_each_other():
    rng = np.random.default_rng(1)
    n, ncol = 6, 5
    both = [np.where(np.arange(ncol) % 2, a, b) for a, b in zip(hydraulics("clay", ncol), hydraulics("sand", ncol))]
    X_i = rng.uniform(0, 0.15, (n, ncol))
    X_w = rng.uniform(0, 1, (n, ncol)) * (both[0] - X_i)
    dz, rain, evaporation = rng.uniform(0.05, 0.5, ncol), rng.uniform(0, 2e-5, ncol), rng.uniform(0, 1e-7, ncol)
    together = soil_water_step(X_w, X_i, dz, 1800.0, rain, evaporation, *both)
    for k in range(ncol):
        one = slice(k, k + 1)
        alone = soil_water_step(X_w[:, one], X_i[:, one], dz[one], 1800.0, rain[one], evaporation[one],
                                *(a[one] for a in both))
        for a, b in zip(together, alone):
            np.testing.assert_allclose(a[..., one], b, rtol=1e-13, atol=1e-18)


def test_what_evaporates_makes_room_for_rain():
    """A top layer whose only water is the rain of the step can give all of it to the air, whatever infiltrates."""
    porosity, *rest = hydraulics("clay")
    rain = np.array([1e-3])                 # a thousand times the conductivity of clay
    new, runoff, _ = soil_water_step(np.zeros((4, 1)), np.zeros((4, 1)), 0.1, 600.0, rain, rain, porosity, *rest)
    np.testing.assert_allclose(new, 0.0, atol=1e-15)
    np.testing.assert_allclose(runoff, 0.0, atol=1e-18)


def test_water_that_the_column_does_not_hold_is_seen_as_negative_drainage():
    none = np.zeros(1)
    new, runoff, drainage = soil_water_step(np.full((4, 1), 1e-4), np.zeros((4, 1)), 0.1, 600.0, none, none + 1e-6,
                                            *hydraulics("clay"))
    np.testing.assert_array_equal(new, 0.0)
    np.testing.assert_allclose(drainage, 4e-4 * 0.1 / 600.0 - 1e-6, rtol=1e-12)
    assert runoff == 0.0


# --- how accurate the drainage is -----------------------------------------------------------------

def converged_drainage(X_w, dz, dt, porosity, retention_exponent, saturated_conductivity, _):
    """Step 4 of the kernel for one column without ice, each layer solved by bisection."""
    courant, power = dt * saturated_conductivity[0] / (porosity[0] * dz), 2 * retention_exponent[0] + 3
    above, held = 0.0, np.zeros(len(X_w))
    for k in reversed(range(len(X_w))):
        available = min(X_w[k, 0] / porosity[0] + above, 1.0 + courant)
        low, high = 0.0, available
        for _ in range(200):
            middle = 0.5 * (low + high)
            low, high = (low, middle) if middle + courant * middle ** power > available else (middle, high)
        held[k], above = low, available - low
    return held[:, None] * porosity[0], above * porosity[0] * dz / dt


def drain(soil, n, dt, hours, step):
    """What has left the bottom of a full column after each of ``hours``, m."""
    properties = hydraulics(soil)
    X_w, total, out = np.full((n, 1), properties[0]), 0.0, []
    for k in range(int(round(hours[-1] * 3600 / dt))):
        X_w, drainage = step(X_w, GRIDS[n], dt, properties)
        total += float(np.squeeze(drainage)) * dt
        if (k + 1) * dt / 3600 in hours:
            out.append(total)
    return np.array(out)


def _kernel_without_diffusion(X_w, dz, dt, properties):
    porosity, exponent, conductivity, _ = properties
    none = np.zeros(1)
    # a suction of 0 switches diffusion off
    new, _, drainage = soil_water_step(X_w, 0 * X_w, dz, dt, none, none, porosity, exponent, conductivity, none)
    return new, drainage


def _converged(X_w, dz, dt, properties):
    return converged_drainage(X_w, dz, dt, *properties)


@pytest.mark.parametrize("soil, n, dt", [("clay", 4, 600.0), ("clay", 20, 3600.0), ("clay", 1, 3600.0),
                                         ("sand", 1, 3600.0), ("sand", 4, 3600.0)])
def test_drainage_is_the_converged_solution(soil, n, dt):
    hours = (1.0, 24.0)
    np.testing.assert_allclose(drain(soil, n, dt, hours, _kernel_without_diffusion),
                               drain(soil, n, dt, hours, _converged), rtol=1e-10)


def test_drainage_of_full_thin_sand_lags_for_a_few_hours():
    """``settle_column`` takes 10 Newton steps down from all the water that is there. In sand layers of 10 cm that is
    too few while the column is full: the first hour lets out about half of what it should, and the hours after it
    catch up. The water closes all the same. This pins the size of the error."""
    hours = (1.0, 6.0, 24.0)
    ratio = drain("sand", 20, 3600.0, hours, _kernel_without_diffusion) / drain("sand", 20, 3600.0, hours, _converged)
    assert 0.4 < ratio[0] < 0.6
    assert abs(ratio[1] - 1.0) < 0.02 and abs(ratio[2] - 1.0) < 1e-3
    ratio = drain("sand", 20, 600.0, hours, _kernel_without_diffusion) / drain("sand", 20, 600.0, hours, _converged)
    np.testing.assert_allclose(ratio, 1.0, atol=1e-3)


def test_a_full_layer_that_receives_more_passes_no_more_than_its_conductivity():
    """Clay layers full of water, with 12 mm more on the top one: each lets through what a full layer does."""
    porosity, exponent, conductivity, _ = hydraulics("clay")
    X_w = np.full((5, 1), porosity)
    X_w[-1] += 0.12
    none = np.zeros(1)
    new, runoff, drainage = soil_water_step(X_w, 0 * X_w, 0.1, 600.0, none, none, porosity, exponent, conductivity,
                                            none)
    np.testing.assert_allclose(drainage, conductivity, rtol=2e-3)
    np.testing.assert_allclose((runoff + drainage) * 600.0, 0.012 - (new - porosity).sum() * 0.1, rtol=1e-12)


def test_jax_equals_numpy():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    rng = np.random.default_rng(3)
    ncol = 12
    for n in GRIDS:
        both = [np.where(np.arange(ncol) % 2, a, b) for a, b in zip(hydraulics("clay", ncol), hydraulics("sand", ncol))]
        X_i = rng.uniform(0, 1, (n, ncol)) * both[0] * np.where(np.arange(ncol) < 6, 0.0, 1.0)
        X_i[:, -1] = both[0][-1]             # solid ice
        X_w = rng.uniform(0, 1, (n, ncol)) * (both[0] - X_i)
        X_w[:, 0] = 0.0
        X_w[:, 1] = both[0][1]
        arguments = (X_w, X_i, np.full(ncol, GRIDS[n]), 1800.0, rng.uniform(0, 2e-5, ncol),
                     rng.uniform(0, 1e-9, ncol), *both)
        for drains in (True, False):
            expected = soil_water_step(*arguments, drains=drains)
            actual = jax.jit(lambda *a: soil_water_step(*a, drains=drains))(*arguments)
            for a, b, size in zip(actual, expected, (1.0, 1e-6, 1e-6)):
                assert isinstance(a, jax.Array)
                np.testing.assert_allclose(np.asarray(a), b, rtol=1e-12, atol=1e-13 * size)


# --- the formulas, each on its own ---------------------------------------------------------------

@every_soil
@pytest.mark.parametrize("wetness", [(0.6, 0.8), (0.9, 0.5)])
def test_diffusion_has_the_diffusivity_of_the_formula(soil, wetness):
    """A hundredth of a second in two layers, too short for D to change. Less the same step without suction, what passed between them is
    D (X_lower - X_upper) / dz, with D = B K0 psi0 / porosity W^(B + 2), the mean of the two layers."""
    porosity, exponent, conductivity, head = hydraulics(soil)
    dz, dt, none = 0.1, 0.01, np.zeros(1)
    X_w = np.array(wetness)[:, None] * porosity

    def after(suction):
        return soil_water_step(X_w, 0 * X_w, dz, dt, none, none, porosity, exponent, conductivity, suction)[0]

    passed = (after(head) - after(0 * head)) * dz / dt
    D = [exponent * conductivity * head / porosity * W ** (exponent + 2.0) for W in wetness]
    upward = 0.5 * (D[0] + D[1]) * (X_w[0] - X_w[1]) / dz
    np.testing.assert_allclose(passed[1], upward, rtol=1e-3)
    np.testing.assert_allclose(passed[0], -upward, rtol=1e-3)


@pytest.mark.parametrize("soil, dt", [("clay", 600.0), ("sand", 5.0)])
@pytest.mark.parametrize("ice", [0.0, 0.25])
def test_rain_above_the_capacity_runs_off(soil, dt, ice):
    """The capacity is K0 [1 + B psi0 / (dz/2) (1 - W)] with half of the free pores full: 2.1e-5 m/s in clay and
    9e-4 m/s in sand. What evaporates in the step makes room for as much more."""
    porosity, exponent, conductivity, head = hydraulics(soil)
    X_i = np.full((3, 1), ice) * porosity
    X_w = 0.5 * (porosity - X_i)
    capacity = {"clay": 1e-6 * (1 + 10 * 0.2 / 0.05 * 0.5), "sand": 1e-4 * (1 + 4 * 0.2 / 0.05 * 0.5)}[soil]
    for rain, evaporation, expected in ((2.0 * capacity, 0.0, capacity), (2.0 * capacity, 0.1 * capacity, 0.9 * capacity),
                                        (0.99 * capacity, 0.0, 0.0)):
        _, runoff, _ = soil_water_step(X_w, X_i, 0.1, dt, np.full(1, rain), np.full(1, evaporation), porosity, exponent,
                                       conductivity, head)
        np.testing.assert_allclose(runoff, expected, rtol=1e-5, atol=1e-18)


# --- the limit on evaporation (BEST Section 8) ----------------------------------------------------

RHO, LV, LF = 1000.0, 2.5e6, 3.3e5


def greatest_evaporation(soil, liquid, dt, ice=0.0):
    """kg m^-2 s^-1 from liquid and ice as shares of the pores: the efficiency under a demand no soil can meet,
    less the part for ice."""
    porosity, exponent, conductivity, head = (value[0] for value in hydraulics(soil))
    demand = 1e3
    beta = evaporation_efficiency(liquid, ice, demand, porosity, exponent, RHO * conductivity, -head, dt, RHO, LV, LF)
    return (beta - ice * LV / (LV + LF)) * demand


@pytest.mark.parametrize("soil, dt, expected", [
    # (4 1e-3 10 0.2 1000 0.6 / (pi 3600))^(1/2) = 2.0601e-2, times 0.5^7, less 1e-3 0.5^23
    ("clay", 3600.0, 1.6094e-4),
    # (4 0.1 4 0.2 1000 0.33 / (pi 600))^(1/2) = 0.23669, times 0.5^4, less 0.1 0.5^11
    ("sand", 600.0, 1.4744e-2),
])
def test_greatest_evaporation_worked_out_by_hand(soil, dt, expected):
    np.testing.assert_allclose(greatest_evaporation(soil, 0.51, dt), expected, rtol=1e-4)      # Theta = 0.5


def test_ice_leaves_less_room_for_the_water_that_diffuses():
    """Half the pores frozen and Theta = 0.5 as before: the root of a half."""
    np.testing.assert_allclose(greatest_evaporation("clay", 0.26, 3600.0, ice=0.5), 1.6094e-4 * 0.5**0.5, rtol=1e-4)


@every_soil
def test_efficiency_does_not_depend_on_the_units(soil):
    """The same soil in kg, m, s and in units of 3 kg, 7 m, 11 s: the limit is a flux of mass, so its ratio to the
    demand stays."""
    porosity, exponent, conductivity, head = (value[0] for value in hydraulics(soil))
    mass, length, time = 1 / 3.0, 1 / 7.0, 1 / 11.0
    flux, density = mass / length**2 / time, mass / length**3
    demand = 3.0 * greatest_evaporation(soil, 0.6, 600.0)
    args = (demand, porosity, exponent, RHO * conductivity, -head, 600.0, RHO)
    scaled = (demand * flux, porosity, exponent, RHO * conductivity * flux, -head * length, 600.0 * time, RHO * density)
    beta = evaporation_efficiency(0.6, 0.0, *args, LV, LF)
    np.testing.assert_allclose(beta, 1 / 3.0, rtol=1e-12)
    np.testing.assert_allclose(evaporation_efficiency(0.6, 0.0, *scaled, LV, LF), beta, rtol=1e-12)


@every_soil
def test_limit_falls_as_the_root_of_the_step(soil):
    """Clay at Theta = 0.2 and sand at 0.1, where the gravity term is less than 1e-4 of the limit."""
    liquid = {"clay": 0.21, "sand": 0.11}[soil]
    np.testing.assert_allclose(greatest_evaporation(soil, liquid, 600.0) / greatest_evaporation(soil, liquid, 3600.0),
                               6.0**0.5, rtol=1e-4)


def test_efficiency_of_a_frozen_soil_has_a_finite_gradient():
    """No free pores: the root's argument is 0, or below it by round-off."""
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    porosity, exponent, conductivity, head = (value[0] for value in hydraulics("clay"))

    def beta(liquid, ice, porosity, demand):
        return evaporation_efficiency(liquid, ice, demand, porosity, exponent, RHO * conductivity, -head, 600.0,
                                      RHO, LV, LF)

    for ice in (1.0, 1.0 + 2.3e-16, 1.0 - 1.2e-16, 0.5, 0.0):
        assert np.isfinite(beta(0.0, ice, porosity, 1e-4))
        for liquid in (0.0, 0.3):
            gradient = jax.grad(beta, argnums=(0, 1, 2, 3))(liquid, ice, porosity, 1e-4)
            assert np.isfinite(gradient).all(), (liquid, ice)
            np.testing.assert_allclose(float(jax.jit(beta)(liquid, ice, porosity, 1e-4)),
                                       beta(liquid, ice, porosity, 1e-4), rtol=1e-12)


# --- the component --------------------------------------------------------------------------------

LATENT, SENSIBLE = "surface_upward_latent_heat_flux", "surface_upward_sensible_heat_flux"
LIQUID, ICE = "soil_liquid_water_content", "soil_ice_content"
CONVECTIVE, STRATIFORM = "convective_precipitation_rate", "stratiform_precipitation_rate"


@pytest.fixture(autouse=True)
def dataarray_backend():
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    yield
    sympl.set_backend(previous)


def constant(name, units):
    return float(sympl.get_constant(name, units))


def raw_state(soil="clay", n=20, thickness=0.1, ncol=1, **fields):
    """A raw state of ``ncol`` land columns in warm, dry, windy air."""
    state = {
        "air_temperature": np.full((2, ncol), 295.0), "specific_humidity": np.full((2, ncol), 5e-3),
        "northward_wind": np.zeros((2, ncol)), "eastward_wind": np.full((2, ncol), 6.0),
        "air_pressure": np.full((2, ncol), 9.9e4), "surface_air_pressure": np.full(ncol, 1e5),
        "area_type": np.full(ncol, "land"), "soil_type": np.full(ncol, soil),
        "surface_temperature": np.full(ncol, 295.0), "soil_temperature": np.full((n, ncol), 295.0),
        LIQUID: np.full((n, ncol), 0.2), ICE: np.zeros((n, ncol)), "surface_snow_thickness": np.zeros(ncol),
        "height_on_soil_interface_levels": thickness * np.arange(n)[:, None] + np.zeros((n, ncol)),
        "heat_capacity_of_soil": np.full(ncol, 2000.0), CONVECTIVE: np.zeros(ncol), STRATIFORM: np.zeros(ncol),
    }
    for name, value in (("downwelling_shortwave", 250.0), ("upwelling_shortwave", 50.0),
                        ("downwelling_longwave", 350.0), ("upwelling_longwave", 430.0)):
        state[name + "_flux_in_air"] = np.full((ncol, 3), value)
    for name, value in fields.items():
        state[name][...] = value
    return state


def hard_states(seed, n=5, ncol=60):
    """Dry, wet, full, partly and wholly frozen columns of clay and sand, with and without rain, in all weathers."""
    rng = np.random.default_rng(seed)
    state = raw_state(n=n, ncol=ncol)
    state["soil_type"] = np.where(np.arange(ncol) % 2, "sand", "clay")
    porosity = np.where(np.arange(ncol) % 2, 0.33, 0.6)
    share = rng.uniform(0, 1, (n, ncol)) * (np.arange(ncol) % 3 == 0)
    share[:, :4] = 1.0
    state[ICE] = share * porosity
    state[LIQUID] = rng.uniform(0, 1, (n, ncol)) * (porosity - state[ICE])
    state[LIQUID][:, 10:14] = 0.0
    state[LIQUID][-1, 14:18] = 1e-4
    state[LIQUID][:, 18:22] = (porosity - state[ICE])[:, 18:22]
    state["soil_temperature"] = np.where(share > 0, rng.uniform(263, 275, (n, ncol)), rng.uniform(272, 315, (n, ncol)))
    state["surface_temperature"] = state["soil_temperature"][-1].copy()
    state["specific_humidity"][:] = rng.uniform(0, 0.02, ncol)
    state["eastward_wind"][:] = rng.uniform(-20, 20, ncol)
    state[CONVECTIVE] = rng.uniform(0, 1e-5, ncol) * (np.arange(ncol) % 4 == 0)
    state[STRATIFORM] = rng.uniform(0, 1e-6, ncol) * (np.arange(ncol) % 4 < 2)
    for name in ("downwelling_shortwave_flux_in_air", "upwelling_longwave_flux_in_air"):
        state[name] = rng.uniform(100, 700, ncol)[:, None] + np.zeros((ncol, 3))
    return state


def seconds(dt):
    return timedelta(seconds=dt)


def advance(component, state, dt):
    """Steps a raw state in place; returns the diagnostics and the state before."""
    before = dict(state)
    diagnostics, new = component.array_call(state, seconds(dt))
    state.update(new)
    return diagnostics, before


OPTIONS = [{}, {"drains": False}, {"implicit_surface_flux": False}]


def efficiency_without_the_root(liquid, ice, demand, porosity, exponent, conductivity, head, dt, rho_w, Lv, Lf):
    """``evaporation_efficiency`` as SecondBEST had it before: Eq. 8.9 without its square root."""
    wetness = np.clip((liquid - 0.01) / np.maximum(1.0 - ice, 1e-6), 1e-3, 1.0)
    diffusion = -4.0 * conductivity * exponent * head * rho_w * porosity * (1.0 - ice) / (np.pi * dt)
    greatest = diffusion * wetness**(0.5 * exponent + 2.0) - conductivity * wetness**(2.0 * exponent + 3.0)
    wanted = np.abs(demand) > 1e-12
    ratio = np.where(wanted, np.clip(greatest / np.where(wanted, demand, 1.0), 0.0, 1.0), 0.0)
    return np.clip(ice * Lv / (Lv + Lf) + ratio, 0.0, 1.0)


@pytest.mark.parametrize("dt", STEPS)
def test_fixed_is_the_old_scheme_but_for_the_root_and_dew(dt, monkeypatch):
    """``golden/second_best_before_water.npz`` has a state of ``hard_states`` and what SecondBEST made of it at
    30021f7f, before it had a water budget. The root changes some columns by more than a tenth. With the efficiency of that time and no dew "fixed" gives the same; with the efficiency alone it does not."""
    from climt._components.second_best import component as module

    with np.load(Path(__file__).parent / "golden" / "second_best_before_water.npz") as saved:
        state = {name[3:]: saved[name] for name in saved.files if name.startswith("in_")}
        then = {kind: {name.split(kind)[1]: saved[name] for name in saved.files if name.startswith(f"{dt:.0f}{kind}")}
                for kind in ("_diagnostic_", "_output_")}
    component = SecondBEST(soil_water="fixed")
    now, _ = component.array_call(state, seconds(dt))
    # One column is so stable that BEST's limit on the Richardson number (Eq. 6.6), which came later, holds in it.
    drag = "surface_drag_coefficient_for_momentum_in_air"
    same = ~((now[drag] < 1e-10) & (then["_diagnostic_"][drag] > 1e-6))
    assert (~same).sum() == 1
    old_evaporation = then["_diagnostic_"]["evaporation_rate"]
    assert (np.abs(now["evaporation_rate"] - old_evaporation) > 0.1 * np.abs(old_evaporation)).sum() >= 3
    monkeypatch.setattr(module, "evaporation_efficiency", efficiency_without_the_root)
    with_dew, _ = component.array_call(state, seconds(dt))
    dewy = with_dew[LATENT] < 0.0
    assert dewy.sum() >= 3
    np.testing.assert_allclose(with_dew[LATENT][~dewy], then["_diagnostic_"][LATENT][~dewy], rtol=1e-11, atol=1e-15)
    more = then["_diagnostic_"][LATENT][dewy] - with_dew[LATENT][dewy]
    assert (more > -1e-9).all() and (more > 1e-3).sum() >= 3
    monkeypatch.setattr(module, "dew_forms", no_dew)
    for values, expected in zip(component.array_call(state, seconds(dt)), then.values()):
        assert set(values) == set(expected)
        for name, value in values.items():
            np.testing.assert_allclose(value[..., same], expected[name][..., same], rtol=1e-11, atol=1e-20, err_msg=name)


@every_soil
@pytest.mark.parametrize("soil_water", ["prognostic", "fixed"])
def test_full_soil_evaporates_in_a_step_of_an_hour(soil, soil_water):
    """At the rate the air asks for. Without the root of Eq. 8.9 neither soil gave any water."""
    state = raw_state(soil, **{LIQUID: hydraulics(soil)[0][0]})
    diagnostics, _ = advance(SecondBEST(soil_water=soil_water), state, 3600.0)
    np.testing.assert_allclose(diagnostics["surface_evaporation_efficiency"], 1.0, rtol=1e-12)
    assert diagnostics["evaporation_rate"][0] * DAY * 1e3 > 3.0             # mm/day


@pytest.mark.parametrize("dt", STEPS)
def test_a_thin_wet_layer_gives_no_more_than_it_holds(dt):
    """0.1 mm in the top layer of 0.2 mm of clay, which could pass on far more than the air asks for: the limit is
    what the layer holds above 1 % of its pores, and water and heat close."""
    thickness = 2e-4
    state = raw_state(n=5, thickness=thickness, **{LIQUID: 0.5, "eastward_wind": 20.0})
    diagnostics, before = advance(SecondBEST(drains=False), state, dt)
    assert 0.0 < diagnostics["surface_evaporation_efficiency"][0] < 1.0
    evaporated = diagnostics["evaporation_rate"][0] * dt
    assert 0.0 < evaporated <= 0.5 * thickness * (1 + 1e-12)
    np.testing.assert_allclose((before[LIQUID] - state[LIQUID]).sum() * thickness, evaporated, rtol=0, atol=1e-14)
    gained = thickness * 2e6 * (state["soil_temperature"] - before["soil_temperature"]).sum() / dt
    np.testing.assert_allclose(gained, 250 + 350 - 50 - 430 - diagnostics[LATENT][0] - diagnostics[SENSIBLE][0],
                               rtol=0, atol=1e-8)


def test_fixed_has_the_properties_without_water():
    fixed, moving = SecondBEST(soil_water="fixed"), SecondBEST()
    assert set(moving.input_properties) - set(fixed.input_properties) == {CONVECTIVE, STRATIFORM}
    assert (set(moving.diagnostic_properties) - set(fixed.diagnostic_properties)
            == {"runoff_rate", "subsurface_runoff_rate"})
    assert fixed.output_properties == moving.output_properties


@pytest.mark.parametrize("options", OPTIONS)
@pytest.mark.parametrize("dt", STEPS)
def test_component_closes_water(options, dt):
    component = SecondBEST(**options)
    for seed in range(3):
        state = hard_states(seed)
        porosity = np.where(state["soil_type"] == "clay", 0.6, 0.33)
        for _ in range(20):
            diagnostics, before = advance(component, state, dt)
            stored = (state[LIQUID] + state[ICE] - before[LIQUID] - before[ICE]).sum(axis=0) * 0.1
            crossed = (state[CONVECTIVE] + state[STRATIFORM] - diagnostics["evaporation_rate"]
                       - diagnostics["runoff_rate"] - diagnostics["subsurface_runoff_rate"]) * dt
            np.testing.assert_allclose(stored, crossed, rtol=0, atol=1e-12)
            assert state[LIQUID].min() >= 0.0 and state[ICE].min() >= 0.0
            assert (state[LIQUID] + state[ICE] - porosity).max() <= 1e-15
            assert diagnostics["runoff_rate"].min() >= 0.0
            assert diagnostics["subsurface_runoff_rate"].min() >= -1e-20     # nothing comes in from below


@pytest.mark.parametrize("options", OPTIONS)
@pytest.mark.parametrize("dt", STEPS)
def test_component_closes_heat(options, dt):
    """The heat of the soil and its ice changes by the net flux, whose latent part is the one reported."""
    component = SecondBEST(**options)
    fusion = constant("latent_heat_of_fusion", "J/kg") * constant("density_of_liquid_water", "kg/m^3")
    state = hard_states(0)
    for _ in range(20):
        diagnostics, before = advance(component, state, dt)
        gained = 0.1 * (2e6 * (state["soil_temperature"] - before["soil_temperature"])
                        - fusion * (state[ICE] - before[ICE])).sum(axis=0) / dt
        net = (state["downwelling_shortwave_flux_in_air"] + state["downwelling_longwave_flux_in_air"]
               - state["upwelling_shortwave_flux_in_air"] - state["upwelling_longwave_flux_in_air"])[:, 0]
        np.testing.assert_allclose(gained, net - diagnostics[LATENT] - diagnostics[SENSIBLE], rtol=0, atol=1e-6)
        np.testing.assert_array_equal(state["surface_temperature"], state["soil_temperature"][-1])


@pytest.mark.parametrize("options", OPTIONS)
def test_soil_loses_what_the_air_gains(options):
    component = SecondBEST(**options)
    heat = constant("latent_heat_of_vaporization", "J/kg") * constant("density_of_liquid_water", "kg/m^3")
    state = hard_states(1)
    for _ in range(20):
        diagnostics, _ = advance(component, state, 600.0)
        np.testing.assert_allclose(diagnostics["evaporation_rate"] * heat, diagnostics[LATENT], rtol=1e-14, atol=1e-20)
    # in a column that neither gets rain nor drains, the store itself says how much left
    state = raw_state(**{LIQUID: 0.5})
    diagnostics, before = advance(SecondBEST(drains=False), state, 3600.0)
    lost = (before[LIQUID] - state[LIQUID]).sum() * 0.1
    assert lost > 1e-5
    np.testing.assert_allclose(lost, diagnostics[LATENT][0] / heat * 3600.0, rtol=1e-9)


@every_soil
def test_evaporation_stops_at_the_reserve(soil):
    """A wet layer of 0.2 mm under a strong wind for an hour: all its liquid evaporates but 1 % of the pores, and with
    no more than that in it nothing does. (Without the implicit correction, which could ask for more.)"""
    component, thickness = SecondBEST(implicit_surface_flux=False, drains=False), 2e-4
    porosity = hydraulics(soil)[0][0]
    for liquid in (0.8 * porosity, 0.6 * porosity):
        state = raw_state(soil, n=5, thickness=thickness, **{LIQUID: liquid, "eastward_wind": 20.0})
        diagnostics, _ = advance(component, state, 3600.0)
        np.testing.assert_allclose(diagnostics["evaporation_rate"] * 3600.0, (liquid - 0.01 * porosity) * thickness,
                                   rtol=1e-12)
    state = raw_state(soil, n=5, thickness=thickness, **{LIQUID: 0.01 * porosity, "eastward_wind": 20.0})
    diagnostics, _ = advance(component, state, 3600.0)
    np.testing.assert_allclose(diagnostics["evaporation_rate"], 0.0, atol=1e-25)


def test_evaporation_that_outruns_its_water_is_cut_and_its_heat_stays(monkeypatch):
    """0.33 mm in a top layer of 2 mm of sand, which strong sunlight heats within the step: the efficiency is limited
    for the skin at the start of the step, and the implicit correction then asks for more water than there is."""
    from climt._components.second_best import component as module

    asked = []

    def spy(*args):
        asked.append(args[4])
        return take_evaporation(*args)

    monkeypatch.setattr(module, "take_evaporation", spy)
    state = raw_state("sand", n=5, thickness=0.002, **{
        LIQUID: 0.165, "eastward_wind": 20.0, "surface_temperature": 330.0, "soil_temperature": 330.0,
        "air_temperature": 330.0, "downwelling_shortwave_flux_in_air": 4000.0})
    diagnostics, before = advance(SecondBEST(drains=False), state, 600.0)
    possible = 0.165 * 0.002 / 600.0
    assert asked[0][0] > 1.05 * possible
    np.testing.assert_allclose(diagnostics["evaporation_rate"], possible, rtol=1e-12)
    np.testing.assert_allclose((before[LIQUID] - state[LIQUID]).sum() * 0.002, possible * 600.0, rtol=1e-12)
    gained = 0.002 * 2e6 * (state["soil_temperature"] - before["soil_temperature"]).sum() / 600.0
    np.testing.assert_allclose(gained, 4000 + 350 - 50 - 430 - diagnostics[LATENT][0] - diagnostics[SENSIBLE][0],
                               rtol=1e-9)


def test_rain_units():
    """86.4 mm/day of convective rain, as the registry has it, is 1e-6 m/s of stratiform rain."""
    component = SecondBEST()
    results = []
    for name, value in ((CONVECTIVE, 86.4), (STRATIFORM, 1e-6)):
        state = climt.get_default_state([component], grid_state=climt.get_grid(nx=1, ny=1, nz=5,
                                                                              n_soil_interface_levels=20))
        assert (state[CONVECTIVE].attrs["units"], state[STRATIFORM].attrs["units"]) == ("mm day^-1", "m s^-1")
        state["area_type"].values[:] = "land"
        state[name].values[:] = value
        diagnostics, new = component(state, seconds(600))
        stored = (new[LIQUID].values - state[LIQUID].values).sum() * (2.0 / 19.0) / 600.0
        out = sum(float(diagnostics[k].values.item()) for k in ("evaporation_rate", "runoff_rate",
                                                                "subsurface_runoff_rate"))
        np.testing.assert_allclose(stored + out, 1e-6, rtol=1e-9)
        results.append(new[LIQUID].values)
    np.testing.assert_allclose(*results, rtol=1e-12)


def test_a_dry_spell_dries_and_warms_the_soil():
    runs = {}
    for option in ("fixed", "prognostic"):
        component, state, rows = SecondBEST(soil_water=option), raw_state(**{LIQUID: 0.5}), []
        for _ in range(30 * 48):
            diagnostics, _ = advance(component, state, 1800.0)
            rows.append((diagnostics["evaporation_rate"][0] * DAY * 1e3, state["surface_temperature"][0]))
        runs[option] = np.array(rows)
    evaporation, temperature = runs["prognostic"].T
    second_day, last_day = evaporation[48:96].mean(), evaporation[-48:].mean()
    assert second_day > 4.0 and last_day < 0.3 * second_day                 # mm/day
    assert temperature[-1] > temperature[96] + 3.0                          # K
    assert temperature[-1] > runs["fixed"][-1, 1] + 3.0
    assert runs["fixed"][-1, 0] > 0.9 * runs["fixed"][96, 0]                # the fixed soil does not dry


def test_evaporating_ice_pays_its_heat_of_fusion():
    """A frozen top layer without liquid: the ice shrinks by what evaporates, and the soil loses the heat of fusion
    besides the heat of vaporisation that the air gets."""
    cold = {"soil_temperature": 262.0, "surface_temperature": 262.0, "air_temperature": 262.0,
            "specific_humidity": 1e-4, LIQUID: 0.0, ICE: 0.3}
    state = raw_state(n=5, **cold)
    diagnostics, before = advance(SecondBEST(), state, 600.0)
    evaporated = diagnostics["evaporation_rate"][0] * 600.0
    assert evaporated > 1e-6
    np.testing.assert_allclose((before[ICE] - state[ICE])[-1, 0] * 0.1, evaporated, rtol=1e-9)
    np.testing.assert_array_equal(state[ICE][:-1], before[ICE][:-1])
    np.testing.assert_array_equal(state[LIQUID], 0.0)
    # the same step without the budget takes nothing from the ice: the difference is the heat of fusion
    unpaid = raw_state(n=5, **cold)
    advance(SecondBEST(soil_water="fixed"), unpaid, 600.0)
    fusion = constant("latent_heat_of_fusion", "J/kg") * constant("density_of_liquid_water", "kg/m^3")
    np.testing.assert_allclose((unpaid["soil_temperature"] - state["soil_temperature"])[-1, 0] * 2e6 * 0.1,
                               fusion * evaporated, rtol=1e-6)


def test_rain_on_frozen_ground_runs_off_the_component():
    state = raw_state(n=5, **{"soil_temperature": 250.0, "surface_temperature": 250.0, "air_temperature": 250.0,
                              "specific_humidity": 1e-3, LIQUID: 0.0, ICE: 0.6, STRATIFORM: 1e-6})
    diagnostics, before = advance(SecondBEST(), state, 600.0)
    # dew on the ice, if any, runs off with the rain
    np.testing.assert_allclose(diagnostics["runoff_rate"],
                               1e-6 + np.maximum(-diagnostics["evaporation_rate"], 0.0), rtol=1e-9)


def test_a_dry_soil_gives_no_water():
    state = raw_state(**{LIQUID: 0.0})
    diagnostics, _ = advance(SecondBEST(), state, 600.0)
    assert diagnostics["evaporation_rate"][0] == 0.0 and diagnostics["surface_evaporation_efficiency"][0] == 0.0


def test_cells_that_are_not_land_are_left_alone():
    state = hard_states(2)
    sea = np.arange(60) % 5 == 0
    state["area_type"] = np.where(sea, "sea", "land")
    for name in (CONVECTIVE, STRATIFORM, LIQUID, ICE, "soil_temperature"):
        state[name][..., sea] = np.nan
    diagnostics, before = advance(SecondBEST(), state, 600.0)
    for name in ("runoff_rate", "subsurface_runoff_rate", "evaporation_rate"):
        np.testing.assert_array_equal(diagnostics[name][sea], 0.0)
    for name in (LIQUID, ICE, "soil_temperature"):
        np.testing.assert_array_equal(state[name][..., sea], np.nan)
        assert np.isfinite(state[name][..., ~sea]).all()


# --- dew (BEST Eq. 8.5) ---------------------------------------------------------------------------

def no_dew(potential):
    return potential < -np.inf


def humid_night(soil="clay", **fields):
    """Ground at 288 K under moist air at 290 K, losing 60 W/m^2 of radiation."""
    return raw_state(soil, **{"air_temperature": 290.0, "specific_humidity": 0.0118, "surface_temperature": 288.0,
                              "soil_temperature": 288.0, "eastward_wind": 4.0, LIQUID: 0.2,
                              "downwelling_shortwave_flux_in_air": 0.0, "upwelling_shortwave_flux_in_air": 0.0,
                              "downwelling_longwave_flux_in_air": 330.0, "upwelling_longwave_flux_in_air": 390.0,
                              **fields})


FROST = {"air_temperature": 268.0, "specific_humidity": 2.6e-3, "surface_temperature": 262.0, "soil_temperature": 262.0,
         "downwelling_longwave_flux_in_air": 200.0, "upwelling_longwave_flux_in_air": 260.0}
GROUNDS = {"dry": {LIQUID: 0.0}, "wet": {LIQUID: 0.2}, "full": {LIQUID: 0.6},
           "frozen": {**FROST, LIQUID: 0.0, ICE: 0.3}, "frozen full": {**FROST, LIQUID: 0.0, ICE: 0.6}}


@pytest.mark.parametrize("options", OPTIONS + [{"soil_water": "fixed"}])
@pytest.mark.parametrize("ground", GROUNDS)
def test_dew_forms_at_the_potential_rate(ground, options):
    """beta = 1 on any ground, and with a vanishing step the flux is that of a water surface."""
    from climt._core.surface_fluxes import bulk_conductance, lowest_level_air_density
    from climt._core.saturation import huang_q_sat, saturation_params

    state = humid_night(**GROUNDS[ground])
    diagnostics, before = advance(SecondBEST(**options), state, 1e-3)
    assert diagnostics["surface_evaporation_efficiency"][0] == 1.0
    exchange = bulk_conductance(lowest_level_air_density(9.9e4, before["air_temperature"][0]),
                                diagnostics["surface_drag_coefficient_for_heat_in_air"], 4.0)
    excess = huang_q_sat(before["surface_temperature"], 1e5, saturation_params()) - before["specific_humidity"][0]
    assert excess[0] < 0.0
    np.testing.assert_allclose(diagnostics[LATENT], 2.5e6 * exchange * excess, rtol=1e-5)


@pytest.mark.parametrize("options", OPTIONS)
@pytest.mark.parametrize("dt", STEPS)
@pytest.mark.parametrize("ground", GROUNDS)
def test_water_and_heat_close_over_a_humid_night(ground, dt, options):
    component, state = SecondBEST(**options), humid_night(n=5, **GROUNDS[ground])
    fusion, dew = 333550.0 * 1000.0, 0.0
    for _ in range(int(12 * 3600 / dt)):
        diagnostics, before = advance(component, state, dt)
        gained = (state[LIQUID] + state[ICE] - before[LIQUID] - before[ICE]).sum(axis=0) * 0.1
        out = sum(diagnostics[k] for k in ("evaporation_rate", "runoff_rate", "subsurface_runoff_rate"))
        np.testing.assert_allclose(gained, -out * dt, rtol=0, atol=1e-13)
        assert (state[LIQUID] + state[ICE]).max() <= 0.6 + 1e-15 and state[LIQUID].min() >= 0.0
        warmed = 0.1 * (2e6 * (state["soil_temperature"] - before["soil_temperature"])
                        - fusion * (state[ICE] - before[ICE])).sum(axis=0) / dt
        net = -60.0 - diagnostics[LATENT] - diagnostics[SENSIBLE]
        np.testing.assert_allclose(warmed, net, rtol=0, atol=1e-6)
        dew -= diagnostics["evaporation_rate"][0] * dt
    assert dew > 4e-6                               # m; the least is the frost


def test_saturated_air_counts_as_dew():
    """BEST Eq. 8.5 has beta = 1 also where the air is exactly saturated at the ground."""
    from climt._components.second_best.component import dew_forms

    assert dew_forms(np.array([-1e-6, 0.0, 1e-6])).tolist() == [True, True, False]


def test_dew_on_full_ground_runs_off():
    state = humid_night(n=5, **{LIQUID: 0.6})
    diagnostics, before = advance(SecondBEST(drains=False), state, 600.0)
    assert diagnostics["evaporation_rate"][0] < -1e-9
    np.testing.assert_allclose(diagnostics["runoff_rate"], -diagnostics["evaporation_rate"], rtol=1e-6)
    np.testing.assert_allclose(state[LIQUID], before[LIQUID], rtol=1e-14)


def test_dew_on_frozen_ground_is_liquid_that_freezes_in_the_next_step():
    """It brings the heat of vaporisation when it arrives, and that of fusion when it freezes. On ground whose pores are
    full of ice it finds no room and runs off, as rain does."""
    component, state = SecondBEST(), humid_night(n=5, **GROUNDS["frozen"])
    first, start = advance(component, state, 600.0)
    dew = -first["evaporation_rate"][0] * 600.0 / 0.1
    assert dew > 5e-7
    np.testing.assert_allclose(state[LIQUID].sum(), dew, rtol=1e-9)
    np.testing.assert_array_equal(state[ICE], start[ICE])
    second, middle = advance(component, state, 600.0)
    np.testing.assert_allclose((state[ICE] - middle[ICE]).sum(), dew, rtol=1e-9)
    full = humid_night(n=5, **GROUNDS["frozen full"])
    diagnostics, _ = advance(component, full, 600.0)
    np.testing.assert_allclose(diagnostics["runoff_rate"], -diagnostics["evaporation_rate"], rtol=1e-12)


def crossing(night, **fields):
    """A thin layer in which one step carries the ground across the saturation of the air at 0.0118 kg/kg: from
    287 K up in the sun, or from 291 K down at night."""
    radiation = {"downwelling_shortwave_flux_in_air": 0.0 if night else 700.0,
                 "downwelling_longwave_flux_in_air": 250.0 if night else 390.0}
    start = 291.0 if night else 287.0
    return humid_night(n=5, thickness=0.01, **{"surface_temperature": start, "soil_temperature": start, **radiation,
                                              **fields})


@pytest.mark.parametrize("option", ["prognostic", "fixed"])
@pytest.mark.parametrize("liquid", [0.0, 0.06, 0.2, 0.5])
def test_the_flux_at_the_end_of_the_step_decides(liquid, option):
    """Ground that crosses the saturation of the air within the step: where it ends with dew, dew forms at the potential
    rate of the end, although evaporation had begun. Where it ends without, nothing comes out of the ground beyond
    its limit, although beta = 1 at the start would have let dry soil evaporate as a lake does."""
    component = SecondBEST(soil_water=option)
    cooled = crossing(True, **{LIQUID: liquid})
    diagnostics, _ = advance(component, cooled, 3600.0)
    assert diagnostics["surface_evaporation_efficiency"][0] == 1.0 and diagnostics[LATENT][0] < -1.0
    warmed = crossing(False, **{LIQUID: liquid})
    diagnostics, _ = advance(component, warmed, 3600.0)
    assert warmed["surface_temperature"][0] > 290.0
    assert diagnostics["surface_evaporation_efficiency"][0] == 0.0 and diagnostics[LATENT][0] == 0.0


@pytest.mark.parametrize("options", [{}, {"soil_water": "fixed"}, {"implicit_surface_flux": False},
                                     {"air_response": True}])
def test_without_dew_nothing_changes(options, monkeypatch):
    """Bit for bit, in 2400 random columns, of which many get dew. The sign of every flux fits its beta."""
    from climt._components.second_best import component as module

    component, dewy, clear = SecondBEST(**options), 0, 0
    for seed in range(40, 44):
        state = hard_states(seed, ncol=200)
        rng = np.random.default_rng(seed)
        state["air_temperature"][:] = state["surface_temperature"] + rng.uniform(-8, 8, 200)
        for name, low, high in (("air_response_resistance_to_surface_flux", 0, 50),
                                ("air_temperature_response_to_surface_flux", -1, 1),
                                ("specific_humidity_response_to_surface_flux", -1e-3, 1e-3)):
            state[name] = rng.uniform(low, high, 200)
        for dt in (60.0, 600.0, 3600.0):
            now = component.array_call(state, seconds(dt))
            with monkeypatch.context() as patch:
                patch.setattr(module, "dew_forms", no_dew)
                before = component.array_call(state, seconds(dt))
            dew = now[0][LATENT] < 0.0
            dewy, clear = dewy + dew.sum(), clear + (~dew).sum()
            assert (now[0]["surface_evaporation_efficiency"][dew] == 1.0).all()
            for new, old in zip(now, before):
                for name in new:
                    np.testing.assert_array_equal(new[name][..., ~dew], old[name][..., ~dew], err_msg=name)
    assert dewy > 300 and clear > 300


def test_dew_closes_with_the_coupler_and_the_boundary_layer():
    """``fluxes="model"`` with the air's response in the skin: a night in which the vapour that leaves the air, by
    ``StableBoundaryLayer``, is the dew the soil gets."""
    land = SecondBEST(air_response=True)
    air = climt.StableBoundaryLayer(surface_fluxes="external", report_air_response=True)
    surface = climt.CoupledSurface([climt.Surface(land, "land", fluxes="model")])
    grid = climt.get_grid(nx=1, ny=1, nz=20, n_soil_interface_levels=20)
    state = climt.get_default_state([land, air], grid_state=grid)
    for name, value in {
            "area_type": "land", "air_temperature": 290.0, "specific_humidity": 0.0118, "surface_temperature": 288.0,
            "soil_temperature": 288.0, "eastward_wind": 6.0, LIQUID: 0.2, "downwelling_longwave_flux_in_air": 330.0,
            "upwelling_longwave_flux_in_air": 390.0, "air_response_resistance_to_surface_flux": 0.0}.items():
        state[name].values[...] = value
    state.update(surface.prime(state, recompute=True))
    mass = np.abs(np.diff(state["air_pressure_on_interface_levels"].values.reshape(-1))) / 9.80665

    def water():
        soil = (state[LIQUID].values + state[ICE].values).sum() * 2.0 / 19.0 * 1000.0
        return (state["specific_humidity"].values.reshape(-1) * mass).sum(), soil

    start, dew, out = water(), 0.0, 0.0
    for _ in range(48):
        state["time"] = state["time"] + seconds(600)
        state.update(surface(state))
        rate = {k: float(state[k].values.item()) for k in ("evaporation_rate", "runoff_rate", "subsurface_runoff_rate")}
        dew -= rate["evaporation_rate"] * 6e5
        out += (rate["runoff_rate"] + rate["subsurface_runoff_rate"]) * 6e5
        diagnostics, new = air(state, seconds(600))
        state.update(new)
        state.update(diagnostics)
    end = water()
    assert dew > 0.02                               # kg/m^2
    np.testing.assert_allclose(start[0] - end[0], dew, rtol=1e-9)
    np.testing.assert_allclose(end[1] - start[1], dew - out, rtol=1e-9)


# --- a condensible other than water ---------------------------------------------------------------

METHANE = 451.0                 # kg/m^3, liquid


@pytest.fixture
def titan():
    climt.load_atmospheric_properties("titan")
    yield
    climt.reset_atmospheric_properties()


def methane_state(**fields):
    """Wet clay in dry air on Titan; the liquid freezes at 80 K."""
    return raw_state(**{"air_temperature": 93.0, "specific_humidity": 0.03, "surface_temperature": 94.0,
                        "soil_temperature": 94.0, "air_pressure": 1.46e5, "surface_air_pressure": 1.467e5,
                        "eastward_wind": 1.0, LIQUID: 0.4, "downwelling_shortwave_flux_in_air": 5.0,
                        "upwelling_shortwave_flux_in_air": 1.0, "downwelling_longwave_flux_in_air": 4.0,
                        "upwelling_longwave_flux_in_air": 4.4, **fields})


@pytest.mark.parametrize("options", OPTIONS + [{"soil_water": "fixed"}])
def test_methane_evaporates_as_a_depth_of_liquid_methane(titan, options):
    """The mass the air gets from the latent heat flux, with the latent heat every component uses, is that of
    ``evaporation_rate`` metres of liquid methane per second."""
    from climt._core.surface_fluxes import condensate_latent_heat_and_density

    latent_heat, density = condensate_latent_heat_and_density()
    assert density == METHANE
    diagnostics, _ = advance(SecondBEST(**options), methane_state(), 600.0)
    assert diagnostics[LATENT][0] > 0.1             # W/m^2
    np.testing.assert_allclose(diagnostics["evaporation_rate"] * METHANE, diagnostics[LATENT] / latent_heat, rtol=1e-12)


def test_methane_closes_in_the_soil_and_with_the_boundary_layer(titan):
    """An hour of rain and evaporation: what ``StableBoundaryLayer`` adds to the air in kg/m^2 is what the soil
    lost, in metres of liquid times the density of methane."""
    land, air = SecondBEST(), climt.StableBoundaryLayer(surface_fluxes="external")
    grid = climt.get_grid(nx=1, ny=1, nz=10, n_soil_interface_levels=20)
    state = climt.get_default_state([land, air], grid_state=grid)
    for name, value in {
            "area_type": "land", "air_temperature": 93.0, "specific_humidity": 0.03, "surface_temperature": 94.0,
            "soil_temperature": 94.0, "eastward_wind": 1.0, LIQUID: 0.4, STRATIFORM: 1e-8, CONVECTIVE: 1.0,
            "downwelling_shortwave_flux_in_air": 5.0, "upwelling_shortwave_flux_in_air": 1.0,
            "downwelling_longwave_flux_in_air": 4.0, "upwelling_longwave_flux_in_air": 4.4}.items():
        state[name].values[...] = value
    pressure = state["air_pressure_on_interface_levels"].values.reshape(-1)
    mass = np.abs(np.diff(pressure)) / constant("gravitational_acceleration", "m/s^2")

    def vapour():
        return (state["specific_humidity"].values.reshape(-1) * mass).sum()

    def soil():
        return (state[LIQUID].values + state[ICE].values).sum() * 2.0 / 19.0

    rain = 1e-8 + 1.0 / 86.4e6
    gained, lost = 0.0, 0.0
    for _ in range(6):
        before = soil()
        diagnostics, new = land(state, seconds(600))
        state.update(new)
        state.update(diagnostics)
        runoff, drainage = (float(diagnostics[k].values.item()) for k in ("runoff_rate", "subsurface_runoff_rate"))
        lost += before - soil() + (rain - runoff - drainage) * 600.0
        before = vapour()
        diagnostics, new = air(state, seconds(600))
        state.update(new)
        gained += vapour() - before
    assert gained > 1e-3                            # kg/m^2
    np.testing.assert_allclose(lost * METHANE, gained, rtol=1e-9)


def test_methane_closes_heat_when_it_freezes(titan):
    """Soil half frozen, above and below 80 K: the heat of fusion is that of the methane that changes."""
    fusion = 58600.0 * METHANE
    state = methane_state(**{ICE: 0.1})
    state["soil_temperature"][:, 0] = np.linspace(78.0, 82.0, 20)
    state["surface_temperature"][:] = 82.0
    diagnostics, before = advance(SecondBEST(), state, 3600.0)
    assert np.abs(state[ICE] - before[ICE]).max() > 1e-3
    gained = 0.1 * (2e6 * (state["soil_temperature"] - before["soil_temperature"])
                    - fusion * (state[ICE] - before[ICE])).sum() / 3600.0
    np.testing.assert_allclose(gained, 5.0 + 4.0 - 1.0 - 4.4 - diagnostics[LATENT][0] - diagnostics[SENSIBLE][0],
                               rtol=0, atol=1e-6)


def test_unknown_soil_water_option_is_refused():
    with pytest.raises(ValueError, match="prognostic.*fixed.*'moving'"):
        SecondBEST(soil_water="moving")
