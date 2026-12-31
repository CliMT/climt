"""The water of SecondBEST's soil: the step of the kernel, then the component that uses it."""
import functools

import numpy as np
import pytest

from climt._components.second_best.kernels import soil_water_step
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
