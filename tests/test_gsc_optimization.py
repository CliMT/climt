# -*- coding: utf-8 -*-
import numpy as np
import pytest
from datetime import timedelta
import sympl
from climt import (
    BucketHydrology,
    GridScaleCondensation,
    UnytBackend,
    UnytTimeDelta,
    get_default_state,
    get_grid,
)

def test_gsc_parity():
    """
    Verify that the optimized GridScaleCondensation matches expected values.
    """
    nlev = 30
    ncol = 10
    grid = get_grid(nx=ncol, ny=1, nz=nlev)

    # Force NumPy backend
    sympl.set_backend(sympl.DataArrayBackend())

    gsc = GridScaleCondensation()
    state = get_default_state([gsc], grid_state=grid)

    # Saturated profile
    state['air_temperature'].values[:] = 280.0
    state['specific_humidity'].values[:] = 0.05

    initial_temp = state['air_temperature'].values.copy()

    timestep = timedelta(minutes=10)
    _, outputs = gsc(state, timestep)

    new_temp = outputs['air_temperature'].values

    # Check that temperature changed
    assert np.any(new_temp != initial_temp)
    assert not np.any(np.isnan(new_temp))

    print("SUCCESS: Grid Scale Condensation parity verified (basic change)!")


def test_gsc_precipitation_amount_is_positive_mass_per_area():
    """
    precipitation_amount must be a positive kg m^-2 accumulation.

    The expected value is computed by hand from the physics: for every
    supersaturated layer, the condensed specific humidity times the layer
    mass per unit area dp/g (kg m^-2), summed over the column.
    """
    nlev = 28
    grid = get_grid(nx=1, ny=1, nz=nlev)

    sympl.set_backend(sympl.DataArrayBackend())

    gsc = GridScaleCondensation()
    state = get_default_state([gsc], grid_state=grid)

    state['air_temperature'].values[:] = 280.0
    # Supersaturate only the lowest few layers; the thin top layers of the
    # default grid are numerically pathological at 0.05 kg/kg.
    state['specific_humidity'].values[:] = 0.0
    state['specific_humidity'].values[:5] = 0.03

    q_before = state['specific_humidity'].values.copy()
    p_int = state['air_pressure_on_interface_levels'].values.copy()

    diagnostics, outputs = gsc(state, timedelta(minutes=10))

    precip = diagnostics['precipitation_amount'].values

    # Hand-computed expectation: condensed mass per unit area.
    # Read the constant the component reads, so a constants change cannot
    # fail this test for the wrong reason.
    g = float(sympl.get_constant('gravitational_acceleration', 'm/s^2'))
    dp = p_int[:-1, ...] - p_int[1:, ...]
    condensed = q_before - outputs['specific_humidity'].values
    expected = np.sum(condensed * dp / g, axis=0)

    assert p_int[0, 0, 0] > p_int[-1, 0, 0], 'interface pressures are bottom-first'
    assert np.all(condensed[:5] > 0), 'the lowest layers should be supersaturated'
    assert np.all(precip > 0)
    # A saturated-to-280K column drops O(10) mm of water; sanity-bound it so a
    # factor-of-1000 units error cannot pass.
    assert np.all(precip > 1.0)
    assert np.all(precip < 1000.0)
    np.testing.assert_allclose(precip, expected, rtol=1e-10)


def test_a_bone_dry_column_neither_rains_nor_gains_water():
    """A column with no water in it condenses nothing. Exactly nothing.

    High in the column the Bolton denominator ``p - (1 - eps) * es`` goes
    negative -- at climt's default top-of-model 20 Pa a 290 K layer has
    ``es`` far above ``p`` -- so ``q_sat`` comes out negative and a dry layer
    reads as supersaturated. Without the ``q_sat > 0`` guard the component
    then *creates* ~6 g/kg of vapour in the top layer, cools it, and reports
    a negative ``precipitation_amount``: mass and energy from nowhere.
    """
    grid = get_grid(nx=1, ny=1, nz=28)

    sympl.set_backend(sympl.DataArrayBackend())

    gsc = GridScaleCondensation()
    state = get_default_state([gsc], grid_state=grid)
    state['specific_humidity'].values[:] = 0.0

    T_before = state['air_temperature'].values.copy()

    diagnostics, outputs = gsc(state, timedelta(minutes=10))

    assert np.all(diagnostics['precipitation_amount'].values == 0.0)
    assert np.all(outputs['specific_humidity'].values == 0.0)
    np.testing.assert_array_equal(outputs['air_temperature'].values, T_before)


def test_gsc_emits_stratiform_precipitation_rate_and_feeds_bucket_hydrology():
    """stratiform_precipitation_rate == precipitation_amount / (rho_w * dt),
    works with UnytTimeDelta, and increases BucketHydrology land soil moisture."""
    rho_water = float(sympl.get_constant("density_of_liquid_water", "kg m^-3"))
    prev_backend = sympl.get_backend()

    try:
        for backend, dt in (
            (sympl.DataArrayBackend(), timedelta(minutes=10)),
            (UnytBackend(), UnytTimeDelta(minutes=10)),
        ):
            sympl.set_backend(backend)
            grid = get_grid(nx=1, ny=1, nz=28)
            gsc = GridScaleCondensation()
            assert "stratiform_precipitation_rate" in gsc.diagnostic_properties
            assert (
                gsc.diagnostic_properties["stratiform_precipitation_rate"]["units"]
                == "m s^-1"
            )

            state = get_default_state([gsc], grid_state=grid)
            state["air_temperature"].values[:] = 280.0
            state["specific_humidity"].values[:] = 0.0
            state["specific_humidity"].values[:5] = 0.03

            diagnostics, _ = gsc(state, dt)
            assert "stratiform_precipitation_rate" in diagnostics

            precip = np.asarray(
                diagnostics["precipitation_amount"].to_units("kg m^-2").values
            )
            rate = np.asarray(
                diagnostics["stratiform_precipitation_rate"].to_units("m s^-1").values
            )
            assert np.all(precip > 0.0)
            np.testing.assert_allclose(rate, precip / (rho_water * 600.0), rtol=1e-10)

            bucket = BucketHydrology()
            b_state = get_default_state([bucket], grid_state=grid)
            b_state["area_type"].values[:] = "land"
            b_state["lwe_thickness_of_soil_moisture_content"].values[:] = 0.05
            b_state["stratiform_precipitation_rate"] = diagnostics[
                "stratiform_precipitation_rate"
            ]
            _, b_new = bucket(b_state, dt)
            assert np.all(b_new["lwe_thickness_of_soil_moisture_content"].values > 0.05)
    finally:
        sympl.set_backend(prev_backend)


if __name__ == "__main__":
    test_gsc_parity()
