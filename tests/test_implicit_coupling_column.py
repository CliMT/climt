"""The implicit surface-atmosphere coupling in a one-column model.

A column is a 1 x 1 grid, the real ``StableBoundaryLayer(surface_fluxes="coupled")`` and
``CoupledSurface``, and gray longwave radiation stepped forward in time (Euler); the shortwave
is a fixed pair of fluxes the atmosphere does not absorb. Each step is

    radiation  ->  boundary layer (adds the pending correction)  ->  surface (reports a new one).

Closure. In the coupled mode the surface solves its skin with the flux the air gave it at the
old surface temperature plus ``d (T_solve - T_old)``, and reports that second term, the
correction C (applied minus given, upward positive, W m^-2). The air adds C at its next call,
so at any time the last C is energy the surface has already taken (or given) and the air does
not yet have: it is *pending*. With ``C_k`` reported at step ``k``:

    air gains at step k:      (N_top - N_surface) + (SH_k + LH_k) + C_{k-1}
    surface applied at k:     (SH_k + LH_k) + C_k

with N the net downward longwave flux. The two tests below count the pending term.

* Sea ice (``SeaIce``): the ice column's boundary is quasi-steady (see
  ``tests/test_sea_ice.py``: the energy it holds does not close under real forcing, with or
  without this coupling), so its interior enthalpy is not counted. What is tested is the
  atmosphere's budget and the ice's *skin* balance, the one thing the coupling changes.
* Land (``SecondBEST``): the soil is unfrozen and wet, or frozen and dry, with no phase change,
  so the soil enthalpy ``cv dz sum(T)`` closes and the total (air plus soil) is tested.
"""
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl
from sympl import get_constant

import climt
from climt import (CoupledSurface, GrayLongwaveRadiation, SecondBEST, SeaIce,
                   StableBoundaryLayer, Surface, build_column_model, get_default_state,
                   get_grid)
from climt.io import Checkpoint, Every, OutputPlan
from climt._core.surface_fluxes import LATENT_FLUX_CORRECTION, SENSIBLE_FLUX_CORRECTION

START = datetime(2000, 1, 1)
HALF_HOUR = timedelta(minutes=30)
SENSIBLE = "surface_upward_sensible_heat_flux"
LATENT = "surface_upward_latent_heat_flux"
SOIL_HEAT_CAPACITY_PER_VOLUME = 2.0e6      # density_of_soil * heat_capacity_of_soil, J m^-3 K^-1


@pytest.fixture(autouse=True)
def dataarray_backend():
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    try:
        yield
    finally:
        sympl.set_backend(previous)


def _value(state, name):
    return float(np.ravel(state[name].values)[0])


def _constants():
    return (get_constant("gravitational_acceleration", "m s^-2"),
            get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1"),
            climt._core.condensibles.get_condensible_constants().Lv)


def _air_content(state):
    """Column enthalpy ``sum (cp T + Lv q) dp / g`` (J m^-2) and water ``sum q dp / g``."""
    g, cp, Lv = _constants()
    pressure = state["air_pressure_on_interface_levels"].values.reshape(-1)
    mass = (pressure[:-1] - pressure[1:]) / g
    q = state["specific_humidity"].values.reshape(-1)
    t = state["air_temperature"].values.reshape(-1)
    return float(np.sum((cp * t + Lv * q) * mass)), float(np.sum(q * mass))


def _soil_enthalpy(state):
    z = state["height_on_soil_interface_levels"].values
    return (SOIL_HEAT_CAPACITY_PER_VOLUME * abs(z[1] - z[0])
            * float(np.sum(state["soil_temperature"].values)))


def _set(state, **values):
    for name, value in values.items():
        state[name].values[...] = value


def _fixed_shortwave(state, down, up):
    _set(state, downwelling_shortwave_flux_in_air=down, upwelling_shortwave_flux_in_air=up)


def _land_column(boundary_layer, surface_fluxes="state", soil_liquid=0.2, soil_temperature=286.0,
                 air_temperature=284.0, humidity=5e-3, interval=None):
    """Warm, wet land under a gray atmosphere; ``SecondBEST`` takes the layer's fluxes."""
    second_best = SecondBEST(surface_fluxes=surface_fluxes)
    radiation = GrayLongwaveRadiation()
    surface = CoupledSurface([Surface(second_best, "land", fluxes="state", interval=interval)])
    grid = get_grid(nx=1, ny=1, nz=20, n_soil_interface_levels=4)
    state = get_default_state([boundary_layer, radiation, second_best], grid_state=grid)
    _set(state, area_type="land", soil_liquid_water_content=soil_liquid, soil_ice_content=0.0,
         soil_temperature=soil_temperature, surface_temperature=soil_temperature,
         air_temperature=air_temperature, specific_humidity=humidity, eastward_wind=8.0)
    state["time"] = START
    _fixed_shortwave(state, 500.0, 80.0)
    state.update(surface.prime(state, recompute=True))
    return state, radiation, surface


def _ice_column(boundary_layer, implicit, thickness=1.0, wind=8.0, air_temperature=250.0,
                skin=255.0):
    ice = SeaIce(implicit_surface_flux=implicit)
    radiation = GrayLongwaveRadiation()
    surface = CoupledSurface([Surface(ice, "sea_ice", fluxes="state")])
    grid = get_grid(nx=1, ny=1, nz=20)
    state = get_default_state([boundary_layer, radiation, ice], grid_state=grid)
    levels = state["height_on_ice_interface_levels"].shape[0]
    # SeaIce declares this coordinate on the horizontal dims ("*"), so under CoupledSurface the
    # state's copy must be on them too (the default state's is a bare vertical coordinate).
    state["height_on_ice_interface_levels"] = sympl.get_backend().create_quantity(
        np.zeros((levels, 1, 1)), "height_on_ice_interface_levels", "m",
        ("ice_interface_levels", "lat", "lon"))
    _set(state, area_type="sea_ice", sea_ice_thickness=thickness, surface_snow_thickness=0.0,
         surface_temperature=skin, air_temperature=air_temperature, specific_humidity=1e-4,
         eastward_wind=wind, heat_flux_into_sea_water_due_to_sea_ice=0.0)
    state["snow_and_ice_temperature"].values[...] = np.linspace(
        255.0, 271.0, levels).reshape(levels, 1, 1)
    state["time"] = START
    _fixed_shortwave(state, 60.0, 40.0)
    state.update(surface.prime(state, recompute=True))
    return state, radiation, surface


def _step(state, radiation, boundary_layer, surface, timestep=HALF_HOUR):
    """One step; returns what the budgets need: (net longwave in at the top, at the
    surface, the air content after radiation)."""
    seconds = timestep.total_seconds()
    tendencies, diagnostics = radiation(state)
    state.update(diagnostics)
    state["air_temperature"] = (state["air_temperature"]
                                + tendencies["air_temperature"].to_units("K s^-1") * seconds)
    top = (_value_at(state, "downwelling_longwave_flux_in_air", -1)
           - _value_at(state, "upwelling_longwave_flux_in_air", -1))
    bottom = (_value_at(state, "downwelling_longwave_flux_in_air", 0)
              - _value_at(state, "upwelling_longwave_flux_in_air", 0))
    after_radiation = _air_content(state)[0]
    diagnostics, new_state = boundary_layer(state, timestep)
    state.update(new_state)
    state.update(diagnostics)
    state["time"] = state["time"] + timestep
    state.update(surface(state))
    return top, bottom, after_radiation


def _value_at(state, name, level):
    return float(state[name].values[level].reshape(-1)[0])


def _pending(state):
    return (_value(state, SENSIBLE_FLUX_CORRECTION), _value(state, LATENT_FLUX_CORRECTION))


def test_column_energy_closes_over_sea_ice():
    """48 steps of 30 min with ``SeaIce(implicit_surface_flux=True)``.

    Air:  (H_after - H_before) / dt = (N_top - N_surface) + SH + LH + C_old, with H the moist
          enthalpy and C_old the pending correction at the start of the step.
    Skin: the ice's net downward flux at its top, with the flux it applied (given + C_new) in
          place of the given one, equals the heat it conducts into the ice:
          SW_net + N_surface - (SH + LH + C_new) = ``surface_downward_heat_flux_in_sea_ice``.
    Both close to round-off, with the correction counted. Without C_old the air's budget is off
    by as much as the correction itself, so the test is not vacuous.
    """
    boundary_layer = StableBoundaryLayer(surface_fluxes="coupled", diffuse="temperature")
    state, radiation, surface = _ice_column(boundary_layer, implicit=True)
    seconds = HALF_HOUR.total_seconds()
    air, skin, uncounted = [], [], []
    for _ in range(48):
        before = _air_content(state)[0]
        old = sum(_pending(state))
        top, bottom, _ = _step(state, radiation, boundary_layer, surface)
        turbulent = _value(state, SENSIBLE) + _value(state, LATENT)
        gain = (_air_content(state)[0] - before) / seconds - (top - bottom)
        air.append(gain - (turbulent + old))
        uncounted.append(gain - turbulent)
        shortwave = (_value_at(state, "downwelling_shortwave_flux_in_air", 0)
                     - _value_at(state, "upwelling_shortwave_flux_in_air", 0))
        skin.append(shortwave + bottom - (turbulent + sum(_pending(state)))
                    - _value(state, "surface_downward_heat_flux_in_sea_ice"))
    assert np.mean(np.abs(air)) < 1e-9
    assert np.mean(np.abs(skin)) < 1e-9
    assert np.max(np.abs(uncounted)) > 1.0      # the pending correction is large, and counted
    assert np.all(np.isfinite(state["snow_and_ice_temperature"].values))


def test_column_energy_and_water_close_over_land():
    """48 steps of 30 min with ``SecondBEST(surface_fluxes="state")``, warm wet soil.

    Energy: H_air + E_soil changes by the top-of-atmosphere net flux, less the change in the
    pending correction:  (dH + dE) / dt = (SW_down - SW_up - OLR)_top - (C_new - C_old),
    with E_soil = cv dz sum(T) and C the sum of the sensible and latent corrections.

    Water: SecondBEST has no water store that evaporation draws on, so the water of its latent
    flux goes to the air through the boundary layer. The air's column water changes by the
    latent flux the layer was given at the old temperature, plus the pending latent correction,
    over Lv:  dW / dt = (LH + LH_correction_old) / Lv   (kg m^-2 s^-1).
    """
    _, _, Lv = _constants()
    boundary_layer = StableBoundaryLayer(surface_fluxes="coupled", diffuse="temperature")
    state, radiation, surface = _land_column(boundary_layer)
    seconds = HALF_HOUR.total_seconds()
    energy, water, latent = [], [], []
    for _ in range(48):
        h0, w0 = _air_content(state)
        e0 = _soil_enthalpy(state)
        c_old = sum(_pending(state))
        lh_old = _value(state, LATENT_FLUX_CORRECTION)
        top_sw = (_value_at(state, "downwelling_shortwave_flux_in_air", -1)
                  - _value_at(state, "upwelling_shortwave_flux_in_air", -1))
        top, _, _ = _step(state, radiation, boundary_layer, surface)
        toa = top_sw + top
        h1, w1 = _air_content(state)
        c_new = sum(_pending(state))
        energy.append(((h1 - h0) + (_soil_enthalpy(state) - e0)) / seconds - toa + (c_new - c_old))
        water.append((w1 - w0) / seconds - (_value(state, LATENT) + lh_old) / Lv)
        latent.append(abs(_value(state, LATENT)) + abs(lh_old))
    assert np.mean(np.abs(energy)) < 1e-9
    assert np.mean(np.abs(water)) < 1e-9 / Lv      # kg m^-2 s^-1: 1e-9 W m^-2 of latent heat
    assert max(latent) > 10.0                    # evaporating: the water test is not vacuous


def _skin_range(boundary_layer, implicit, days=10):
    """Min and max skin temperature of a 0.45 m ice column (10 levels: layers of 0.05 m) in
    strong wind, with a 1 h step."""
    state, radiation, surface = _ice_column(boundary_layer, implicit, thickness=0.45, wind=15.0)
    timestep = timedelta(hours=1)
    low, high = np.inf, -np.inf
    for _ in range(days * 24):
        _step(state, radiation, boundary_layer, surface, timestep)
        skin = _value(state, "surface_temperature")
        low, high = min(low, skin), max(high, skin)
        if not np.isfinite(skin):
            return np.nan, np.nan
    return low, high


def test_column_stable_thin_skin():
    """0.05 m ice layers at a 1 h step in 15 m s^-1 wind, 10 days.

    Coupled: the skin stays between 150 and 320 K. The same column in bulk mode with an
    explicit surface (``SeaIce()`` given the layer's flux and no derivative) is run and its
    range printed (``-s``), not asserted. An explicit skin multiplies its error by
    -(dF/dT) dz / k each step and fails once that exceeds 1 in size; here dF/dT dz / k is about
    0.7, so on 21 Dec 2026 the bulk column stayed bounded too (228.6-262.8 K, against
    228.6-265.4 K coupled): SeaIce's ice column is implicit inside, and the explicit
    failure needs a stronger flux derivative or thinner layers than this set-up reaches.
    """
    coupled = StableBoundaryLayer(surface_fluxes="coupled", diffuse="temperature")
    low, high = _skin_range(coupled, implicit=True)
    assert 150.0 < low and high < 320.0
    bulk = StableBoundaryLayer(surface_fluxes="bulk", diffuse="temperature")
    try:
        print("bulk mode, explicit surface: skin range (K)", _skin_range(bulk, implicit=False))
    except Exception as error:      # recorded, not asserted
        print("bulk mode, explicit surface failed:", repr(error))


def _land_model(interval=HALF_HOUR):
    boundary_layer = StableBoundaryLayer(surface_fluxes="coupled", diffuse="temperature")
    state, radiation, surface = _land_column(boundary_layer, interval=interval)
    return build_column_model(state, timestep=HALF_HOUR, tendency_components=[radiation],
                              steppers=[boundary_layer], surface=surface,
                              time_stepping="euler")


def _assert_states_identical(a, b):
    assert set(a) == set(b)
    for name in a:
        np.testing.assert_array_equal(np.asarray(a[name]), np.asarray(b[name]), err_msg=name)


def test_column_restart_exact(tmp_path):
    """24 unbroken steps equal 12 steps, a ``climt.io`` checkpoint, a new model resumed from it,
    and 12 more steps, bit for bit. The pending correction is in the state, so the checkpoint
    carries it; it is not zero at the cut."""
    unbroken = _land_model()
    unbroken.run(24)

    first = _land_model()
    plan = OutputPlan(tmp_path / "run", [Checkpoint(Every(hours=6))])
    first.run_until(START + 12 * HALF_HOUR, outputs=plan)
    plan.close()
    assert any(abs(np.ravel(first.state[name])[0]) > 1e-6
               for name in (SENSIBLE_FLUX_CORRECTION, LATENT_FLUX_CORRECTION))

    second = _land_model()
    resumed = OutputPlan(tmp_path / "run", [Checkpoint(Every(hours=6))], resume="latest")
    second.run_until(START + 24 * HALF_HOUR, outputs=resumed)
    resumed.close()
    assert second.step_index == unbroken.step_index == 24
    _assert_states_identical(unbroken.state, second.state)
