"""The surface-owned implicit coupling in a one-column model.

A column is a 1 x 1 grid, the real ``StableBoundaryLayer(surface_fluxes="external",
report_air_response=True)`` and ``CoupledSurface``, and gray longwave radiation stepped forward in
time (Euler); the shortwave is a fixed pair of fluxes the atmosphere does not absorb. Each step is

    radiation  ->  boundary layer (takes the flux the surface applied last step)  ->  surface.

Closure. The surface owns the turbulent flux: at step ``k`` it reports the flux ``F_k`` it applied
(sensible + latent, upward positive), and the boundary layer at step ``k + 1`` applies exactly
that number. Nothing else crosses, so with ``F_k`` the flux in the state at the start of step
``k`` (the last one reported) and ``F_{k+1}`` the one reported at its end:

    air gains at step k:     (N_top - N_surface) + F_k
    surface applied at k:    F_{k+1}

The tests below count that one-step lag, which telescopes over a run. Sea ice: the ice column's
boundary is quasi-steady, so its interior enthalpy is not counted; what is tested is the air's
budget and the ice's skin balance. Land: the soil is unfrozen and wet, with no phase change, so
the soil enthalpy ``cv dz sum(T)`` closes and the total (air plus soil) is tested.
"""
import pickle
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl
from sympl import get_constant

import climt
from climt import (CoupledSurface, GrayLongwaveRadiation, SecondBEST, SeaIce,
                   StableBoundaryLayer, Surface, get_default_state, get_grid)

START = datetime(2000, 1, 1)
HALF_HOUR = timedelta(minutes=30)
SENSIBLE = "surface_upward_sensible_heat_flux"
LATENT = "surface_upward_latent_heat_flux"
RESPONSE = "air_response_resistance_to_surface_flux"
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


def _boundary_layer():
    return StableBoundaryLayer(surface_fluxes="external", report_air_response=True,
                               diffuse="temperature")


def _land_column(boundary_layer, soil_liquid=0.3, soil_temperature=286.0, air_temperature=284.0,
                 humidity=5e-3, interval=None, nz=20, wind=8.0):
    """Warm, wet land under a gray atmosphere; ``SecondBEST`` owns the flux and takes R."""
    second_best = SecondBEST(implicit_surface_flux=True, air_response=True)
    radiation = GrayLongwaveRadiation()
    surface = CoupledSurface([Surface(second_best, "land", fluxes="model", interval=interval)])
    grid = get_grid(nx=1, ny=1, nz=nz, n_soil_interface_levels=4)
    state = get_default_state([boundary_layer, radiation, second_best], grid_state=grid)
    _set(state, area_type="land", soil_liquid_water_content=soil_liquid, soil_ice_content=0.0,
         soil_temperature=soil_temperature, surface_temperature=soil_temperature,
         air_temperature=air_temperature, specific_humidity=humidity, eastward_wind=wind)
    state["time"] = START
    _fixed_shortwave(state, 500.0, 80.0)
    state.update(surface.prime(state, recompute=True))
    return state, radiation, surface


def _ice_column(boundary_layer, thickness=1.0, wind=8.0, air_temperature=250.0, skin=255.0,
                nz=20, air_response=True, n_ice_interface_levels=10, implicit_skin=True,
                beta=None):
    """``implicit_skin=False`` is the explicit skin (``SeaIce()`` given the bulk flux at the old
    skin temperature), for the experiment script; the tests use the implicit one. ``beta`` puts a
    fixed ``surface_evaporation_efficiency`` in the state and builds the wrapper with
    ``surface_humidity="evaporation_efficiency"``."""
    ice = SeaIce(implicit_surface_flux=implicit_skin)
    radiation = GrayLongwaveRadiation()
    surface = CoupledSurface([Surface(ice, "sea_ice",
                                      fluxes="implicit" if implicit_skin else "bulk")],
                             air_response=air_response,
                             surface_humidity=("saturation" if beta is None
                                               else "evaporation_efficiency"))
    grid = get_grid(nx=1, ny=1, nz=nz, n_ice_interface_levels=n_ice_interface_levels)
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
    if beta is not None:
        state["surface_evaporation_efficiency"] = sympl.get_backend().create_quantity(
            np.full((1, 1), beta), "surface_evaporation_efficiency", "dimensionless",
            ("lat", "lon"))
    state.update(surface.prime(state, recompute=True))
    return state, radiation, surface


def _step(state, radiation, boundary_layer, surface, timestep=HALF_HOUR):
    """One step; returns (net longwave in at the top, at the surface)."""
    seconds = timestep.total_seconds()
    tendencies, diagnostics = radiation(state)
    state.update(diagnostics)
    state["air_temperature"] = (state["air_temperature"]
                                + tendencies["air_temperature"].to_units("K s^-1") * seconds)
    top = (_value_at(state, "downwelling_longwave_flux_in_air", -1)
           - _value_at(state, "upwelling_longwave_flux_in_air", -1))
    bottom = (_value_at(state, "downwelling_longwave_flux_in_air", 0)
              - _value_at(state, "upwelling_longwave_flux_in_air", 0))
    diagnostics, new_state = boundary_layer(state, timestep)
    state.update(new_state)
    state.update(diagnostics)
    state["time"] = state["time"] + timestep
    state.update(surface(state))
    return top, bottom


def _value_at(state, name, level):
    return float(state[name].values[level].reshape(-1)[0])


def _first_response(state, radiation, boundary_layer, timestep=HALF_HOUR):
    """R in the state after one boundary-layer call (the closure would pass with R = 0)."""
    tendencies, diagnostics = radiation(state)
    state.update(diagnostics)
    diagnostics, new_state = boundary_layer(state, timestep)
    return _value(diagnostics, RESPONSE)


def test_column_energy_closes_over_sea_ice():
    """48 steps of 30 min with the ice's flux applied by the surface and given to the air.

    Air:  (H_after - H_before) / dt = (N_top - N_surface) + F_old, with H the moist enthalpy and
          F_old the flux in the state at the start of the step: the air received exactly the
          flux the surface reported.
    Skin: the ice's net downward flux at its top, with the flux it applied F_new, equals the
          heat it conducts into the ice:
          SW_net + N_surface - F_new = ``surface_downward_heat_flux_in_sea_ice``.
    Both close to round-off. Without the lag (F_old replaced by F_new) the air's budget is off by
    the change of the flux in one step, so the test is not vacuous.
    """
    boundary_layer = _boundary_layer()
    state, radiation, surface = _ice_column(boundary_layer)
    assert _first_response(copy_state(state), radiation, boundary_layer) > 0.0
    seconds = HALF_HOUR.total_seconds()
    air, skin, lagless = [], [], []
    for _ in range(48):
        before = _air_content(state)[0]
        old = _value(state, SENSIBLE) + _value(state, LATENT)
        top, bottom = _step(state, radiation, boundary_layer, surface)
        assert _value(state, RESPONSE) > 0.0
        new = _value(state, SENSIBLE) + _value(state, LATENT)
        gain = (_air_content(state)[0] - before) / seconds - (top - bottom)
        air.append(gain - old)
        lagless.append(gain - new)
        shortwave = (_value_at(state, "downwelling_shortwave_flux_in_air", 0)
                     - _value_at(state, "upwelling_shortwave_flux_in_air", 0))
        skin.append(shortwave + bottom - new
                    - _value(state, "surface_downward_heat_flux_in_sea_ice"))
    assert np.mean(np.abs(air)) < 1e-9
    assert np.mean(np.abs(skin)) < 1e-9
    assert np.max(np.abs(lagless)) > 0.1       # the flux changes within a step, and is counted
    assert np.all(np.isfinite(state["snow_and_ice_temperature"].values))


def copy_state(state):
    import copy
    return copy.deepcopy(state)


def test_column_energy_and_water_close_over_land():
    """48 steps of 30 min with ``SecondBEST(implicit_surface_flux=True, air_response=True)``.

    Energy: H_air + E_soil changes by the top-of-atmosphere net flux, plus the flux the air was
    given (the last reported, F_old) less the flux the soil applied (F_new):
        (dH + dE) / dt = (SW_down - SW_up - OLR)_top + F_old - F_new,
    with E_soil = cv dz sum(T).

    Water: SecondBEST has no water store that evaporation draws on, so the water of its latent
    flux goes to the air through the boundary layer, as the latent flux in the state at the start
    of the step, over Lv:  dW / dt = LH_old / Lv   (kg m^-2 s^-1).
    """
    _, _, Lv = _constants()
    boundary_layer = _boundary_layer()
    state, radiation, surface = _land_column(boundary_layer)
    assert _first_response(copy_state(state), radiation, boundary_layer) > 0.0
    seconds = HALF_HOUR.total_seconds()
    energy, water, latent = [], [], []
    for _ in range(48):
        h0, w0 = _air_content(state)
        e0 = _soil_enthalpy(state)
        f_old = _value(state, SENSIBLE) + _value(state, LATENT)
        lh_old = _value(state, LATENT)
        top_sw = (_value_at(state, "downwelling_shortwave_flux_in_air", -1)
                  - _value_at(state, "upwelling_shortwave_flux_in_air", -1))
        top, _ = _step(state, radiation, boundary_layer, surface)
        assert _value(state, RESPONSE) > 0.0
        f_new = _value(state, SENSIBLE) + _value(state, LATENT)
        h1, w1 = _air_content(state)
        energy.append(((h1 - h0) + (_soil_enthalpy(state) - e0)) / seconds
                      - (top_sw + top) - (f_old - f_new))
        water.append((w1 - w0) / seconds - lh_old / Lv)
        latent.append(abs(lh_old))
    assert np.mean(np.abs(energy)) < 1e-9
    assert np.mean(np.abs(water)) < 1e-9 / Lv      # kg m^-2 s^-1: 1e-9 W m^-2 of latent heat
    assert max(latent) > 10.0                      # evaporating: the water test is not vacuous


def _skin_range(boundary_layer, air_response, days=10, implicit_skin=True):
    """Min and max skin temperature of a 1 cm ice column (10 levels) under a 20 m lowest layer in
    20 m s^-1 wind, with a 1 h step."""
    state, radiation, surface = _ice_column(boundary_layer, thickness=0.01, wind=20.0, nz=60,
                                            air_response=air_response,
                                            implicit_skin=implicit_skin)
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
    """A 1 cm ice skin, a 1 h step, a 20 m lowest layer and 20 m s^-1 wind, 10 days.

    With R the skin stays between 150 and 320 K. The same column with ``air_response=False`` and
    with an explicit skin is run by ``scripts/experiments/implicit_coupling_trappist_column.py
    --thin-skin``, not asserted here.
    """
    p = get_grid(nx=1, ny=1, nz=60)["air_pressure_on_interface_levels"].values.reshape(-1)
    thickness = (p[0] - p[1]) / (1.2 * 9.8)
    assert 15.0 < thickness < 30.0                  # the lowest layer is about 20 m thick
    low, high = _skin_range(_boundary_layer(), air_response=True)
    assert 150.0 < low and high < 320.0


FIXED_POINT_TOLERANCE = np.array([1e-4, 1e-3, 1e-3])    # K, W m^-2, W m^-2


def _distance_to_fixed_point(history, lag=50):
    """An upper bound on how far the last row of ``history`` (steps x quantities) is from the
    run's fixed point, per quantity.

    Near a stable fixed point the slowest mode decays geometrically, x_n - x_inf = a rho^n, so
    the change of one step is d_n = x_n - x_(n-1) = a rho^n (1 - 1/rho) and the distance left is
    |x_n - x_inf| = |d_n| rho / (1 - rho). rho is measured from the changes ``lag`` steps apart,
    rho = (|d_n| / |d_(n-lag)|)^(1/lag), over the last ``lag`` steps and over the ``lag`` steps
    before them. A faster mode still present would make the earlier changes larger, the measured
    rho too small and the bound too small, so the two measures of 1 - rho must agree to 10 %:
    one mode is left, and the bound is good to about that much.
    """
    change = np.abs(np.diff(np.asarray(history, dtype=float), axis=0))
    rho = (change[-1] / change[-1 - lag]) ** (1.0 / lag)
    rho_before = (change[-1 - lag] / change[-1 - 2 * lag]) ** (1.0 / lag)
    assert np.all(rho < 1.0), rho
    assert np.all(np.abs((1.0 - rho_before) / (1.0 - rho) - 1.0) < 0.1), (rho, rho_before)
    return change[-1] * rho / (1.0 - rho)


def _assert_same_fixed_point(with_response, held_fixed):
    """The two runs' fixed points are within ``FIXED_POINT_TOLERANCE`` of each other: their last
    values differ by less than the tolerance less both distances still to go."""
    bound = (np.abs(with_response[-1] - held_fixed[-1])
             + _distance_to_fixed_point(with_response) + _distance_to_fixed_point(held_fixed))
    assert np.all(bound < FIXED_POINT_TOLERANCE), (with_response[-1], held_fixed[-1], bound)


def _relaxed_ice_column(air_response, steps=500, relaxation=3 * 3600.0, beta=None):
    """A column with stationary forcing, run to its fixed point.

    Thin sea ice (5 cm, fixed thickness), fixed shortwave and longwave fluxes at the surface, and
    the air relaxed to a fixed temperature, humidity and wind with a 3 h time scale before each
    boundary-layer call (a stand-in for the radiation and the large-scale flow, which have no
    slow mode here). The column's slowest mode decays by a factor of about 0.983 per 30 min step
    (an e-folding of 30 h); after 500 steps the distance left to the fixed point is about 2e-5 K
    and 2e-4 W m^-2. ``air_response=False`` makes the surface ignore R and the two increments:
    the air held fixed. ``beta`` is a fixed ``surface_evaporation_efficiency`` in the state, with
    ``CoupledSurface(surface_humidity="evaporation_efficiency")``. Returns the skin temperature
    (K) and the sensible and latent flux (W m^-2) after every step.
    """
    boundary_layer = _boundary_layer()
    state, _, surface = _ice_column(boundary_layer, thickness=0.05, air_temperature=262.0, nz=10,
                                    air_response=air_response, beta=beta)
    _set(state, downwelling_longwave_flux_in_air=200.0, upwelling_longwave_flux_in_air=235.0)
    weight = HALF_HOUR.total_seconds() / relaxation
    history = []
    for _ in range(steps):
        for name, target in (("air_temperature", 262.0), ("specific_humidity", 1e-4),
                             ("eastward_wind", 8.0), ("northward_wind", 0.0)):
            values = state[name].values
            values[...] += (target - values) * weight
        diagnostics, new_state = boundary_layer(state, HALF_HOUR)
        state.update(new_state)
        state.update(diagnostics)
        state["time"] = state["time"] + HALF_HOUR
        state.update(surface(state))
        history.append((_value(state, "surface_temperature"), _value(state, SENSIBLE),
                        _value(state, LATENT)))
    if beta is not None:
        assert _value(state, "surface_evaporation_efficiency") == beta
    return np.array(history)


def test_fixed_point_does_not_depend_on_the_air_response():
    """The air's implicit response changes how the column gets to its steady state, not the state.

    Same stationary column, run to its fixed point with the surface using R (``air_response=True``)
    and with the air held fixed (R = 0, today's coupling). At a fixed point the lowest layer's
    temperature already holds the flux's own response, T1 = T1* + R H / cp, so the surface must
    take T1* (the boundary layer's increments subtract it) for the formula to reduce to
    H = cp g (Ts - T1). The two fixed points then agree to 1e-4 K and 1e-3 W m^-2 (3e-5 of the
    flux): the last values of the runs differ by less than that, less the distance each run still
    has to go (``_distance_to_fixed_point``). With the air's response counted twice, the exchange
    coefficient is cut by 1 / (1 + g R), g R being about 0.12 here, and the two fixed points
    differ by about 0.13 K and 1 W m^-2.
    """
    with_response = _relaxed_ice_column(True)
    held_fixed = _relaxed_ice_column(False)
    assert abs(held_fixed[-1, 1]) > 10.0           # the sensible flux is not vacuously small
    _assert_same_fixed_point(with_response, held_fixed)


def test_fixed_point_with_the_mixed_surface_humidity_does_not_depend_on_the_air_response():
    """``surface_humidity="evaporation_efficiency"`` with beta = 0.4: the same column and the same
    test as above. The R = 0 flux is beta g (q_sat - q1), with the surface humidity
    beta q_sat + (1 - beta) q1. With R the flux must reduce to it at the fixed point, where
    q1 = q1* + R E. Mixing with q1* in the beta = 1 series form, g (q_s - q1*) / (1 + g R), gives
    E = beta g (q_sat - q1) / (1 + (1 - beta) g R) there instead: 0.36 W m^-2 (4 %) less latent
    heat and a skin 0.06 K warmer in this column."""
    with_response = _relaxed_ice_column(True, beta=0.4)
    held_fixed = _relaxed_ice_column(False, beta=0.4)
    assert abs(held_fixed[-1, 2]) > 5.0            # evaporating: the test is not vacuous
    _assert_same_fixed_point(with_response, held_fixed)


def _relaxed_land_column(air_response, steps=400, relaxation=3 * 3600.0):
    """Land whose soil limits evaporation (beta about 0.25), run to its fixed point.

    ``SecondBEST(implicit_surface_flux=True)`` in ``CoupledSurface`` (``fluxes="model"``) under
    the ``StableBoundaryLayer``, fixed radiation at the surface (shortwave 300 W m^-2 down and
    80 up, longwave 330 down and 400 up), the air relaxed to 284 K, 5 g/kg and 8 m/s as in
    ``_relaxed_ice_column``. A 15 cm soil of three layers (wetness 0.38, unfrozen, so its water
    does not change) keeps the slowest mode at a factor of about 0.96 per 30 min step; after 400
    steps the distance left is about 1e-6 K and 1e-5 W m^-2. Returns the skin temperature (K),
    the sensible and latent flux (W m^-2) after every step, and beta after the last.
    """
    boundary_layer = _boundary_layer()
    second_best = SecondBEST(implicit_surface_flux=True, air_response=air_response)
    surface = CoupledSurface([Surface(second_best, "land", fluxes="model")])
    grid = get_grid(nx=1, ny=1, nz=10, n_soil_interface_levels=4)
    state = get_default_state([boundary_layer, second_best], grid_state=grid)
    heights = state["height_on_soil_interface_levels"]
    heights.values[...] = np.linspace(0.0, 0.15, 4).reshape(heights.shape)
    _set(state, area_type="land", soil_liquid_water_content=0.38, soil_ice_content=0.0,
         soil_temperature=290.0, surface_temperature=290.0, air_temperature=284.0,
         specific_humidity=5e-3, eastward_wind=8.0, downwelling_longwave_flux_in_air=330.0,
         upwelling_longwave_flux_in_air=400.0)
    _fixed_shortwave(state, 300.0, 80.0)
    state["time"] = START
    state.update(surface.prime(state, recompute=True))
    weight = HALF_HOUR.total_seconds() / relaxation
    history = []
    for _ in range(steps):
        for name, target in (("air_temperature", 284.0), ("specific_humidity", 5e-3),
                             ("eastward_wind", 8.0), ("northward_wind", 0.0)):
            values = state[name].values
            values[...] += (target - values) * weight
        diagnostics, new_state = boundary_layer(state, HALF_HOUR)
        state.update(new_state)
        state.update(diagnostics)
        state["time"] = state["time"] + HALF_HOUR
        state.update(surface(state))
        history.append((_value(state, "surface_temperature"), _value(state, SENSIBLE),
                        _value(state, LATENT)))
    return np.array(history), _value(state, "surface_evaporation_efficiency")


def test_land_fixed_point_with_limited_evaporation_does_not_depend_on_the_air_response():
    """SecondBEST over a soil that limits evaporation: the same test as above, beta about 0.25.

    Where the soil limits it, beta = E_max / PE with PE = g (q_sat - q1) the potential
    evaporation, so the R = 0 flux is E_max. With R, beta must still come from the state's q1:
    then E (1 + beta g R) = beta g (q_sat - q1*) = beta g (q_sat - q1) + beta g R E at the fixed
    point, so E = beta g (q_sat - q1). With PE taken against q1*, beta falls and
    E = E_max / (1 + beta g R): 3.4 W m^-2 (4 %) less latent heat and a skin 0.25 K warmer in
    this column."""
    with_response, beta_with_response = _relaxed_land_column(True)
    held_fixed, beta_held_fixed = _relaxed_land_column(False)
    for beta in (beta_with_response, beta_held_fixed):
        assert 0.2 < beta < 0.5                    # the soil limits evaporation
    assert abs(held_fixed[-1, 2]) > 50.0           # and it evaporates
    _assert_same_fixed_point(with_response, held_fixed)


def _run_land(steps, state=None):
    """``steps`` steps of the land column, from a fresh one or from ``state`` with new
    components."""
    boundary_layer = _boundary_layer()
    fresh, radiation, surface = _land_column(boundary_layer)
    if state is None:
        state = fresh
    else:       # a restart: ``prime`` without ``recompute`` only sets the first step's start time
        state.update(surface.prime(state))
    for _ in range(steps):
        _step(state, radiation, boundary_layer, surface)
    return state


def _assert_states_identical(a, b):
    assert set(a) == set(b)
    for name in a:
        if name == "time":
            assert a[name] == b[name]
            continue
        np.testing.assert_array_equal(np.asarray(a[name].values), np.asarray(b[name].values),
                                      err_msg=name)


def test_column_restart_exact():
    """24 unbroken steps equal 12 steps, a pickled state, new components built from scratch
    (``prime`` without ``recompute``, which keeps the saved fluxes), and 12 more steps, bit for
    bit. The flux the surface applied is in the state, so the restart carries it; it is not zero
    at the cut. R is in the state too and the comparison covers it, but in this stepping order
    the boundary layer overwrites R before anything reads it, so only the applied flux is truly
    carried.

    This is a restart of the state, as ``climt.io`` writes it. The test does not go through
    ``climt.io.OutputPlan``: ``build_column_model`` hosts a surface only with ``fluxes="state"``
    (``RawSurface``), not the ``"model"`` and ``"implicit"`` modes of this design, and a plan
    on a hand-written loop checkpoints its own carries, not the model state.
    """
    unbroken = _run_land(24)
    first = _run_land(12)
    assert abs(_value(first, SENSIBLE)) > 1e-6
    assert _value(first, RESPONSE) > 0.0
    restored = pickle.loads(pickle.dumps(first))
    resumed = _run_land(12, state=restored)
    _assert_states_identical(unbroken, resumed)


def test_dry_column_stays_dry():
    """Bone-dry soil, q = 0 everywhere: no water appears in the air.

    SecondBEST clamps its soil wetness Theta to 1e-3 (BEST, and its cached outputs), so beta of
    dry soil is about 4e-21, not exactly 0, and q after 48 steps is about 1e-22 kg/kg. The test
    bounds q at 1e-20 kg/kg (a million times below what the old coupled mode put in on its first
    call) and checks R reaches the surface; ``tests/test_air_response_surfaces.py`` has the
    exact beta = 0 case of the formula."""
    boundary_layer = _boundary_layer()
    state, radiation, surface = _land_column(boundary_layer, soil_liquid=0.0, humidity=0.0)
    for _ in range(48):
        _step(state, radiation, boundary_layer, surface)
        assert np.all(np.abs(state["specific_humidity"].values) < 1e-20)
        assert abs(_value(state, LATENT)) < 1e-15
    assert _value(state, RESPONSE) > 0.0
