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

The tests below count that one-step lag, which telescopes over a run. ``ORDERS`` lists other
orders of the three calls; the call-order tests run the columns in each. Sea ice: the ice column's
boundary is quasi-steady, so its interior enthalpy is not counted; what is tested is the air's
budget and the ice's skin balance. Land: the soil is unfrozen and wet, with no phase change, so
the soil enthalpy ``cv dz sum(T)`` closes and the total (air plus soil) is tested.
"""
import functools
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


def _soil_water(state):
    """Liquid and ice of the soil, m of water."""
    z = state["height_on_soil_interface_levels"].values
    return abs(z[1] - z[0]) * float(np.sum(state["soil_liquid_water_content"].values
                                           + state["soil_ice_content"].values))


def _set(state, **values):
    for name, value in values.items():
        state[name].values[...] = value


def _fixed_shortwave(state, down, up):
    _set(state, downwelling_shortwave_flux_in_air=down, upwelling_shortwave_flux_in_air=up)


def _boundary_layer():
    return StableBoundaryLayer(surface_fluxes="external", report_air_response=True)


def _land_column(boundary_layer, soil_liquid=0.3, soil_temperature=286.0, air_temperature=284.0,
                 humidity=5e-3, interval=None, nz=20, wind=8.0, air_response=True):
    """Warm, wet land under a gray atmosphere; ``SecondBEST`` owns the flux and takes R
    (``air_response=False``: R = 0)."""
    second_best = SecondBEST(implicit_surface_flux=True, air_response=air_response)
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


def _radiate(state, radiation, timestep):
    """The gray longwave, stepped forward (Euler); returns the net longwave in at the top and at
    the surface (W m^-2)."""
    seconds = timestep.total_seconds()
    tendencies, diagnostics = radiation(state)
    state.update(diagnostics)
    state["air_temperature"] = (state["air_temperature"]
                                + tendencies["air_temperature"].to_units("K s^-1") * seconds)
    top = (_value_at(state, "downwelling_longwave_flux_in_air", -1)
           - _value_at(state, "upwelling_longwave_flux_in_air", -1))
    bottom = (_value_at(state, "downwelling_longwave_flux_in_air", 0)
              - _value_at(state, "upwelling_longwave_flux_in_air", 0))
    return top, bottom


def _call_boundary_layer(state, boundary_layer, timestep):
    diagnostics, new_state = boundary_layer(state, timestep)
    state.update(new_state)
    state.update(diagnostics)


def _call_surface(state, surface, timestep):
    """``CoupledSurface`` steps over the time since its last call, so the time advances first.
    Nothing else in these columns reads the time."""
    state["time"] = state["time"] + timestep
    state.update(surface(state))


def _step(state, radiation, boundary_layer, surface, timestep=HALF_HOUR):
    """One step; returns (net longwave in at the top, at the surface)."""
    top, bottom = _radiate(state, radiation, timestep)
    _call_boundary_layer(state, boundary_layer, timestep)
    _call_surface(state, surface, timestep)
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

    Water: the air takes the water of the latent flux in the state at the start of the step,
    dW / dt = LH_old / Lv (kg m^-2 s^-1), and the soil loses that of the flux it reports at the end,
    LH_new / Lv, besides what drains and runs off.
    """
    _, _, Lv = _constants()
    boundary_layer = _boundary_layer()
    state, radiation, surface = _land_column(boundary_layer)
    assert _first_response(copy_state(state), radiation, boundary_layer) > 0.0
    seconds = HALF_HOUR.total_seconds()
    energy, water, latent, soil_water = [], [], [], []
    rho_w = get_constant("density_of_liquid_water", "kg m^-3")
    for _ in range(48):
        h0, w0 = _air_content(state)
        e0, s0 = _soil_enthalpy(state), _soil_water(state)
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
        soil_water.append((_soil_water(state) - s0) / seconds + _value(state, LATENT) / Lv / rho_w
                          + _value(state, "runoff_rate") + _value(state, "subsurface_runoff_rate"))
    assert np.max(np.abs(soil_water)) * seconds < 1e-12      # m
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


# The order of the calls in a step. A step has three: the boundary layer, the surface, and a
# component that changes the lowest layer ("heating": the gray radiation in the radiation
# columns, the relaxation in the relaxed ones). Three calls have two cyclic orders, heating ->
# boundary layer -> surface and heating -> surface -> boundary layer; the other two orders below
# are the second one started at another point of the cycle, so they differ in their first step.
# The first is the order of ``_step``, and the default of the relaxed columns.
ORDERS = {
    "heating, boundary layer, surface": ("heating", "boundary_layer", "surface"),
    "surface, boundary layer, heating": ("surface", "boundary_layer", "heating"),
    "boundary layer, heating, surface": ("boundary_layer", "heating", "surface"),
}
DEFAULT_ORDER = ORDERS["heating, boundary layer, surface"]
DT1 = "air_temperature_response_to_surface_flux"
DQ1 = "specific_humidity_response_to_surface_flux"


def _with_neutral_air_response(state):
    """Put R and the boundary layer's two increments, at their registry defaults (0, neutral),
    into a state that lacks them. ``CoupledSurface(air_response=True)`` refuses a state without
    them, so an order whose first call is the surface needs them; its first surface step is then
    an R = 0 step. In the other orders the boundary layer writes them before the surface reads
    them."""
    for name in (RESPONSE, DT1, DQ1):
        if name not in state:
            entry = climt._core.initialization.default_values[name]
            state[name] = sympl.get_backend().create_quantity(
                np.full((1, 1), entry["value"]), name, entry["units"], ("lat", "lon"))


def _relax(state, targets, relaxation=3 * 3600.0, timestep=HALF_HOUR):
    """Relax each field of ``targets`` (name, value) towards its value with the time scale
    ``relaxation`` (s), over one step."""
    weight = timestep.total_seconds() / relaxation
    for name, target in targets:
        values = state[name].values
        values[...] += (target - values) * weight


def _boundary_layer_calls(boundary_layer, substeps=1):
    """The boundary layer called ``substeps`` times per step, each over 1 / ``substeps`` of it."""
    def call(state):
        for _ in range(substeps):
            _call_boundary_layer(state, boundary_layer, HALF_HOUR / substeps)
    return call


ICE_TARGETS = (("air_temperature", 262.0), ("specific_humidity", 1e-4), ("eastward_wind", 8.0),
               ("northward_wind", 0.0))
LAND_TARGETS = (("air_temperature", 284.0), ("specific_humidity", 5e-3), ("eastward_wind", 8.0),
                ("northward_wind", 0.0))


def _run_relaxed(state, boundary_layer, surface, targets, steps, order, substeps):
    """Run a relaxed column ``steps`` steps of 30 min in ``order``; returns the skin temperature
    (K) and the sensible and latent flux (W m^-2) after every step."""
    _with_neutral_air_response(state)
    calls = {"heating": lambda s: _relax(s, targets),
             "boundary_layer": _boundary_layer_calls(boundary_layer, substeps),
             "surface": lambda s: _call_surface(s, surface, HALF_HOUR)}
    history = []
    for _ in range(steps):
        for name in order:
            calls[name](state)
        history.append((_value(state, "surface_temperature"), _value(state, SENSIBLE),
                        _value(state, LATENT)))
    return np.array(history)


def _relaxed_ice_column(air_response, steps=160, beta=None, order=DEFAULT_ORDER):
    """A column with stationary forcing, run to its fixed point.

    Thin sea ice (5 cm, fixed thickness), fixed shortwave and longwave fluxes at the surface, and
    the air relaxed to a fixed temperature, humidity and wind with a 3 h time scale before each
    boundary-layer call (a stand-in for the radiation and the large-scale flow, which have no
    slow mode here). The column's slowest mode decays by a factor of about 0.91 per 30 min step
    (an e-folding of 5 h); after 160 steps the distance left to the fixed point is about 2e-6 K.
    Many more steps reach it to the last bit, and then there is no decay left to measure. ``air_response=False`` makes the surface ignore R and the two increments:
    the air held fixed. ``beta`` is a fixed ``surface_evaporation_efficiency`` in the state, with
    ``CoupledSurface(surface_humidity="evaporation_efficiency")``. ``order`` is one of
    ``ORDERS``, the relaxation playing the "heating". Returns the skin temperature (K) and the
    sensible and latent flux (W m^-2) after every step.
    """
    boundary_layer = _boundary_layer()
    state, _, surface = _ice_column(boundary_layer, thickness=0.05, air_temperature=262.0, nz=10,
                                    air_response=air_response, beta=beta)
    _set(state, downwelling_longwave_flux_in_air=200.0, upwelling_longwave_flux_in_air=235.0)
    history = _run_relaxed(state, boundary_layer, surface, ICE_TARGETS, steps, order, 1)
    if beta is not None:
        assert _value(state, "surface_evaporation_efficiency") == beta
    return history


@pytest.mark.parametrize("order", ["heating, boundary layer, surface",
                                   "boundary layer, heating, surface"])
def test_fixed_point_does_not_depend_on_the_air_response(order):
    """The air's implicit response changes how the column gets to its steady state, not the state.

    Run in both cyclic orders of ``ORDERS``: with the relaxation between the boundary layer and
    the surface as well, the R terms cancel against the state the surface reads (see
    ``test_land_fixed_point_in_every_call_order``).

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
    with_response = _relaxed_ice_column(True, order=ORDERS[order])
    held_fixed = _relaxed_ice_column(False, order=ORDERS[order])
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


def _relaxed_land_column(air_response, steps=400, order=DEFAULT_ORDER, substeps=1):
    """``_relaxed_land_run`` with its arguments in one form, so that its cache sees every call
    of one set-up as the same."""
    return _relaxed_land_run(bool(air_response), int(steps), tuple(order), int(substeps))


@functools.lru_cache(maxsize=None)
def _relaxed_land_run(air_response, steps, order, substeps):
    """Land whose soil limits evaporation (beta about 0.25), run to its fixed point.

    ``SecondBEST(implicit_surface_flux=True)`` in ``CoupledSurface`` (``fluxes="model"``) under
    the ``StableBoundaryLayer``, fixed radiation at the surface (shortwave 300 W m^-2 down and
    80 up, longwave 330 down and 400 up), the air relaxed to 284 K, 5 g/kg and 8 m/s as in
    ``_relaxed_ice_column``. A 15 cm soil of three layers (wetness 0.2317, unfrozen, so its water
    does not change) keeps the slowest mode at a factor of about 0.96 per 30 min step; after 400
    steps the distance left is about 1e-6 K and 1e-5 W m^-2. ``order`` is one of ``ORDERS``;
    ``substeps`` calls the boundary layer that many times per step. Returns the skin temperature
    (K), the sensible and latent flux (W m^-2) after every step, and beta after the last.
    Cached, so the tests that share a run (the default order, with and without R) run it once;
    the returned array is read-only.
    """
    boundary_layer = _boundary_layer()
    # a soil that dries has no fixed point of its fluxes
    second_best = SecondBEST(implicit_surface_flux=True, air_response=air_response, soil_water="fixed")
    surface = CoupledSurface([Surface(second_best, "land", fluxes="model")])
    grid = get_grid(nx=1, ny=1, nz=10, n_soil_interface_levels=4)
    state = get_default_state([boundary_layer, second_best], grid_state=grid)
    heights = state["height_on_soil_interface_levels"]
    heights.values[...] = np.linspace(0.0, 0.15, 4).reshape(heights.shape)
    _set(state, area_type="land", soil_liquid_water_content=0.2317, soil_ice_content=0.0,
         soil_temperature=290.0, surface_temperature=290.0, air_temperature=284.0,
         specific_humidity=5e-3, eastward_wind=8.0, downwelling_longwave_flux_in_air=330.0,
         upwelling_longwave_flux_in_air=400.0)
    _fixed_shortwave(state, 300.0, 80.0)
    state["time"] = START
    state.update(surface.prime(state, recompute=True))
    history = _run_relaxed(state, boundary_layer, surface, LAND_TARGETS, steps, order, substeps)
    history.flags.writeable = False                 # shared through the cache
    return history, _value(state, "surface_evaporation_efficiency")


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


def _fixed_point_offset_bound(a, b, a0, b0):
    """An upper bound on how far the fixed-point difference b - a of two runs with R is from the
    difference b0 - a0 of the same two set-ups with R = 0: the difference of their last values
    plus the distance each of the four runs still has to go."""
    return (np.abs((b[-1] - a[-1]) - (b0[-1] - a0[-1]))
            + sum(_distance_to_fixed_point(run) for run in (a, b, a0, b0)))


def test_land_fixed_point_in_every_call_order():
    """R adds no dependence on the order of the calls to the fixed point; the R = 0 scheme has
    its own, and R keeps it as it is.

    The land column with limited evaporation of the test above, run in each order of ``ORDERS``
    with R and with R = 0. Let T1s be the lowest layer's temperature in the state when the
    surface is called, whatever ran before it. The surface's formula is
    H (1 + g R) = cp g (Ts - T1*) with T1* = T1s - delta T1, and at a fixed point the increment
    the boundary layer reports is that of the flux it applied, which is the surface's:
    delta T1 = R H / cp. So H = cp g (Ts - T1s), the R = 0 flux against the same T1s, in every
    order (and likewise E with beta). Checked:

    - R and R = 0 reach the same fixed point in each order, to ``FIXED_POINT_TOLERANCE``.
    - The second and third orders are one cycle started at different calls; their fixed point is
      the same.
    - The R = 0 fixed point does depend on the cyclic order: the surface reads the lowest layer
      after the boundary layer in one, after the relaxation in the other. The relaxation here
      takes a sixth of the departure each step, so the surface sees a cooler lowest layer (and
      a different wind, hence drag), and the skin moves by 0.72 K (the fluxes are pinned by the
      fixed radiation and the soil's supply).
      With R the move is the same to within the tolerance.
    """
    runs = {(name, response): _relaxed_land_column(response, order=order)[0]
            for name, order in ORDERS.items() for response in (True, False)}
    for name in ORDERS:
        _assert_same_fixed_point(runs[name, True], runs[name, False])
    first, second, third = ORDERS
    _assert_same_fixed_point(runs[second, True], runs[third, True])
    bound = _fixed_point_offset_bound(runs[first, True], runs[third, True],
                                      runs[first, False], runs[third, False])
    assert np.all(bound < FIXED_POINT_TOLERANCE), bound
    move = runs[third, False][-1, 0] - runs[first, False][-1, 0]
    assert 0.5 < abs(move) < 1.0, move             # the R = 0 scheme's own order dependence, K


def test_land_fixed_point_with_a_substepped_boundary_layer_does_not_depend_on_the_air_response():
    """The boundary layer called twice per surface step, each over 15 min. R is then the
    response of one substep, not of the surface's step, which is a worse guess of the air's
    response within the step; but the increments it reports are those of the same R, so at a
    fixed point delta T1 = R H / cp still cancels the R in the denominator, and the fixed point is
    the R = 0 one (which moves by about 0.12 K of skin from the unsubstepped run)."""
    with_response, _ = _relaxed_land_column(True, substeps=2)
    held_fixed, _ = _relaxed_land_column(False, substeps=2)
    _assert_same_fixed_point(with_response, held_fixed)


def _radiation_column_calls(radiation, boundary_layer, surface, timestep=HALF_HOUR):
    """The three calls of a radiation column, by the names of ``ORDERS``."""
    return {"heating": lambda state: _radiate(state, radiation, timestep),
            "boundary_layer": lambda state: _call_boundary_layer(state, boundary_layer, timestep),
            "surface": lambda state: _call_surface(state, surface, timestep)}


def _net_radiation_at_surface(state):
    """Net downward radiation at the surface in the state (W m^-2)."""
    return (_value_at(state, "downwelling_shortwave_flux_in_air", 0)
            - _value_at(state, "upwelling_shortwave_flux_in_air", 0)
            + _value_at(state, "downwelling_longwave_flux_in_air", 0)
            - _value_at(state, "upwelling_longwave_flux_in_air", 0))


@pytest.mark.parametrize("order", list(ORDERS))
@pytest.mark.parametrize("column", ["sea ice", "land"])
def test_the_air_takes_the_applied_flux_in_every_call_order(column, order):
    """Closure does not depend on the order of the calls; only the lag does.

    24 steps of 30 min of the radiation columns, each call measured on its own.

    - Each boundary-layer call changes the air's moist enthalpy by exactly the flux in the state,
      (H_after - H_before) / dt = F, and its water by LH / Lv.
    - That flux is the one the surface reported at its last call: in the same step when the
      surface is called before the boundary layer, in the step before otherwise (the first call
      then takes the flux of ``prime``).
    - Each surface call closes its own balance with the flux it reported, F_rep, and the
      radiation in the state when it is called: over land the soil's enthalpy changes by the net
      radiation at the surface less F_rep; over sea ice the skin passes net radiation less F_rep
      into the ice (``surface_downward_heat_flux_in_sea_ice``).

    All to round-off (the column enthalpy is about 3e9 J m^-2, so 1e-8 W m^-2 over 30 min is a
    few units in its last place). Pairing with the other lag fails by more than 0.1 W m^-2.
    """
    _, _, Lv = _constants()
    seconds = HALF_HOUR.total_seconds()
    boundary_layer = _boundary_layer()
    if column == "land":
        state, radiation, surface = _land_column(boundary_layer)
    else:
        state, radiation, surface = _ice_column(boundary_layer)
    _with_neutral_air_response(state)
    calls = _radiation_column_calls(radiation, boundary_layer, surface)
    primed = (_value(state, SENSIBLE) + _value(state, LATENT), _value(state, LATENT))
    air, reported, surface_balance = [], [], []

    def boundary_layer_call(state):
        enthalpy, water = _air_content(state)
        given = (_value(state, SENSIBLE) + _value(state, LATENT), _value(state, LATENT))
        calls["boundary_layer"](state)
        after = _air_content(state)
        air.append(((after[0] - enthalpy) / seconds, (after[1] - water) / seconds, given))

    def surface_call(state):
        radiation_in = _net_radiation_at_surface(state)
        soil = _soil_enthalpy(state) if column == "land" else 0.0
        calls["surface"](state)
        flux = (_value(state, SENSIBLE) + _value(state, LATENT), _value(state, LATENT))
        reported.append(flux)
        if column == "land":
            surface_balance.append((_soil_enthalpy(state) - soil) / seconds
                                   - (radiation_in - flux[0]))
        else:
            surface_balance.append(radiation_in - flux[0]
                                   - _value(state, "surface_downward_heat_flux_in_sea_ice"))

    run = {"heating": calls["heating"], "boundary_layer": boundary_layer_call,
           "surface": surface_call}
    for _ in range(24):
        for name in ORDERS[order]:
            run[name](state)

    same_step = ORDERS[order].index("surface") < ORDERS[order].index("boundary_layer")
    lagged = [primed] + reported[:-1]
    expected, other = (reported, lagged) if same_step else (lagged, reported)
    gain = np.array([a[0] for a in air])
    water = np.array([a[1] for a in air])
    given = np.array([a[2][0] for a in air])
    assert np.max(np.abs(gain - given)) < 1e-8
    assert np.max(np.abs(gain - np.array([f[0] for f in expected]))) < 1e-8
    assert np.max(np.abs(water - np.array([f[1] for f in expected]) / Lv)) < 1e-8 / Lv
    assert np.max(np.abs(gain - np.array([f[0] for f in other]))) > 0.1
    assert np.max(np.abs(surface_balance)) < 1e-8
    if column == "land":
        assert max(abs(f[1]) for f in reported) > 10.0     # evaporating: the water test counts


def _run_land(steps, state=None, order=DEFAULT_ORDER):
    """``steps`` steps of the land column in ``order``, from a fresh one or from ``state`` with
    new components."""
    boundary_layer = _boundary_layer()
    fresh, radiation, surface = _land_column(boundary_layer)
    if state is None:
        state = fresh
    else:       # a restart: ``prime`` without ``recompute`` only sets the first step's start time
        state.update(surface.prime(state))
    calls = _radiation_column_calls(radiation, boundary_layer, surface)
    for _ in range(steps):
        for name in order:
            calls[name](state)
    return state


def _assert_states_identical(a, b):
    assert set(a) == set(b)
    for name in a:
        if name == "time":
            assert a[name] == b[name]
            continue
        np.testing.assert_array_equal(np.asarray(a[name].values), np.asarray(b[name].values),
                                      err_msg=name)


@pytest.mark.parametrize("order", ["heating, boundary layer, surface",
                                   "surface, boundary layer, heating"])
def test_column_restart_exact(order):
    """24 unbroken steps equal 12 steps, a pickled state, new components built from scratch
    (``prime`` without ``recompute``, which keeps the saved fluxes), and 12 more steps, bit for
    bit. The flux the surface applied is in the state, so the restart carries it; it is not zero
    at the cut.

    What else the restart must carry depends on the order. With the boundary layer before the
    surface, the boundary layer overwrites R and its two increments before anything reads them,
    so a restart that loses them (here: reset to 0) is still bit for bit. With the surface first,
    the surface reads them before the boundary layer writes them, so they are carried, and a
    restart that loses them is not bit for bit.

    This is a restart of the state, as ``climt.io`` writes it. The test does not go through
    ``climt.io.OutputPlan``: ``build_column_model`` hosts surfaces with ``fluxes="state"``,
    ``"bulk"`` or ``"model"`` (``SurfaceCoupler``), not the ``"implicit"`` mode of this design,
    and a plan on a hand-written loop checkpoints its own carries, not the model state.
    """
    order = ORDERS[order]
    unbroken = _run_land(24, order=order)
    first = _run_land(12, order=order)
    assert abs(_value(first, SENSIBLE)) > 1e-6
    assert _value(first, RESPONSE) > 0.0
    restored = pickle.loads(pickle.dumps(first))
    resumed = _run_land(12, state=restored, order=order)
    _assert_states_identical(unbroken, resumed)

    forgetful = pickle.loads(pickle.dumps(first))
    _set(forgetful, **{RESPONSE: 0.0, DT1: 0.0, DQ1: 0.0})
    resumed = _run_land(12, state=forgetful, order=order)
    surface_first = order.index("surface") < order.index("boundary_layer")
    skin = abs(_value(resumed, "surface_temperature") - _value(unbroken, "surface_temperature"))
    if surface_first:
        assert skin > 1e-6
    else:
        _assert_states_identical(unbroken, resumed)


def test_dry_column_stays_dry():
    """Bone-dry soil, q = 0 everywhere: no water appears in the air.

    SecondBEST limits its evaporation to the water of the top layer, so that of dry soil is exactly 0.
    (With ``soil_water="fixed"`` beta is about 9e-20, from the clamp of the wetness at 1e-3, and q after 48
    steps about 2e-21 kg/kg.) The test bounds q at 1e-20 kg/kg (a million times below what the old coupled
    mode put in on its first call) and checks R reaches the surface; ``tests/test_air_response_surfaces.py``
    has the exact beta = 0 case of the formula."""
    boundary_layer = _boundary_layer()
    state, radiation, surface = _land_column(boundary_layer, soil_liquid=0.0, humidity=0.0)
    for _ in range(48):
        _step(state, radiation, boundary_layer, surface)
        assert np.all(np.abs(state["specific_humidity"].values) < 1e-20)
        assert abs(_value(state, LATENT)) < 1e-15
    assert _value(state, RESPONSE) > 0.0
