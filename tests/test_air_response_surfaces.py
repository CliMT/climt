"""Surfaces that compute their turbulent fluxes with the air's implicit response R.

R (``air_response_resistance_to_surface_flux``, m^2 s kg^-1) is a resistance in series with the
aerodynamic one, H = cp g (Ts - T1*)/(1 + gR) and E = beta g (qs - q1*)/(1 + beta g R), with
T1* = T1 - dT1 and q1* = q1 - dq1 the lowest layer's values without the flux it last applied (the
boundary layer's two increments, ``air_temperature_response_to_surface_flux`` and
``specific_humidity_response_to_surface_flux``). Each surface takes the three from the state only
when built with ``air_response=True``; the formulas are the shared ``bulk_fluxes`` and
``bulk_flux_derivatives``. The resistances here (R = 20-100 m^2 s kg^-1) give g R of 0.5-1, as in
the repo's own columns (R = 10-140).
"""
import copy
from datetime import timedelta

import numpy as np
import pytest
import sympl
from sympl import get_constant

from climt import (BucketHydrology, CoupledSurface, LandIceSurface, SeaIce, SecondBEST, Surface,
                   get_default_state, get_grid)
from climt._components.second_best.component import DQSAT_STEP
from climt._components.simcloud.component import SimCloud
from climt._core.saturation import huang_q_sat
from climt._core.surface_fluxes import (LATENT_FLUX_CORRECTION, SENSIBLE_FLUX_CORRECTION,
                                        bulk_flux_derivatives, bulk_fluxes,
                                        lowest_level_air_density, lowest_level_wind_speed)

from .test_coupled_surface import DT, TURBULENT, _container, slab, values
from .test_surfaces import (EVAP, QS, SH, LH, add_land_ice, advance, earth_state, expected_bulk,
                            view_like, _windy_polar_night)

R = "air_response_resistance_to_surface_flux"
DT1 = "air_temperature_response_to_surface_flux"
DQ1 = "specific_humidity_response_to_surface_flux"
DRAG = 0.0011        # ConstantDrag's value
DELTA_T, DELTA_Q = 0.5, 1e-4     # increments used by the tests: K, kg kg^-1


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def _give_response(state, value, d_temperature=DELTA_T, d_humidity=DELTA_Q):
    """R and the boundary layer's two increments, as it reports them."""
    ref = state["surface_temperature"]
    for name, field, units in ((R, value, "m^2 s kg^-1"), (DT1, d_temperature, "K"),
                               (DQ1, d_humidity, "kg kg^-1")):
        state[name] = _container(np.full(ref.shape, field), list(ref.dims), units)


def _linearised(state, mask, skin, resistance, beta=1.0, drag=DRAG, d_temperature=0.0,
                d_humidity=0.0):
    """The shared formulas at ``skin`` and the slope, from a state with the lowest level air
    less the increments (T1*, q1*)."""
    params = SimCloud().params
    p_s = values(state["surface_air_pressure"])
    wind = lowest_level_wind_speed(values(state["northward_wind"])[0],
                                   values(state["eastward_wind"])[0])
    t_air = values(state["air_temperature"])[0]
    density = lowest_level_air_density(values(state["air_pressure"])[0], t_air)
    t_air = t_air - d_temperature
    q_sat = huang_q_sat(skin, p_s, params)
    slope = (huang_q_sat(skin + DQSAT_STEP, p_s, params)
             - huang_q_sat(skin - DQSAT_STEP, p_s, params)) / (2.0 * DQSAT_STEP)
    bulk = bulk_fluxes(wind, skin, t_air, q_sat, values(state["specific_humidity"])[0] - d_humidity,
                       density,
                       bulk_coefficient=drag, beta=beta, air_response=resistance)
    d_sensible, d_latent = bulk_flux_derivatives(wind, density, slope, bulk_coefficient=drag,
                                                 beta=beta, air_response=resistance)
    return bulk, d_sensible, d_latent


# --- SecondBEST ---------------------------------------------------------------------------


def _land_state(component, wet=True):
    state = get_default_state([component], grid_state=get_grid(
        nx=1, ny=1, nz=10, n_soil_interface_levels=4))
    state["area_type"].values[:] = "land"
    state["eastward_wind"].values[:] = 5.0
    state["air_temperature"].values[:] = 280.0
    state["specific_humidity"].values[:] = 0.002
    state["surface_temperature"].values[:] = 295.0
    state["soil_temperature"].values[:] = 295.0
    # Near field capacity beta is 0.6; the default 0.2 of the clay is dry (beta 0.002).
    state["soil_liquid_water_content"].values[:] = 0.275
    if not wet:
        state["soil_liquid_water_content"].values[:] = 0.0
        state["soil_ice_content"].values[:] = 0.0
    return state


def test_second_best_air_response_needs_the_implicit_skin():
    with pytest.raises(ValueError, match="implicit_surface_flux"):
        SecondBEST(air_response=True, implicit_surface_flux=False)
    with pytest.raises(ValueError, match="implicit_fluxes"):
        LandIceSurface(air_response=True)


def test_second_best_default_has_no_response_input():
    for name in (R, DT1, DQ1):
        assert name not in SecondBEST().input_properties
        assert name in SecondBEST(air_response=True).input_properties
        assert name not in SecondBEST(air_response=True).diagnostic_properties


def test_second_best_false_ignores_the_state_response():
    plain, with_r = SecondBEST(), SecondBEST()
    state = _land_state(plain)
    other = copy.deepcopy(state)
    _give_response(other, 50.0)
    a, out_a = plain(state, timedelta(seconds=600))
    b, out_b = with_r(other, timedelta(seconds=600))
    for name in a:
        np.testing.assert_array_equal(a[name].values, b[name].values)
    for name in out_a:
        np.testing.assert_array_equal(out_a[name].values, out_b[name].values)


def test_second_best_zero_response_is_today_bit_for_bit():
    plain, comp = SecondBEST(), SecondBEST(air_response=True)
    state = _land_state(comp)
    for name in (R, DT1, DQ1):
        state[name].values[:] = 0.0
    a, out_a = plain(copy.deepcopy(state), timedelta(seconds=600))
    b, out_b = comp(state, timedelta(seconds=600))
    for name in a:
        np.testing.assert_array_equal(a[name].values, b[name].values)
    for name in out_a:
        np.testing.assert_array_equal(out_a[name].values, out_b[name].values)


def test_second_best_flux_is_the_series_formula():
    """The reported fluxes are the shared formulas with R, linearised about the old skin:
    F(T_old) + dF/dT * change, one skin change for both fluxes (the solve's, before any
    phase adjustment, so not necessarily T_new - T_old)."""
    comp = SecondBEST(air_response=True)
    state = _land_state(comp)
    _give_response(state, 20.0)
    old = values(state["surface_temperature"]).copy()
    diagnostics, _ = comp(copy.deepcopy(state), timedelta(seconds=600))
    beta = values(diagnostics["surface_evaporation_efficiency"])
    assert 0.3 < float(beta.ravel()[0]) < 1.0                  # a wet soil, not a dry one
    drag = values(diagnostics["surface_drag_coefficient_for_heat_in_air"])
    bulk, d_sensible, d_latent = _linearised(state, None, old, 20.0, beta=beta, drag=drag,
                                             d_temperature=DELTA_T, d_humidity=DELTA_Q)
    change_sensible = (values(diagnostics[SH]) - bulk["sensible_heat_flux"]) / d_sensible
    change_latent = (values(diagnostics[LH]) - bulk["latent_heat_flux"]) / d_latent
    assert abs(float(change_sensible.ravel()[0])) > 0.05      # the skin moved
    np.testing.assert_allclose(change_sensible, change_latent, rtol=1e-9)
    # R weakens the flux the same skin change makes: against the response-free fluxes
    free_bulk, free_sensible, _ = _linearised(state, None, old, 0.0, beta=beta, drag=drag)
    assert np.all(np.abs(d_sensible) < 0.6 * np.abs(free_sensible))     # g R about 0.7


def test_second_best_beta_takes_the_state_humidity():
    """beta comes from the potential evaporation against the state's q1, not q1*: R and the
    increments leave it unchanged, bit for bit. Where the soil limits evaporation
    (beta = E_max / PE), PE against q1* would lower beta and move the fixed point to
    E_max / (1 + beta g R); ``test_land_fixed_point_with_limited_evaporation_does_not_depend_on_
    the_air_response`` (tests/test_implicit_coupling_column.py) runs that fixed point."""
    plain, comp = SecondBEST(), SecondBEST(air_response=True)
    state = _land_state(comp)
    _give_response(state, 40.0, DELTA_T, 1e-3)      # a large dq1, half the state's q1
    a, _ = plain(copy.deepcopy(state), timedelta(minutes=30))
    b, _ = comp(state, timedelta(minutes=30))
    beta = values(a["surface_evaporation_efficiency"])
    assert 0.1 < float(beta.ravel()[0]) < 0.5       # limited by the soil
    np.testing.assert_array_equal(values(b["surface_evaporation_efficiency"]), beta)


def test_second_best_dry_soil_gives_no_water_whatever_the_response():
    """beta -> 0: E -> 0 for any R, a millionth of the wet soil's at most."""
    wet_state = _land_state(SecondBEST(air_response=True))
    _give_response(wet_state, 20.0)
    wet, _ = SecondBEST(air_response=True)(wet_state, timedelta(seconds=600))
    wet_evaporation = float(values(wet[EVAP]).ravel()[0])
    assert wet_evaporation > 1e-8
    for resistance in (0.0, 20.0, 100.0):
        comp = SecondBEST(air_response=True)
        state = _land_state(comp, wet=False)
        _give_response(state, resistance)
        diagnostics, _ = comp(state, timedelta(seconds=600))
        beta = float(values(diagnostics["surface_evaporation_efficiency"]).ravel()[0])
        assert beta < 1e-3
        assert abs(float(values(diagnostics[EVAP]).ravel()[0])) < 1e-6 * wet_evaporation


# --- LandIceSurface -----------------------------------------------------------------------


def _ice_state():
    state, sea, land, ice = earth_state()
    add_land_ice(state)
    _windy_polar_night(state, ice)
    return state, ice


def test_land_ice_surface_default_has_no_response_input():
    for name in (R, DT1, DQ1):
        assert name not in LandIceSurface(implicit_fluxes=True).input_properties
        assert name in LandIceSurface(implicit_fluxes=True, air_response=True).input_properties


def _run_ice(component, state, ice):
    view = view_like(state, ice, "land_ice")
    view["time"] = state["time"]
    return component(view, timedelta(seconds=600))


def test_land_ice_surface_false_ignores_the_state_response():
    state, ice = _ice_state()
    other = copy.deepcopy(state)
    _give_response(other, 50.0)
    a, out_a = _run_ice(LandIceSurface(implicit_fluxes=True), state, ice)
    b, out_b = _run_ice(LandIceSurface(implicit_fluxes=True), other, ice)
    for name in a:
        np.testing.assert_array_equal(values(a[name]), values(b[name]))
    for name in out_a:
        np.testing.assert_array_equal(values(out_a[name]), values(out_b[name]))


def test_land_ice_surface_zero_response_is_today_bit_for_bit():
    """R = 0 and zero increments in the state: ``air_response=True`` is ``air_response=False``."""
    state, ice = _ice_state()
    other = copy.deepcopy(state)
    _give_response(other, 0.0, 0.0, 0.0)
    a, out_a = _run_ice(LandIceSurface(implicit_fluxes=True), state, ice)
    b, out_b = _run_ice(LandIceSurface(implicit_fluxes=True, air_response=True), other, ice)
    assert set(a) <= set(b) and set(out_a) == set(out_b)
    for name in a:
        np.testing.assert_array_equal(values(a[name]), values(b[name]), err_msg=name)
    for name in out_a:
        np.testing.assert_array_equal(values(out_a[name]), values(out_b[name]), err_msg=name)


def test_land_ice_surface_flux_is_the_series_formula():
    state, ice = _ice_state()
    resistance = 60.0
    _give_response(state, resistance)
    old = values(state["surface_temperature"]).copy()
    diagnostics, out = _run_ice(LandIceSurface(implicit_fluxes=True, air_response=True),
                                state, ice)
    new = values(out["surface_temperature"])
    skin = values(state["land_ice_column_temperature"])  # (levels, columns)
    columns = np.array(skin[-1], dtype=float)
    # the old skin of the owned cells is the top of the column
    assert columns.shape[0] == int(ice.sum())
    bulk, d_sensible, d_latent = _linearised(state, None, _expand(columns, ice, old), resistance,
                                             d_temperature=DELTA_T, d_humidity=DELTA_Q)
    change = new - _expand(columns, ice, old)
    for name, key, slope in ((SH, "sensible_heat_flux", d_sensible),
                             (LH, "latent_heat_flux", d_latent)):
        np.testing.assert_allclose(values(diagnostics[name])[ice],
                                   (bulk[key] + slope * change)[ice], rtol=1e-9, err_msg=name)


def _expand(columns, ice, fill):
    full = np.array(fill, dtype=float)
    full[ice] = columns
    return full


# --- CoupledSurface ---------------------------------------------------------------------------


def _sea_run(air_response, resistance=None, diagnostics=None, increments=(DELTA_T, DELTA_Q),
             beta=None):
    """``beta``: a ``surface_evaporation_efficiency`` in the state, with
    ``surface_humidity="evaporation_efficiency"``."""
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    if resistance is not None:
        _give_response(state, resistance, *increments)
    if beta is not None:
        ref = state["surface_temperature"]
        state["surface_evaporation_efficiency"] = _container(
            np.full(ref.shape, beta), list(ref.dims), "dimensionless")
    surface = CoupledSurface([Surface(slab(), "sea")], air_response=air_response,
                             diagnostics=diagnostics,
                             surface_humidity=("saturation" if beta is None
                                               else "evaporation_efficiency"))
    state.update(surface.prime(state, recompute=True))
    before = copy.deepcopy(state)
    return before, advance(state, surface)


def test_coupled_surface_false_is_bit_for_bit_and_ignores_the_response():
    _, plain = _sea_run(False)
    _, ignoring = _sea_run(False, 100.0)
    for name in (SH, LH, EVAP, "surface_temperature"):
        np.testing.assert_array_equal(values(plain[name]), values(ignoring[name]))


@pytest.mark.parametrize("beta", [None, 1.0])
def test_coupled_surface_zero_response_is_bit_for_bit(beta):
    """R = 0 and zero increments: ``air_response=True`` is ``air_response=False``, bit for bit,
    also with ``surface_humidity="evaporation_efficiency"`` at beta = 1 (where the flux with R
    takes beta in series, ``bulk_fluxes(..., beta=beta)``)."""
    _, plain = _sea_run(False, beta=beta)
    _, zero = _sea_run(True, 0.0, increments=(0.0, 0.0), beta=beta)
    for name in (SH, LH, EVAP, QS, "surface_temperature"):
        np.testing.assert_array_equal(values(plain[name]), values(zero[name]), err_msg=name)


def test_coupled_surface_zero_response_mixed_humidity_is_the_same_flux():
    """beta = 0.4 and R = 0: beta g (q_sat - q1) with R in use and g (beta q_sat + (1 - beta) q1
    - q1) without are the same flux, to round-off (not bit for bit: the operations differ)."""
    _, plain = _sea_run(False, beta=0.4)
    _, zero = _sea_run(True, 0.0, increments=(0.0, 0.0), beta=0.4)
    np.testing.assert_array_equal(values(plain[QS]), values(zero[QS]))
    np.testing.assert_array_equal(values(plain[SH]), values(zero[SH]))
    for name in (LH, EVAP):
        np.testing.assert_allclose(values(zero[name]), values(plain[name]), rtol=1e-12,
                                   atol=1e-12 * np.max(np.abs(values(plain[name]))),
                                   err_msg=name)


def test_coupled_surface_bulk_flux_is_the_series_formula():
    resistance = 100.0
    before, out = _sea_run(True, resistance)
    q_sat = values(before[QS])
    wind = lowest_level_wind_speed(values(before["northward_wind"])[0],
                                   values(before["eastward_wind"])[0])
    density = lowest_level_air_density(values(before["air_pressure"])[0],
                                       values(before["air_temperature"])[0])
    cp = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    g = density * DRAG * wind
    ts = values(before["surface_temperature"])
    assert 0.5 < float(np.median(g * resistance)) < 1.5         # g R about 1, as in the columns
    t1 = values(before["air_temperature"])[0] - DELTA_T           # T1*
    np.testing.assert_allclose(values(out[SH]), cp * g * (ts - t1) / (1 + g * resistance),
                               rtol=1e-12)
    mass = g * (q_sat - (values(before["specific_humidity"])[0] - DELTA_Q)) / (1 + g * resistance)
    latent_heat = get_constant("latent_heat_of_condensation", "J kg^-1")
    np.testing.assert_allclose(values(out[LH]), latent_heat * mass, rtol=1e-12)
    assert np.all(np.abs(values(out[SH])) < np.abs(expected_bulk(before)[SH]) + 1e-12)


# --- fluxes="implicit" ------------------------------------------------------------------------


def _sea_ice_world(resistance=None, air_response=False, fluxes="implicit", implicit_ice=True,
                   surface_humidity="saturation"):
    # CoupledSurface(air_response=True) refuses a fluxes="model" surface that cannot take R
    # (BucketHydrology), so with it the world has no land.
    state, sea, land, _ = earth_state(land=not air_response, land_ice=False)
    lat = values(state["latitude"])
    ice = sea & (lat > 60.0)
    area = state["area_type"].values
    area[...] = np.where(ice, b"sea_ice", area).astype(area.dtype)
    grid = get_grid(nx=32, ny=16, nz=10)
    for name, quantity in get_default_state([SeaIce(implicit_surface_flux=True)],
                                            grid_state=grid).items():
        state.setdefault(name, quantity)
    height = state["height_on_ice_interface_levels"]
    if height.ndim == 1:        # the default state's profile, given the horizontal dims
        full = np.broadcast_to(values(height)[:, None, None],
                               values(state["snow_and_ice_temperature"]).shape)
        state["height_on_ice_interface_levels"] = _container(
            full, list(state["snow_and_ice_temperature"].dims), "m")
    state["sea_ice_thickness"].values[...] = np.where(ice, 1.5, 0.0)
    state["surface_snow_thickness"].values[...] = 0.0
    state["snow_and_ice_temperature"].values[...] = 262.0
    state["surface_temperature"].values[...] = np.where(ice, 262.0,
                                                        values(state["surface_temperature"]))
    state["air_temperature"].values[0] = 255.0
    state["specific_humidity"].values[0] = 5e-4
    state["eastward_wind"].values[...] = 8.0
    if resistance is not None:
        _give_response(state, resistance)
    ice_model = SeaIce(implicit_surface_flux=implicit_ice)
    surface = CoupledSurface([
        Surface(slab(), "sea"),
        Surface(ice_model, "sea_ice", fluxes=fluxes),
        *([] if air_response else [Surface(BucketHydrology(), "land", fluxes="model")]),
    ], air_response=air_response, surface_humidity=surface_humidity)
    return state, surface, ice


@pytest.mark.parametrize("resistance, air_response", [(None, False), (100.0, True)])
def test_implicit_mode_returns_given_plus_correction(resistance, air_response):
    state, surface, ice = _sea_ice_world(resistance, air_response)
    state.update(surface.prime(state, recompute=True))
    before = copy.deepcopy(state)
    out = advance(state, surface)
    old = values(before["surface_temperature"])
    new = values(out["surface_temperature"])
    assert np.all(np.isfinite(values(out[SH])))
    given, d_sensible, d_latent = _linearised(
        before, None, old, resistance if air_response else 0.0,
        d_temperature=DELTA_T if air_response else 0.0,
        d_humidity=DELTA_Q if air_response else 0.0)
    change = new - old
    assert np.all(np.abs(change[ice]) > 1e-3)         # the skin moved: the check means something
    for name, key, slope, correction in (
            (SH, "sensible_heat_flux", d_sensible, SENSIBLE_FLUX_CORRECTION),
            (LH, "latent_heat_flux", d_latent, LATENT_FLUX_CORRECTION)):
        np.testing.assert_allclose(values(out[name])[ice],
                                   (given[key] + slope * change)[ice], rtol=1e-9, err_msg=name)
        np.testing.assert_allclose(values(out[correction])[ice], (slope * change)[ice],
                                   rtol=1e-9, err_msg=correction)
    # forced with the flux it applied and returned that flux: the interface closes
    assert abs(surface.interface_residual) < 1e-9
    # the energy the ice applied is the flux returned: replaying the explicit ice with the
    # returned flux reproduces the column
    replay = view_like(before, ice, "sea_ice")
    for name in (SH, LH):
        replay[name] = out[name]
    replay["time"] = before["time"]
    _, explicit = SeaIce()(replay, DT)
    np.testing.assert_allclose(values(explicit["snow_and_ice_temperature"]),
                               values(out["snow_and_ice_temperature"]), rtol=0, atol=1e-9)


def test_implicit_mode_refuses_a_surface_that_does_not_take_a_given_flux():
    with pytest.raises(ValueError, match="implicit_surface_flux"):
        Surface(SeaIce(), "sea_ice", fluxes="implicit")
    with pytest.raises(ValueError, match="implicit_surface_flux"):
        Surface(BucketHydrology(), "land", fluxes="implicit")
    Surface(SeaIce(implicit_surface_flux=True), "sea_ice", fluxes="implicit")


def test_implicit_mode_follows_the_drag_list():
    """``diagnostics=[]`` reads the state's drag coefficient; the default is ConstantDrag."""
    state, surface, ice = _sea_ice_world()
    ref = state["surface_temperature"]
    state["surface_drag_coefficient_for_heat_in_air"] = _container(
        np.full(ref.shape, 2 * DRAG), list(ref.dims), "dimensionless")
    state.update(surface.prime(state, recompute=True))
    default = advance(copy.deepcopy(state), surface)
    state2, surface2, _ = _sea_ice_world()
    surface2 = CoupledSurface(list(surface2.surfaces), diagnostics=[])
    state2["surface_drag_coefficient_for_heat_in_air"] = state["surface_drag_coefficient_for_heat_in_air"]
    state2.update(surface2.prime(state2, recompute=True))
    state_drag = advance(state2, surface2)
    assert not np.allclose(values(default[SH])[ice], values(state_drag[SH])[ice])


def test_implicit_mode_wrapper_returns_no_field_the_state_carries():
    state, surface, ice = _sea_ice_world()
    state.update(surface.prime(state, recompute=True))
    out = advance(state, surface)
    assert "surface_upward_sensible_heat_flux_derivative" not in out
    assert "surface_upward_latent_heat_flux_derivative" not in out


def test_implicit_mode_needs_a_step_every_call():
    from datetime import timedelta as td
    with pytest.raises(ValueError, match="interval"):
        Surface(SeaIce(implicit_surface_flux=True), "sea_ice", fluxes="implicit",
                interval=td(hours=1))


def test_air_response_without_the_state_field_is_refused():
    state, surface, _ = _sea_ice_world(air_response=True)
    state.update(surface.prime(state, recompute=True))      # prime: R is 0 before any report
    state["time"] = state["time"] + DT
    with pytest.raises(ValueError, match=R):
        surface(state)


@pytest.mark.parametrize("missing", [DT1, DQ1])
def test_air_response_with_the_response_but_not_an_increment_is_refused(missing):
    state, surface, _ = _sea_ice_world(100.0, air_response=True)
    state.update(surface.prime(state, recompute=True))
    state["time"] = state["time"] + DT
    del state[missing]
    with pytest.raises(ValueError, match=missing):
        surface(state)


def test_air_response_increments_default_to_zero_without_the_response():
    """``prime`` runs before any boundary layer has reported: no R, so no increments either."""
    state, surface, _ = _sea_ice_world(air_response=True)
    assert R not in state and DT1 not in state
    state.update(surface.prime(state, recompute=True))


def test_air_response_is_refused_with_a_model_surface_that_cannot_take_it():
    """BucketHydrology computes its own flux (``fluxes="model"``) without R, so
    ``air_response=True`` would do nothing for it: refused, naming the surface."""
    with pytest.raises(ValueError, match="land"):
        CoupledSurface([Surface(BucketHydrology(), "land", fluxes="model")], air_response=True)
    CoupledSurface([Surface(SecondBEST(air_response=True), "land", fluxes="model")],
                   air_response=True)
    CoupledSurface([Surface(BucketHydrology(), "land", fluxes="model")])


def test_implicit_mixed_surface_humidity_takes_beta_in_series_with_the_response():
    """With ``surface_humidity="evaporation_efficiency"`` and R, the given latent flux is
    beta g (q_sat - q1*) / (1 + beta g R) and its slope L beta g q_sat' / (1 + beta g R): the mix
    beta q_sat + (1 - beta) q1 taken at the air humidity the step ends with, q1* + R E. The
    beta = 1 form on the mix with q1*, beta g (q_sat - q1*) / (1 + g R), moved the fixed point to
    beta g (q_sat - q1) / (1 + (1 - beta) g R) (``test_fixed_point_with_the_mixed_surface_
    humidity_does_not_depend_on_the_air_response`` in tests/test_implicit_coupling_column.py).
    The correction is the slope times the skin change; the returned surface humidity is the mix
    with the state's q1, as at R = 0."""
    beta = 0.5
    state, surface, ice = _sea_ice_world(100.0, True, surface_humidity="evaporation_efficiency")
    ref = state["surface_temperature"]
    state["surface_evaporation_efficiency"] = _container(
        np.full(ref.shape, beta), list(ref.dims), "dimensionless")
    state.update(surface.prime(state, recompute=True))
    before = copy.deepcopy(state)
    out = advance(state, surface)
    old = values(before["surface_temperature"])
    change = values(out["surface_temperature"]) - old
    assert np.all(np.abs(change[ice]) > 1e-3)
    given, d_sensible, d_latent = _linearised(before, None, old, 100.0, beta=beta,
                                              d_temperature=DELTA_T, d_humidity=DELTA_Q)
    np.testing.assert_allclose(values(out[LATENT_FLUX_CORRECTION])[ice],
                               (d_latent * change)[ice], rtol=1e-9)
    np.testing.assert_allclose(values(out[LH])[ice],
                               (given["latent_heat_flux"] + d_latent * change)[ice], rtol=1e-9)
    np.testing.assert_allclose(values(out[SH])[ice],
                               (given["sensible_heat_flux"] + d_sensible * change)[ice],
                               rtol=1e-9)
    # step 1's humidity: from the skin the call starts from
    q_sat = huang_q_sat(old, values(before["surface_air_pressure"]), SimCloud().params)
    q1 = values(before["specific_humidity"])[0]
    np.testing.assert_allclose(values(out[QS])[ice], (beta * q_sat + (1 - beta) * q1)[ice],
                               rtol=1e-12)
