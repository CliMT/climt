"""ThicknessDistributionSeaIce: the climt component, called alone and as the upper surface
of a CoupledSurface stack over a slab CodronOcean (plan amendment 6)."""
import copy
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl
import xarray as xr

pytest.importorskip("climt_fv")

from climt import (BucketHydrology, CodronOcean, CoupledSurface,  # noqa: E402
                   LandIceSurface, Surface, ThicknessDistributionSeaIce,
                   initial_sea_ice_state)
from climt._components.sea_ice_itd.bins import sinh_bins  # noqa: E402
from climt._components.sea_ice_itd.component import flux_derivative  # noqa: E402
from climt._components.sea_ice_itd.params import SeaIceParameters  # noqa: E402
from climt._components.simcloud.component import SimCloud, huang_q_sat  # noqa: E402
from climt._core.initialization import default_values  # noqa: E402
from climt._core.surface_fluxes import bulk_fluxes, lowest_level_air_density  # noqa: E402
from climt._core.unyt_backend import UnytBackend, UnytTimeDelta  # noqa: E402

P = SeaIceParameters()
B = sinh_bins()
N = B.n
TF = P.freezing_temperature
RHO_I_LF = P.ice_density * P.latent_heat_of_fusion
RHO_C = P.sea_water_density * P.sea_water_heat_capacity
SIGMA = sympl.get_constant("stefan_boltzmann_constant", "W m^-2 K^-4")
DT = timedelta(minutes=10)
HOUR = timedelta(hours=1)
H = ("lat", "lon")
#: The four columns: sea with 2 m ice and 5 % leads, open sea, land, land ice.
SEA = np.array([True, True, False, False])
RAD = ("downwelling_shortwave_flux_in_air", "upwelling_shortwave_flux_in_air",
       "downwelling_longwave_flux_in_air", "upwelling_longwave_flux_in_air")
SH, LH = "surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux"
ALBEDOS = ("surface_albedo_for_direct_shortwave", "surface_albedo_for_diffuse_shortwave",
           "surface_albedo_for_direct_near_infrared", "surface_albedo_for_diffuse_near_infrared")
OW, AREA, VOL = ("open_water_area_fraction", "sea_ice_area_fraction_in_category",
                 "sea_ice_volume_in_category")
SNOW, TCAT = "snow_volume_on_sea_ice", "sea_ice_surface_temperature_in_category"
SST, DEEP = "sea_surface_temperature", "deep_ocean_temperature"
RESIDUAL = "sea_ice_energy_residual"
PASS_HEAT = "heat_flux_into_surface_below"
ICE_FIELDS = (OW, AREA, VOL, SNOW, TCAT, SST)
# TW17's published mechanics, pinned on purpose: thinning k1 = 0.048 H_eq / t_R (m s-1) and
# an export of 10 % of the ice per year (s-1).
K1 = 0.048 * 1.5 / 1e6
EXPORT = 0.1 / (365.0 * 86400.0)
K_2M = int(np.searchsorted(B.edges, 2.0, side="right") - 1)


@pytest.fixture(autouse=True, params=["dataarray", "unyt"])
def backend(request):
    """Every test on both state backends (conftest restores the backend afterwards)."""
    sympl.set_backend(sympl.DataArrayBackend() if request.param == "dataarray"
                      else UnytBackend())
    return request.param


def _unyt():
    return isinstance(sympl.get_backend(), UnytBackend)


def values(quantity):
    return np.asarray(quantity.values)


def _container(array, dims, units, name=""):
    """A state quantity of the active backend (a string array keeps no units under unyt)."""
    return sympl.get_backend().create_quantity(np.array(array), name, units, list(dims))


def _da(array, dims, units):
    return _container(np.array(array, dtype=float), dims, units)


def _h(row, units):
    return _da(np.reshape(row, (1, 4)), H, units)


def _levels(rows, dim, units):
    rows = np.asarray(rows, dtype=float)
    return _da(np.broadcast_to(rows[:, None, None], (rows.shape[0], 1, 4)), (dim,) + H, units)

DRAG_DEFAULT = default_values["surface_drag_coefficient_for_heat_in_air"]["value"]


def _state():
    """Four columns on a 1 x 4 grid at 75 N, two model levels, a winter day with a
    little sun. Column 0 has 2 m of ice under 20 cm of snow and 5 % leads."""
    t_sfc = np.array([262.0, TF + 0.5, 265.0, 250.0])
    albedo = np.array([0.8, 0.07, 0.2, 0.6])
    sw_down = 20.0
    state = {
        "time": datetime(2000, 1, 1),
        "latitude": _h([75.0] * 4, "degrees_north"),
        "longitude": _h([0.0, 90.0, 180.0, 270.0], "degrees_east"),
        "area_type": _container(np.array([["sea", "sea", "land", "land_ice"]]), H,
                                "dimensionless"),
        "surface_temperature": _h(t_sfc, "degK"),
        SST: _h([TF + 0.02, TF + 0.5, 265.0, 250.0], "degK"),
        DEEP: _h([TF + 0.01, TF + 0.3, 265.0, 250.0], "degK"),
        SH: _h([10.0, 80.0, 5.0, 3.0], "W m^-2"),
        LH: _h([2.0, 30.0, 5.0, 1.0], "W m^-2"),
        "air_temperature": _levels([255.0, 240.0], "mid_levels", "degK"),
        "air_pressure": _levels([99000.0, 50000.0], "mid_levels", "Pa"),
        "eastward_wind": _levels([8.0, 6.0], "mid_levels", "m s^-1"),
        "northward_wind": _levels([2.0, 1.0], "mid_levels", "m s^-1"),
        "specific_humidity": _levels([8e-4, 3e-4], "mid_levels", "kg/kg"),
        "surface_air_pressure": _h([101000.0] * 4, "Pa"),
        "convective_precipitation_rate": _h([0.0] * 4, "m s^-1"),
        "stratiform_precipitation_rate": _h([1e-8] * 4, "m s^-1"),
        "surface_downward_eastward_stress": _h([0.1] * 4, "N m^-2"),
        "surface_downward_northward_stress": _h([0.02] * 4, "N m^-2"),
        "surface_drag_coefficient_for_heat_in_air": _h([DRAG_DEFAULT] * 4, "dimensionless"),
    }
    surface = {RAD[0]: np.full(4, sw_down), RAD[1]: sw_down * albedo,
               RAD[2]: np.full(4, 180.0), RAD[3]: SIGMA * t_sfc ** 4}
    for name, row in surface.items():
        state[name] = _da(np.broadcast_to(row, (3, 1, 4)), ("interface_levels",) + H, "W m^-2")
    for name in ALBEDOS:
        state[name] = _h(albedo, "dimensionless")
    area = np.zeros((N, 1, 4))
    area[K_2M, 0, 0] = 0.95
    t_bins = np.full((N, 1, 4), TF)
    t_bins[K_2M, 0, 0] = 260.0
    cats = ("sea_ice_categories",) + H
    state.update({
        OW: _h([0.05, 1.0, 1.0, 1.0], "dimensionless"),
        AREA: _da(area, cats, "dimensionless"),
        VOL: _da(2.0 * area, cats, "m"),
        SNOW: _h([0.95 * 0.2, 0.0, 0.0, 0.0], "m"),
        TCAT: _da(t_bins, cats, "degK"),
    })
    return state


def _stack_state():
    """``_state`` with what BucketHydrology needs on the land column. Under unyt the fourth
    column is land too: LandIceSurface needs DataArrays (as in test_surfaces)."""
    state = _state()
    state.update({
        "surface_material_density": _h([1000.0] * 4, "kg m^-3"),
        "soil_layer_thickness": _h([50.0] * 4, "m"),
        "heat_capacity_of_soil": _h([2000.0] * 4, "J kg^-1 degK^-1"),
        "lwe_thickness_of_soil_moisture_content": _h([0.0, 0.0, 0.1, 0.0], "m"),
    })
    if _unyt():
        state["area_type"] = _container(np.array([["sea", "sea", "land", "land"]]), H,
                                        "dimensionless")
        state["lwe_thickness_of_soil_moisture_content"] = _h([0.0, 0.0, 0.1, 0.1], "m")
    return state


def _stack(ocean, ice):
    surfaces = [
        Surface(ocean, "sea", interval=HOUR, name="ocean"),
        Surface(ice, "sea", over="ocean"),
        Surface(BucketHydrology(), "land", fluxes="model"),
    ]
    if not _unyt():
        surfaces.append(Surface(LandIceSurface(), "land_ice"))
    return CoupledSurface(surfaces)


def _slab():
    return CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False,
                       minimum_temperature=None)


def _advance(state, surface, dt=DT):
    state["time"] = state["time"] + dt
    out = surface(state)
    state.update(out)
    return out


def _row(quantity):
    """A horizontal field as its 4 columns; a category field as (N, 4)."""
    return values(quantity).reshape(values(quantity).shape[:-2] + (4,))


# --- the flux derivative D -------------------------------------------------------------------


def test_flux_derivative_matches_finite_difference():
    t = np.array([245.0, 262.0, TF, P.melting_temperature])
    air_t, air_p, p_s, wind, q_air = 255.0, 99000.0, 101000.0, 8.0, 8e-4
    sat = SimCloud().params
    density = lowest_level_air_density(air_p, air_t)

    def upward(ts):
        bulk = bulk_fluxes(wind, ts, air_t, huang_q_sat(ts, p_s, sat), q_air, density,
                           bulk_coefficient=DRAG_DEFAULT)   # the stack's latent heat
        return SIGMA * ts ** 4 + bulk["sensible_heat_flux"] + bulk["latent_heat_flux"]

    centred = (upward(t + 0.01) - upward(t - 0.01)) / 0.02
    d = flux_derivative(t, air_t, air_p, p_s, wind, DRAG_DEFAULT)
    np.testing.assert_allclose(d, centred, rtol=0.05)
    assert np.all(d > 4 * SIGMA * t ** 3)


# --- the component alone ---------------------------------------------------------------------


def test_one_step_on_mixed_state():
    ice = ThicknessDistributionSeaIce()
    state = _state()
    diagnostics, new = ice(state, DT)
    assert set(new) == set(ice.output_properties)
    assert set(diagnostics) == set(ice.diagnostic_properties)
    residual = _row(diagnostics[RESIDUAL])
    assert np.all(np.abs(residual[SEA]) <= 1e-6)
    for name, quantity in list(diagnostics.items()) + list(new.items()):
        assert np.all(np.isfinite(values(quantity))), name
    ow, area, volume = _row(new[OW]), _row(new[AREA]), _row(new[VOL])
    np.testing.assert_allclose((ow + area.sum(0))[SEA], 1.0, atol=1e-12)
    np.testing.assert_allclose(_row(diagnostics["sea_ice_concentration"])[SEA], 1 - ow[SEA])
    np.testing.assert_allclose(_row(diagnostics["sea_ice_volume"])[SEA], volume.sum(0)[SEA])
    thickness = _row(diagnostics["sea_ice_thickness"])
    assert 1.9 < thickness[0] < 2.1 and thickness[1] == 0.0
    # The open sea shows the ocean's SST and open-water albedo; the ice is colder and brighter.
    t_sfc = _row(new["surface_temperature"])
    assert t_sfc[1] == _row(state[SST])[1]
    assert t_sfc[0] < TF
    np.testing.assert_array_equal(_row(new[ALBEDOS[0]])[1], P.open_water_albedo)
    assert _row(new[ALBEDOS[0]])[0] > _row(new[ALBEDOS[2]])[0] > 0.5
    np.testing.assert_array_equal(_row(new[ALBEDOS[0]]), _row(new[ALBEDOS[1]]))
    np.testing.assert_array_equal(_row(new[ALBEDOS[2]]), _row(new[ALBEDOS[3]]))
    assert "sea_ice_mechanical_volume_loss_heat_flux" not in diagnostics


def test_non_sea_columns_untouched():
    rng = np.random.default_rng(3)
    state = _state()
    for name in (OW, AREA, VOL, SNOW, TCAT, "surface_temperature") + ALBEDOS:
        array = state[name].values
        array[..., 0, 2:] = rng.uniform(0.0, 300.0, array[..., 0, 2:].shape)
    before = copy.deepcopy(state)
    ice = ThicknessDistributionSeaIce()
    diagnostics, new = ice(state, DT)
    for name, quantity in new.items():
        np.testing.assert_array_equal(_row(quantity)[..., 2:], _row(state[name])[..., 2:],
                                      err_msg=name)
    for name, quantity in diagnostics.items():
        if name == "surface_drag_coefficient_for_heat_in_air":
            continue        # the drag list reports on every cell, as ConstantDrag does
        np.testing.assert_array_equal(_row(quantity)[..., 2:], 0.0, err_msg=name)
    for name in before:                      # inputs are not mutated
        if name != "time":
            np.testing.assert_array_equal(values(state[name]), values(before[name]), name)


def test_wrong_number_of_categories_raises():
    with pytest.raises(ValueError, match="categories"):
        ThicknessDistributionSeaIce(bins=sinh_bins(n_bins=10))(_state(), DT)


def _without_ice(state):
    """A control checkpoint: no ice fields, and the control's freezing_floor_heating."""
    state = {name: q for name, q in state.items() if name not in ICE_FIELDS}
    state["freezing_floor_heating"] = _h([0.0, 1.5, 0.0, 0.0], "W m^-2")
    return state


def _stepped(ice, state):
    diagnostics, new = ice(state, DT)
    out = dict(state)
    out.update(diagnostics)
    out.update(new)
    return out


def test_initial_state_and_netcdf_round_trip(tmp_path):
    control = _without_ice(_state())
    initial = initial_sea_ice_state(control)
    assert set(initial) == set(ICE_FIELDS)
    assert np.all(_row(initial[OW]) == 1.0)
    for name in (AREA, VOL):
        assert _row(initial[name]).shape == (N, 4) and np.all(_row(initial[name]) == 0.0)
    assert np.all(_row(initial[TCAT]) == TF)
    np.testing.assert_array_equal(_row(initial[SST]), _row(control["surface_temperature"]))
    control.update({name: q for name, q in initial.items() if name not in control})
    ice = ThicknessDistributionSeaIce()
    first = _stepped(ice, control)
    assert np.all(np.abs(_row(first[RESIDUAL])[SEA]) <= 1e-6)
    # Write every quantity to netCDF and read it back as the backend's quantities.
    path = tmp_path / "checkpoint.nc"
    backend = sympl.get_backend()
    xr.Dataset({name: xr.DataArray(values(q), dims=backend.get_dims(q),
                                   attrs={"units": q.attrs.get("units", "dimensionless")})
                for name, q in first.items() if name != "time"}).to_netcdf(path)
    with xr.open_dataset(path) as ds:
        restored = {name: _container(ds[name].values, ds[name].dims, ds[name].attrs["units"])
                    for name in ds.data_vars}
    restored["time"] = first["time"]
    expected = _stepped(ThicknessDistributionSeaIce(), first)
    again = _stepped(ThicknessDistributionSeaIce(), restored)
    for name in ThicknessDistributionSeaIce().output_properties:
        np.testing.assert_array_equal(values(again[name]), values(expected[name]), name)
    for name in ThicknessDistributionSeaIce().diagnostic_properties:
        np.testing.assert_array_equal(values(again[name]), values(expected[name]), name)


def test_rejects_unknown_mechanics():
    with pytest.raises(ValueError, match="mechanics"):
        ThicknessDistributionSeaIce(mechanics="other")


def test_literal_mechanics_reports_volume_loss():
    day = timedelta(days=1)
    state = _state()
    conserving_diagnostics, conserving = ThicknessDistributionSeaIce()(copy.deepcopy(state), day)
    literal = ThicknessDistributionSeaIce(mechanics="toppaladoddi2023")
    diagnostics, new = literal(state, day)
    area, volume = _row(state[AREA])[:, 0], _row(state[VOL])[:, 0]
    # Over one step of a day: k1 on the ice area, and 10 % of the volume per year.
    loss = (K1 * area.sum() + EXPORT * volume.sum()) * 86400.0
    lost = _row(conserving[VOL]).sum(0)[0] - _row(new[VOL]).sum(0)[0]
    np.testing.assert_allclose(lost, loss, rtol=1e-9)
    heat = _row(diagnostics["sea_ice_mechanical_volume_loss_heat_flux"])
    np.testing.assert_allclose(heat[0], RHO_I_LF * loss / 86400.0, rtol=1e-9)
    np.testing.assert_array_equal(heat[1:], 0.0)
    assert np.all(np.abs(_row(diagnostics[RESIDUAL])[SEA]) <= 1e-6)
    # The volume it removes is not charged to the ocean.
    np.testing.assert_array_equal(_row(diagnostics[PASS_HEAT]),
                                  _row(conserving_diagnostics[PASS_HEAT]))


def test_parameter_override():
    ice = ThicknessDistributionSeaIce(frazil_thickness=0.15)
    assert ice.params.frazil_thickness == 0.15
    assert ice.params.ice_density == P.ice_density
    assert ice.bins.n == N


def test_frozen_snowfall_input():
    state = _state()
    state["precipitation_amount"] = _h([2.0] * 4, "kg m^-2")
    state["snowfall_amount"] = _h([1.0] * 4, "kg m^-2")
    ice = ThicknessDistributionSeaIce(frozen_snowfall=True)
    diagnostics, new = ice(state, DT)
    assert np.all(np.abs(_row(diagnostics[RESIDUAL])[SEA]) <= 1e-6)
    strat = 1e-8
    np.testing.assert_allclose(
        _row(diagnostics["sea_ice_frozen_snowfall_heat_flux"])[SEA],
        -P.liquid_water_density * P.latent_heat_of_fusion * strat / 2, rtol=1e-12)
    # The other half falls as liquid at -18 C and freezes on the ice, releasing L_f there.
    ice_cover = 1.0 - _row(state[OW])
    np.testing.assert_allclose(
        _row(diagnostics["sea_ice_snowfall_heat_flux"])[SEA],
        (ice_cover * P.liquid_water_density * P.latent_heat_of_fusion * strat / 2)[SEA],
        rtol=1e-12)


def test_refuses_unflagged_frozen_snowfall():
    state = _state()
    state["snowfall_amount"] = _h([1.0] * 4, "kg m^-2")
    with pytest.raises(ValueError, match="frozen_snowfall"):
        ThicknessDistributionSeaIce()(state, DT)


# --- the stack over a slab ocean -------------------------------------------------------------


def test_stack_over_slab_ocean():
    state = _stack_state()
    ice = ThicknessDistributionSeaIce()
    surface = _stack(_slab(), ice)
    state.update(surface.prime(state, recompute=True))
    sst0 = _row(state[SST]).copy()
    passed = []
    for k in range(1, 13):
        before = {name: _row(state[name]).copy() for name in (SST, DEEP)}
        out = _advance(state, surface)
        passed.append(_row(out[PASS_HEAT]).copy())
        # The ice is the top owner of the sea: its skin and albedos are the cell's.
        t_sfc = _row(out["surface_temperature"])
        assert t_sfc[1] == before[SST][1]            # open sea: A = 1, the SST it read
        assert t_sfc[0] < TF
        np.testing.assert_array_equal(_row(out[ALBEDOS[0]])[1], P.open_water_albedo)
        assert _row(out[ALBEDOS[0]])[0] > 0.5
        # The ocean keeps its own SST in sea_surface_temperature, stepped hourly from what the
        # ice passed down (no frazil here: both layers stay above T_f).
        sst = _row(out[SST])
        if k % 6:
            np.testing.assert_array_equal(sst[SEA], before[SST][SEA])
        else:
            flux = np.mean(passed[-6:], axis=0)
            np.testing.assert_allclose(
                sst[SEA], (before[SST] + flux * 3600.0 / (RHO_C * P.mixed_layer_depth))[SEA],
                rtol=0, atol=1e-11)
            assert np.all(sst[SEA] > TF) and np.all(_row(out[DEEP])[SEA] > TF)
            assert abs(surface.last_closure["ocean"]) < 1e-6
        np.testing.assert_array_equal(sst[~SEA], sst0[~SEA])
        assert np.all(np.abs(_row(out[RESIDUAL])[SEA]) <= 1e-6)
        if surface.interface_residual is not None:
            assert abs(surface.interface_residual) < 1e-10
    assert surface.interface_residual is not None
    assert np.all(np.abs(passed[-1][SEA]) > 0.0)


def test_frazil_through_adjust_below():
    state = _stack_state()
    # Open sea just above freezing, under a cold, windy, dark sky.
    state[SST].values[0, 1] = TF + 0.05
    state[DEEP].values[0, 1] = TF
    state["surface_temperature"].values[0, 1] = TF + 0.05
    state["air_temperature"].values[...] = 235.0
    state["eastward_wind"].values[...] = 12.0
    for name in RAD[:2]:
        state[name].values[...] = 0.0
    state[RAD[2]].values[...] = 120.0
    ice = ThicknessDistributionSeaIce()
    adjusted = []
    adjust = ice.adjust_below

    def recording(lower_outputs):
        corrections, updates = adjust(lower_outputs)
        adjusted.append((corrections, updates))
        return corrections, updates

    ice.adjust_below = recording
    surface = _stack(_slab(), ice)
    state.update(surface.prime(state, recompute=True))
    for k in range(1, 145):
        out = _advance(state, surface)
        assert np.all(_row(out[SST])[SEA] >= TF), k
        assert np.all(np.abs(_row(out[RESIDUAL])[SEA]) <= 1e-6), k
        if k % 6 == 0:
            ow = _row(out[OW])
            np.testing.assert_allclose(_row(out["sea_ice_concentration"]), 1.0 - ow,
                                       rtol=0, atol=1e-14)
            np.testing.assert_allclose(_row(out["sea_ice_volume"]), _row(out[VOL]).sum(0),
                                       rtol=1e-14, atol=0)
    assert len(adjusted) == 24
    froze = 0
    for corrections, updates in adjusted:
        d1, d2 = _row_of(corrections[SST]), _row_of(corrections[DEEP])
        assert np.all(d1 >= 0) and np.all(d2 >= 0)
        np.testing.assert_array_equal(d1[~SEA], 0.0)
        heat = RHO_C * (P.mixed_layer_depth * d1 + P.deep_layer_depth * d2)
        latent = RHO_I_LF * _row_of(updates[VOL]).sum(0)
        np.testing.assert_allclose(heat, latent, rtol=1e-12, atol=0)
        froze += int(np.any(heat > 0))
        for name, increment in updates.items():
            np.testing.assert_array_equal(_row_of(increment)[..., ~SEA], 0.0, name)
    assert froze > 0
    # New ice in the open-sea column.
    assert _row(state[OW])[1] < 1.0
    assert _row(state[AREA]).sum(0)[1] > 0.0 and _row(state[VOL]).sum(0)[1] > 0.0


def _row_of(array):
    array = np.asarray(array)
    return array.reshape(array.shape[:-2] + (4,))


def _below_freezing_layers(state, units):
    """The ocean's layer temperatures, as ``adjust_below`` gets them, in ``units``: both
    layers of the open-sea column below T_f."""
    t1, t2 = _row(state[SST]).copy(), _row(state[DEEP]).copy()
    t1[1], t2[1] = TF - 0.2, TF - 0.1
    offset = 273.15 if units == "degC" else 0.0      # the kelvin-to-celsius offset
    return {SST: _h(t1 - offset, units), DEEP: _h(t2 - offset, units)}


def test_adjust_below_reads_layer_temperatures_in_their_units():
    results = {}
    for units in ("degK", "degC"):
        state = _state()
        ice = ThicknessDistributionSeaIce()
        ice(state, DT)
        results[units] = ice.adjust_below(_below_freezing_layers(state, units))
    (kelvin, kelvin_updates), (celsius, celsius_updates) = results["degK"], results["degC"]
    assert np.all(_row_of(kelvin[SST])[1] > 0.1)
    for name in (SST, DEEP):        # an increment in degC is the same as in K
        np.testing.assert_allclose(_row_of(celsius[name]), _row_of(kelvin[name]),
                                   rtol=0, atol=1e-9)
    for name, increment in kelvin_updates.items():
        np.testing.assert_allclose(_row_of(celsius_updates[name]), _row_of(increment),
                                   rtol=1e-8, atol=1e-15, err_msg=name)


def test_step_takes_the_backend_timedelta():
    """Under unyt a UnytTimeDelta (total_seconds() in s) steps as a plain timedelta."""
    timestep = UnytTimeDelta(DT) if _unyt() else DT
    expected_diagnostics, expected = ThicknessDistributionSeaIce()(_state(), DT)
    diagnostics, new = ThicknessDistributionSeaIce()(_state(), timestep)
    for name in expected:
        np.testing.assert_array_equal(values(new[name]), values(expected[name]), name)
    for name in expected_diagnostics:
        np.testing.assert_array_equal(values(diagnostics[name]),
                                      values(expected_diagnostics[name]), name)
