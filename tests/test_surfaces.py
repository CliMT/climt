"""CoupledSurface list form: every surface model of a run behind one call (spec §5, §6, §8).

Surfaces stepped every call (``interval=None``) and at their own interval, prescribed
fields, ``last_closure``, ``interface_residual``, exact restart, and a surface over
another (``over=``: sea ice over the ocean, with a stub ice).
"""
import copy
import os
import re
from datetime import timedelta

import numpy as np
import pytest
import sympl
import xarray as xr

import climt
from climt import (BucketHydrology, CodronOcean, CoupledSurface, DataOcean, LandIceSurface,
                   MonthlyClimatology, SecondBEST, Surface, SurfaceSpecificHumidity)
from climt._core.surface_fluxes import (bulk_fluxes, lowest_level_air_density,
                                        lowest_level_wind_speed)
from climt._core.unyt_backend import UnytBackend

from .test_coupled_surface import (C, DT, FLOOR, H1, HOUR, RAD, RHO, STRESS, TURBULENT,
                                   StubSurface, _container, masks, set_areas, slab, values,
                                   write_climatology)

SH, LH = TURBULENT
EVAP = "evaporation_rate"
QS = "surface_specific_humidity"
NET = "surface_net_downward_heat_flux"
SOIL = "lwe_thickness_of_soil_moisture_content"
ALBEDOS = ("surface_albedo_for_direct_shortwave", "surface_albedo_for_diffuse_shortwave",
           "surface_albedo_for_direct_near_infrared", "surface_albedo_for_diffuse_near_infrared")


@pytest.fixture(autouse=True)
def dataarray_backend():
    # Set explicitly: another module's unyt backend must not leak in (conftest restores it after).
    sympl.set_backend(sympl.DataArrayBackend())


def use_backend(name):
    sympl.set_backend(sympl.DataArrayBackend() if name == "dataarray" else UnytBackend())


# --- states and helpers ------------------------------------------------------------------


def earth_state(land=True, land_ice=True, extra=()):
    """A 32x16 state with sea, land and land ice, wind, a moist lowest level and radiation."""
    grid = climt.get_grid(nx=32, ny=16, nz=10, n_soil_interface_levels=4)
    state = climt.get_default_state([CodronOcean()], grid_state=grid)
    for component in (BucketHydrology(),) + tuple(extra):
        for name, quantity in climt.get_default_state([component], grid_state=grid).items():
            state.setdefault(name, quantity)
    ref = state["surface_temperature"]
    for name in TURBULENT:
        state[name] = _container(np.zeros(ref.shape), list(ref.dims), "W m^-2")
    for name in STRESS:
        state[name] = _container(np.zeros(ref.shape), list(ref.dims), "N m^-2")
    land_mask, ice_mask, _ = masks(state)
    if not land:
        land_mask = np.zeros_like(land_mask)
    if not land_ice:
        ice_mask = np.zeros_like(ice_mask)
    set_areas(state, land_mask, ice_mask)
    sea = ~land_mask & ~ice_mask
    lat = values(state["latitude"])
    lon = values(state["longitude"])
    ts = np.where(sea, 300.0 - 0.3 * np.abs(lat), np.where(land_mask, 290.0, 250.0))
    state["surface_temperature"].values[...] = ts
    state["deep_ocean_temperature"].values[...] = ts - 1.0
    state["eastward_wind"].values[...] = 5.0 + 2.0 * np.cos(np.radians(lat))
    state["northward_wind"].values[...] = 1.0 + np.sin(np.radians(lon))
    state["air_temperature"].values[0] = 288.0 - 0.2 * np.abs(lat)
    state["specific_humidity"].values[0] = 0.002
    soil = np.where((np.arange(lon.shape[1]) % 2 == 0)[None, :], 0.15, 0.05)
    state[SOIL].values[...] = np.where(land_mask, soil, 0.0)
    set_radiation(state)
    return state, sea, land_mask, ice_mask


def set_radiation(state, scale=1.0, where=None, value=None):
    """Sunlit radiation at every interface; with ``where``, ``value`` on those cells instead."""
    lat = values(state["latitude"])
    sw = np.maximum(250.0 * np.cos(np.radians(lat)), 0.0) * scale
    for name, field in zip(RAD, (sw, 0.1 * sw, np.full(lat.shape, 330.0), np.full(lat.shape, 400.0))):
        arr = state[name]
        view = np.moveaxis(arr.values, list(arr.dims).index("interface_levels"), -1)
        if where is None:
            view[...] = field[..., None]
        else:
            view[where] = value


def net_radiation(state):
    """SW_down - SW_up + LW_down - LW_up at the surface, in SurfaceForcingAccumulator's order."""
    def surface(name):
        arr = state[name]
        return np.take(values(arr), 0, axis=list(arr.dims).index("interface_levels"))
    return (((surface(RAD[0]) - surface(RAD[1])) + surface(RAD[2])) - surface(RAD[3]))


def expected_bulk(state):
    """bulk_fluxes on every cell from the state as it is (beta = 1)."""
    qs = values(SurfaceSpecificHumidity()(state)[QS])
    fluxes = bulk_fluxes(
        lowest_level_wind_speed(values(state["northward_wind"])[0],
                                values(state["eastward_wind"])[0]),
        values(state["surface_temperature"]),
        values(state["air_temperature"])[0],
        qs,
        values(state["specific_humidity"])[0],
        lowest_level_air_density(values(state["air_pressure"])[0],
                                 values(state["air_temperature"])[0]),
        bulk_coefficient=0.0011)
    return {SH: fluxes["sensible_heat_flux"], LH: fluxes["latent_heat_flux"],
            EVAP: fluxes["evaporation_rate"], QS: qs}


def advance(state, surface, timestep=DT):
    state["time"] = state["time"] + timestep
    out = surface(state)
    state.update(out)
    return out


def sst_dataset():
    """Monthly SST on a 4-degree grid, 0.5 K warmer each month."""
    lat = np.arange(-88.0, 90.0, 4.0)
    lon = np.arange(2.0, 360.0, 4.0)
    month = np.arange(12)
    data = (295.0 - 0.002 * lat[None, :, None] ** 2 + 0.5 * month[:, None, None]
            + 0.0 * lon[None, None, :])
    ds = xr.Dataset({"tos": (("time", "lat", "lon"), data)},
                    coords={"time": month, "lat": lat, "lon": lon})
    ds["tos"].attrs["units"] = "K"
    return ds


def add_land_ice(state):
    state.update(LandIceSurface().initial_fields(state))
    ref = state["surface_temperature"]
    for name in ALBEDOS:
        state[name] = sympl.DataArray(np.full(ref.shape, 0.07), dims=ref.dims,
                                      attrs={"units": "dimensionless"})


class Recorder(sympl.Stepper):
    """Records the inputs it is stepped with and warms every cell it is given by 1 K."""

    input_properties = {}
    diagnostic_properties = {}
    output_properties = {"surface_temperature": {"dims": ["lat", "lon"], "units": "degK"}}

    def __init__(self, fields=(SH, LH, NET), **kwargs):
        self.input_properties = {
            "area_type": {"dims": ["lat", "lon"], "units": "dimensionless"},
            "surface_temperature": {"dims": ["lat", "lon"], "units": "degK"},
            **{name: {"dims": ["lat", "lon"], "units": "W m^-2"} for name in fields},
        }
        self.seen = []
        super(Recorder, self).__init__(**kwargs)

    def array_call(self, state, timestep):
        self.seen.append({name: np.array(state[name]) for name in self.input_properties})
        return {}, {"surface_temperature": state["surface_temperature"] + 1.0}


class FluxReporter(Recorder):
    """Reports turbulent fluxes, but also takes them as inputs: not a fluxes="model" surface."""

    diagnostic_properties = {SH: {"dims": ["lat", "lon"], "units": "W m^-2"},
                             LH: {"dims": ["lat", "lon"], "units": "W m^-2"}}


class CountingBucket(BucketHydrology):
    def __init__(self, **kwargs):
        self.calls = 0
        super(CountingBucket, self).__init__(**kwargs)

    def array_call(self, state, timestep):
        self.calls += 1
        return super(CountingBucket, self).array_call(state, timestep)


class CountingLandIce(LandIceSurface):
    def __init__(self, **kwargs):
        self.calls = 0
        super(CountingLandIce, self).__init__(**kwargs)

    def array_call(self, state, timestep):
        self.calls += 1
        return super(CountingLandIce, self).array_call(state, timestep)


def view_like(state, owned, name):
    """The state as the wrapper shows it to a model owning ``owned`` (area 'none' elsewhere)."""
    view = dict(state)
    view["area_type"] = sympl.DataArray(np.where(owned, name, "none"), dims=("lat", "lon"),
                                        attrs={"units": "dimensionless"})
    view[QS] = SurfaceSpecificHumidity()(state)[QS]
    return view


# --- §6 configurations ---------------------------------------------------------------------


@pytest.mark.parametrize("backend", ["dataarray", "unyt"])
def test_config2_aquaplanet_one_slab_every_call(backend):
    use_backend(backend)
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    assert sea.all()
    surface = CoupledSurface([Surface(slab(), "sea")])
    state.update(surface.prime(state, recompute=True))
    for _ in range(3):
        expected = expected_bulk(state)
        ts0 = values(state["surface_temperature"]).copy()
        net = net_radiation(state) - expected[SH] - expected[LH]
        before = {name: values(q) for name, q in state.items() if name != "time"}
        out = advance(state, surface)
        for name in (SH, LH, EVAP, QS):
            np.testing.assert_array_equal(values(out[name]), expected[name], err_msg=name)
        assert np.all(expected[LH] > 0.0)
        # The slab is forced with exactly the fluxes returned (G2).
        np.testing.assert_allclose(values(out["surface_temperature"]) - ts0,
                                   net * DT.total_seconds() / (RHO * C * H1), rtol=0, atol=1e-11)
        for name, quantity in out.items():
            for old in before.values():
                assert not np.shares_memory(values(quantity), old), name


def test_config3_amip_earth():
    state, sea, land, ice = earth_state()
    add_land_ice(state)
    reference_ocean = DataOcean(sst_dataset(), compute_fluxes=False)
    surface = CoupledSurface([
        Surface(DataOcean(sst_dataset(), compute_fluxes=False), "sea"),
        Surface(BucketHydrology(), "land", fluxes="model"),
        Surface(LandIceSurface(), "land_ice"),
    ])
    state.update(surface.prime(state, recompute=True))
    for _ in range(3):
        before = {name: values(q).copy() for name, q in state.items() if name != "time"}
        out = advance(state, surface)
        sst = values(reference_ocean(state)["surface_temperature"])
        ts = values(out["surface_temperature"])
        np.testing.assert_array_equal(ts[sea], sst[sea])
        assert np.all(ts[sea] != before["surface_temperature"][sea])   # SST at this call's time
        assert np.all(ts[land] != before["surface_temperature"][land])
        assert np.any(ts[ice] != before["surface_temperature"][ice])
        assert np.all(values(out[SOIL])[land] != before[SOIL][land])
        assert not np.array_equal(values(out["land_ice_column_temperature"]),
                                  before["land_ice_column_temperature"])
        np.testing.assert_array_equal(values(out[ALBEDOS[0]])[ice], 0.6)
        np.testing.assert_array_equal(values(out[ALBEDOS[0]])[~ice], 0.07)
        for name in (SH, LH, EVAP, QS, "surface_temperature"):
            assert np.all(np.isfinite(values(out[name]))), name


def test_config6_second_best_land():
    state, sea, land, _ = earth_state(land_ice=False, extra=(SecondBEST(),))
    surface = CoupledSurface([
        Surface(slab(), "sea"),
        Surface(SecondBEST(), "land", fluxes="model"),
    ])
    state.update(surface.prime(state, recompute=True))
    for _ in range(3):
        before = {name: values(q).copy() for name, q in state.items() if name != "time"}
        out = advance(state, surface)
        ts = values(out["surface_temperature"])
        assert np.all(np.isfinite(ts))
        assert np.all(ts[land] != before["surface_temperature"][land])
        for name in (SH, LH):
            flux = values(out[name])
            assert np.all(np.isfinite(flux)) and np.all(flux[land] != 0.0), name
        # evaporation_rate is liquid water, whichever model reports it: each flux is its own L
        # (SecondBEST's Lv; the bulk formula's latent heat of condensation) times the water.
        rho_w = sympl.get_constant("density_of_liquid_water", "kg m^-3")
        for cells, name in ((land, "latent_heat_of_vaporization"),
                            (sea, "latent_heat_of_condensation")):
            latent_heat = sympl.get_constant(name, "J kg^-1")
            np.testing.assert_allclose(values(out[EVAP])[cells] * rho_w * latent_heat,
                                       values(out[LH])[cells], rtol=1e-12, atol=0)
        soil = values(out["soil_temperature"])
        assert np.all(soil[-1][land] != before["soil_temperature"][-1][land])   # top level
        np.testing.assert_array_equal(soil[:, ~land], before["soil_temperature"][:, ~land])


# --- fluxes ---------------------------------------------------------------------------------


@pytest.mark.parametrize("backend", ["dataarray", "unyt"])
def test_fluxes_used_equal_fluxes_returned(backend):
    use_backend(backend)
    state, sea, land, ice = earth_state()
    stubs = {"sea": Recorder(), "land": Recorder(), "land_ice": Recorder()}
    owned = {"sea": sea, "land": land, "land_ice": ice}
    surface = CoupledSurface([Surface(stub, name) for name, stub in stubs.items()])
    state.update(surface.prime(state, recompute=True))
    for k in range(3):
        expected = expected_bulk(state)      # from the surface temperature before the step
        radiation = net_radiation(state)
        out = advance(state, surface)
        sh, lh = values(out[SH]), values(out[LH])
        np.testing.assert_array_equal(sh, expected[SH])
        np.testing.assert_array_equal(lh, expected[LH])
        for name, stub in stubs.items():
            seen, mask = stub.seen[k], owned[name]
            np.testing.assert_array_equal(seen[SH][mask], sh[mask])
            np.testing.assert_array_equal(seen[LH][mask], lh[mask])
            np.testing.assert_array_equal(seen[NET][mask], (radiation - sh - lh)[mask])
            for field in (SH, LH, NET):        # forcing is 0 off the model's cells
                assert np.all(seen[field][~mask] == 0.0), (name, field)
    assert all(len(stub.seen) == 3 for stub in stubs.values())


def test_model_fluxes_come_from_the_model():
    state, sea, land, ice = earth_state()
    dry = land & (values(state[SOIL]) < 0.75 * 0.15)
    assert dry.any() and (land & ~dry).any()
    surface = CoupledSurface([
        Surface(Recorder(), "sea"),
        Surface(BucketHydrology(), "land", fluxes="model"),
        Surface(Recorder(), "land_ice"),
    ])
    state.update(surface.prime(state, recompute=True))
    bucket_diagnostics, _ = BucketHydrology()(
        view_like(state, land, "land"), DT)
    bulk = expected_bulk(state)
    out = advance(state, surface)
    for name in (SH, LH, EVAP):
        np.testing.assert_array_equal(values(out[name])[land],
                                      values(bucket_diagnostics[name])[land], err_msg=name)
    # beta < 1 on dry land: the bucket's latent heat flux, not the bulk formula's.
    assert np.all(values(out[LH])[dry] < bulk[LH][dry])
    np.testing.assert_array_equal(values(out[LH])[land & ~dry], bulk[LH][land & ~dry])


# --- ownership --------------------------------------------------------------------------------


def test_uncovered_cell_raises():
    state, _, _, ice = earth_state()
    surface = CoupledSurface([Surface(Recorder(), "sea"), Surface(Recorder(), "land")])
    with pytest.raises(ValueError, match="land_ice") as error:
        surface.prime(state, recompute=True)
    assert str(int(ice.sum())) in str(error.value)


def test_doubly_owned_cell_raises():
    state, sea, _, _ = earth_state()
    basin = sea & (values(state["longitude"]) < 180.0)
    surface = CoupledSurface([
        Surface(Recorder(), "sea"),
        Surface(Recorder(), basin, name="basin"),
        Surface(Recorder(), "land"),
        Surface(Recorder(), "land_ice"),
    ])
    with pytest.raises(ValueError, match="more than one") as error:
        surface.prime(state, recompute=True)
    assert str(int(basin.sum())) in str(error.value)
    assert "basin" in str(error.value)


def test_duplicate_names_raise():
    with pytest.raises(ValueError, match="'sea'"):
        CoupledSurface([Surface(Recorder(), "sea"), Surface(Recorder(), ("sea",), name="sea")])


def test_model_sees_none_off_its_cells():
    state, sea, land, ice = earth_state()
    calls = []

    def where_land(s):
        calls.append(1)
        return np.asarray(values(s["area_type"])).astype(str) == "land"

    stubs = [Recorder(), Recorder(), Recorder()]
    surface = CoupledSurface([Surface(stubs[0], "sea"), Surface(stubs[1], where_land, name="land"),
                              Surface(stubs[2], ("land_ice",))])
    state.update(surface.prime(state, recompute=True))
    for _ in range(2):
        advance(state, surface)
    assert len(calls) == 1      # a callable where is evaluated once
    for stub, mask, area in zip(stubs, (sea, land, ice), ("sea", "land", "land_ice")):
        seen = np.asarray(stub.seen[-1]["area_type"]).astype(str)
        assert np.all(seen[mask] == area) and np.all(seen[~mask] == "none"), area


def test_empty_surface_is_allowed():
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    bucket = CountingBucket()
    surface = CoupledSurface([Surface(slab(), "sea"), Surface(bucket, "land", fluxes="model")])
    state.update(surface.prime(state, recompute=True))
    for _ in range(2):
        out = advance(state, surface)
    assert bucket.calls == 0
    assert SOIL not in out and "precipitation_rate" not in out
    assert set(surface.last_closure) == {"sea", "land"}
    assert surface.last_closure["land"] is None


@pytest.mark.parametrize("bad", [np.nan, 1e30])
def test_non_finite_off_owner_does_not_leak(bad):
    def run(bad_value):
        state, sea, land, _ = earth_state(land_ice=False)
        if bad_value is not None:
            state["deep_ocean_temperature"].values[land] = np.nan
            set_radiation(state, where=land, value=bad_value)
            for name in TURBULENT + STRESS:
                state[name].values[land] = bad_value
        surface = CoupledSurface([Surface(slab(), "sea"),
                                  Surface(Recorder(fields=(SH, LH)), "land")])
        state.update(surface.prime(state, recompute=True))
        for _ in range(3):
            out = advance(state, surface)
        return out, sea

    clean, sea = run(None)
    dirty, _ = run(bad)
    assert set(clean) == set(dirty)
    for name in clean:
        a, b = values(clean[name]), values(dirty[name])
        if a.ndim and a.shape[-2:] == sea.shape:
            assert np.all(np.isfinite(b[..., sea])), name
            np.testing.assert_array_equal(b[..., sea], a[..., sea], err_msg=name)
    for name in (SH, LH, EVAP, QS, "surface_temperature"):
        np.testing.assert_array_equal(values(dirty[name]), values(clean[name]), err_msg=name)


# --- prime ------------------------------------------------------------------------------------


def test_prime_fresh_without_radiation():
    state, sea, land, ice = earth_state()
    add_land_ice(state)
    for name in RAD:
        del state[name]
    bucket, land_ice = CountingBucket(), CountingLandIce()
    surface = CoupledSurface([
        Surface(DataOcean(sst_dataset(), compute_fluxes=False), "sea"),
        Surface(bucket, "land", fluxes="model"),
        Surface(land_ice, "land_ice"),
    ])
    out = surface.prime(state, recompute=True)
    sst = values(DataOcean(sst_dataset(), compute_fluxes=False)(state)["surface_temperature"])
    np.testing.assert_array_equal(values(out["surface_temperature"])[sea], sst[sea])
    with_sst = dict(state)
    with_sst["surface_temperature"] = out["surface_temperature"]
    expected = expected_bulk(with_sst)
    for name in (SH, LH):
        flux = values(out[name])
        np.testing.assert_array_equal(flux[sea | ice], expected[name][sea | ice])
        assert np.all(flux[sea] != 0.0), name
        assert np.all(flux[land] == 0.0), name     # the state's: the bucket is not stepped
    assert bucket.calls == 0 and land_ice.calls == 0
    assert SOIL not in out and "land_ice_column_temperature" not in out


def test_prime_returns_saved_fluxes():
    state, _, _, _ = earth_state()
    rng = np.random.default_rng(5)
    ref = state["surface_temperature"]
    for name in (SH, LH, QS):
        state[name].values[...] = rng.uniform(1.0, 2.0, ref.shape)
    state[EVAP] = _container(rng.uniform(1.0, 2.0, ref.shape), list(ref.dims), "m s^-1")
    stubs = [Recorder(), Recorder(), Recorder()]
    surface = CoupledSurface([Surface(s, n) for s, n in zip(stubs, ("sea", "land", "land_ice"))])
    out = surface.prime(state)
    assert set(out) == {SH, LH, QS, EVAP}
    for name, quantity in out.items():
        np.testing.assert_array_equal(values(quantity), values(state[name]), err_msg=name)
        assert not np.shares_memory(values(quantity), values(state[name])), name
    assert all(stub.seen == [] for stub in stubs)
    # A start file without the fluxes is primed as a fresh run.
    del state[EVAP], state[SH]
    out = surface.prime(state)
    np.testing.assert_array_equal(values(out[SH]), expected_bulk(state)[SH])
    assert all(stub.seen == [] for stub in stubs)


def test_prime_fills_missing_fields_from_initial_fields():
    """A start file from before LandIceSurface has no land_ice_thickness."""
    state, _, _, ice = earth_state()
    add_land_ice(state)
    column = state["land_ice_column_temperature"]
    column.values[...] = 240.0
    state["surface_temperature"].values[ice] = 245.0
    complete = dict(state)
    del state["land_ice_thickness"]

    def surface():
        return CoupledSurface([Surface(slab(), "sea", interval=HOUR),
                               Surface(BucketHydrology(), "land", fluxes="model"),
                               Surface(LandIceSurface(thickness=80.0), "land_ice")])

    primed = surface().prime(state, recompute=True)
    assert "land_ice_thickness" not in state
    np.testing.assert_array_equal(values(primed["land_ice_thickness"]), np.full(ice.sum(), 80.0))
    # only what is missing: the file's column and surface temperatures stay
    assert "land_ice_column_temperature" not in primed
    np.testing.assert_array_equal(values(primed["surface_temperature"])[ice], 245.0)
    assert "land_ice_thickness" not in surface().prime(complete, recompute=True)
    # a restart fills nothing: a prognostic lost from a checkpoint must not be replaced silently
    assert "land_ice_thickness" not in surface().prime(state)

    wrapper = surface()
    state.update(wrapper.prime(state, recompute=True))
    advance(state, wrapper)
    assert np.isfinite(values(state["land_ice_thickness"])).all()


def test_prime_fills_only_the_owned_cells_of_a_masked_surface():
    """LandIceSurface on part of the land_ice cells: prime makes its columns, not all of them."""
    state, sea, land, ice = earth_state()
    state["surface_temperature"].values[ice] = 245.0
    for name in ALBEDOS:
        state[name] = _container(np.full(ice.shape, 0.07), ["lat", "lon"], "dimensionless")
    west = ice & (values(state["longitude"]) < 180.0)
    assert 0 < west.sum() < ice.sum()
    surface = CoupledSurface([
        Surface(Recorder(), sea | (ice & ~west), name="rest"),
        Surface(BucketHydrology(), "land", fluxes="model"),
        Surface(LandIceSurface(), west, name="west"),
    ])
    primed = surface.prime(state, recompute=True)
    assert values(primed["land_ice_thickness"]).shape == (west.sum(),)
    assert values(primed["land_ice_column_temperature"]).shape == (2000, west.sum())
    state.update(primed)
    before = values(state["surface_temperature"]).copy()
    advance(state, surface)
    ts = values(state["surface_temperature"])
    assert np.isfinite(ts).all() and np.any(ts[west] != before[west])
    np.testing.assert_array_equal(ts[ice & ~west], before[ice & ~west] + 1.0)


@pytest.mark.parametrize("recompute", [True, False])
@pytest.mark.parametrize("config", [5, 7])
def test_prime_empties_the_sums_of_a_stopped_run(config, recompute):
    """A wrapper primed again after a run stopped mid-window continues as a new one does."""
    fresh, build = config_state_and_builder(config)
    used = build()
    state = copy.deepcopy(fresh)
    state.update(used.prime(state, recompute=True))
    start = copy.deepcopy(dict(state))
    run_steps(state, used, 4)                      # the ocean steps hourly: 6 calls
    assert not used.state_on_boundary()

    ends = []
    for surface in (used, build()):
        state = copy.deepcopy(start)
        state.update(surface.prime(state, recompute=recompute))
        assert surface.state_on_boundary()
        run_steps(state, surface, 6)
        assert surface.state_on_boundary()
        ends.append(state)
    assert_same_state(*ends)


def test_call_before_prime_raises():
    state, _, _, _ = earth_state()
    surface = CoupledSurface([Surface(Recorder(), n) for n in ("sea", "land", "land_ice")])
    state["time"] = state["time"] + DT
    with pytest.raises(ValueError, match="prime"):
        surface(state)


def test_time_not_advanced_raises():
    # Review Focus 5: the error names the surfaces it stops, as the one-surface form's does.
    state, _, _, _ = earth_state()
    surface = CoupledSurface([Surface(Recorder(), "sea", interval=HOUR),
                              Surface(Recorder(), "land"), Surface(Recorder(), "land_ice")])
    state.update(surface.prime(state, recompute=True))
    with pytest.raises(ValueError, match="advance") as error:
        surface(state)
    assert "'sea'" in str(error.value) and "'land'" in str(error.value)
    advance(state, surface)
    state["time"] = state["time"] - DT / 2
    with pytest.raises(ValueError, match="advance"):
        surface(state)


def test_step_length_is_time_since_last_call():
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    surface = CoupledSurface([Surface(slab(), "sea")])
    state.update(surface.prime(state, recompute=True))
    for step in (DT, 2 * DT):
        expected = expected_bulk(state)
        ts0 = values(state["surface_temperature"]).copy()
        net = net_radiation(state) - expected[SH] - expected[LH]
        state["time"] = state["time"] + step
        out = surface(state)
        state.update(out)
        np.testing.assert_allclose(values(out["surface_temperature"]) - ts0,
                                   net * step.total_seconds() / (RHO * C * H1), rtol=0, atol=1e-11)


# --- Surface arguments, renaming, prescribed fields -----------------------------------------


def test_tendency_component_refused():
    with pytest.raises(TypeError, match="TendencyComponent"):
        Surface(climt.SlabSurface(), "sea")


def test_surface_argument_checks():
    with pytest.raises(ValueError, match="fluxes"):
        Surface(Recorder(), "sea", fluxes="atmosphere")
    with pytest.raises(TypeError, match="where"):
        Surface(Recorder(), 3)
    with pytest.raises(ValueError, match="surface_upward_sensible_heat_flux"):
        Surface(Recorder(fields=()), "land", fluxes="model")      # reports no fluxes
    with pytest.raises(ValueError, match="input"):
        Surface(FluxReporter(), "land", fluxes="model")       # takes them as inputs
    assert Surface(Recorder(), "sea", interval=timedelta(hours=5)).interval == timedelta(hours=5)
    for bad in (timedelta(0), timedelta(hours=-1), 3600):
        with pytest.raises(ValueError, match="positive timedelta"):
            Surface(Recorder(), "sea", interval=bad)
    with pytest.raises(ValueError, match="not an input"):
        Surface(Recorder(), "sea", prescribed={"no_such_input": object()})
    with pytest.raises(TypeError, match="Surface"):
        CoupledSurface([Recorder()])
    with pytest.raises(ValueError, match="at least one"):
        CoupledSurface([])
    with pytest.raises(ValueError, match="'ocean'"):
        CoupledSurface([Surface(Recorder(), "sea", over="ocean")])
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    surface = CoupledSurface([Surface(Recorder(), np.ones((3, 3), bool), name="odd")])
    with pytest.raises(ValueError, match="odd"):
        surface.prime(state, recompute=True)


@pytest.mark.parametrize("field", [
    NET, "surface_downward_eastward_stress", "surface_downward_northward_stress",
    "freshwater_flux_into_surface_below"])
def test_prescribed_forcing_field_refused(field):
    """The wrapper computes these from the atmosphere: a prescribed one would be overwritten."""
    with pytest.raises(ValueError, match=field) as error:
        Surface(WaterRecorder(), "sea", prescribed={field: object()})
    assert "prescribed" in str(error.value)


def test_state_names_rename_to_and_from_the_state():
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    ref = state["surface_temperature"]
    state["sea_surface_temperature"] = _container(np.full(ref.shape, 280.0), list(ref.dims), "K")
    stub = Recorder()
    surface = CoupledSurface([Surface(stub, "sea", state_names={
        "surface_temperature": "sea_surface_temperature"})])
    state.update(surface.prime(state, recompute=True))
    ts = values(state["surface_temperature"]).copy()
    out = advance(state, surface)
    np.testing.assert_array_equal(stub.seen[0]["surface_temperature"], 280.0)
    np.testing.assert_array_equal(values(out["sea_surface_temperature"]), 281.0)
    np.testing.assert_array_equal(values(out["surface_temperature"]), ts)


def test_prescribed_every_call(tmp_path):
    component = slab(prescribed_heat_convergence=True)
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    monthly = np.full((12,) + sea.shape, 25.0)
    path = write_climatology(tmp_path / "q.nc", state, monthly)
    times = []

    class Recording(MonthlyClimatology):
        def __call__(self, time, state=None):
            times.append(time)
            return super(Recording, self).__call__(time, state)

    clim = Recording(path, "q", "ocean_heat_transport_convergence", "W m^-2")
    surface = CoupledSurface([Surface(component, "sea", prescribed={
        "ocean_heat_transport_convergence": clim})])
    state.update(surface.prime(state, recompute=True))
    start = state["time"]
    expected = expected_bulk(state)
    ts0 = values(state["surface_temperature"]).copy()
    net = net_radiation(state) - expected[SH] - expected[LH]
    out = advance(state, surface)
    np.testing.assert_allclose(values(out["surface_temperature"]) - ts0,
                               (net + 25.0) * DT.total_seconds() / (RHO * C * H1),
                               rtol=0, atol=1e-11)
    assert times == [start + DT / 2]


class PrescribedDiagnostic(sympl.DiagnosticComponent):
    """Writes its prescribed input (+ 300 K) as the surface temperature."""

    input_properties = {
        "area_type": {"dims": ["lat", "lon"], "units": "dimensionless"},
        "ocean_heat_transport_convergence": {"dims": ["lat", "lon"], "units": "W m^-2"},
    }
    diagnostic_properties = {"surface_temperature": {"dims": ["lat", "lon"], "units": "degK"}}

    def array_call(self, state):
        return {"surface_temperature": 300.0 + state["ocean_heat_transport_convergence"]}


def test_prescribed_diagnostic_at_middle_of_step(tmp_path):
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    path = write_climatology(tmp_path / "q.nc", state, np.full((12,) + sea.shape, 5.0))
    times = []

    class Recording(MonthlyClimatology):
        def __call__(self, time, state=None):
            times.append(time)
            return super(Recording, self).__call__(time, state)

    clim = Recording(path, "q", "ocean_heat_transport_convergence", "W m^-2")
    surface = CoupledSurface([Surface(PrescribedDiagnostic(), "sea", prescribed={
        "ocean_heat_transport_convergence": clim})])
    start = state["time"]
    out = surface.prime(state, recompute=True)
    np.testing.assert_array_equal(values(out["surface_temperature"]), 305.0)
    state.update(out)
    advance(state, surface)
    assert times == [start, start + DT / 2]


def test_one_surface_form_unchanged():
    from climt._components.surfaces import _MultiSurface
    legacy = CoupledSurface(StubSurface())
    assert type(legacy) is CoupledSurface
    keyword = CoupledSurface(component=StubSurface(), interval=timedelta(hours=1))
    assert type(keyword) is CoupledSurface
    assert isinstance(CoupledSurface([Surface(StubSurface(), "sea")]), _MultiSurface)
    assert isinstance(CoupledSurface((Surface(StubSurface(), "sea"),)), _MultiSurface)


# --- intervals, prescribed fields, closure, interface residual, restart -----------------------


#: Air mass (kg m^-2) of the stub atmosphere's lowest level.
COLUMN_MASS = 1000.0
DOWNWARD_STRESS = ("surface_downward_eastward_stress", "surface_downward_northward_stress")
CONVERGENCES = ("ocean_heat_convergence_from_ekman", "ocean_heat_convergence_from_gent_mcwilliams",
                "ocean_heat_convergence_from_diffusion")


def stub_atmosphere_step(state):
    """The atmosphere's step, reduced to its surface coupling: the lowest-level temperature
    and humidity move by the state's (last returned) sensible heat flux and evaporation over DT."""
    dt = DT.total_seconds()
    cp = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    state["air_temperature"].values[0] += values(state[SH]) * dt / (cp * COLUMN_MASS)
    state["specific_humidity"].values[0] += 1000.0 * values(state[EVAP]) * dt / COLUMN_MASS


def run_steps(state, surface, n):
    outs = []
    for _ in range(n):
        stub_atmosphere_step(state)
        outs.append(advance(state, surface))
    return outs


def set_stress(state, scale=1.0):
    lat = values(state["latitude"])
    state[STRESS[0]].values[...] = -0.1 * np.cos(np.radians(3 * lat)) * scale
    state[STRESS[1]].values[...] = 0.02 * np.sin(np.radians(lat)) * scale


def close(actual, desired):
    """Equal to rtol 1e-12, with an absolute floor of 1e-12 of the largest value
    (fluxes cross 0)."""
    np.testing.assert_allclose(actual, desired, rtol=1e-12, atol=1e-12 * np.abs(desired).max())


class CountingCodron(CodronOcean):
    """CodronOcean that counts its steps and records the forcing it is stepped with."""

    def __init__(self, **kwargs):
        self.calls = 0
        self.fluxes = []
        self.stresses = []
        super(CountingCodron, self).__init__(**kwargs)

    def array_call(self, state, timestep):
        self.calls += 1
        self.fluxes.append(np.array(state[NET], dtype=float))
        self.stresses.append(tuple(np.array(state[name], dtype=float) for name in DOWNWARD_STRESS))
        return super(CountingCodron, self).array_call(state, timestep)


def codron_area(state):
    """Codron's own cell areas, in model order (the measure its transports conserve)."""
    from climt._components.codron_ocean.geometry import build_ocean_grid, to_model_order
    grid = build_ocean_grid(values(state["latitude"]), values(state["longitude"]),
                            np.asarray(values(state["area_type"])).astype(str),
                            sympl.get_constant("planetary_radius", "m"),
                            sympl.get_constant("planetary_rotation_rate", "s^-1"))
    return to_model_order(grid.area, grid)


def test_config4_codron_hourly_with_land():
    state, sea, land, ice = earth_state()
    add_land_ice(state)
    set_stress(state)
    ocean, bucket, land_ice = CountingCodron(), CountingBucket(), CountingLandIce()
    surface = CoupledSurface([
        Surface(ocean, "sea", interval=HOUR),
        Surface(bucket, "land", fluxes="model"),
        Surface(land_ice, "land_ice"),
    ])
    state.update(surface.prime(state, recompute=True))
    assert surface.state_on_boundary()
    for k in range(1, 13):
        before = values(state["surface_temperature"]).copy()
        stub_atmosphere_step(state)
        out = advance(state, surface)
        assert ocean.calls == k // 6, k
        assert bucket.calls == k and land_ice.calls == k, k
        assert surface.state_on_boundary() == (k % 6 == 0), k
        ts = values(out["surface_temperature"])
        assert np.all(ts[land] != before[land]), k
        if k % 6:
            np.testing.assert_array_equal(ts[sea], before[sea])    # between boundaries
        else:
            assert np.all(ts[sea] != before[sea]), k


@pytest.mark.parametrize("interval, calls", [(None, 1), (HOUR, 6)])
def test_hourly_surface_forced_with_mean_of_returned(interval, calls):
    # G2 over an interval: what Codron is stepped with is the mean of what the atmosphere got.
    state, sea, land, ice = earth_state()
    add_land_ice(state)
    set_stress(state)
    ocean = CountingCodron()
    surface = CoupledSurface([
        Surface(ocean, "sea", interval=interval),
        Surface(BucketHydrology(), "land", fluxes="model"),
        Surface(LandIceSurface(), "land_ice"),
    ])
    state.update(surface.prime(state, recompute=True))
    assert surface.interface_residual is None
    returned = []
    for k in range(1, 13):
        stub_atmosphere_step(state)
        set_radiation(state, scale=1.0 + 0.05 * k)
        radiation = net_radiation(state)
        out = advance(state, surface)
        returned.append(radiation - values(out[SH]) - values(out[LH]))
        if k < calls:     # until every surface has completed a step
            assert surface.interface_residual is None, k
        else:
            assert abs(surface.interface_residual) < 1e-12, k
    assert len(ocean.fluxes) == 12 // calls
    for j, seen in enumerate(ocean.fluxes):
        close(seen[sea], np.mean(returned[j * calls:(j + 1) * calls], axis=0)[sea])
        assert np.all(seen[~sea] == 0.0)


@pytest.mark.parametrize("backend", ["dataarray", "unyt"])
def test_interval_surface_sees_mean_of_fluxes_it_takes(backend):
    # A model that takes the turbulent fluxes themselves is stepped with their interval means.
    use_backend(backend)
    state, sea, land, ice = earth_state()
    stub = Recorder()
    surface = CoupledSurface([Surface(stub, "sea", interval=HOUR), Surface(Recorder(), "land"),
                              Surface(Recorder(), "land_ice")])
    state.update(surface.prime(state, recompute=True))
    ts0 = values(state["surface_temperature"]).copy()
    returned = {SH: [], LH: [], NET: []}
    for k in range(1, 13):
        stub_atmosphere_step(state)
        radiation = net_radiation(state)
        out = advance(state, surface)
        sh, lh = values(out[SH]), values(out[LH])
        returned[SH].append(sh)
        returned[LH].append(lh)
        returned[NET].append(radiation - sh - lh)
        ts = values(out["surface_temperature"])
        np.testing.assert_array_equal(ts[sea], ts0[sea] + k // 6)    # last values between
    assert len(stub.seen) == 2
    assert not np.array_equal(returned[SH][0][sea], returned[SH][5][sea])
    for window, seen in enumerate(stub.seen):
        for name, series in returned.items():
            close(seen[name][sea], np.mean(series[6 * window:6 * window + 6], axis=0)[sea])
            assert np.all(seen[name][~sea] == 0.0), name
    assert abs(surface.interface_residual) < 1e-12


def test_returns_last_values_between_boundaries():
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    state["surface_temperature"].values[...] = 290.0
    stub = StubSurface()
    surface = CoupledSurface([Surface(stub, "sea", interval=HOUR)])
    state.update(surface.prime(state, recompute=True))
    for k in range(1, 7):
        out = advance(state, surface)
        np.testing.assert_array_equal(values(out["surface_temperature"]), 290.0 + k // 6)
    assert len(stub.seen) == 1
    # The last values come back even if the driver dropped them, and changing a
    # returned array does not change what the wrapper holds.
    flux_seen = values(out["stub_flux_seen"]).copy()
    out["surface_temperature"].values[...] = -1.0
    state["surface_temperature"].values[...] = 290.0
    del state["stub_flux_seen"]
    state["time"] = state["time"] + DT
    out = surface(state)
    np.testing.assert_array_equal(values(out["surface_temperature"]), 291.0)
    np.testing.assert_array_equal(values(out["stub_flux_seen"]), flux_seen)
    assert len(stub.seen) == 1 and not surface.state_on_boundary()


def test_config5_basin_mask_codron_and_slab():
    def run(basin_model):
        state, sea, land, ice = earth_state()
        add_land_ice(state)
        set_stress(state)
        basin = sea & (values(state["longitude"]) < 180.0)
        surface = CoupledSurface([
            Surface(basin_model, basin, interval=HOUR, name="codron"),
            Surface(slab(), sea & ~basin, interval=HOUR, name="slab"),
            Surface(BucketHydrology(), "land", fluxes="model"),
            Surface(LandIceSurface(), "land_ice"),
        ])
        state.update(surface.prime(state, recompute=True))
        outs = [advance(state, surface) for _ in range(12)]
        return state, outs, basin, sea

    state, outs, basin, sea = run(CodronOcean())
    rest = sea & ~basin
    assert basin.any() and rest.any()
    area = codron_area(state)
    # Codron sees the basin edge as a coast: its transports conserve heat within the basin.
    for out in (outs[5], outs[11]):
        for name in CONVERGENCES:
            conv = values(out[name])
            scale = np.sum(area[basin] * np.abs(conv[basin]))
            assert scale > 0.0, name
            assert abs(np.sum(area[basin] * conv[basin])) <= 1e-9 * scale, name
            assert np.all(conv[rest] == 0.0), name
    # The slab's cells are untouched by Codron: the same as with a slab on the basin too.
    _, reference, _, _ = run(slab())
    for out, ref in zip(outs, reference):
        assert set(out) == set(ref)
        for name in out:
            a, b = values(out[name]), values(ref[name])
            if a.shape[-2:] == sea.shape:
                np.testing.assert_array_equal(a[..., rest], b[..., rest], err_msg=name)
    ts = values(outs[-1]["surface_temperature"])
    assert not np.array_equal(ts[basin], values(reference[-1]["surface_temperature"])[basin])


def test_prescribed_reaches_component(tmp_path):
    component = slab(prescribed_heat_convergence=True)
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    path = write_climatology(tmp_path / "q.nc", state, np.full((12,) + sea.shape, 25.0))
    times = []

    class Recording(MonthlyClimatology):
        def __call__(self, time, state=None):
            times.append(time)
            return super(Recording, self).__call__(time, state)

    clim = Recording(path, "q", "ocean_heat_transport_convergence", "W m^-2")
    surface = CoupledSurface([Surface(component, "sea", interval=HOUR, prescribed={
        "ocean_heat_transport_convergence": clim})])
    state.update(surface.prime(state, recompute=True))
    start = state["time"]
    ts0 = values(state["surface_temperature"]).copy()
    net = []
    for _ in range(6):
        stub_atmosphere_step(state)
        radiation = net_radiation(state)
        out = advance(state, surface)
        net.append(radiation - values(out[SH]) - values(out[LH]))
    np.testing.assert_allclose(values(out["surface_temperature"]) - ts0,
                               (np.mean(net, axis=0) + 25.0) * 3600.0 / (RHO * C * H1),
                               rtol=0, atol=1e-12)
    assert times == [start + timedelta(minutes=30)]      # at mid-interval


def test_last_closure_by_surface():
    state, sea, land, ice = earth_state()
    add_land_ice(state)
    set_stress(state)
    surface = CoupledSurface([
        Surface(CodronOcean(minimum_temperature=FLOOR), "sea", interval=HOUR),
        Surface(BucketHydrology(), "land", fluxes="model"),
        Surface(LandIceSurface(), "land_ice"),
    ])
    # The one-surface form, fed the same forcing: it reads the returned fluxes from the state.
    legacy = CoupledSurface(CodronOcean(minimum_temperature=FLOOR), interval=HOUR)
    state.update(surface.prime(state, recompute=True))
    assert surface.last_closure == {"sea": None, "land": None, "land_ice": None}
    for k in range(1, 13):
        stub_atmosphere_step(state)
        state["time"] = state["time"] + DT
        legacy_state = copy.deepcopy(state)
        out = surface(state)
        state.update(out)
        for name in TURBULENT:
            legacy_state[name] = copy.deepcopy(out[name])
        legacy(legacy_state)
        closure = surface.last_closure
        assert set(closure) == {"sea", "land", "land_ice"}
        assert closure["land"] is None and closure["land_ice"] is None
        if k < 6:
            assert closure["sea"] is None
            continue
        # The one-surface form's formula, bit for bit, on the same step.
        assert closure["sea"] == legacy.last_closure, (k, closure, legacy.last_closure)
        # |closure| is round-off: below 4 ulp of each cell's heat content per step
        # (about 6e-8 W m^-2 here; this state gives a few 1e-9).
        t1, t2 = values(state["surface_temperature"]), values(state["deep_ocean_temperature"])
        area = codron_area(state)
        roundoff = 4 * np.finfo(float).eps * RHO * C * np.sum(
            (area * (H1 * np.abs(t1) + 150.0 * np.abs(t2)))[sea]) / (
            np.sum(area[sea]) * HOUR.total_seconds())
        assert abs(closure["sea"]) < roundoff, (k, closure, roundoff)
    # Every call: the step is the time since the last call. Over a 10-minute step the
    # residual is round-off in the temperature change, rho c (H1 + H2) eps T / dt per cell.
    roundoff = RHO * C * 200.0 * np.finfo(float).eps * 300.0 / DT.total_seconds()
    state, _, _, _ = earth_state(land=False, land_ice=False)
    surface = CoupledSurface([Surface(slab(), "sea")])
    state.update(surface.prime(state, recompute=True))
    for _ in range(2):
        advance(state, surface)
        assert abs(surface.last_closure["sea"]) < roundoff


def test_skipped_boundary_raises_naming_surface():
    state, _, _, _ = earth_state(land=False, land_ice=False)
    surface = CoupledSurface([Surface(slab(), "sea", interval=HOUR)])
    state.update(surface.prime(state, recompute=True))
    step = timedelta(minutes=25)
    for _ in range(2):
        state["time"] = state["time"] + step
        state.update(surface(state))
    state["time"] = state["time"] + step
    with pytest.raises(ValueError, match="boundary") as error:
        surface(state)
    assert "'sea'" in str(error.value)


def test_model_fluxes_with_interval_longer_than_a_call_raise():
    def run(interval):
        state, _, _, _ = earth_state(land_ice=False)
        surface = CoupledSurface([Surface(slab(), "sea"), Surface(
            BucketHydrology(), "land", fluxes="model", interval=interval)])
        state.update(surface.prime(state, recompute=True))
        return [advance(state, surface) for _ in range(2)]

    with pytest.raises(ValueError, match="interval=None") as error:
        run(HOUR)
    assert "'land'" in str(error.value)
    for a, b in zip(run(DT), run(None)):     # an interval of one call is every call
        assert set(a) == set(b)
        for name in a:
            np.testing.assert_array_equal(values(a[name]), values(b[name]), err_msg=name)


def test_state_fluxes_reach_model_masked():
    state, sea, land, ice = earth_state()
    stubs = {"sea": Recorder(), "land": Recorder(), "land_ice": Recorder()}
    surface = CoupledSurface([Surface(stubs["sea"], "sea", fluxes="state"),
                              Surface(stubs["land"], "land"),
                              Surface(stubs["land_ice"], "land_ice")])
    state.update(surface.prime(state, recompute=True))
    rng = np.random.default_rng(7)
    shape = values(state["surface_temperature"]).shape
    for name in (SH, LH):
        state[name].values[...] = rng.uniform(-20.0, 100.0, shape)
    given = {name: values(state[name]).copy() for name in (SH, LH)}
    bulk = expected_bulk(state)
    out = advance(state, surface)
    seen = stubs["sea"].seen[0]
    for name in (SH, LH):
        np.testing.assert_array_equal(values(out[name])[sea], given[name][sea])
        np.testing.assert_array_equal(values(out[name])[~sea], bulk[name][~sea])
        np.testing.assert_array_equal(seen[name][sea], given[name][sea])
        assert np.all(seen[name][~sea] == 0.0), name
    assert abs(surface.interface_residual) < 1e-12
    del state[SH]
    state["time"] = state["time"] + DT
    with pytest.raises(ValueError, match="from the state") as error:
        surface(state)
    assert "'sea'" in str(error.value)


def config_state_and_builder(number):
    """A fresh state for §6 configuration ``number``, and a builder of fresh wrappers for it."""
    if number == 2:
        state, _, _, _ = earth_state(land=False, land_ice=False)

        def build():
            return CoupledSurface([Surface(slab(), "sea", interval=HOUR)])
    elif number == 3:
        state, _, _, _ = earth_state()
        add_land_ice(state)

        def build():
            return CoupledSurface([
                Surface(DataOcean(sst_dataset(), compute_fluxes=False), "sea"),
                Surface(BucketHydrology(), "land", fluxes="model"),
                Surface(LandIceSurface(), "land_ice"),
            ])
    elif number in (7, "7, ice every 30 min"):
        state, _, _, _ = ice_state()

        def build():
            return config7(ice_interval=None if number == 7 else timedelta(minutes=30))
    else:
        state, sea, _, _ = earth_state()
        add_land_ice(state)
        set_stress(state)
        basin = sea & (values(state["longitude"]) < 180.0)

        def build():
            return CoupledSurface([
                Surface(CodronOcean(), basin, interval=HOUR, name="codron"),
                Surface(slab(), sea & ~basin, interval=HOUR, name="slab"),
                Surface(BucketHydrology(), "land", fluxes="model"),
                Surface(LandIceSurface(), "land_ice"),
            ])
    return state, build


def assert_same_state(a, b):
    assert set(a) == set(b)
    for name in a:
        if name == "time":
            assert a[name] == b[name]
            continue
        x, y = values(a[name]), values(b[name])
        same = (np.array_equal(x, y, equal_nan=True) if x.dtype.kind in "fc"
                else np.array_equal(x, y))
        assert same, name


@pytest.mark.parametrize("config", [2, 3, 5, 7, "7, ice every 30 min"])
def test_restart_through_stub_atmosphere(config):
    # Review Focus 1: a checkpoint on a boundary, a new wrapper and prime(restored) continue
    # bit for bit, through an atmosphere that applies the returned fluxes. The calls return
    # the same dicts too (the Earth driver may write diagnostics from them).
    fresh, build = config_state_and_builder(config)

    def start():
        state, surface = copy.deepcopy(fresh), build()
        state.update(surface.prime(state, recompute=True))
        return state, surface

    continuous, surface = start()
    continuous_outs = run_steps(continuous, surface, 12)

    state, surface = start()
    run_steps(state, surface, 6)
    assert surface.state_on_boundary()
    restored = copy.deepcopy(dict(state))         # the checkpoint
    resumed = build()
    restored.update(resumed.prime(restored))
    resumed_outs = run_steps(restored, resumed, 6)
    assert_same_state(restored, continuous)
    for k, (a, b) in enumerate(zip(resumed_outs, continuous_outs[6:])):
        assert set(a) == set(b), (k, set(a) ^ set(b))
        assert_same_state(a, b)
    changed = [name for name in fresh if name != "time" and not np.array_equal(
        values(continuous[name]), values(fresh[name]))]
    assert "air_temperature" in changed and "surface_temperature" in changed
    if config not in (2, 3, 5):
        assert SST in changed and THICKNESS in changed


def test_call_over_a_whole_window_raises():
    # A call that lands on a later boundary, jumping over one, cannot step two windows.
    state, _, _, _ = earth_state(land=False, land_ice=False)
    surface = CoupledSurface([Surface(slab(), "sea", interval=timedelta(minutes=20))])
    state.update(surface.prime(state, recompute=True))
    state["time"] = state["time"] + timedelta(minutes=40)
    with pytest.raises(ValueError, match="boundary") as error:
        surface(state)
    assert "'sea'" in str(error.value)
    # The same after a window stepped normally.
    state["time"] = state["time"] - timedelta(minutes=20)
    state.update(surface(state))
    state["time"] = state["time"] + timedelta(minutes=40)
    with pytest.raises(ValueError, match="boundary") as error:
        surface(state)
    assert "'sea'" in str(error.value)


# --- a surface over another (spec §5.6) -----------------------------------------------------


SST = "sea_surface_temperature"
THICKNESS = "stub_ice_thickness"
PASS_HEAT = "heat_flux_into_surface_below"
PASS_STRESS = ("eastward_stress_on_surface_below", "northward_stress_on_surface_below")
PASS_WATER = "freshwater_flux_into_surface_below"
#: The stub ice's frazil-like corrections, added after each ocean step.
SST_CORRECTION, THICKNESS_INCREMENT = 0.1, 0.01


def _horizontal(units):
    return {"dims": ["lat", "lon"], "units": units}


class StubIce(sympl.Stepper):
    """Sea ice reduced to its coupling: a 260 K skin and albedo 0.6 on every cell it is
    given, half of its net forcing passed down, and after each ocean step 0.1 K added to
    the SST and a fixed thickness increment (``adjust_below``)."""

    input_properties = {"area_type": _horizontal("dimensionless"), SST: _horizontal("degK"),
                        NET: _horizontal("W m^-2"), THICKNESS: _horizontal("m")}
    diagnostic_properties = dict({PASS_HEAT: _horizontal("W m^-2"),
                                  "surface_temperature": _horizontal("degK")},
                                 **{name: _horizontal("dimensionless") for name in ALBEDOS})
    output_properties = {THICKNESS: _horizontal("m")}

    def __init__(self, **kwargs):
        self.seen = []
        self.adjusted = []
        super(StubIce, self).__init__(**kwargs)

    def array_call(self, state, timestep):
        self.seen.append({name: np.array(state[name]) for name in (SST, NET, THICKNESS)})
        shape = state[NET].shape
        diagnostics = {PASS_HEAT: 0.5 * state[NET], "surface_temperature": np.full(shape, 260.0)}
        diagnostics.update({name: np.full(shape, 0.6) for name in ALBEDOS})
        return diagnostics, {THICKNESS: np.array(state[THICKNESS])}

    def adjust_below(self, lower_outputs):
        self.adjusted.append({name: values(q).copy() for name, q in lower_outputs.items()})
        shape = values(lower_outputs[SST]).shape
        return ({SST: np.full(shape, SST_CORRECTION)},
                {THICKNESS: np.full(shape, THICKNESS_INCREMENT)})


class PassingIce(StubIce):
    """StubIce that also passes down its own stresses and a freshwater flux, changing every
    call."""

    diagnostic_properties = dict(StubIce.diagnostic_properties, **{
        PASS_STRESS[0]: _horizontal("N m^-2"), PASS_STRESS[1]: _horizontal("N m^-2"),
        PASS_WATER: _horizontal("m s^-1")})

    def array_call(self, state, timestep):
        diagnostics, outputs = super(PassingIce, self).array_call(state, timestep)
        k, shape = len(self.seen), state[NET].shape
        diagnostics[PASS_STRESS[0]] = np.full(shape, 0.04 + 0.001 * k)
        diagnostics[PASS_STRESS[1]] = np.full(shape, -0.02 * k)
        diagnostics[PASS_WATER] = np.full(shape, 1e-8 * k)
        return diagnostics, outputs


class WaterRecorder(sympl.Stepper):
    """A lower surface that takes every pass-down field, records it and writes its SST."""

    input_properties = {"area_type": _horizontal("dimensionless"),
                        "surface_temperature": _horizontal("degK"), NET: _horizontal("W m^-2"),
                        DOWNWARD_STRESS[0]: _horizontal("N m^-2"),
                        DOWNWARD_STRESS[1]: _horizontal("N m^-2"),
                        PASS_WATER: _horizontal("m s^-1")}
    diagnostic_properties = {}
    output_properties = {"surface_temperature": _horizontal("degK")}

    def __init__(self, **kwargs):
        self.seen = []
        super(WaterRecorder, self).__init__(**kwargs)

    def array_call(self, state, timestep):
        self.seen.append({name: np.array(state[name]) for name in self.input_properties
                          if name != "area_type"})
        return {}, {"surface_temperature": np.array(state["surface_temperature"])}


def ice_state(land_ice=True):
    """earth_state with land ice and stress, the ocean's own SST and a stub ice thickness."""
    state, sea, land, ice = earth_state(land_ice=land_ice)
    if land_ice:
        add_land_ice(state)
    set_stress(state)
    ref = state["surface_temperature"]
    state[SST] = _container(values(ref).copy(), list(ref.dims), "degK")
    state[THICKNESS] = _container(np.zeros(ref.shape), list(ref.dims), "m")
    return state, sea, land, ice


def config7(ocean=None, ice=None, ice_interval=None, ocean_interval=HOUR):
    """§6 configuration 7: a slab ocean, stub ice over it, land and land ice."""
    return CoupledSurface([
        Surface(ocean if ocean is not None else slab(), "sea", interval=ocean_interval,
                name="ocean"),
        Surface(ice if ice is not None else StubIce(), "sea", interval=ice_interval,
                over="ocean"),
        Surface(BucketHydrology(), "land", fluxes="model"),
        Surface(LandIceSurface(), "land_ice"),
    ])


def counting_slab():
    return CountingCodron(ekman=False, gent_mcwilliams=False, diffusion=False,
                          convective_adjustment=False)


def test_config7_ice_over_slab():
    state, sea, land, ice = ice_state()
    ocean, stub = counting_slab(), StubIce()
    surface = config7(ocean, stub)
    state.update(surface.prime(state, recompute=True))
    sst0 = values(state[SST]).copy()
    for k in range(1, 13):
        before = {name: values(state[name]).copy() for name in (SST, "surface_temperature")}
        stub_atmosphere_step(state)
        out = advance(state, surface)
        assert ocean.calls == k // 6, k
        # The ice is the top owner: its skin and albedo on the sea.
        np.testing.assert_array_equal(values(out["surface_temperature"])[sea], 260.0)
        for name in ALBEDOS:
            np.testing.assert_array_equal(values(out[name])[sea], 0.6)
        skin = values(out["surface_temperature"])
        assert np.all(skin[land] != before["surface_temperature"][land])
        # The ice reads the ocean's SST, not its own skin.
        np.testing.assert_array_equal(stub.seen[-1][SST][sea], before[SST][sea])
        # The ocean keeps its own SST and steps from it, forced by what the ice passes down.
        sst = values(out[SST])
        if k % 6:
            np.testing.assert_array_equal(sst[sea], before[SST][sea])
        else:
            np.testing.assert_allclose(
                sst[sea], (before[SST] + ocean.fluxes[-1] * 3600.0 / (RHO * C * H1))[sea]
                + SST_CORRECTION, rtol=0, atol=1e-11)
            assert np.all(np.abs(ocean.fluxes[-1][sea]) > 0.0)
        np.testing.assert_array_equal(sst[~sea], sst0[~sea])
        for name in (SH, LH, EVAP, QS, "surface_temperature", SST):
            assert np.all(np.isfinite(values(out[name]))), name
    # The ocean's heat budget closes on its own SST and the passed-down flux, to round-off
    # (about 1e-8 W m^-2 here). The 0.1 K of adjust_below, some 5000 W m^-2, is not in it.
    assert surface.last_closure["ocean"] is not None
    assert abs(surface.last_closure["ocean"]) < 1e-7
    assert surface.last_closure["sea"] is None


@pytest.mark.parametrize("backend", ["dataarray", "unyt"])
def test_lower_forced_by_passed_down_flux(backend):
    use_backend(backend)
    state, sea, _, _ = ice_state(land_ice=False)     # LandIceSurface needs DataArrays
    ocean, stub = counting_slab(), StubIce()
    surface = config7(ocean, stub)
    state.update(surface.prime(state, recompute=True))
    atmosphere, stresses = [], []
    for k in range(1, 13):
        stub_atmosphere_step(state)
        set_radiation(state, scale=1.0 + 0.05 * k)
        set_stress(state, scale=1.0 + 0.1 * k)
        radiation = net_radiation(state)
        stresses.append([values(state[name]).copy() for name in STRESS])
        out = advance(state, surface)
        atmosphere.append(radiation - values(out[SH]) - values(out[LH]))
    assert len(ocean.fluxes) == 2 and len(stub.seen) == 12
    for j, seen in enumerate(ocean.fluxes):
        passed = [0.5 * s[NET] for s in stub.seen[6 * j:6 * j + 6]]
        close(seen[sea], np.mean(passed, axis=0)[sea])
        assert np.all(seen[~sea] == 0.0)
        # Not the atmosphere's forcing: the ice is forced with that.
        close(stub.seen[6 * j][NET][sea], atmosphere[6 * j][sea])
        assert not np.allclose(seen[sea], np.mean(atmosphere[6 * j:6 * j + 6], axis=0)[sea])
        # The ice passes no stress down, so the ocean gets the mean of the atmosphere's.
        for stress, expected in zip(ocean.stresses[j], np.mean(stresses[6 * j:6 * j + 6], axis=0)):
            close(stress[sea], expected[sea])
            assert np.all(stress[~sea] == 0.0)


def test_stress_and_freshwater_passed_down():
    state, sea, _, _ = ice_state()
    stub, lower = PassingIce(), WaterRecorder()
    surface = config7(lower, stub)
    state.update(surface.prime(state, recompute=True))
    for _ in range(12):
        advance(state, surface)
    assert len(lower.seen) == 2
    for j, seen in enumerate(lower.seen):
        calls = np.arange(6 * j + 1, 6 * j + 7)          # the ice's call numbers, 1-based
        expected = {NET: np.mean([0.5 * s[NET] for s in stub.seen[6 * j:6 * j + 6]], axis=0),
                    DOWNWARD_STRESS[0]: np.mean(0.04 + 0.001 * calls),
                    DOWNWARD_STRESS[1]: np.mean(-0.02 * calls),
                    PASS_WATER: np.mean(1e-8 * calls)}
        for name, value in expected.items():
            close(seen[name][sea], np.broadcast_to(value, sea.shape)[sea])
            assert np.all(seen[name][~sea] == 0.0), name


class DirtyIce(PassingIce):
    """PassingIce whose pass-down is ``bad`` off its cells, and on ``spoil`` of them."""

    def __init__(self, bad=0.0, spoil=0, **kwargs):
        self.bad, self.spoil = bad, spoil
        super(DirtyIce, self).__init__(**kwargs)

    def array_call(self, state, timestep):
        diagnostics, outputs = super(DirtyIce, self).array_call(state, timestep)
        sea = np.asarray(state["area_type"]).astype(str) == "sea"
        off = ~sea
        off[tuple(index[:self.spoil] for index in np.nonzero(sea))] = True
        for name in (PASS_HEAT, PASS_WATER) + PASS_STRESS:
            diagnostics[name] = np.where(off, self.bad, diagnostics[name])
        return diagnostics, outputs


@pytest.mark.parametrize("bad", [np.nan, 1e30])
def test_passed_down_non_finite_off_owner_does_not_leak(bad):
    def run(value):
        state, sea, _, _ = ice_state()
        if value:
            state[SST].values[~sea] = value
        lower = WaterRecorder()
        surface = config7(lower, DirtyIce(bad=value))
        state.update(surface.prime(state, recompute=True))
        for _ in range(6):
            out = advance(state, surface)
        return out, lower.seen[-1], surface.interface_residual, sea

    clean, clean_seen, _, sea = run(0.0)
    dirty, dirty_seen, residual, _ = run(bad)
    for name in (NET, PASS_WATER) + DOWNWARD_STRESS:
        np.testing.assert_array_equal(dirty_seen[name], clean_seen[name], err_msg=name)
    assert abs(residual) < 1e-12
    for name in (PASS_HEAT, SST, THICKNESS):
        np.testing.assert_array_equal(values(dirty[name])[sea], values(clean[name])[sea])
    for name in (SH, LH, EVAP, QS, "surface_temperature", PASS_HEAT):
        np.testing.assert_array_equal(values(dirty[name]), values(clean[name]), err_msg=name)


def test_passed_down_non_finite_on_owner_raises():
    state, _, _, _ = ice_state()
    surface = config7(WaterRecorder(), DirtyIce(bad=np.nan, spoil=3))
    state.update(surface.prime(state, recompute=True))
    for _ in range(5):
        advance(state, surface)
    with pytest.raises(ValueError, match="not finite on 3 cells") as error:
        advance(state, surface)
    assert "'ocean'" in str(error.value)


def test_upper_with_interval_feeds_lower_without_lag():
    # Ice every 30 min, ocean hourly: the ocean gets the mean of the two ice steps of its
    # hour, each weighted by the calls it covers, not the last ice step repeated.
    state, sea, _, _ = ice_state()
    ocean, stub = counting_slab(), StubIce()
    surface = config7(ocean, stub, ice_interval=timedelta(minutes=30))
    state.update(surface.prime(state, recompute=True))
    for k in range(1, 13):
        stub_atmosphere_step(state)
        set_radiation(state, scale=1.0 + 0.05 * k)
        advance(state, surface)
    assert len(stub.seen) == 4 and len(ocean.fluxes) == 2
    for j, seen in enumerate(ocean.fluxes):
        close(seen[sea], (0.5 * (stub.seen[2 * j][NET] + stub.seen[2 * j + 1][NET]) / 2.0)[sea])
    assert abs(surface.interface_residual) < 1e-12


def test_returned_fluxes_are_the_upper_surface_s():
    # The ice takes the state's fluxes; the ocean under it, listed last, must not put the
    # bulk formula's in their place.
    state, sea, _, _ = ice_state()
    surface = CoupledSurface([
        Surface(StubIce(), "sea", over="ocean", fluxes="state"),
        Surface(Recorder(), "land"), Surface(Recorder(), "land_ice"),
        Surface(slab(), "sea", interval=HOUR, name="ocean")])
    state.update(surface.prime(state, recompute=True))
    for name, value in zip((SH, LH), (12.0, 34.0)):
        state[name].values[sea] = value
    bulk = expected_bulk(state)
    out = advance(state, surface)
    for name, value in zip((SH, LH), (12.0, 34.0)):
        np.testing.assert_array_equal(values(out[name])[sea], value)
        np.testing.assert_array_equal(values(out[name])[~sea], bulk[name][~sea])


def test_data_ocean_under_ice():
    # A DiagnosticComponent under the ice, every call: prime sets its first SST, so the ice
    # reads that on the first call and not the start state's.
    state, sea, _, _ = ice_state()
    start = values(state[SST]).copy()
    stub = StubIce()
    stub.adjust_below = None
    surface = config7(DataOcean(sst_dataset(), compute_fluxes=False), stub, ocean_interval=None)
    state.update(surface.prime(state, recompute=True))
    assert np.all(values(state[SST])[sea] != start[sea])
    for _ in range(3):
        before = values(state[SST]).copy()
        out = advance(state, surface)
        np.testing.assert_array_equal(stub.seen[-1][SST][sea], before[sea])
        assert np.all(values(out[SST])[sea] != before[sea])
        np.testing.assert_array_equal(values(out["surface_temperature"])[sea], 260.0)
        assert abs(surface.interface_residual) < 1e-12


def test_adjust_below_applied_once_per_lower_step():
    state, sea, _, _ = ice_state()
    ocean, stub = counting_slab(), StubIce()
    surface = config7(ocean, stub)
    state.update(surface.prime(state, recompute=True))
    for k in range(1, 13):
        before = values(state[SST]).copy()
        out = advance(state, surface)
        assert len(stub.adjusted) == ocean.calls == k // 6, k
        thickness = values(out[THICKNESS])
        np.testing.assert_array_equal(thickness[sea], THICKNESS_INCREMENT * (k // 6))
        assert np.all(thickness[~sea] == 0.0)
        if k % 6 == 0:
            # adjust_below sees the ocean's step, and the correction is added to it once.
            seen = stub.adjusted[-1]
            assert SST in seen and "deep_ocean_temperature" in seen
            np.testing.assert_array_equal(values(out[SST])[sea], seen[SST][sea] + SST_CORRECTION)
            assert np.all(seen[SST][sea] != before[sea])
        else:
            np.testing.assert_array_equal(values(out[SST]), before)


@pytest.mark.parametrize("results, match", [
    (({"surface_temperature": 0.1}, {}), "did not write"),     # the ocean's is renamed SST
    (({}, {THICKNESS: np.zeros(3)}), "shaped"),
])
def test_adjust_below_bad_results_raise(results, match):
    state, _, _, _ = ice_state()
    stub = StubIce()
    stub.adjust_below = lambda lower_outputs: results
    surface = config7(ice=stub, ocean_interval=None)
    state.update(surface.prime(state, recompute=True))
    with pytest.raises(ValueError, match=match):
        advance(state, surface)


class AlbedoOcean(Recorder):
    """A lower surface that also writes an albedo (as the ice over it does)."""

    diagnostic_properties = {ALBEDOS[0]: _horizontal("dimensionless")}

    def array_call(self, state, timestep):
        diagnostics, outputs = super(AlbedoOcean, self).array_call(state, timestep)
        return {ALBEDOS[0]: np.full(state[NET].shape, 0.06)}, outputs


def test_unrenamed_clash_raises():
    def build(**kwargs):
        return CoupledSurface([
            Surface(AlbedoOcean(fields=(NET,)), "sea", interval=HOUR, name="ocean", **kwargs),
            Surface(StubIce(), "sea", over="ocean"),
            Surface(Recorder(), "land"), Surface(Recorder(), "land_ice")])

    with pytest.raises(ValueError, match=ALBEDOS[0]) as error:
        build()
    assert "'ocean'" in str(error.value) and "state_names" in str(error.value)
    # Renamed, it builds; surface_temperature keeps its default renaming.
    surface = build(state_names={ALBEDOS[0]: "ocean_albedo"})
    state, sea, _, _ = ice_state()
    state.update(surface.prime(state, recompute=True))
    for _ in range(6):
        out = advance(state, surface)
    np.testing.assert_array_equal(values(out["ocean_albedo"])[sea], 0.06)
    np.testing.assert_array_equal(values(out[ALBEDOS[0]])[sea], 0.6)
    np.testing.assert_array_equal(values(out["surface_temperature"])[sea], 260.0)


def test_closure_over_both_interfaces():
    state, sea, _, _ = ice_state()
    surface = config7()
    state.update(surface.prime(state, recompute=True))
    for k in range(1, 13):
        stub_atmosphere_step(state)
        set_radiation(state, scale=1.0 + 0.05 * k)
        advance(state, surface)
        if k < 6:       # the ocean (the ice-to-ocean interface) has not closed a window yet
            assert surface.interface_residual is None, k
        else:
            assert abs(surface.interface_residual) < 1e-12, k


class BlindIce(StubIce):
    """StubIce that does not read the ocean's SST."""

    input_properties = {name: p for name, p in StubIce.input_properties.items() if name != SST}

    def array_call(self, state, timestep):
        shape = state[NET].shape
        diagnostics = {PASS_HEAT: 0.5 * state[NET], "surface_temperature": np.full(shape, 260.0)}
        diagnostics.update({name: np.full(shape, 0.6) for name in ALBEDOS})
        return diagnostics, {THICKNESS: np.array(state[THICKNESS])}


def test_lower_reads_its_own_renamed_input():
    # Without sea_surface_temperature the ocean would step from the ice skin: refused.
    state, _, _, _ = ice_state()
    del state[SST]
    surface = config7(ice=BlindIce())
    state.update(surface.prime(state, recompute=True))
    for _ in range(5):
        advance(state, surface)
    with pytest.raises(ValueError, match=SST) as error:
        advance(state, surface)
    assert "'ocean'" in str(error.value)


class ForcedDiagnostic(sympl.DiagnosticComponent):
    input_properties = {"area_type": _horizontal("dimensionless"), NET: _horizontal("W m^-2")}
    diagnostic_properties = {"surface_temperature": _horizontal("degK")}

    def array_call(self, state):
        return {"surface_temperature": 280.0 + 0.0 * state[NET]}


def test_stacking_argument_checks():
    def build(ocean, ice=None, ocean_kwargs=None, ice_kwargs=None):
        return CoupledSurface([
            Surface(ocean, "sea", name="ocean", **(ocean_kwargs or {})),
            Surface(ice if ice is not None else StubIce(), "sea", over="ocean",
                    **(ice_kwargs or {})),
            Surface(Recorder(), "land"), Surface(Recorder(), "land_ice")])

    with pytest.raises(ValueError, match="itself"):
        CoupledSurface([Surface(StubIce(), "sea", name="ice", over="ice")])
    with pytest.raises(ValueError, match="more than one"):
        CoupledSurface([Surface(slab(), "sea", name="ocean"),
                        Surface(StubIce(), "sea", name="a", over="ocean"),
                        Surface(StubIce(), "sea", name="b", over="ocean")])
    with pytest.raises(NotImplementedError, match="one level"):
        CoupledSurface([Surface(slab(), "sea", name="ocean"),
                        Surface(StubIce(), "sea", name="ice", over="ocean"),
                        Surface(StubIce(), "sea", name="snow", over="ice")])
    with pytest.raises(ValueError, match=PASS_HEAT):        # the upper must pass heat down
        build(slab(), ice=Recorder(fields=(NET,)))
    with pytest.raises(ValueError, match="fluxes"):
        build(BucketHydrology(), ocean_kwargs={"fluxes": "model"})
    with pytest.raises(ValueError, match=SH):                # the atmosphere's fluxes: no
        build(Recorder())
    with pytest.raises(ValueError, match="interval"):        # ice hourly, ocean every call
        build(slab(), ice_kwargs={"interval": HOUR})
    with pytest.raises(ValueError, match="multiple"):
        build(slab(), ocean_kwargs={"interval": HOUR},
              ice_kwargs={"interval": timedelta(minutes=40)})
    with pytest.raises(ValueError, match=PASS_WATER):        # taken but not passed down
        build(WaterRecorder())
    with pytest.raises(ValueError, match="DiagnosticComponent"):
        build(ForcedDiagnostic())
    # The ice must cover exactly the ocean's cells.
    state, sea, _, _ = ice_state()
    basin = sea & (values(state["longitude"]) < 180.0)
    surface = CoupledSurface([Surface(slab(), basin, name="ocean"),
                              Surface(StubIce(), "sea", over="ocean"),
                              Surface(Recorder(), "land"), Surface(Recorder(), "land_ice")])
    with pytest.raises(ValueError, match="cover") as error:
        surface.prime(state, recompute=True)
    assert str(int((sea & ~basin).sum())) in str(error.value)


# --- the user guide --------------------------------------------------------------------------


def guide_blocks():
    """The python blocks of the user guide's "Coupling every surface"."""
    path = os.path.join(os.path.dirname(__file__), "..", "docs", "user-guide", "codron_ocean.qmd")
    with open(path, encoding="utf-8") as f:
        section = f.read().split("### Coupling every surface\n")[1].split("\n## ")[0]
    return re.findall(r"``` python\n(.*?)```", section, flags=re.S)


def test_user_guide_configurations_run(monkeypatch):
    """Every list the guide builds steps for an hour, through the guide's own loop."""
    built = []

    def recording(surfaces):
        built.append(CoupledSurface(surfaces))
        return built[-1]

    monkeypatch.setattr(climt, "CoupledSurface", recording)
    amip, others, loop, initial = guide_blocks()
    names = {"sst": sst_dataset(), "ice": StubIce()}
    exec(amip, names)
    exec(others, names)
    assert len(built) == 6
    # Every bucket has the boundary layer's latent heat, not its own default.
    buckets = [s.model for surface in built for s in surface.surfaces
               if isinstance(s.model, BucketHydrology)]
    assert len(buckets) == 4
    assert {bucket._l for bucket in buckets} == {
        sympl.get_constant("latent_heat_of_condensation", "J kg^-1")}

    def dycore(state, dt):
        stub_atmosphere_step(state)
        return {}, state

    for i, surface in enumerate(built):
        everywhere_sea = i == 1
        if i == 5:
            state = ice_state()[0]
        else:
            state = earth_state(land=not everywhere_sea, land_ice=not everywhere_sea,
                                extra=(SecondBEST(),) if i == 4 else ())[0]
            set_stress(state)
            add_land_ice(state)        # for the albedos, which RRTMG's default state has
        names.update(state=state, surface=surface, dycore=dycore, dt=DT, n_steps=6)
        exec(initial, names)
        exec(loop, names)
        assert surface.state_on_boundary(), i
        assert surface.interface_residual is not None and abs(surface.interface_residual) < 1e-12, i
        assert np.isfinite(values(names["state"]["surface_temperature"])).all(), i


# --- implicit land-ice skin ------------------------------------------------------------------


def _windy_polar_night(state, ice, wind=40.0):
    """Strong wind, dry air at 265 K over ice at 250 K, no sun: a step of an hour multiplies
    the explicit skin's error by about -2 (dF/dTs) sqrt(dt / (pi k rho c)) ~ -2."""
    state["eastward_wind"].values[...] = wind
    state["northward_wind"].values[...] = 0.0
    state["air_temperature"].values[0] = 265.0
    state["specific_humidity"].values[0] = 0.0
    for name, value in zip(RAD, (0.0, 0.0, 200.0, 200.0)):
        set_radiation(state, where=ice, value=value)
        arr = state[name]
        view = np.moveaxis(arr.values, list(arr.dims).index("interface_levels"), -1)
        view[ice] = value


def _land_ice_run(implicit, steps=40, timestep=DT):
    state, sea, land, ice = earth_state()
    add_land_ice(state)
    _windy_polar_night(state, ice)
    ice_surface = (Surface(LandIceSurface(implicit_fluxes=True), "land_ice", fluxes="model")
                   if implicit else Surface(LandIceSurface(), "land_ice"))
    surface = CoupledSurface([Surface(slab(), "sea"),
                              Surface(BucketHydrology(), "land", fluxes="model"), ice_surface])
    state.update(surface.prime(state, recompute=True))
    history = []
    try:
        for _ in range(steps):
            out = advance(state, surface, timestep)
            history.append(values(out["surface_temperature"])[ice].copy())
    except (ValueError, RuntimeError, FloatingPointError):
        history.append(np.full(int(ice.sum()), np.nan))
    return np.array(history), state, surface, ice


def test_explicit_land_ice_skin_is_unstable_here():
    """The setup of the next test, by steps of an hour, does make the explicit skin swing: between
    the melting point, which caps it, and far below the ice and the air."""
    history, *_ = _land_ice_run(implicit=False, timestep=timedelta(hours=1))
    assert not np.all(np.isfinite(history)) or np.ptp(history[-10:]) > 30.0


@pytest.mark.parametrize("timestep", [DT, timedelta(hours=1)])
def test_implicit_land_ice_skin_is_stable_in_strong_wind(timestep):
    history, *_ = _land_ice_run(implicit=True, timestep=timestep)
    assert np.all(np.isfinite(history))
    assert np.all((history > 249.0) & (history < 265.0))
    # warms towards the air without overshooting back and forth
    steps = np.diff(history, axis=0)
    assert np.all(steps > -1e-9)


def test_implicit_land_ice_fluxes_are_the_fluxes_the_ice_used():
    """Energy: the ice is stepped with exactly the turbulent fluxes the atmosphere gets.
    Stepping the explicit LandIceSurface with the returned fluxes gives the same column."""
    state, sea, land, ice = earth_state()
    add_land_ice(state)
    _windy_polar_night(state, ice)
    model = LandIceSurface(implicit_fluxes=True)
    surface = CoupledSurface([Surface(slab(), "sea"),
                              Surface(BucketHydrology(), "land", fluxes="model"),
                              Surface(model, "land_ice", fluxes="model")])
    state.update(surface.prime(state, recompute=True))
    before = copy.deepcopy(state)
    out = advance(state, surface)
    replay = dict(view_like(before, ice, "land_ice"))
    for name in (SH, LH):
        replay[name] = out[name]
    replay["time"] = before["time"]
    _, explicit = LandIceSurface()(replay, DT)
    np.testing.assert_allclose(values(explicit["land_ice_column_temperature"]),
                               values(out["land_ice_column_temperature"]), rtol=0, atol=1e-9)
    np.testing.assert_allclose(values(explicit["surface_temperature"])[ice],
                               values(out["surface_temperature"])[ice], rtol=0, atol=1e-9)
    # evaporation is the latent heat flux's water, as in the bulk formula
    rho_w = sympl.get_constant("density_of_liquid_water", "kg m^-3")
    latent_heat = sympl.get_constant("latent_heat_of_condensation", "J kg^-1")
    np.testing.assert_allclose(values(out[EVAP])[ice] * rho_w * latent_heat,
                               values(out[LH])[ice], rtol=1e-12, atol=0)
    # the fluxes are the bulk formula linearised about the old surface temperature
    # (slope here by an independent finite difference of the same formula)
    old_bulk = expected_bulk(before)
    nudged = copy.deepcopy(before)
    nudged["surface_temperature"].values[...] += 0.01
    slope = {name: (expected_bulk(nudged)[name] - old_bulk[name]) / 0.01 for name in (SH, LH)}
    change = (values(out["surface_temperature"]) - values(before["surface_temperature"]))[ice]
    assert np.all(change > 1.0)                 # the skin did move, so the check means something
    for name in (SH, LH):
        np.testing.assert_allclose(values(out[name])[ice],
                                   old_bulk[name][ice] + slope[name][ice] * change,
                                   rtol=1e-3, err_msg=name)


@pytest.mark.parametrize("fluxes", ["bulk", "state"])
def test_model_computing_its_own_fluxes_must_be_fluxes_model(fluxes):
    """Else the atmosphere would get other fluxes than the ones the model used: a leak."""
    with pytest.raises(ValueError, match="fluxes='model'"):
        Surface(LandIceSurface(implicit_fluxes=True), "land_ice", fluxes=fluxes)


# --- surface_evaporation_efficiency -----------------------------------------------------------


def test_evaporation_efficiency_default_keeps_humidity():
    """beta = 1 (and absent beta) gives today's surface humidity bit for bit."""
    state_absent, _, _, _ = earth_state()
    state_absent.pop("surface_evaporation_efficiency", None)
    q_sat = values(SurfaceSpecificHumidity()(state_absent)[QS])

    state_ones = copy.deepcopy(state_absent)
    ref = state_ones["surface_temperature"]
    state_ones["surface_evaporation_efficiency"] = _container(
        np.ones(ref.shape), list(ref.dims), "dimensionless")

    for state in (state_absent, state_ones):
        surface = CoupledSurface([Surface(Recorder(), "sea"), Surface(Recorder(), "land"),
                                  Surface(Recorder(), "land_ice")])
        primed = surface.prime(state, recompute=True)
        np.testing.assert_array_equal(values(primed[QS]), q_sat)
        state.update(primed)
        out = advance(state, surface)
        np.testing.assert_array_equal(values(out[QS]), q_sat)


def test_evaporation_efficiency_dry_cell():
    """beta = 0 gives q_1, beta = 1 gives q_sat bit for bit, and 0 < beta < 1 mixes them."""
    state, sea, land, ice = earth_state()
    q_sat = values(SurfaceSpecificHumidity()(state)[QS])
    q_air = values(state["specific_humidity"])[0]
    assert np.all(q_sat[land | ice] != q_air[land | ice])

    beta = np.ones(q_sat.shape)
    beta[land] = 0.0
    beta[ice] = 0.4
    ref = state["surface_temperature"]
    state["surface_evaporation_efficiency"] = _container(
        beta, list(ref.dims), "dimensionless")

    surface = CoupledSurface([Surface(Recorder(), "sea"), Surface(Recorder(), "land"),
                              Surface(Recorder(), "land_ice")],
                             surface_humidity="evaporation_efficiency")
    primed = surface.prime(state, recompute=True)
    state.update(primed)
    out = advance(state, surface)

    qs = values(out[QS])
    np.testing.assert_array_equal(qs[land], q_air[land])
    np.testing.assert_array_equal(qs[sea], q_sat[sea])
    np.testing.assert_allclose(
        qs[ice], 0.4 * q_sat[ice] + 0.6 * q_air[ice], rtol=1e-14, atol=0.0)
    np.testing.assert_array_equal(values(out[LH])[land], 0.0)
    np.testing.assert_array_equal(values(out[EVAP])[land], 0.0)


def test_bucket_in_coupled_surface_applies_beta_once_and_keeps_ocean_default_one():
    """With ``surface_humidity="evaporation_efficiency"``. BucketHydrology receives raw q_sat (not beta-mixed humidity) so step 2+ uses beta,
    not beta^2; non-reporting sea/land_ice cells default to 1.0, not 0.0."""
    state, sea, land, ice = earth_state()
    state.pop("surface_evaporation_efficiency", None)
    dry = land & (values(state[SOIL]) < 0.75 * 0.15)
    assert dry.any()

    surface = CoupledSurface([
        Surface(Recorder(), "sea"),
        Surface(BucketHydrology(), "land", fluxes="model"),
        Surface(Recorder(), "land_ice"),
    ], surface_humidity="evaporation_efficiency")
    state.update(surface.prime(state, recompute=True))

    out1 = advance(state, surface)
    beta_name = "surface_evaporation_efficiency"
    assert beta_name in out1
    np.testing.assert_array_equal(values(out1[beta_name])[sea | ice], 1.0)
    assert np.all((values(out1[beta_name])[dry] >= 0.0) & (values(out1[beta_name])[dry] < 1.0))

    # Step 2: state now carries beta < 1 on dry land.
    before_step2 = copy.deepcopy(state)
    q_sat_2 = values(SurfaceSpecificHumidity()(before_step2)[QS])
    q_air_2 = values(before_step2["specific_humidity"])[0]
    beta_2 = values(before_step2[beta_name])
    bucket_diag, _ = BucketHydrology()(view_like(before_step2, land, "land"), DT)

    out2 = advance(state, surface)
    np.testing.assert_array_equal(values(out2[beta_name])[sea | ice], 1.0)
    # Returned surface_specific_humidity carries beta mixing for bulk/atmosphere readers.
    np.testing.assert_allclose(
        values(out2[QS])[dry],
        beta_2[dry] * q_sat_2[dry] + (1.0 - beta_2[dry]) * q_air_2[dry],
        rtol=1e-14, atol=0.0,
    )
    np.testing.assert_array_equal(values(out2[QS])[sea | ice], q_sat_2[sea | ice])
    # BucketHydrology must still match its standalone run on raw q_sat (beta, not beta^2).
    for name in (SH, LH, EVAP):
        np.testing.assert_array_equal(
            values(out2[name])[land], values(bucket_diag[name])[land], err_msg=name)
    assert np.all(values(out2[LH])[dry] > 0.0)


def test_default_surface_humidity_is_saturation_over_dry_bucket():
    """By default the returned humidity is q_sat as before the branch, on dry land too, from the
    first call on; the opt-in "evaporation_efficiency" gives the mixed value."""
    results = {}
    for mode in ("saturation", "evaporation_efficiency"):
        state, sea, land, ice = earth_state()
        state.pop("surface_evaporation_efficiency", None)
        dry = land & (values(state[SOIL]) < 0.75 * 0.15)
        assert dry.any()
        surface = CoupledSurface([
            Surface(Recorder(), "sea"),
            Surface(BucketHydrology(), "land", fluxes="model"),
            Surface(Recorder(), "land_ice"),
        ], surface_humidity=mode)
        state.update(surface.prime(state, recompute=True))
        advance(state, surface)                 # beta < 1 is in the state from here on
        q_sat = values(SurfaceSpecificHumidity()(state)[QS])
        q_air = values(state["specific_humidity"])[0]
        beta = values(state["surface_evaporation_efficiency"])
        out = advance(state, surface)
        results[mode] = values(out[QS])
        if mode == "saturation":
            np.testing.assert_array_equal(results[mode], q_sat)
        else:
            np.testing.assert_allclose(results[mode][dry],
                                       beta[dry] * q_sat[dry] + (1 - beta[dry]) * q_air[dry],
                                       rtol=1e-12)
    assert np.any(results["saturation"] != results["evaporation_efficiency"])


def test_surface_humidity_keyword_is_validated():
    with pytest.raises(ValueError, match="surface_humidity"):
        CoupledSurface([Surface(Recorder(), "sea")], surface_humidity="beta")
