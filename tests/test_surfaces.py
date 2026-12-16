"""CoupledSurface list form: every surface model of a run behind one call (spec §5.1-5.4, §6).

Surfaces here are stepped every call (``interval=None``); intervals, closure and
restart come in later tasks.
"""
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

from .test_coupled_surface import (C, DT, H1, RAD, RHO, STRESS, TURBULENT, StubSurface,
                                   _container, masks, set_areas, slab, values,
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
                                 values(state["air_temperature"])[0]))
    return {SH: fluxes["sensible_heat_flux"], LH: fluxes["latent_heat_flux"],
            EVAP: fluxes["evaporation_rate"], QS: qs}


def advance(state, surface):
    state["time"] = state["time"] + DT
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
    # The boundary layer's latent heat, so wet land matches the bulk formula exactly.
    latent_heat = sympl.get_constant("latent_heat_of_condensation", "J kg^-1")
    surface = CoupledSurface([
        Surface(Recorder(), "sea"),
        Surface(BucketHydrology(specific_latent_heat_of_water=latent_heat), "land",
                fluxes="model"),
        Surface(Recorder(), "land_ice"),
    ])
    state.update(surface.prime(state, recompute=True))
    bucket_diagnostics, _ = BucketHydrology(specific_latent_heat_of_water=latent_heat)(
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
    assert surface.last_closure == {"sea": None, "land": None}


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


def test_call_before_prime_raises():
    state, _, _, _ = earth_state()
    surface = CoupledSurface([Surface(Recorder(), n) for n in ("sea", "land", "land_ice")])
    state["time"] = state["time"] + DT
    with pytest.raises(ValueError, match="prime"):
        surface(state)


def test_time_not_advanced_raises():
    state, _, _, _ = earth_state()
    surface = CoupledSurface([Surface(Recorder(), n) for n in ("sea", "land", "land_ice")])
    state.update(surface.prime(state, recompute=True))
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
    with pytest.raises(ValueError, match="divide"):
        Surface(Recorder(), "sea", interval=timedelta(hours=5))
    with pytest.raises(ValueError, match="not an input"):
        Surface(Recorder(), "sea", prescribed={"no_such_input": object()})
    with pytest.raises(TypeError, match="Surface"):
        CoupledSurface([Recorder()])
    with pytest.raises(ValueError, match="at least one"):
        CoupledSurface([])
    with pytest.raises(NotImplementedError, match="interval"):
        CoupledSurface([Surface(Recorder(), "sea", interval=timedelta(hours=1))])
    with pytest.raises(NotImplementedError, match="over"):
        CoupledSurface([Surface(Recorder(), "sea", over="ocean")])
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    surface = CoupledSurface([Surface(Recorder(), np.ones((3, 3), bool), name="odd")])
    with pytest.raises(ValueError, match="odd"):
        surface.prime(state, recompute=True)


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

    clim = Recording(path, "q", "prescribed_ocean_heat_convergence", "W m^-2")
    surface = CoupledSurface([Surface(component, "sea", prescribed={
        "prescribed_ocean_heat_convergence": clim})])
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
        "prescribed_ocean_heat_convergence": {"dims": ["lat", "lon"], "units": "W m^-2"},
    }
    diagnostic_properties = {"surface_temperature": {"dims": ["lat", "lon"], "units": "degK"}}

    def array_call(self, state):
        return {"surface_temperature": 300.0 + state["prescribed_ocean_heat_convergence"]}


def test_prescribed_diagnostic_at_middle_of_step(tmp_path):
    state, sea, _, _ = earth_state(land=False, land_ice=False)
    path = write_climatology(tmp_path / "q.nc", state, np.full((12,) + sea.shape, 5.0))
    times = []

    class Recording(MonthlyClimatology):
        def __call__(self, time, state=None):
            times.append(time)
            return super(Recording, self).__call__(time, state)

    clim = Recording(path, "q", "prescribed_ocean_heat_convergence", "W m^-2")
    surface = CoupledSurface([Surface(PrescribedDiagnostic(), "sea", prescribed={
        "prescribed_ocean_heat_convergence": clim})])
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
