"""CoupledSurface (one-line coupling of a surface Stepper) and MonthlyClimatology."""
import copy
from datetime import datetime, timedelta

import cftime
import numpy as np
import pytest
import sympl
import xarray as xr

import climt
from climt import CodronOcean, CoupledSurface, MonthlyClimatology, planet_day
from climt._components.codron_ocean.geometry import build_ocean_grid, to_model_order
from climt._components.coupled_surface import _boundary_at_or_after
from climt._components.data_ocean._sst_interpolation import _DAYS, mid_month_values
from climt._core.unyt_backend import UnytBackend, UnytStateContainer

# CodronOcean's rho and c are the registry's sea water; the floor is its freezing point.
RHO = sympl.get_constant("density_of_sea_water", "kg m^-3")
C = sympl.get_constant("heat_capacity_of_sea_water", "J kg^-1 K^-1")
H1, H2 = 50.0, 150.0
DT = timedelta(minutes=10)
HOUR = timedelta(hours=1)
FLOOR = sympl.get_constant("freezing_temperature_of_sea_water", "degK")
RAD = (
    "downwelling_shortwave_flux_in_air",
    "upwelling_shortwave_flux_in_air",
    "downwelling_longwave_flux_in_air",
    "upwelling_longwave_flux_in_air",
)
TURBULENT = ("surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux")
STRESS = ("surface_downward_eastward_stress", "surface_downward_northward_stress")


@pytest.fixture(autouse=True, params=["dataarray", "unyt"])
def backend(request):
    saved = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend() if request.param == "dataarray"
                      else UnytBackend())
    yield request.param
    sympl.set_backend(saved)


def _container(values, dims, units):
    if isinstance(sympl.get_backend(), UnytBackend):
        return UnytStateContainer(np.array(values, dtype=float), dims=dims,
                                  attrs={"units": units})
    return sympl.DataArray(np.array(values, dtype=float), dims=dims, attrs={"units": units})


def values(quantity):
    return np.asarray(quantity.values)


def atmosphere_state(nx=32, ny=16, component=None):
    """A default ocean state plus the atmosphere's surface fluxes and stresses (all 0)."""
    grid = climt.get_grid(nx=nx, ny=ny, nz=10)
    state = climt.get_default_state([component or CodronOcean()], grid_state=grid)
    fluxes = climt.get_default_state([climt.SlabSurface()], grid_state=grid)
    for name in RAD + TURBULENT:
        state[name] = fluxes[name]
    ref = state["surface_temperature"]
    for name in STRESS:
        state[name] = _container(np.zeros(ref.shape), list(ref.dims), "N m^-2")
    return state


def masks(state):
    lat = values(state["latitude"])
    lon = values(state["longitude"])
    land = (lon >= 90.0) & (lon < 180.0) & (np.abs(lat) < 40.0)
    land_ice = lat < -65.0
    return land, land_ice, ~land & ~land_ice


def set_areas(state, land, land_ice):
    area = state["area_type"].values
    area[...] = np.where(land, b"land", np.where(land_ice, b"land_ice", b"sea")).astype(area.dtype)


def set_forcing(state, flux, taux=0.0, tauy=0.0, turbulent=0.0):
    """Net downward flux ``flux`` as downwelling shortwave at every interface."""
    for name in RAD:
        arr = state[name]
        view = np.moveaxis(arr.values, list(arr.dims).index("interface_levels"), 0)
        view[...] = flux if name == RAD[0] else 0.0
    for name in TURBULENT:
        state[name].values[...] = turbulent
    state[STRESS[0]].values[...] = taux
    state[STRESS[1]].values[...] = tauy


def advance(state, ocean, update=True):
    state["time"] = state["time"] + DT
    out = ocean(state)
    if update:
        state.update(out)
    return out


class StubSurface(sympl.Stepper):
    """Records the flux it is stepped with and warms every cell by 1 K."""

    input_properties = {
        "area_type": {"dims": ["lat", "lon"], "units": "dimensionless"},
        "surface_temperature": {"dims": ["lat", "lon"], "units": "degK"},
        "surface_net_downward_heat_flux": {"dims": ["lat", "lon"], "units": "W m^-2"},
    }
    output_properties = {
        "surface_temperature": {"dims": ["lat", "lon"], "units": "degK"},
    }
    diagnostic_properties = {
        "stub_flux_seen": {"dims": ["lat", "lon"], "units": "W m^-2"},
    }

    def __init__(self, **kwargs):
        self.seen = []
        super(StubSurface, self).__init__(**kwargs)

    def array_call(self, state, timestep):
        flux = np.array(state["surface_net_downward_heat_flux"])
        self.seen.append(flux)
        return ({"stub_flux_seen": flux},
                {"surface_temperature": state["surface_temperature"] + 1.0})


def slab(**kwargs):
    return CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False,
                       convective_adjustment=False, **kwargs)


def write_climatology(path, state, monthly, name="q", units="W m^-2"):
    lat = values(state["latitude"])[:, 0]
    lon = values(state["longitude"])[0, :]
    ds = xr.Dataset({name: (("month", "lat", "lon"), monthly)},
                    coords={"month": np.arange(1, 13), "lat": lat, "lon": lon})
    ds[name].attrs["units"] = units
    ds.to_netcdf(path)
    return str(path)


# --- CoupledSurface ------------------------------------------------------------


def test_mean_forcing_over_interval():
    stub = StubSurface()
    state = atmosphere_state(component=stub)
    land, land_ice, sea = masks(state)
    set_areas(state, land, land_ice)
    ocean = CoupledSurface(stub, interval=HOUR)
    for k in range(1, 7):
        set_forcing(state, float(k))
        advance(state, ocean)
        assert len(stub.seen) == (1 if k == 6 else 0)
    assert np.all(stub.seen[0][sea] == 3.5)
    # The wrapper hands the component 0 off its area type.
    assert np.all(stub.seen[0][~sea] == 0.0)


def test_returns_last_values_between_steps():
    stub = StubSurface()
    state = atmosphere_state(component=stub)
    state["surface_temperature"].values[...] = 280.0
    ocean = CoupledSurface(stub, interval=HOUR)
    for k in range(1, 6):
        set_forcing(state, 10.0)
        out = advance(state, ocean)
        np.testing.assert_array_equal(values(out["surface_temperature"]), 280.0)
    set_forcing(state, 10.0)
    out = advance(state, ocean)
    np.testing.assert_array_equal(values(out["surface_temperature"]), 281.0)
    # Between steps the last outputs come back even if the driver dropped them,
    # and changing a returned array does not change what the wrapper holds.
    out["surface_temperature"].values[...] = -1.0
    state["surface_temperature"].values[...] = 280.0
    out = advance(state, ocean, update=False)
    np.testing.assert_array_equal(values(out["surface_temperature"]), 281.0)
    assert len(stub.seen) == 1


def _run_other_cells(state, stub, sea):
    ocean = CoupledSurface(stub, interval=HOUR)
    returned = []
    for k in range(1, 8):
        set_forcing(state, float(k))
        before = {name: values(state[name]).copy() for name in state
                  if name != "time"}
        state["time"] = state["time"] + DT
        out = ocean(state)
        for name, quantity in out.items():
            new = values(quantity)
            if name in before:
                assert np.array_equal(new[~sea], before[name][~sea], equal_nan=True), name
                assert not np.shares_memory(new, values(state[name])), name
            else:
                assert np.all(new[~sea] == 0.0), name
            for old in returned:
                assert not np.shares_memory(new, old), name
        returned.extend(values(q) for q in out.values())
        state.update(out)
    return out


def test_other_cells_untouched():
    stub = StubSurface()
    state = atmosphere_state(component=stub)
    land, land_ice, sea = masks(state)
    set_areas(state, land, land_ice)
    ts = state["surface_temperature"].values
    ts[...] = 290.0
    ts[land] = np.nan
    ts[land_ice] = 250.0
    out = _run_other_cells(state, stub, sea)
    assert len(stub.seen) == 1
    t = values(out["surface_temperature"])
    assert np.all(np.isnan(t[land])) and np.all(t[land_ice] == 250.0)
    assert np.all(t[sea] == 291.0)


def test_first_call_without_fluxes_does_not_step():
    stub = StubSurface()
    state = atmosphere_state(component=stub)        # all fluxes exactly 0
    ts = values(state["surface_temperature"]).copy()
    ocean = CoupledSurface(stub, interval=HOUR)
    for _ in range(7):
        out = advance(state, ocean)
    assert stub.seen == []
    assert ocean.state_on_boundary()
    np.testing.assert_array_equal(values(out["surface_temperature"]), ts)


def test_missing_forcing_field_does_not_step():
    stub = StubSurface()
    state = atmosphere_state(component=stub)
    set_forcing(state, 50.0)
    del state["surface_downward_northward_stress"]
    ocean = CoupledSurface(stub, interval=HOUR)
    for _ in range(7):
        advance(state, ocean)
    assert stub.seen == []
    assert ocean.state_on_boundary()


def _codron_state(ocean_component):
    state = atmosphere_state(component=ocean_component)
    land, land_ice, sea = masks(state)
    set_areas(state, land, land_ice)
    lat = values(state["latitude"])
    ts = np.where(np.abs(lat) > 60.0, FLOOR + 0.002, 300.0 - 0.4 * np.abs(lat))
    state["surface_temperature"].values[...] = np.where(land_ice, 250.0, ts)
    state["deep_ocean_temperature"].values[...] = np.maximum(ts - 1.0, 271.0)
    return state, sea


def _codron_forcing(state, k):
    lat = values(state["latitude"])
    flux = np.where(np.abs(lat) > 60.0, -600.0, 150.0 * np.cos(np.radians(lat)) - 50.0)
    set_forcing(state, flux + 3.0 * k, taux=-0.1 * np.cos(np.radians(3 * lat)),
                tauy=0.02 * np.sin(np.radians(lat)))


def test_energy_closure_codron():
    ocean_component = CodronOcean(minimum_temperature=FLOOR)
    state, sea = _codron_state(ocean_component)
    grid = build_ocean_grid(values(state["latitude"]), values(state["longitude"]),
                            np.asarray(values(state["area_type"])).astype(str),
                            sympl.get_constant("planetary_radius", "m"),
                            sympl.get_constant("planetary_rotation_rate", "s^-1"))
    area = to_model_order(grid.area, grid)

    def heat(s):
        t1, t2 = values(s["surface_temperature"]), values(s["deep_ocean_temperature"])
        return RHO * C * np.sum((area * (H1 * t1 + H2 * t2))[sea])

    heat0 = heat(state)
    ocean = CoupledSurface(ocean_component, interval=HOUR)
    supplied = 0.0
    floor_seen = 0.0
    for k in range(1, 13):
        _codron_forcing(state, k)
        out = advance(state, ocean)
        if k % 6 == 0:
            flux = values(out["surface_net_downward_heat_flux"])
            floor = values(out["ocean_freezing_floor_heat_flux"])
            supplied += 3600.0 * np.sum((area * (flux + floor))[sea])
            floor_seen = max(floor_seen, floor[sea].max())
    assert floor_seen > 0.0, "the freezing floor must bind somewhere"
    change = heat(state) - heat0
    # The heat contents are ~1e6 times their change, so rtol 1e-12 on the change
    # is below round-off. Bound the mismatch by 4 ulp of every cell's heat.
    t1, t2 = values(state["surface_temperature"]), values(state["deep_ocean_temperature"])
    roundoff = 4 * np.finfo(float).eps * RHO * C * np.sum(
        (area * (H1 * np.abs(t1) + H2 * np.abs(t2)))[sea])
    assert abs(change) > 1e6 * roundoff
    np.testing.assert_allclose(change, supplied, rtol=0, atol=roundoff)


def test_restart_on_boundary_is_exact():
    def make():
        component = CodronOcean(minimum_temperature=FLOOR)
        state, _ = _codron_state(component)
        return component, state

    component, state = make()
    ocean = CoupledSurface(component, interval=HOUR)
    reference = []
    for k in range(1, 13):
        _codron_forcing(state, k)
        out = advance(state, ocean)
        if k > 6:
            reference.append({n: values(q).copy() for n, q in out.items()})

    component, state = make()
    ocean = CoupledSurface(component, interval=HOUR)
    for k in range(1, 7):
        _codron_forcing(state, k)
        advance(state, ocean)
        assert ocean.state_on_boundary() == (k == 6)
    restored = copy.deepcopy(state)
    ocean = CoupledSurface(CodronOcean(minimum_temperature=FLOOR), interval=HOUR)
    for k in range(7, 13):
        _codron_forcing(restored, k)
        out = advance(restored, ocean)
        expected = reference[k - 7]
        assert set(out) == set(expected)
        for name, quantity in out.items():
            np.testing.assert_array_equal(values(quantity), expected[name], err_msg=name)


def test_atmosphere_stress_is_not_overwritten():
    """The ocean is forced by the window mean of surface_downward_*_stress, the
    atmosphere's field of the same name; CoupledSurface must not return that mean."""
    component = CodronOcean(minimum_temperature=FLOOR)
    state, _ = _codron_state(component)
    ocean = CoupledSurface(component, interval=HOUR)
    for k in range(1, 8):
        _codron_forcing(state, k)
        given = {name: values(state[name]).copy() for name in STRESS}
        out = advance(state, ocean)
        for name in STRESS:
            assert name not in out
            np.testing.assert_array_equal(values(state[name]), given[name])


def test_returned_units_and_dims():
    stub = StubSurface()
    state = atmosphere_state(component=stub)
    state["surface_temperature"].values[...] = 280.0
    ocean = CoupledSurface(stub, interval=HOUR)
    for _ in range(6):
        set_forcing(state, 5.0)
        out = advance(state, ocean)
    backend = sympl.get_backend()

    def read(name, units):
        dims = list(out[name].dims)
        return backend.get_array(out[name], name, units, dims,
                                 dict(zip(dims, backend.get_shape(out[name]))))

    # A field in the state keeps its dims; a new one has the declared dims and units.
    assert tuple(out["surface_temperature"].dims) == tuple(state["surface_temperature"].dims)
    assert tuple(out["stub_flux_seen"].dims) == ("lat", "lon")
    np.testing.assert_allclose(read("surface_temperature", "degK"), 281.0)
    np.testing.assert_allclose(read("stub_flux_seen", "W m^-2"), 5.0)
    np.testing.assert_allclose(read("stub_flux_seen", "kW m^-2"), 0.005)


def test_skipped_boundary_raises():
    stub = StubSurface()
    state = atmosphere_state(component=stub)
    ocean = CoupledSurface(stub, interval=HOUR)
    set_forcing(state, 5.0)
    state["time"] = state["time"] + timedelta(minutes=25)
    ocean(state)
    state["time"] = state["time"] + timedelta(minutes=25)
    ocean(state)
    state["time"] = state["time"] + timedelta(minutes=25)
    with pytest.raises(ValueError, match="boundary"):
        ocean(state)


def test_constructor_checks():
    assert CoupledSurface(StubSurface(), interval=timedelta(hours=7)).interval == timedelta(hours=7)
    for bad in (timedelta(0), timedelta(hours=-1), 3600, "1h"):
        with pytest.raises(ValueError, match="positive timedelta"):
            CoupledSurface(StubSurface(), interval=bad)
    with pytest.raises(ValueError, match="not an input"):
        CoupledSurface(StubSurface(), prescribed={"no_such_input": object()})


@pytest.mark.parametrize("interval", [timedelta(minutes=30), timedelta(hours=1),
                                      timedelta(hours=3), timedelta(days=1)])
def test_day_divisor_boundaries_unchanged(interval):
    rng = np.random.default_rng(0)
    # 200 random times in 1990-2030 (including pre-epoch and exact boundaries)
    day_offsets = rng.integers(0, 40 * 365, size=200)
    sec_offsets = rng.integers(0, 86400, size=200)
    usec_offsets = np.where(rng.random(200) < 0.25, 0, rng.integers(0, 1_000_000, size=200))
    for cls in (datetime, cftime.DatetimeNoLeap):
        start = cls(1990, 1, 1)
        for d, s, us in zip(day_offsets, sec_offsets, usec_offsets):
            time = start + timedelta(days=int(d), seconds=int(s), microseconds=int(us))
            midnight = time.replace(hour=0, minute=0, second=0, microsecond=0)
            since = time - midnight
            n = since // interval
            if since % interval:
                n += 1
            expected = midnight + n * interval
            assert _boundary_at_or_after(time, interval) == expected


def test_boundary_at_or_after_arbitrary_interval_and_pre_epoch():
    interval = timedelta(hours=7)
    for cls in (datetime, cftime.DatetimeNoLeap):
        epoch = cls(2000, 1, 1)
        assert _boundary_at_or_after(epoch, interval) == epoch
        assert _boundary_at_or_after(epoch + timedelta(hours=7), interval) == epoch + timedelta(hours=7)
        assert _boundary_at_or_after(epoch + timedelta(hours=1), interval) == epoch + timedelta(hours=7)
        assert _boundary_at_or_after(epoch - timedelta(hours=7), interval) == epoch - timedelta(hours=7)
        assert _boundary_at_or_after(epoch - timedelta(hours=8), interval) == epoch - timedelta(hours=7)
        assert _boundary_at_or_after(epoch - timedelta(hours=1), interval) == epoch


def test_planet_day_interval_accepted():
    climt.load_atmospheric_properties("titan")
    try:
        interval = planet_day() / 24
        assert timedelta(days=1) % interval != timedelta(0)
        stub = StubSurface()
        state = atmosphere_state(component=stub)
        ocean = CoupledSurface(stub, interval=interval)
        dt = interval / 8
        for k in range(1, 9):
            set_forcing(state, 10.0)
            state["time"] = state["time"] + dt
            state.update(ocean(state))
            assert len(stub.seen) == (1 if k == 8 else 0)
        assert ocean.state_on_boundary()
    finally:
        climt.reset_atmospheric_properties()


def test_coupled_surface_call_with_cftime_noleap():
    stub = StubSurface()
    state = atmosphere_state(component=stub)
    state["time"] = cftime.DatetimeNoLeap(2001, 1, 1)
    land, land_ice, sea = masks(state)
    set_areas(state, land, land_ice)
    ocean = CoupledSurface(stub, interval=HOUR)
    for k in range(1, 7):
        set_forcing(state, float(k))
        advance(state, ocean)
        assert len(stub.seen) == (1 if k == 6 else 0)
    assert ocean.state_on_boundary()
    assert state["time"] == cftime.DatetimeNoLeap(2001, 1, 1, 1, 0)
    assert np.all(stub.seen[0][sea] == 3.5)
    assert np.all(stub.seen[0][~sea] == 0.0)


# --- prescribed fields ------------------------------------------------------------


def test_prescribed_field_reaches_component(tmp_path):
    component = slab(prescribed_heat_convergence=True)
    state = atmosphere_state(component=component)
    land, land_ice, sea = masks(state)
    set_areas(state, land, land_ice)
    state["surface_temperature"].values[...] = 290.0
    monthly = np.full((12,) + values(state["latitude"]).shape, 25.0)
    path = write_climatology(tmp_path / "q.nc", state, monthly)

    times = []

    class Recording(MonthlyClimatology):
        def __call__(self, time, state=None):
            times.append(time)
            return super(Recording, self).__call__(time, state)

    clim = Recording(path, "q", "ocean_heat_transport_convergence", "W m^-2")
    ocean = CoupledSurface(component, interval=HOUR,
                           prescribed={"ocean_heat_transport_convergence": clim})
    start = state["time"]
    for _ in range(6):
        set_forcing(state, 40.0)
        out = advance(state, ocean)
    dts = values(out["surface_temperature"]) - 290.0
    np.testing.assert_allclose(dts[sea], (40.0 + 25.0) * 3600.0 / (RHO * C * H1),
                               rtol=0, atol=1e-12)
    assert np.all(dts[~sea] == 0.0)
    assert times == [start + timedelta(minutes=30)]


@pytest.mark.parametrize("bad", [np.nan, 1e30])
def test_land_values_do_not_leak(tmp_path, bad):
    def run(bad_value):
        component = CodronOcean(minimum_temperature=FLOOR, prescribed_heat_convergence=True)
        state, sea = _codron_state(component)
        monthly = np.full((12,) + sea.shape, 25.0)
        if bad_value is not None:
            monthly[:, ~sea] = bad_value
        path = write_climatology(tmp_path / "q{}.nc".format(bad_value), state, monthly)
        clim = MonthlyClimatology(path, "q", "ocean_heat_transport_convergence", "W m^-2")
        ocean = CoupledSurface(component, interval=HOUR,
                               prescribed={"ocean_heat_transport_convergence": clim})
        for k in range(1, 7):
            _codron_forcing(state, k)
            if bad_value is not None:
                for name in RAD + TURBULENT + STRESS:
                    arr = state[name]
                    if "interface_levels" in arr.dims:
                        view = np.moveaxis(arr.values,
                                           list(arr.dims).index("interface_levels"), -1)
                        view[~sea] = bad_value
                    else:
                        arr.values[~sea] = bad_value
            out = advance(state, ocean)
        return out, sea

    clean, sea = run(None)
    dirty, _ = run(bad)
    for name in clean:
        a, b = values(clean[name]), values(dirty[name])
        assert np.all(np.isfinite(b[sea])), name
        np.testing.assert_array_equal(b[sea], a[sea], err_msg=name)
    for name in ("ocean_mixed_layer_heat_convergence", "ocean_freezing_floor_heat_flux",
                 "surface_net_downward_heat_flux"):
        assert np.all(values(dirty[name])[~sea] == 0.0), name


def test_non_finite_prescribed_on_sea_raises(tmp_path):
    component = slab(prescribed_heat_convergence=True)
    state = atmosphere_state(component=component)
    monthly = np.full((12,) + values(state["latitude"]).shape, 25.0)
    monthly[:, 3, 4] = np.nan
    path = write_climatology(tmp_path / "q.nc", state, monthly)
    clim = MonthlyClimatology(path, "q", "ocean_heat_transport_convergence", "W m^-2")
    ocean = CoupledSurface(component, interval=HOUR,
                           prescribed={"ocean_heat_transport_convergence": clim})
    with pytest.raises(ValueError, match="ocean_heat_transport_convergence"):
        for _ in range(6):
            set_forcing(state, 40.0)
            advance(state, ocean)


# --- MonthlyClimatology ------------------------------------------------------------


def _month_edges(year):
    edges = [datetime(year, m, 1) for m in range(1, 13)] + [datetime(year + 1, 1, 1)]
    return edges


def test_monthly_climatology_mean_preserving_and_wraps(tmp_path):
    state = atmosphere_state()
    lat = values(state["latitude"])
    rng = np.random.default_rng(3)
    month = np.arange(12)[:, None, None]
    monthly = (60.0 * np.cos(2 * np.pi * (month + 0.5) / 12 + np.radians(lat)[None])
               + rng.normal(0.0, 5.0, (12,) + lat.shape))
    path = write_climatology(tmp_path / "q.nc", state, monthly)
    clim = MonthlyClimatology(path, "q", "ocean_heat_transport_convergence", "W m^-2")
    clim.check_grid(state)

    # The interpolant is linear between a month edge and its mid-month, so the
    # trapezoid rule on (start, middle, end) is its exact monthly mean.
    edges = _month_edges(2001)
    means = []
    for m in range(12):
        start, end = edges[m], edges[m + 1]
        middle = start + (end - start) / 2
        a, b, c = clim(start), clim(middle), clim(end)
        means.append(0.25 * (a + 2.0 * b + c))
    np.testing.assert_allclose(np.array(means), monthly, rtol=1e-10, atol=1e-10)

    # The same means from an hourly series, which does not know where the kinks are.
    hourly = []
    for m in range(12):
        start, end = edges[m], edges[m + 1]
        n = int((end - start) / HOUR)
        hourly.append(np.mean([clim(start + (i + 0.5) * HOUR) for i in range(n)], axis=0))
    np.testing.assert_allclose(np.array(hourly), monthly, rtol=0, atol=1e-3)

    # Continuous across the year: one second either side of New Year.
    jump = np.abs(monthly[0] - monthly[11])
    before = clim(datetime(2001, 12, 31, 23, 59, 59))
    after = clim(datetime(2002, 1, 1, 0, 0, 0))
    assert np.all(np.abs(after - before) < 1e-3 * jump)


def test_calendar_solve_reduces_to_data_ocean_solve():
    means = 285.0 + np.random.default_rng(4).normal(0, 3, size=12)
    np.testing.assert_allclose(mid_month_values(means, month_lengths=np.full(12, 30.0)),
                               mid_month_values(means), rtol=1e-14)
    assert not np.allclose(mid_month_values(means, month_lengths=_DAYS),
                           mid_month_values(means), rtol=1e-6)


def test_monthly_climatology_rejects_wrong_grid(tmp_path):
    small = atmosphere_state(nx=16, ny=8)
    monthly = np.zeros((12,) + values(small["latitude"]).shape)
    path = write_climatology(tmp_path / "q.nc", small, monthly)
    clim = MonthlyClimatology(path, "q", "ocean_heat_transport_convergence", "W m^-2")
    big = atmosphere_state(nx=32, ny=16)
    with pytest.raises(ValueError, match="grid"):
        clim(big["time"], big)
    with pytest.raises(ValueError, match="grid"):
        CoupledSurface(slab(prescribed_heat_convergence=True),
                       prescribed={"ocean_heat_transport_convergence": clim})(big)


def test_monthly_climatology_converts_units(tmp_path):
    state = atmosphere_state(nx=16, ny=8)
    monthly = np.full((12,) + values(state["latitude"]).shape, 0.025)
    path = write_climatology(tmp_path / "q.nc", state, monthly, units="kW m^-2")
    clim = MonthlyClimatology(path, "q", "ocean_heat_transport_convergence", "W m^-2")
    np.testing.assert_allclose(clim(datetime(2001, 5, 3)), 25.0, rtol=1e-12)


def test_last_closure_codron_with_floor():
    ocean_component = CodronOcean(minimum_temperature=FLOOR)
    state, sea = _codron_state(ocean_component)
    ocean = CoupledSurface(ocean_component, interval=HOUR)
    assert ocean.last_closure is None
    floor_seen = 0.0
    closures = []
    for k in range(1, 13):
        _codron_forcing(state, k)
        out = advance(state, ocean)
        if k % 6 == 0:
            floor_seen = max(floor_seen, values(out["ocean_freezing_floor_heat_flux"])[sea].max())
            closures.append(ocean.last_closure)
    assert floor_seen > 0.0, "the freezing floor must bind somewhere"
    # One ulp of T ~ 300 K (5.7e-14 K) in both layers is rho c (H1 + H2) ulp / 3600 s
    # = 1.3e-8 W m-2: the closure scatters by ~3e-9 W m-2 as c moves by 1 J kg-1 K-1,
    # so the old 1e-9 held for c = 3994 by luck. Bound it by that round-off.
    assert all(c is not None and abs(c) <= 2e-8 for c in closures), closures


def test_last_closure_none_without_params():
    stub = StubSurface()
    state = atmosphere_state(component=stub)
    ocean = CoupledSurface(stub, interval=HOUR)
    for _ in range(6):
        set_forcing(state, 40.0)
        advance(state, ocean)
    assert ocean.last_closure is None


def test_monthly_climatology_float32_grid(tmp_path):
    state = atmosphere_state()
    lat = values(state["latitude"])[:, 0]
    lon = values(state["longitude"])[0, :]
    monthly = np.zeros((12,) + values(state["latitude"]).shape)
    for coords, ok in (((lat.astype(np.float32), lon.astype(np.float32)), True),
                       ((lat.astype(np.float32) + np.float32(0.5), lon.astype(np.float32)), False)):
        ds = xr.Dataset({"q": (("month", "lat", "lon"), monthly)},
                        coords={"month": np.arange(1, 13), "lat": coords[0], "lon": coords[1]})
        ds["q"].attrs["units"] = "W m^-2"
        clim = MonthlyClimatology(ds, "q", "ocean_heat_transport_convergence", "W m^-2")
        if ok:
            clim.check_grid(state)
        else:
            with pytest.raises(ValueError, match="grid"):
                clim.check_grid(state)


def test_last_closure_finite_with_nan_deep_on_land():
    ocean_component = CodronOcean(minimum_temperature=FLOOR)
    state, sea = _codron_state(ocean_component)
    state["deep_ocean_temperature"].values[...] = np.where(
        sea, state["deep_ocean_temperature"].values, np.nan)
    ocean = CoupledSurface(ocean_component, interval=HOUR)
    for k in range(1, 7):
        _codron_forcing(state, k)
        advance(state, ocean)
    assert np.isfinite(ocean.last_closure) and abs(ocean.last_closure) <= 1e-9
