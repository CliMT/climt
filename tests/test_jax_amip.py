"""The JAX AMIP driver, examples/amip/run.py, on a T10 grid with synthetic boundary data.

``build_amip`` sets global constants; conftest's fixture restores them.
"""
from datetime import datetime, timedelta
import json
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

jax = pytest.importorskip("jax")
pytest.importorskip("gfs_dynamical_core")
jax.config.update("jax_enable_x64", True)

import climt  # noqa: E402
from examples.amip import run as amip  # noqa: E402

pytestmark = pytest.mark.jax

NX, NY, NZ = 21, 11, 10     # T10
DT = 10                     # minutes
ICE_LEVELS = 2000     # thinner layers than the model default matter: see LandIceSurface
_LAT = np.linspace(-90.0, 90.0, 37)
_LON = np.arange(0.0, 360.0, 5.0)


def _sst():
    lat = np.radians(_LAT)[None, :, None]
    month = np.arange(12)[:, None, None]
    sst = 271.0 + 28.0 * np.cos(lat) ** 2 + 2.0 * np.sin(2 * np.pi * month / 12) * np.sin(lat)
    return xr.Dataset({"tos": (("time", "lat", "lon"), np.repeat(sst, _LON.size, axis=2),
                               {"units": "K"})},
                      coords={"lat": _LAT, "lon": _LON})


def _land_mask():
    """A continent with a mountain, and a polar ice sheet, all on the sea."""
    lon, lat = np.meshgrid(_LON, _LAT)
    code = np.zeros(lat.shape, dtype=int)
    code[(np.abs(lat - 30.0) < 30.0) & (lon > 40.0) & (lon < 160.0)] = 1
    code[lat < -65.0] = 2
    mountain = 30000.0 * np.exp(-(((lat - 30.0) / 15.0) ** 2 + ((lon - 90.0) / 20.0) ** 2))
    mountain[code == 0] = 0.0
    mask = xr.Dataset({"area_type_code": (("lat", "lon"), code)},
                      coords={"lat": _LAT, "lon": _LON})
    topography = xr.Dataset({"surface_geopotential": (("lat", "lon"), mountain),
                             "land_ice_thickness": (("lat", "lon"), np.where(code == 2, 1000.0, 0.0))},
                            coords={"lat": _LAT, "lon": _LON})
    return climt.LandMask(mask_dataset=mask, topography_dataset=topography)


def _build(start=datetime(2000, 1, 1), **kwargs):
    return amip.build_amip(nx=NX, ny=NY, nz=NZ, dt_minutes=DT, sst=_sst(), land_mask=_land_mask(),
                           start=start, land_ice_levels=ICE_LEVELS, **kwargs)


def _setup(start=datetime(2000, 1, 1)):
    return amip.make_setup(nx=NX, ny=NY, nz=NZ, sst=_sst(), land_mask=_land_mask(), start=start,
                           land_ice_levels=ICE_LEVELS)


@pytest.fixture(autouse=True)
def humid_start(monkeypatch):
    """A moister start than the driver's 1 g/kg, so the first hours have clouds."""
    from examples.amip import settings

    monkeypatch.setattr(settings, "INITIAL_SPECIFIC_HUMIDITY", 0.008)


def test_all_three_surfaces_are_present():
    model, state = _build()
    area = state["area_type"].values.astype(str)
    assert {"sea", "land", "land_ice"} == set(np.unique(area))


def test_one_step_matches_the_sympl_path(monkeypatch):
    from examples.amip import settings
    from gfs_dynamical_core.component_jax import GFSDynamicsJAX

    # near saturation at the bottom, so the first step has clouds and rain
    monkeypatch.setattr(settings, "INITIAL_SPECIFIC_HUMIDITY", 0.015)

    model, _ = _build()
    setup = _setup()
    state = setup.state
    dt = timedelta(minutes=DT)
    # The NumPy path of CorkShortwaveRadiation scales the table's float32 solar source
    # by the distance factor in float32 (up to 8e-8 relative); the compiled path works
    # in float64. Give the reference the float64 source, so that nothing else hides there.
    shortwave = setup.tendencies[0].component
    assert shortwave._solar_source.dtype == np.float32
    shortwave._solar_source = shortwave._solar_source.astype(np.float64)
    for component in setup.diagnostics:
        state.update(component(state))
    dycore = GFSDynamicsJAX(setup.tendencies, **amip.DYCORE_OPTIONS)
    diagnostics, new_state = dycore(state, dt)
    state.update(new_state)
    state.update(diagnostics)
    state["time"] += dt
    state.update(setup.surface(state))

    model.run(1, outputs=["surface_temperature"])
    assert model.time == state["time"]
    only_compiled = sorted(set(model.state) - set(state))
    only_sympl = sorted(set(state) - set(model.state) - {"time"})
    # unused defaults of get_default_state, and the string area_type, which is static
    assert only_sympl == [
        "aerosol_asymmetry_parameter", "aerosol_optical_depth_at_55_micron", "area_type",
        "cloud_forward_scattering_fraction", "height_on_ice_interface_levels",
        "height_on_soil_interface_levels", "longwave_optical_thickness_due_to_aerosol",
        "shortwave_optical_thickness_due_to_aerosol",
        "single_scattering_albedo_due_to_aerosol"]
    # a field the compiled model has and the sympl state lacks would go unchecked
    # the coupler's checks, which the sympl CoupledSurface holds as attributes, not fields
    surfaces = ("land", "land_ice", "sea")
    assert only_compiled == ["interface_residual"] + [f"surface_energy_closure_{n}"
                                                      for n in surfaces]
    assert abs(float(model.state["interface_residual"])) < 1e-9
    assert abs(setup.surface.interface_residual) < 1e-9
    assert "surface_air_pressure" in model.state
    compared = 0
    for name in sorted(set(model.state) & set(state)):
        spec = model.specs[name]
        ref = np.asarray(state[name].to_units(spec.units).transpose(*spec.dims).values)
        # atol from the field's own size, for its near-zero points
        np.testing.assert_allclose(np.asarray(model.state[name]), ref, rtol=1e-8,
                                   atol=1e-10 * np.abs(ref).max(), err_msg=name)
        compared += 1
    assert compared > 60
    # the step did something: it rained, the clouds are there and the sun shone
    assert np.asarray(model.state["cloud_area_fraction_in_atmosphere_layer"]).max() > 0.0
    assert np.asarray(model.state["downwelling_shortwave_flux_in_air"]).max() > 100.0
    assert np.abs(np.asarray(model.state["surface_upward_latent_heat_flux"])).max() > 0.0
    assert np.asarray(model.state["shortwave_optical_thickness_due_to_cloud"]).max() > 0.0
    assert np.asarray(model.state["stratiform_precipitation_rate"]).max() > 0.0


def test_six_hours_are_finite_and_sst_is_prescribed():
    model, state = _build()
    model.run(36, outputs=["surface_temperature"])
    for name, value in model.state.items():
        if np.issubdtype(value.dtype, np.floating) and not name.startswith(
                ("interface_residual", "surface_energy_closure")):
            assert np.all(np.isfinite(np.asarray(value))), name
    sea = state["area_type"].values.astype(str) == "sea"
    data = climt.DataOcean(sst_dataset=_sst())(
        {**state, "time": datetime(2000, 1, 1, 6)})["sea_surface_temperature"].values
    np.testing.assert_allclose(np.asarray(model.state["surface_temperature"])[sea], data[sea],
                               rtol=0, atol=1e-10)
    # the clouds reach the radiation
    assert np.asarray(model.state["shortwave_optical_thickness_due_to_cloud"]).max() > 0.0


def test_shortwave_takes_the_earth_sun_distance_once():
    model, _ = _build()
    model.run(1, outputs=["surface_temperature"])
    factor = float(model.state["flux_adjustment_for_earth_sun_distance"])
    assert factor > 1.03                                        # early January
    np.testing.assert_allclose(
        np.asarray(model.state["downwelling_shortwave_flux_in_air"])[-1],
        1361.0 * factor * np.cos(np.asarray(model.state["solar_zenith_angle"])),
        rtol=1e-6, atol=1e-9)


def test_the_atmosphere_has_the_reference_mass():
    model, state = _build()
    weights = np.polynomial.legendre.leggauss(NY)[1]

    def mean(ps):
        return np.average(np.asarray(ps).reshape(NY, NX).mean(axis=1), weights=weights)

    np.testing.assert_allclose(mean(state["surface_air_pressure"].values), 98500.0, rtol=1e-12)
    model.run(36, outputs=["surface_temperature"])
    np.testing.assert_allclose(mean(model.state["surface_air_pressure"]), 98500.0, rtol=2e-3)


def test_surface_and_boundary_layer_exchange_the_same_flux():
    model, state = _build()
    for _ in range(12):
        model.run(1, outputs=["surface_temperature"])
        assert abs(float(model.state["interface_residual"])) < 1e-9
    latent = np.asarray(model.state["surface_upward_latent_heat_flux"])
    area = state["area_type"].values.astype(str)
    for surface in ("sea", "land", "land_ice"):
        assert np.abs(latent[area == surface]).max() > 0.0, surface


def test_restart_is_bit_for_bit(tmp_path):
    start = datetime(2000, 1, 31, 23, 0)
    stop = start + timedelta(hours=1, minutes=30)      # between hourly radiation calls
    end = start + timedelta(hours=3)

    def plan(root, resume=None):
        return amip.make_plan(tmp_path / root, checkpoint_every=timedelta(minutes=30),
                              resume=resume)

    whole, _ = _build(start=start)
    whole.run_until(end, outputs=plan("whole"))

    first, _ = _build(start=start)
    first.run_until(stop, outputs=plan("parts"))
    assert np.asarray(first.state["cloud_area_fraction_in_atmosphere_layer"]).max() > 0.0
    second, _ = _build(start=start)
    second.run_until(end, outputs=plan("parts", resume="latest"))

    assert second.time == whole.time == end
    for name, value in whole.state.items():
        np.testing.assert_array_equal(np.asarray(second.state[name]), np.asarray(value),
                                      err_msg=name)


def test_topography_is_filtered_once():
    """The gradient the dynamics use is that of the field filtered once, at their truncation."""
    import jax.numpy as jnp
    from gfs_dynamical_core.jax.transforms import s2_forward, s2_inverse
    from gfs_dynamical_core.topography import hoskins_filter

    raw = _land_mask()(climt.get_default_state([climt.KeplerInstellation()],
                                               grid_state=climt.get_grid(nx=NX, ny=NY)))
    raw = raw["surface_geopotential"].values.reshape(NY, NX)
    model, state = _build()
    config = model._gfs_setup.trans_config
    once = hoskins_filter(raw, config.truncation, 0.1)
    assert np.abs(once - raw).max() > 100.0          # the filter does something here
    np.testing.assert_allclose(state["surface_geopotential"].values.reshape(NY, NX), once,
                               rtol=1e-12, atol=1e-9)

    lm = s2_forward(jnp.asarray(once), config.L, config.sampling)
    degree = jnp.arange(config.L)
    spin1 = s2_inverse(-jnp.sqrt(degree * (degree + 1))[:, None] * lm, config.L,
                       config.sampling, spin=1)
    radius = model._gfs_setup.dyn_config.radius
    for got, expected in zip(model._gfs_setup.phis_grads,
                             (spin1.imag / radius, -spin1.real / radius)):
        scale = float(jnp.abs(expected).max())
        np.testing.assert_allclose(np.asarray(got), np.asarray(expected), rtol=0,
                                   atol=1e-10 * scale)


def test_land_ice_height_is_checked():
    from examples.amip.run import check_land_ice_height

    setup = _setup()
    land_ice = setup.surface.surfaces[2].model
    setup.state["land_ice_thickness"].values[:] = 2000.0
    with pytest.raises(ValueError, match="maximum"):
        check_land_ice_height(setup.state, land_ice)


def test_numba_backend_is_refused():
    with pytest.raises(ValueError, match="build_gcm"):
        _build(backend="numba")


def test_attributes_of_a_run_without_output_are_rewritten(tmp_path):
    """A run that died before any output must not leave its settings to the next one."""
    from examples.amip.run import _write_attributes

    run_dir = tmp_path / "amip"
    saved = run_dir / "attributes.json"
    _write_attributes(run_dir, {"qcl_val": 0.07}, resume=False)
    _write_attributes(run_dir, {"qcl_val": 0.10}, resume=False)
    assert json.loads(saved.read_text()) == {"qcl_val": 0.10}
    _write_attributes(run_dir, {"qcl_val": 0.10}, resume=True)


def test_command_line_writes_and_resumes(tmp_path, capsys):
    arguments = ["--years", str(1 / 365), "--nx", str(NX), "--ny", str(NY), "--nz", str(NZ),
                 "--land-ice-levels", str(ICE_LEVELS), "--out", str(tmp_path)]
    run_dir = amip.main(arguments)
    capsys.readouterr()
    attributes = Path(run_dir) / "attributes.json"
    recorded = attributes.read_text()
    with pytest.raises(ValueError):         # the store holds output, and no --resume
        amip.main(arguments + ["--qcl-val", "0.1"])
    assert attributes.read_text() == recorded
    amip.main(arguments[:1] + [str(2 / 365)] + arguments[2:] + ["--resume"])
    assert "continuing from 2000-01-02" in capsys.readouterr().out
    means = climt.io.open_run(run_dir)["time_mean_1d_global_mean"]
    assert means.sizes["time"] == 2
    assert np.isfinite(means["toa_outgoing_longwave_flux"].values).all()
    with pytest.raises(ValueError, match="qcl_val"):
        amip.main(arguments + ["--resume", "--qcl-val", "0.1"])


def test_amip_with_second_best_runs():
    """Six steps: finite, the soil's water within its pores, and it closes."""
    model, state = _build(land="second-best", soil_levels=8)
    assert model.specs["soil_temperature"].dims == ("soil_interface_levels", "lat", "lon")
    land = state["area_type"].values.astype(str) == "land"
    liquid = np.array(model.state["soil_liquid_water_content"])[:, land]
    np.testing.assert_array_equal(liquid, 0.3)          # half of clay's porosity
    np.testing.assert_array_equal(np.asarray(model.state["soil_temperature"])[:, land], 288.0)
    # the AMIP's own albedo of land, not that of bare soil
    np.testing.assert_array_equal(np.asarray(model.state["surface_albedo_for_direct_shortwave"])[land], 0.2)
    names = ("soil_liquid_water_content", "soil_ice_content")
    for _ in range(6):
        before = sum(np.array(model.state[name])[:, land].sum(axis=0) for name in names)
        model.run(1, outputs=["surface_temperature"])
        now = {name: np.asarray(model.state[name])[..., land] for name in names + (
            "convective_precipitation_rate", "stratiform_precipitation_rate", "evaporation_rate", "runoff_rate",
            "subsurface_runoff_rate", "surface_temperature", "surface_upward_latent_heat_flux")}
        for name, value in now.items():
            assert np.isfinite(value).all(), name
        assert now[names[0]].min() >= 0 and (now[names[0]] + now[names[1]]).max() <= 0.6
        rain = (now["convective_precipitation_rate"] / 86.4e6          # mm/day, as the registry has it
                + now["stratiform_precipitation_rate"])
        assert model.specs["convective_precipitation_rate"].units == "mm day^-1"
        out = now["evaporation_rate"] + now["runoff_rate"] + now["subsurface_runoff_rate"]
        np.testing.assert_allclose((sum(now[name].sum(axis=0) for name in names) - before) * 2.0 / 7.0,
                                   (rain - out) * DT * 60.0, rtol=0, atol=1e-12)
        assert abs(float(model.state["interface_residual"])) < 1e-9
    assert now["evaporation_rate"].max() > 0.0
    for name in ("air_temperature", "eastward_wind", "specific_humidity"):
        assert np.isfinite(np.asarray(model.state[name])).all(), name


def test_bucket_is_still_the_default():
    assert type(_setup().surface.surfaces[1].model) is climt.BucketHydrology
    land = amip.make_setup(nx=NX, ny=NY, nz=NZ, sst=_sst(), land_mask=_land_mask(), land_ice_levels=ICE_LEVELS,
                           land="second-best").surface.surfaces[1]
    assert type(land.model) is climt.SecondBEST and land.fluxes == "model"
    with pytest.raises(ValueError, match="bucket.*second-best.*'swamp'"):
        _build(land="swamp")


def test_land_choice_is_recorded_in_attributes(tmp_path, monkeypatch):
    """And a run from before the choice existed is one with the bucket."""
    recorded = {}

    class Stop(Exception):
        pass

    def stop(*args, **kwargs):
        raise Stop

    monkeypatch.setattr(amip, "build_amip", lambda **kwargs: recorded.update(kwargs) or (None, None))
    monkeypatch.setattr(amip, "make_plan", stop)
    with pytest.raises(Stop):
        amip.main(["--out", str(tmp_path / "soil"), "--land", "second-best", "--soil-levels", "12"])
    assert (recorded["land"], recorded["soil_levels"]) == ("second-best", 12)
    saved = json.loads((tmp_path / "soil" / "amip_nz28" / "attributes.json").read_text())
    assert (saved["land"], saved["soil_levels"]) == ("second-best", 12)

    with pytest.raises(Stop):
        amip.main(["--out", str(tmp_path / "bucket")])
    path = tmp_path / "bucket" / "amip_nz28" / "attributes.json"
    saved = json.loads(path.read_text())
    assert (saved["land"], saved["soil_levels"]) == ("bucket", None)
    del saved["land"], saved["soil_levels"]
    path.write_text(json.dumps(saved))
    with pytest.raises(Stop):
        amip.main(["--out", str(tmp_path / "bucket"), "--resume"])
    with pytest.raises(ValueError, match="land='bucket'"):
        amip.main(["--out", str(tmp_path / "bucket"), "--resume", "--land", "second-best"])


def test_water_budget_of_the_soil_closes_from_the_written_output(tmp_path):
    """Three days over the end of a month. The day's change of the water in the soil, over land, is the day's mean rain
    less evaporation and runoff; and so in every column over the days of January."""
    run_dir = amip.run(3 / 365, nx=NX, ny=NY, nz=NZ, land_ice_levels=ICE_LEVELS, out=str(tmp_path),
                       start=datetime(2000, 1, 30), land="second-best", soil_levels=8)
    written = climt.io.open_run(run_dir)

    def gained(means):
        rain = means["convective_precipitation_rate"] / 86.4e6 + means["stratiform_precipitation_rate"]
        assert means["convective_precipitation_rate"].attrs["units"] == "mm day^-1"
        assert float(rain.max()) > 1e-10 and float(means["evaporation_rate"].max()) > 1e-9        # m/s
        return rain - means["evaporation_rate"] - means["runoff_rate"] - means["subsurface_runoff_rate"]

    means, ends = written["time_mean_1d_land_mean"], written["end_of_1d_land_mean"]
    assert means.sizes["time"] == ends.sizes["time"] == 3
    half_full = 0.5 * 0.6 * 8 * 2.0 / 7.0           # m, clay
    store = np.concatenate([[half_full], ends["soil_water_storage"].values])
    np.testing.assert_allclose(np.diff(store), gained(means).values * 86400.0, rtol=0, atol=1e-13)
    # the means are over land: water, temperature and a flux that is not 0 on the sea
    for name in ("soil_liquid_water_content", "soil_ice_content", "soil_temperature"):
        assert means[name].dims == ("time", "soil_interface_levels") and np.isfinite(means[name].values).all()
    np.testing.assert_allclose((means["soil_liquid_water_content"] + means["soil_ice_content"]).sum(
        "soil_interface_levels") * 2.0 / 7.0, means["soil_water_storage"], rtol=1e-12)

    month = written["time_mean_monthly"].isel(time=0)
    end = written["end_of_month"]["soil_water_storage"].isel(time=0)
    land = xr.open_dataset(Path(run_dir) / "geography.nc")["area_type"].values.astype(str) == "land"
    np.testing.assert_allclose(end.values[land] - half_full, gained(month).values[land] * 2 * 86400.0,
                               rtol=0, atol=1e-13)
    assert np.ptp(end.values[land]) > 1e-4
    assert {"soil_liquid_water_content", "soil_ice_content", "soil_temperature"} <= set(month.data_vars)


def test_output_of_a_run_with_the_bucket_has_no_soil(tmp_path):
    plans = [amip.make_plan(tmp_path, land=land) for land in amip.LANDS]
    default, bucket, soil = ([entry.signature() for entry in plan.outputs]
                             for plan in (amip.make_plan(tmp_path), *plans))
    assert default == bucket
    assert [entry[1] for entry in bucket] == ["time_mean_1d_global_mean", "time_mean_1d_zonal_mean",
                                              "time_mean_monthly"]
    assert "soil" not in str(bucket) and "runoff" not in str(bucket)
    assert soil[:2] == bucket[:2]
