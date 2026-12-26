"""The two Earth AMIP drivers compute the same physics with CORK radiation.

``examples/simcloud_test/amip_runs.py --radiation cork`` (sympl, Fortran dynamics) is
compared with ``examples/amip/run.py`` (JAX), so whatever they share must be the same:
a difference between the runs is then the numerics and the coupling.
"""
from datetime import datetime, timedelta
import importlib.util
import os

import numpy as np
import pytest
import sympl
from sympl import DataArray, get_constant

import climt

pytest.importorskip("gfs_dynamical_core")
from examples.amip import physics, settings  # noqa: E402

NX, NY = 32, 16


@pytest.fixture(scope="module")
def driver():
    path = os.path.join(os.path.dirname(__file__), "..", "examples", "simcloud_test", "amip_runs.py")
    spec = importlib.util.spec_from_file_location("amip_runs_cork", path)
    module = importlib.util.module_from_spec(spec)
    environment = dict(os.environ)        # the driver sets the thread-count variables
    try:
        spec.loader.exec_module(module)
    finally:
        os.environ.clear()
        os.environ.update(environment)
    return module


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def unwrapped(component):
    """The component inside sympl's wrappers."""
    return getattr(component, "component", getattr(component, "_implicit", component))


def tendency_components(dycore):
    return dycore._tendency_component.component_list


def build(driver, radiation="cork", **options):
    driver.set_run_constants(radiation)
    return driver.build_components(
        NX, NY, radiation, options.pop("condensation", None),
        options.pop("convection_min_layer", settings.CONVECTION_MIN_LAYER),
        settings.DAMPED_LEVELS, settings.DAMPING_DAYS, **options)


def start_state(driver, dycore, boundary, tmp_path, humidity=0.012, radiation="cork"):
    driver.set_output_directory(str(tmp_path))
    surface = driver.build_surface(driver.build_ocean("data", driver.SST_PATH), radiation)
    state = driver.fresh_state(dycore, surface, boundary, NX, NY, "spectral",
                               mean_pressure=settings.REFERENCE_SURFACE_PRESSURE)
    driver.set_gases(state)
    if humidity is not None:      # humid enough for clouds and rain
        state["specific_humidity"].values[:] = humidity
        state["time"] = datetime(2000, 1, 1, 12)
    state.update(surface.prime(state, recompute=True))
    return state, surface


def test_physics_is_the_jax_drivers(driver):
    """The same components with the same settings, in the same two lists."""
    dycore, boundary = build(driver)
    diagnostics, tendencies = physics.make_physics(NX, NY, settings.SIMCLOUD_QCL_VAL)
    ours = boundary["diagnostics"], tendency_components(dycore)
    for mine, theirs in zip(ours, (diagnostics, tendencies)):
        assert [type(unwrapped(c)) for c in mine] == [type(unwrapped(c)) for c in theirs]
    radiation = {type(unwrapped(c)).__name__: c for c in tendency_components(dycore)}
    simcloud = next(c for c in boundary["diagnostics"] if isinstance(c, climt.SimCloud))
    assert simcloud.qcl_val == settings.SIMCLOUD_QCL_VAL
    assert driver.critical_humidity_of(simcloud) == settings.SIMCLOUD_CRITICAL_HUMIDITY
    rrtmg = driver.build_simcloud()                       # what an RRTMG run uses
    assert rrtmg.qcl_val == simcloud.qcl_val
    assert driver.critical_humidity_of(rrtmg) == driver.critical_humidity_of(simcloud)
    assert "CorkShortwaveRadiation" in radiation and "CorkLongwaveRadiation" in radiation


def test_constants_are_the_jax_drivers(driver):
    driver.set_run_constants("cork")
    assert get_constant("planetary_rotation_rate", "s^-1") == 7.292115e-05
    assert get_constant("stellar_irradiance", "W m^-2") == settings.SOLAR_CONSTANT


def test_same_radiation_from_the_same_state(driver, tmp_path):
    """Every flux and heating rate equal, bit for bit, with clouds in the column."""
    dycore, boundary = build(driver)
    state, _ = start_state(driver, dycore, boundary, tmp_path)
    reference = dict(state)
    diagnostics, tendencies = physics.make_physics(NX, NY, settings.SIMCLOUD_QCL_VAL)
    for mine, theirs in zip(boundary["diagnostics"], diagnostics):
        state.update(mine(state))
        reference.update(theirs(reference))
    assert state["cloud_area_fraction_in_atmosphere_layer"].values.max() > 0
    compared = 0
    for mine, theirs in zip(tendency_components(dycore), tendencies):
        if "Cork" not in type(unwrapped(mine)).__name__:
            continue
        for got, expected in zip(mine(state), theirs(reference)):
            for name, field in expected.items():
                if isinstance(field, DataArray):
                    np.testing.assert_array_equal(got[name].values, field.values, err_msg=name)
                    compared += 1
    assert compared >= 6


def test_one_step_has_the_seasonal_sunlight(driver, tmp_path):
    """CORK takes the Earth-Sun distance from the state, where RRTMG computes its own."""
    dycore, boundary = build(driver)
    state, surface = start_state(driver, dycore, boundary, tmp_path)
    before = state["solar_zenith_angle"].values.copy()
    state = driver.advance_one_step(state, dycore, boundary, surface)
    factor = float(state["flux_adjustment_for_earth_sun_distance"].values.flat[0])
    assert factor > 1.03                                        # early January
    zenith = state["solar_zenith_angle"].values
    assert np.any(zenith != before)
    np.testing.assert_allclose(state["downwelling_shortwave_flux_in_air"].values[-1],
                               settings.SOLAR_CONSTANT * factor * np.cos(zenith), rtol=1e-6, atol=1e-9)
    # the outputs hold the clouds, and no clear-sky fluxes, which CORK does not report
    fields = driver.daily_fields(state, state["surface_geopotential"].values)
    assert fields["cloud_cover_max_overlap"][0].max() > 0
    assert "toa_sw_up_clear" not in fields


@pytest.mark.parametrize("options", [
    dict(clouds="sundqvist"), dict(condensation="bolton"), dict(convection_min_layer=1)])
def test_options_the_jax_driver_lacks_are_refused(driver, options):
    with pytest.raises(ValueError, match="cork"):
        build(driver, **options)


def test_critical_humidity_is_refused(driver, monkeypatch):
    monkeypatch.setattr(driver, "SIMCLOUD_CRITICAL_HUMIDITY", {"linear_a_surf": 5.0})
    with pytest.raises(ValueError, match="cork"):
        build(driver)


def test_start_from_an_rrtmg_state(driver, tmp_path):
    """RRTMG's band fields have other sizes and its clear-sky fluxes would stay frozen."""
    dycore, boundary = build(driver)
    state, surface = start_state(driver, dycore, boundary, tmp_path)
    shape = state["surface_temperature"].shape
    bands = state["surface_longwave_emissivity"].sizes["num_longwave_bands"]
    state["surface_longwave_emissivity"] = DataArray(
        np.ones((bands + 2,) + shape), dims=("num_longwave_bands", "lat", "lon"),
        attrs={"units": "dimensionless"})
    clear = "upwelling_shortwave_flux_in_air_assuming_clear_sky"
    state[clear] = state["air_pressure_on_interface_levels"].copy()
    del state["flux_adjustment_for_earth_sun_distance"]
    driver.fit_state_to_cork(state, dycore, boundary, NX, NY)
    assert clear not in state
    assert state["surface_longwave_emissivity"].sizes["num_longwave_bands"] == bands
    np.testing.assert_array_equal(state["surface_longwave_emissivity"].values, 1.0)
    temperature = state["air_temperature"].values.copy()
    state = driver.advance_one_step(state, dycore, boundary, surface)
    assert np.all(np.isfinite(state["air_temperature"].values))
    assert np.abs(state["air_temperature"].values - temperature).max() < 20.0


def test_same_start_state(driver, tmp_path):
    pytest.importorskip("jax")
    from examples.amip import run

    dycore, boundary = build(driver)
    state, _ = start_state(driver, dycore, boundary, tmp_path, humidity=None)
    reference = run.make_setup(nx=NX, ny=NY).state
    # the Fortran dynamics' own prognostic fields, which the JAX dynamics do not read
    assert set(state) - set(reference) == {"atmosphere_relative_vorticity", "divergence_of_wind"}
    assert set(reference) <= set(state)
    assert state["time"] == reference["time"]
    for name, field in reference.items():
        if isinstance(field, DataArray):
            np.testing.assert_array_equal(state[name].values, field.values, err_msg=name)


def test_surfaces_give_the_same_fluxes(driver, tmp_path):
    from examples.amip import run

    dycore, boundary = build(driver)
    state, surface = start_state(driver, dycore, boundary, tmp_path)
    ours, theirs = (s.prime(dict(state), recompute=True)
                    for s in (surface, run.make_surface(driver.SST_PATH, 2000)))
    assert set(ours) == set(theirs)
    for name, field in theirs.items():
        np.testing.assert_array_equal(ours[name].values, field.values, err_msg=name)


def test_step_length_and_grid_match(driver):
    from inspect import signature

    from examples.amip import run

    minutes = signature(run.make_setup).parameters, signature(run.build_amip).parameters
    assert driver.MODEL_TIME_STEP == timedelta(minutes=minutes[1]["dt_minutes"].default)
    assert (driver.CORK_GRID == (minutes[0]["nx"].default, minutes[0]["ny"].default))


@pytest.mark.parametrize("clouds", ["sundqvist", "grundner"])
def test_condensation_with_cloud_tracers_steps_after_the_other_physics(driver, tmp_path, empty_tracer_registry, clouds):
    """Evaporation, boundary-layer mixing and convective transport, each computed from the
    same state and added, can remove more cloud water than there is and grow without bound."""
    if not climt.has_fortran_extensions():
        pytest.skip("climt-fortran not available")
    driver.set_run_constants("rrtmg")
    driver.register_cloud_tracers(clouds)
    dycore, boundary = driver.build_components(
        NX, NY, "rrtmg", None, driver.CONVECTION_MIN_LAYER, settings.DAMPED_LEVELS,
        settings.DAMPING_DAYS, clouds=clouds)
    assert [type(c) for c in boundary["steppers"]] == [climt.SundqvistCondensation]
    assert climt.SundqvistCondensation not in [type(unwrapped(c)) for c in tendency_components(dycore)]
    driver.set_output_directory(str(tmp_path))
    surface = driver.build_surface(driver.build_ocean("data", driver.SST_PATH), "rrtmg")
    state = driver.fresh_state(dycore, surface, boundary, NX, NY, "spectral")
    driver.set_gases(state)
    state["specific_humidity"].values[:] = 0.012
    state["cloud_liquid_water_mixing_ratio"].values[::2] = 1e-3     # layers, which the spectral transform overshoots
    state.update(surface.prime(state, recompute=True))
    before = state["time"]
    for _ in range(2):
        state = driver.advance_one_step(state, dycore, boundary, surface)
    assert state["time"] == before + 2 * driver.MODEL_TIME_STEP
    assert state["stratiform_precipitation_rate"].values.max() > 0.0
    for name in driver.CLOUD_TRACERS:
        assert np.isfinite(state[name].values).all() and state[name].values.min() >= 0.0


def test_simcloud_runs_keep_condensation_in_the_dycores_physics(driver, empty_tracer_registry):
    dycore, boundary = driver.build_components(
        NX, NY, "grey", None, driver.CONVECTION_MIN_LAYER, settings.DAMPED_LEVELS, settings.DAMPING_DAYS)
    assert boundary["steppers"] == []
    assert climt.HuangCondensation in [type(unwrapped(c)) for c in tendency_components(dycore)]


# ---- --radiation socrates: the same physics with SOCRATES radiation ------------------------

def socrates_or_skip():
    if not climt.has_fortran_extensions():
        pytest.skip("climt-fortran (SOCRATES) not available")


def test_socrates_physics_differs_from_corks_only_in_the_radiation():
    socrates_or_skip()
    cork_diagnostics, cork_tendencies = physics.make_physics(NX, NY, settings.SIMCLOUD_QCL_VAL)
    diagnostics, tendencies = physics.make_physics(NX, NY, settings.SIMCLOUD_QCL_VAL, radiation="socrates")
    names = lambda components: [type(unwrapped(c)).__name__ for c in components]  # noqa: E731
    assert names(diagnostics) == [n for n in names(cork_diagnostics) if n != "CorkCloudOptics"]
    swap = {"CorkShortwaveRadiation": "SocratesShortwave", "CorkLongwaveRadiation": "SocratesLongwave"}
    assert names(tendencies) == [swap.get(n, n) for n in names(cork_tendencies)]
    # the same hourly radiation step, and the same clouds
    for mine, theirs in zip(tendencies[:2], cork_tendencies[:2]):
        assert isinstance(mine, sympl.UpdateFrequencyWrapper)
        assert mine._update_timedelta == theirs._update_timedelta
    simclouds = [next(c for c in d if isinstance(c, climt.SimCloud)) for d in (diagnostics, cork_diagnostics)]
    assert simclouds[0].qcl_val == simclouds[1].qcl_val
    # Earth's GA9 spectral files and SOCRATES's default overlap
    shortwave, longwave = (unwrapped(c) for c in tendencies[:2])
    assert shortwave._n_band == 6 and longwave._n_band == 9
    with pytest.raises(ValueError, match="radiation"):
        physics.make_physics(NX, NY, radiation="rrtmg")


def test_socrates_driver_builds_the_shared_physics(driver):
    socrates_or_skip()
    dycore, boundary = build(driver, radiation="socrates")
    diagnostics, tendencies = physics.make_physics(NX, NY, settings.SIMCLOUD_QCL_VAL, radiation="socrates")
    for mine, theirs in zip((boundary["diagnostics"], tendency_components(dycore)), (diagnostics, tendencies)):
        assert [type(unwrapped(c)) for c in mine] == [type(unwrapped(c)) for c in theirs]
    assert get_constant("planetary_rotation_rate", "s^-1") == 7.292115e-05
    assert get_constant("stellar_irradiance", "W m^-2") == settings.SOLAR_CONSTANT


@pytest.mark.parametrize("options", [
    dict(clouds="sundqvist"), dict(condensation="bolton"), dict(convection_min_layer=1)])
def test_socrates_refuses_what_the_jax_driver_lacks(driver, options):
    socrates_or_skip()
    with pytest.raises(ValueError, match="socrates"):
        build(driver, radiation="socrates", **options)


def test_socrates_reads_the_state_cork_reads(driver, tmp_path):
    """The same gases at the same amounts, four albedos from the surface types, emissivity 1."""
    socrates_or_skip()
    dycore, boundary = build(driver, radiation="socrates")
    state, _ = start_state(driver, dycore, boundary, tmp_path, radiation="socrates")
    longwave = unwrapped(tendency_components(dycore)[1])
    gases = [name for name in longwave.input_properties if name.startswith("mole_fraction_of_")]
    assert "mole_fraction_of_carbon_dioxide_in_air" in gases and "mole_fraction_of_ozone_in_air" in gases
    for name in gases:
        if name in settings.GAS_MOLE_FRACTIONS:
            np.testing.assert_array_equal(state[name].values, settings.GAS_MOLE_FRACTIONS[name], err_msg=name)
    emissivity = state["surface_longwave_emissivity"]
    assert emissivity.sizes["num_longwave_bands"] == longwave._n_band
    np.testing.assert_array_equal(emissivity.values, 1.0)
    albedo = np.vectorize(settings.ALBEDO_VALUES.get)(state["area_type"].values.astype(str))
    for name in physics.SOCRATES_ALBEDOS:
        np.testing.assert_array_equal(state[name].values, albedo, err_msg=name)


def test_socrates_one_step(driver, tmp_path):
    """A step runs, the sunlight is the seasonal one, and clear-sky fluxes are written."""
    socrates_or_skip()
    dycore, boundary = build(driver, radiation="socrates")
    state, surface = start_state(driver, dycore, boundary, tmp_path, radiation="socrates")
    temperature = state["air_temperature"].values.copy()
    state = driver.advance_one_step(state, dycore, boundary, surface)
    assert np.all(np.isfinite(state["air_temperature"].values))
    assert np.abs(state["air_temperature"].values - temperature).max() < 20.0
    factor = float(state["flux_adjustment_for_earth_sun_distance"].values.flat[0])
    zenith = state["solar_zenith_angle"].values
    np.testing.assert_allclose(state["downwelling_shortwave_flux_in_air"].values[-1],
                               settings.SOLAR_CONSTANT * factor * np.maximum(np.cos(zenith), 0.0),
                               rtol=1e-6, atol=1e-6)
    fields = driver.daily_fields(state, state["surface_geopotential"].values)
    assert fields["cloud_cover_max_overlap"][0].max() > 0
    assert "toa_sw_up_clear" in fields and "toa_lw_up_clear" in fields


def test_socrates_starts_from_an_rrtmg_state(driver, tmp_path):
    socrates_or_skip()
    dycore, boundary = build(driver, radiation="socrates")
    state, surface = start_state(driver, dycore, boundary, tmp_path, radiation="socrates")
    shape = state["surface_temperature"].shape
    state["surface_longwave_emissivity"] = DataArray(
        np.ones((16,) + shape), dims=("num_longwave_bands", "lat", "lon"), attrs={"units": "dimensionless"})
    del state["surface_albedo_for_diffuse_near_infrared"]
    driver.fit_state_to_cork(state, dycore, boundary, NX, NY, "socrates")
    assert state["surface_longwave_emissivity"].sizes["num_longwave_bands"] == 9
    assert "surface_albedo_for_diffuse_near_infrared" in state
    state = driver.advance_one_step(state, dycore, boundary, surface)
    assert np.all(np.isfinite(state["air_temperature"].values))
