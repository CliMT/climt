"""Smoke and configuration tests for examples/full_gcm_land_ocean_ice.py."""
import importlib.util
import os
import sys
from datetime import timedelta

import numpy as np
import pytest
import sympl
from sympl import UpdateFrequencyWrapper

import climt
from climt._components.rrtmg.rrtmg_common import rrtmg_cloud_overlap_method_dict


@pytest.fixture(autouse=True)
def dataarray_backend():
    # Other test modules (e.g. test_components, test_conservation) set
    # UnytBackend at import time; conftest restores whatever was active at
    # fixture entry, so pin DataArrayBackend (what the example runs under).
    sympl.set_backend(sympl.DataArrayBackend())

_EXAMPLE_PATH = os.path.join(
    os.path.dirname(__file__), os.pardir, "examples", "full_gcm_land_ocean_ice.py"
)


def _load_example():
    spec = importlib.util.spec_from_file_location("full_gcm_land_ocean_ice", _EXAMPLE_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _require_gfs_and_fortran():
    if not climt.has_fortran_extensions():
        pytest.skip("needs climt-fortran")
    pytest.importorskip("gfs_dynamical_core")


def _unwrap_rrtmg(dycore):
    lw = sw = None
    for comp in dycore._tendency_component.component_list:
        inner = comp.component if isinstance(comp, UpdateFrequencyWrapper) else comp
        if isinstance(inner, climt.RRTMGLongwave):
            lw = inner
        elif isinstance(inner, climt.RRTMGShortwave):
            sw = inner
    return lw, sw


@pytest.mark.parametrize("clouds", ["simcloud", "none"])
def test_full_gcm_land_ocean_ice_smoke(clouds):
    """4-step integration on a small GFS grid with clouds='simcloud' and clouds='none':
    - Stays finite
    - SurfaceSpecificHumidity updates surface_specific_humidity (tropical ocean > 0.015 kg/kg, not frozen 0.006)
    - CO2 equals 400 ppm
    - RRTMG LW/SW run with mcica=True and cloud_overlap_method='maximum_random'
    - clouds='simcloud' produces nonzero cloud cover and in-cloud water paths; clouds='none' keeps cover == 0
    - stratiform_precipitation_rate is present in state"""
    _require_gfs_and_fortran()
    mod = _load_example()

    nx, ny = 32, 16
    timestep = timedelta(seconds=600)
    radiation_interval = 2 * timestep

    state, dycore, mask, pre_step_diagnostics = mod.build_model(
        nx, ny, timestep, radiation_interval, clouds=clouds
    )
    mod.set_boundary_conditions(state, mask)

    # Check pre-step diagnostic ordering
    expected_types = [
        climt.Instellation,
        climt.DataOcean,
        climt.SurfaceSpecificHumidity,
    ]
    if clouds == "simcloud":
        expected_types.extend([climt.LagrangianPressureTendency, climt.SimCloud])
    assert [type(c) for c in pre_step_diagnostics] == expected_types

    # Present-day CO2 (400 ppm) and physical t=0 surface_specific_humidity (not frozen 0.006)
    np.testing.assert_allclose(
        state["mole_fraction_of_carbon_dioxide_in_air"].values, 400.0e-6, rtol=0, atol=1e-12
    )
    q_surf_t0 = state["surface_specific_humidity"].values
    assert np.all(np.isfinite(q_surf_t0))
    assert not np.allclose(q_surf_t0, 0.006)

    # RRTMG LW and SW must use McICA + maximum_random overlap
    lw, sw = _unwrap_rrtmg(dycore)
    assert lw is not None and sw is not None
    expected_overlap = rrtmg_cloud_overlap_method_dict["maximum_random"]
    assert lw._mcica is True and sw._mcica is True
    assert lw._cloud_overlap == expected_overlap and sw._cloud_overlap == expected_overlap

    # get_default_state starts isothermal at 290 K and bone-dry (q=0), which needs
    # ~10 steps of evaporation to form clouds; seed a realistic tropospheric T/q
    # profile so 4 steps exercise both liquid and ice clouds and stratiform rain.
    p = state["air_pressure"].values
    ps = state["surface_air_pressure"].values[None, :, :]
    state["air_temperature"].values[:] = np.maximum(205.0, 290.0 * (p / ps) ** 0.19)
    state["specific_humidity"].values[:] = 0.014 * (p / ps) ** 2.5

    for _ in range(4):
        state = mod.step(state, dycore, pre_step_diagnostics, timestep)

    for key in (
        "surface_temperature",
        "air_temperature",
        "specific_humidity",
        "eastward_wind",
        "northward_wind",
        "surface_specific_humidity",
        "cloud_area_fraction_in_atmosphere_layer",
        "mass_content_of_cloud_liquid_water_in_atmosphere_layer",
        "mass_content_of_cloud_ice_in_atmosphere_layer",
        "stratiform_precipitation_rate",
    ):
        assert key in state
        assert np.all(np.isfinite(state[key].values)), f"non-finite {key}"

    area = state["area_type"].values.astype(str)
    lat = state["latitude"].values
    tropical_sea = (area == "sea") & (np.abs(lat) < 20.0)
    assert np.any(tropical_sea)
    assert state["surface_specific_humidity"].values[tropical_sea].mean() > 0.015

    cf = state["cloud_area_fraction_in_atmosphere_layer"].values
    lwp = state["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values
    iwp = state["mass_content_of_cloud_ice_in_atmosphere_layer"].values

    if clouds == "simcloud":
        assert cf.min() >= 0.0 and cf.max() <= 1.0
        assert cf.max() > 0.0
        assert lwp.max() > 0.0
        assert iwp.max() > 0.0
        assert np.max(np.abs(state["lagrangian_tendency_of_air_pressure"].values)) > 0.0
    else:
        np.testing.assert_array_equal(cf, 0.0)
        np.testing.assert_array_equal(lwp, 0.0)
        np.testing.assert_array_equal(iwp, 0.0)


def test_full_gcm_validates_clouds_and_propagates_parameters():
    """Invalid --clouds value raises ValueError; co2_ppm and qcl_val propagate."""
    _require_gfs_and_fortran()
    mod = _load_example()
    dt = timedelta(seconds=600)

    with pytest.raises(ValueError):
        mod.build_model(32, 16, dt, 6 * dt, clouds="invalid")

    state, _, mask, pre_step = mod.build_model(
        32, 16, dt, 6 * dt, clouds="simcloud", co2_ppm=280.0, qcl_val=0.30
    )
    mod.set_boundary_conditions(state, mask, co2_ppm=280.0)
    np.testing.assert_allclose(
        state["mole_fraction_of_carbon_dioxide_in_air"].values, 280.0e-6, rtol=0, atol=1e-12
    )
    simcloud = [c for c in pre_step if isinstance(c, climt.SimCloud)][0]
    assert simcloud.params.qcl_val == pytest.approx(0.30)


def test_full_gcm_cli_runs_with_new_flags(monkeypatch):
    """CLI accepts --clouds, --co2-ppm, and --qcl-val and runs cleanly."""
    _require_gfs_and_fortran()
    mod = _load_example()
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "full_gcm_land_ocean_ice.py",
            "--steps",
            "2",
            "--nx",
            "32",
            "--ny",
            "16",
            "--clouds",
            "simcloud",
            "--co2-ppm",
            "415",
            "--qcl-val",
            "0.22",
        ],
    )
    mod.main()
