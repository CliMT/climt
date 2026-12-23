import copy
from datetime import timedelta
import gc
import importlib.resources
import shutil
from pathlib import Path
import warnings

import numpy as np
import pytest
import sympl

import climt
from climt import (
    RRTMGLongwave,
    RRTMGShortwave,
    Scenarios,
    SocratesLongwave,
    SocratesShortwave,
    build_column_model,
    get_default_state,
    get_grid,
)


def test_default_state_runs_lw_and_sw():
    lw = SocratesLongwave()
    sw = SocratesShortwave()
    state = get_default_state([lw, sw])
    state["solar_zenith_angle"].values[:] = np.pi / 4

    t_lw, d_lw = lw(state)
    t_sw, d_sw = sw(state)

    for key in (
        "upwelling_longwave_flux_in_air",
        "downwelling_longwave_flux_in_air",
        "upwelling_longwave_flux_in_air_assuming_clear_sky",
        "downwelling_longwave_flux_in_air_assuming_clear_sky",
        "air_temperature_tendency_from_longwave",
        "air_temperature_tendency_from_longwave_assuming_clear_sky",
    ):
        assert key in d_lw
        assert np.all(np.isfinite(d_lw[key].values))

    for key in (
        "upwelling_shortwave_flux_in_air",
        "downwelling_shortwave_flux_in_air",
        "upwelling_shortwave_flux_in_air_assuming_clear_sky",
        "downwelling_shortwave_flux_in_air_assuming_clear_sky",
        "air_temperature_tendency_from_shortwave",
        "air_temperature_tendency_from_shortwave_assuming_clear_sky",
    ):
        assert key in d_sw
        assert np.all(np.isfinite(d_sw[key].values))

    assert np.all(np.isfinite(t_lw["air_temperature"].values))
    assert np.all(np.isfinite(t_sw["air_temperature"].values))
    assert float(d_lw["upwelling_longwave_flux_in_air"].values[-1, 0, 0]) > 100.0
    assert float(d_sw["downwelling_shortwave_flux_in_air"].values[-1, 0, 0]) > 500.0


def test_mixed_rrtmg_socrates_state_is_rejected():
    lw_r = RRTMGLongwave()
    sw_r = RRTMGShortwave()
    lw_s = SocratesLongwave()
    sw_s = SocratesShortwave()

    # One state cannot carry both RRTMG (16) and SOCRATES (9) LW band dims.
    with pytest.raises(ValueError) as excinfo:
        get_default_state([lw_r, sw_r, lw_s, sw_s])
    assert "RRTMGLongwave" in str(excinfo.value)
    assert "SocratesLongwave" in str(excinfo.value)

    state = get_default_state([lw_s, sw_s])
    state["solar_zenith_angle"].values[:] = np.pi / 4

    t_lw, d_lw = lw_s(state)
    t_sw, d_sw = sw_s(state)

    assert np.all(np.isfinite(t_lw["air_temperature"].values))
    assert np.all(np.isfinite(t_sw["air_temperature"].values))
    assert float(d_lw["upwelling_longwave_flux_in_air"].values[-1, 0, 0]) > 100.0
    assert float(d_sw["downwelling_shortwave_flux_in_air"].values[-1, 0, 0]) > 500.0


def test_clear_only_ignores_clouds():
    lw_clr = SocratesLongwave(cloud_overlap_method="clear_only")
    sw_clr = SocratesShortwave(cloud_overlap_method="clear_only")

    cloud_keys = (
        "cloud_area_fraction_in_atmosphere_layer",
        "mass_content_of_cloud_liquid_water_in_atmosphere_layer",
        "mass_content_of_cloud_ice_in_atmosphere_layer",
        "cloud_ice_particle_size",
        "cloud_water_droplet_radius",
    )
    for comp in (lw_clr, sw_clr):
        for key in cloud_keys:
            assert key not in comp.input_properties

    state_clear_default = get_default_state([lw_clr, sw_clr])
    state_clear_default["solar_zenith_angle"].values[:] = np.pi / 4
    for key in cloud_keys:
        assert key not in state_clear_default

    lw_cld = SocratesLongwave(cloud_overlap_method="maximum_random")
    sw_cld = SocratesShortwave(cloud_overlap_method="maximum_random")

    state_zero = get_default_state([lw_cld, sw_cld])
    state_zero["solar_zenith_angle"].values[:] = np.pi / 4

    state_cloudy = get_default_state([lw_cld, sw_cld])
    state_cloudy["solar_zenith_angle"].values[:] = np.pi / 4
    state_cloudy["cloud_area_fraction_in_atmosphere_layer"].values[5:10] = 0.8
    state_cloudy["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values[
        5:10
    ] = 0.2
    state_cloudy["mass_content_of_cloud_ice_in_atmosphere_layer"].values[15:18] = 0.1

    t_lw_def, d_lw_def = lw_clr(state_clear_default)
    t_lw0, d_lw0 = lw_clr(state_zero)
    t_lwc, d_lwc = lw_clr(state_cloudy)
    np.testing.assert_array_equal(
        t_lw_def["air_temperature"].values, t_lw0["air_temperature"].values
    )
    np.testing.assert_array_equal(
        t_lwc["air_temperature"].values, t_lw0["air_temperature"].values
    )
    for k in d_lw0:
        np.testing.assert_array_equal(d_lw_def[k].values, d_lw0[k].values)
        np.testing.assert_array_equal(d_lwc[k].values, d_lw0[k].values)

    t_sw_def, d_sw_def = sw_clr(state_clear_default)
    t_sw0, d_sw0 = sw_clr(state_zero)
    t_swc, d_swc = sw_clr(state_cloudy)
    np.testing.assert_array_equal(
        t_sw_def["air_temperature"].values, t_sw0["air_temperature"].values
    )
    np.testing.assert_array_equal(
        t_swc["air_temperature"].values, t_sw0["air_temperature"].values
    )
    for k in d_sw0:
        np.testing.assert_array_equal(d_sw_def[k].values, d_sw0[k].values)
        np.testing.assert_array_equal(d_swc[k].values, d_sw0[k].values)


def test_two_lw_components_different_files_coexist(tmp_path):
    data_dir = Path(
        str(importlib.resources.files("climt._data").joinpath("socrates"))
    )
    alt_spec = tmp_path / "sp_lw_alt"
    alt_k = tmp_path / "sp_lw_alt_k"
    shutil.copy2(data_dir / "sp_lw_ga9_k", alt_k)
    # Replace CO2 (id 2) with N2 (id 13) so the two spectra require different
    # state gases and produce different fluxes.
    text = (data_dir / "sp_lw_ga9").read_text()
    old_line = "    2           2       Carbon Dioxide      "
    new_line = "    2          13       Nitrogen            "
    assert old_line in text
    alt_spec.write_text(text.replace(old_line, new_line, 1))

    lw_ga9 = SocratesLongwave()
    lw_alt = SocratesLongwave(spectral_file=str(alt_spec))
    assert lw_ga9._handle != lw_alt._handle
    assert "mole_fraction_of_carbon_dioxide_in_air" in lw_ga9.input_properties
    assert "mole_fraction_of_nitrogen_in_air" in lw_alt.input_properties
    assert "mole_fraction_of_carbon_dioxide_in_air" not in lw_alt.input_properties

    s_ga9 = get_default_state([lw_ga9])
    s_alt = get_default_state([lw_alt])

    ref_t1, ref_d1 = lw_ga9(s_ga9)
    ref_t2, ref_d2 = lw_alt(s_alt)
    olr1 = float(ref_d1["upwelling_longwave_flux_in_air"].values[-1, 0, 0])
    olr2 = float(ref_d2["upwelling_longwave_flux_in_air"].values[-1, 0, 0])
    assert abs(olr1 - olr2) > 1.0

    for _ in range(3):
        t1, d1 = lw_ga9(s_ga9)
        t2, d2 = lw_alt(s_alt)
        np.testing.assert_array_equal(
            t1["air_temperature"].values, ref_t1["air_temperature"].values
        )
        np.testing.assert_array_equal(
            t2["air_temperature"].values, ref_t2["air_temperature"].values
        )
        np.testing.assert_array_equal(
            d1["upwelling_longwave_flux_in_air"].values,
            ref_d1["upwelling_longwave_flux_in_air"].values,
        )
        np.testing.assert_array_equal(
            d2["upwelling_longwave_flux_in_air"].values,
            ref_d2["upwelling_longwave_flux_in_air"].values,
        )


def test_mcica_seed_reproducible():
    lw_a = SocratesLongwave(mcica=True, seed=101)
    lw_b = SocratesLongwave(mcica=True, seed=202)
    sw_a = SocratesShortwave(mcica=True, seed=101)
    sw_b = SocratesShortwave(mcica=True, seed=202)

    state = get_default_state([lw_a, sw_a])
    state["solar_zenith_angle"].values[:] = np.pi / 4
    state["cloud_area_fraction_in_atmosphere_layer"].values[5:10] = 0.5
    state["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values[5:10] = 0.1

    t_lw1, d_lw1 = lw_a(state)
    t_lw2, d_lw2 = lw_a(state)
    _, d_lw_other = lw_b(state)

    np.testing.assert_array_equal(
        t_lw1["air_temperature"].values, t_lw2["air_temperature"].values
    )
    np.testing.assert_array_equal(
        d_lw1["upwelling_longwave_flux_in_air"].values,
        d_lw2["upwelling_longwave_flux_in_air"].values,
    )
    assert (
        d_lw1["upwelling_longwave_flux_in_air"].values[-1, 0, 0]
        != d_lw_other["upwelling_longwave_flux_in_air"].values[-1, 0, 0]
    )

    t_sw1, d_sw1 = sw_a(state)
    t_sw2, d_sw2 = sw_a(state)
    _, d_sw_other = sw_b(state)

    np.testing.assert_array_equal(
        t_sw1["air_temperature"].values, t_sw2["air_temperature"].values
    )
    np.testing.assert_array_equal(
        d_sw1["upwelling_shortwave_flux_in_air"].values,
        d_sw2["upwelling_shortwave_flux_in_air"].values,
    )
    assert (
        d_sw1["upwelling_shortwave_flux_in_air"].values[-1, 0, 0]
        != d_sw_other["upwelling_shortwave_flux_in_air"].values[-1, 0, 0]
    )


def test_heating_rate_units_k_per_s():
    lw = SocratesLongwave()
    sw = SocratesShortwave()
    state = get_default_state([lw, sw])
    state["solar_zenith_angle"].values[:] = np.pi / 4

    t_lw, d_lw = lw(state)
    t_sw, d_sw = sw(state)

    assert t_lw["air_temperature"].attrs["units"] in ("degK s^-1", "degK/s")
    assert t_sw["air_temperature"].attrs["units"] in ("degK s^-1", "degK/s")

    lw_k_day = t_lw["air_temperature"].values * 86400.0
    sw_k_day = t_sw["air_temperature"].values * 86400.0

    np.testing.assert_allclose(
        lw_k_day, d_lw["air_temperature_tendency_from_longwave"].values
    )
    np.testing.assert_allclose(
        sw_k_day, d_sw["air_temperature_tendency_from_shortwave"].values
    )
    assert 0.1 < np.max(np.abs(lw_k_day)) < 50.0
    assert 0.1 < np.max(np.abs(sw_k_day)) < 50.0


def test_build_column_model_accepts_socrates():
    sympl.set_backend(sympl.DataArrayBackend())
    lw = SocratesLongwave(band_fluxes=False)
    sw = SocratesShortwave(band_fluxes=False)
    grid = get_grid(nx=2, ny=1, nz=10)
    state = get_default_state([lw, sw], grid_state=grid)
    state["solar_zenith_angle"].values[:] = np.pi / 4

    dt = timedelta(minutes=5)
    model = build_column_model(
        state, timestep=dt, tendency_components=[lw, sw], time_stepping="euler"
    )
    stepper = sympl.AdamsBashforth(lw, sw, order=1)

    sympl_diag, sympl_next = stepper(state, dt)
    model.step()

    np.testing.assert_allclose(
        model.state["air_temperature"],
        sympl_next["air_temperature"].transpose("mid_levels", "lat", "lon").values,
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        model.state["upwelling_longwave_flux_in_air"],
        sympl_diag["upwelling_longwave_flux_in_air"]
        .transpose("interface_levels", "lat", "lon")
        .values,
        rtol=1e-12,
    )

    # Grouped stellar_irradiance via Scenarios must also work without freeing
    # the shared spectrum handle on shallow copies.
    col_state = get_default_state([lw, sw], grid_state=get_grid(nx=1, ny=1, nz=10))
    col_state["solar_zenith_angle"].values[:] = np.pi / 4
    scenarios = Scenarios(
        2, parameters={(sw, "stellar_irradiance"): np.array([1360.0, 680.0])}
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sc_model = build_column_model(
            col_state,
            timestep=dt,
            tendency_components=[lw, sw],
            scenarios=scenarios,
            time_stepping="euler",
        )
    assert any(
        issubclass(w.category, UserWarning) and "2 groups" in str(w.message)
        for w in caught
    )
    sc_model.run(2)
    down = sc_model.state["downwelling_shortwave_flux_in_air"][-1, 0, :]
    np.testing.assert_allclose(down[1] / down[0], 0.5, rtol=1e-12)


def test_list_components_marks_socrates_fortran_backed(monkeypatch):
    from climt._core import fortran, registry

    assert registry.FORTRAN_BACKED["SocratesLongwave"] == "_socrates"
    assert registry.FORTRAN_BACKED["SocratesShortwave"] == "_socrates"

    listed = {c.name: c for c in climt.list_components()}
    assert listed["SocratesLongwave"].kind == "TendencyComponent"
    assert listed["SocratesShortwave"].kind == "TendencyComponent"
    assert listed["SocratesLongwave"].source == "climt"
    assert listed["SocratesShortwave"].source == "climt"

    stub_status = dict(
        fortran.fortran_status(),
        state="stub",
        modules={m: False for m in fortran.MODULES},
    )
    monkeypatch.setattr(registry, "fortran_status", lambda: stub_status)
    unavailable = {c.name: c for c in climt.list_components()}
    for name in ("SocratesLongwave", "SocratesShortwave"):
        assert unavailable[name].available is False
        assert unavailable[name].requires == "climt-fortran"


def test_wheel_package_data_includes_socrates():
    base = importlib.resources.files("climt._data").joinpath("socrates")
    for fname in ("sp_lw_ga9", "sp_lw_ga9_k", "sp_sw_ga9", "sp_sw_ga9_k", "mcica_data"):
        resource = base.joinpath(fname)
        assert resource.is_file(), fname


def test_band_fluxes_sum_to_broadband():
    lw = SocratesLongwave(band_fluxes=True)
    sw = SocratesShortwave(band_fluxes=True)
    assert lw.num_longwave_bands == 9
    assert sw.num_shortwave_bands == 6

    state = get_default_state([lw, sw])
    state["solar_zenith_angle"].values[:] = np.pi / 4

    _, d_lw = lw(state)
    up_lw_b = d_lw["upwelling_longwave_flux_in_air_per_band"]
    dn_lw_b = d_lw["downwelling_longwave_flux_in_air_per_band"]
    assert up_lw_b.dims[-1] == "num_longwave_bands"
    assert up_lw_b.shape[-1] == 9
    np.testing.assert_allclose(
        up_lw_b.values.sum(axis=-1),
        d_lw["upwelling_longwave_flux_in_air"].values,
        rtol=1e-10,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        dn_lw_b.values.sum(axis=-1),
        d_lw["downwelling_longwave_flux_in_air"].values,
        rtol=1e-10,
        atol=1e-12,
    )

    _, d_sw = sw(state)
    up_sw_b = d_sw["upwelling_shortwave_flux_in_air_per_band"]
    dn_sw_b = d_sw["downwelling_shortwave_flux_in_air_per_band"]
    assert up_sw_b.dims[-1] == "num_shortwave_bands"
    assert up_sw_b.shape[-1] == 6
    np.testing.assert_allclose(
        up_sw_b.values.sum(axis=-1),
        d_sw["upwelling_shortwave_flux_in_air"].values,
        rtol=1e-10,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        dn_sw_b.values.sum(axis=-1),
        d_sw["downwelling_shortwave_flux_in_air"].values,
        rtol=1e-10,
        atol=1e-12,
    )


def test_trace_gases_and_nighttime_and_validation():
    lw_default = SocratesLongwave()
    assert "mole_fraction_of_so2_in_air" not in lw_default.input_properties

    lw_so2 = SocratesLongwave(trace_gases=("so2",))
    assert "mole_fraction_of_so2_in_air" in lw_so2.input_properties

    state = get_default_state([lw_default])
    backend = sympl.get_backend()
    t_air = state["air_temperature"]
    state_zero_so2 = dict(state)
    state_zero_so2["mole_fraction_of_so2_in_air"] = backend.create_quantity(
        np.zeros_like(t_air.values),
        name="mole_fraction_of_so2_in_air",
        units="dimensionless",
        dims=t_air.dims,
    )
    state_high_so2 = dict(state)
    state_high_so2["mole_fraction_of_so2_in_air"] = backend.create_quantity(
        np.full_like(t_air.values, 1e-4),
        name="mole_fraction_of_so2_in_air",
        units="dimensionless",
        dims=t_air.dims,
    )

    _, d0 = lw_default(state)
    _, dz = lw_so2(state_zero_so2)
    _, dh = lw_so2(state_high_so2)
    np.testing.assert_allclose(
        dz["upwelling_longwave_flux_in_air"].values,
        d0["upwelling_longwave_flux_in_air"].values,
    )
    assert (
        dh["upwelling_longwave_flux_in_air"].values[-1, 0, 0]
        < d0["upwelling_longwave_flux_in_air"].values[-1, 0, 0] - 1.0
    )

    # Nighttime shortwave produces zero fluxes.
    sw = SocratesShortwave()
    sw_state = get_default_state([sw])
    sw_state["solar_zenith_angle"].values[:] = np.pi / 2 + 0.1
    t_night, d_night = sw(sw_state)
    np.testing.assert_array_equal(
        d_night["downwelling_shortwave_flux_in_air"].values, 0.0
    )
    np.testing.assert_array_equal(
        d_night["upwelling_shortwave_flux_in_air"].values, 0.0
    )
    np.testing.assert_array_equal(t_night["air_temperature"].values, 0.0)

    # Invalid options raise ValueError.
    with pytest.raises(ValueError, match="cloud_overlap_method"):
        SocratesLongwave(cloud_overlap_method="invalid_overlap")
    with pytest.raises(ValueError, match="trace_gas|gas"):
        SocratesLongwave(trace_gases=("not_a_gas",))
    with pytest.raises(ValueError, match="load_atmospheric_properties"):
        bad_state = get_default_state([lw_default])
        bad_state["mole_fraction_of_carbon_dioxide_in_air"].values[:] = 1.0
        lw_default(bad_state)


def test_openmp_modules_includes_socrates():
    from climt._core.column_model import _openmp_modules

    SocratesLongwave()
    mods = _openmp_modules()
    assert any(mod.__name__ == "climt_fortran._socrates" for mod in mods)


def test_mcica_requires_mcica_file_and_vis_nir_albedos(tmp_path):
    data_dir = Path(
        str(importlib.resources.files("climt._data").joinpath("socrates"))
    )
    custom_sw = tmp_path / "sp_sw_custom"
    shutil.copy2(data_dir / "sp_sw_ga9", custom_sw)
    shutil.copy2(data_dir / "sp_sw_ga9_k", tmp_path / "sp_sw_custom_k")

    with pytest.raises(ValueError, match="mcica_file"):
        SocratesShortwave(spectral_file=str(custom_sw), mcica=True)

    sw = SocratesShortwave()
    s_low = get_default_state([sw])
    s_low["solar_zenith_angle"].values[:] = np.pi / 4
    s_low["surface_albedo_for_direct_shortwave"].values[:] = 0.05
    s_low["surface_albedo_for_diffuse_shortwave"].values[:] = 0.05
    s_low["surface_albedo_for_direct_near_infrared"].values[:] = 0.05
    s_low["surface_albedo_for_diffuse_near_infrared"].values[:] = 0.05

    s_vis = get_default_state([sw])
    s_vis["solar_zenith_angle"].values[:] = np.pi / 4
    s_vis["surface_albedo_for_direct_shortwave"].values[:] = 0.8
    s_vis["surface_albedo_for_diffuse_shortwave"].values[:] = 0.8
    s_vis["surface_albedo_for_direct_near_infrared"].values[:] = 0.05
    s_vis["surface_albedo_for_diffuse_near_infrared"].values[:] = 0.05

    _, d_low = sw(s_low)
    _, d_vis = sw(s_vis)
    assert (
        d_vis["upwelling_shortwave_flux_in_air"].values[0, 0, 0]
        > d_low["upwelling_shortwave_flux_in_air"].values[0, 0, 0] + 50.0
    )


def test_partial_init_del_and_explicit_mcica_file():
    with pytest.raises(FileNotFoundError):
        SocratesLongwave(spectral_file="nonexistent_spectral_file_xyz")

    lw = SocratesLongwave(mcica_file="mcica_data", mcica=True, seed=7)
    state = get_default_state([lw])
    _, diag = lw(state)
    assert np.all(np.isfinite(diag["upwelling_longwave_flux_in_air"].values))


def test_shallow_copy_and_scenarios_preserve_handle():
    sympl.set_backend(sympl.DataArrayBackend())
    lw = SocratesLongwave(band_fluxes=False)
    sw = SocratesShortwave(band_fluxes=False)
    state = get_default_state([lw, sw])
    state["solar_zenith_angle"].values[:] = np.pi / 4

    t_lw0, d_lw0 = lw(state)
    t_sw0, d_sw0 = sw(state)

    lw_copy = copy.copy(lw)
    sw_copy = copy.copy(sw)
    del lw_copy, sw_copy
    gc.collect()

    assert lw._handle > 0
    assert sw._handle > 0
    t_lw1, d_lw1 = lw(state)
    t_sw1, d_sw1 = sw(state)
    np.testing.assert_array_equal(
        t_lw1["air_temperature"].values, t_lw0["air_temperature"].values
    )
    np.testing.assert_array_equal(
        d_lw1["upwelling_longwave_flux_in_air"].values,
        d_lw0["upwelling_longwave_flux_in_air"].values,
    )
    np.testing.assert_array_equal(
        t_sw1["air_temperature"].values, t_sw0["air_temperature"].values
    )
    np.testing.assert_array_equal(
        d_sw1["downwelling_shortwave_flux_in_air"].values,
        d_sw0["downwelling_shortwave_flux_in_air"].values,
    )

    col_state = get_default_state([lw, sw], grid_state=get_grid(nx=1, ny=1, nz=10))
    col_state["solar_zenith_angle"].values[:] = np.pi / 4
    scenarios = Scenarios(
        2, parameters={(sw, "stellar_irradiance"): np.array([1360.0, 680.0])}
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        sc_model = build_column_model(
            col_state,
            timestep=timedelta(minutes=5),
            tendency_components=[lw, sw],
            scenarios=scenarios,
            time_stepping="euler",
        )
    sc_model.step()
    del sc_model
    gc.collect()

    assert lw._handle > 0
    assert sw._handle > 0
    t_lw2, _ = lw(state)
    t_sw2, _ = sw(state)
    np.testing.assert_array_equal(
        t_lw2["air_temperature"].values, t_lw0["air_temperature"].values
    )
    np.testing.assert_array_equal(
        t_sw2["air_temperature"].values, t_sw0["air_temperature"].values
    )


def test_cloud_overlap_exponential_random_and_random():
    with pytest.raises(ValueError, match="cloud_vertical_decorr"):
        SocratesLongwave(
            cloud_overlap_method="exponential_random",
            cloud_vertical_decorr=0.0,
        )
    with pytest.raises(ValueError, match="cloud_vertical_decorr"):
        SocratesShortwave(
            cloud_overlap_method="exponential_random",
            cloud_vertical_decorr=-100.0,
        )

    lw_rand = SocratesLongwave(cloud_overlap_method="random")
    sw_rand = SocratesShortwave(cloud_overlap_method="random")
    lw_exp_a = SocratesLongwave(
        cloud_overlap_method="exponential_random",
        cloud_vertical_decorr=5000.0,
    )
    sw_exp_a = SocratesShortwave(
        cloud_overlap_method="exponential_random",
        cloud_vertical_decorr=5000.0,
    )
    lw_exp_b = SocratesLongwave(
        cloud_overlap_method="exponential_random",
        cloud_vertical_decorr=50000.0,
    )

    state = get_default_state([lw_rand, sw_rand])
    state["solar_zenith_angle"].values[:] = np.pi / 4
    state["cloud_area_fraction_in_atmosphere_layer"].values[5:10] = 0.6
    state["cloud_area_fraction_in_atmosphere_layer"].values[14:18] = 0.4
    state["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values[5:10] = 0.15
    state["mass_content_of_cloud_ice_in_atmosphere_layer"].values[14:18] = 0.08

    for comp in (lw_rand, sw_rand, lw_exp_a, sw_exp_a, lw_exp_b):
        tend, diag = comp(state)
        assert np.all(np.isfinite(tend["air_temperature"].values))
        for arr in diag.values():
            assert np.all(np.isfinite(arr.values))


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), -float("inf")])
def test_cloud_vertical_decorr_must_be_finite(bad):
    with pytest.raises(ValueError, match="finite"):
        SocratesLongwave(cloud_vertical_decorr=bad)


def test_seed_int32_min_rejected():
    with pytest.raises(OverflowError, match="seed"):
        SocratesLongwave(mcica=True, seed=-(2**31))
    SocratesLongwave(mcica=True, seed=-(2**31) + 1)


def test_default_state_creates_requested_trace_gases_at_zero():
    """A trace gas named in trace_gases is an input; get_default_state creates it at
    zero (the same as not requesting it), so a component inside a dycore can be
    initialised and the caller then sets the amount."""
    lw = SocratesLongwave(trace_gases=("so2",))
    state = get_default_state([lw])
    so2 = state["mole_fraction_of_so2_in_air"]
    assert so2.dims == state["air_temperature"].dims
    assert so2.attrs["units"] == "dimensionless"
    assert np.all(so2.values == 0.0)


def test_requested_trace_gas_takes_the_profile_value():
    import os

    titan_dir = os.environ.get(
        "TITAN_SOCRATES_DIR",
        os.path.expanduser("~/github/other_libs/socrates_2511/examples/titan"),
    )
    lw_path = os.path.join(titan_dir, "sp_lw_10_dsa_titan")
    if not os.path.isfile(lw_path):
        pytest.skip(f"Titan SOCRATES spectral file not found at {lw_path}")

    climt.load_atmospheric_properties("titan")
    try:
        state = get_default_state(
            [
                SocratesLongwave(
                    spectral_file=lw_path,
                    trace_gases=("h2",),
                    cloud_overlap_method="clear_only",
                )
            ]
        )
        assert np.all(state["mole_fraction_of_hydrogen_in_air"].values == 1.0e-3)
        assert np.all(state["mole_fraction_of_nitrogen_in_air"].values == 0.999)
    finally:
        climt.reset_atmospheric_properties()
