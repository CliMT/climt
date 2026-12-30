"""Tests for climt_fortran._socrates handle management, metadata, and error paths."""

import importlib.util
import os
from pathlib import Path
import shutil
import sys

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
import pytest

if importlib.util.find_spec("climt_fortran._socrates_cffi") is None:
    if os.environ.get("CLIMT_REQUIRE_FORTRAN") == "1":
        raise ImportError("climt_fortran._socrates_cffi does not exist")
    pytest.skip("climt_fortran._socrates_cffi is not built", allow_module_level=True)

from climt_fortran import _socrates  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from benchmark_calls import BARE_CALLS, bare_call, time_calls_and_bare_min_of_runs  # noqa: E402

FIXTURES = Path(__file__).parent / "fixtures" / "socrates"


def runes_driver_column():
    """Return the 32-layer mid-latitude summer column from runes_driver.f90, bottom-up."""
    p_layer_td = np.array([
        0.337000e+01, 0.509050e+02, 0.135550e+03, 0.254500e+03,
        0.492500e+03, 0.986000e+03, 0.204500e+04, 0.299500e+04,
        0.349000e+04, 0.406500e+04, 0.473500e+04, 0.552500e+04,
        0.645000e+04, 0.753500e+04, 0.881000e+04, 0.103000e+05,
        0.120500e+05, 0.141500e+05, 0.166000e+05, 0.194000e+05,
        0.226000e+05, 0.262000e+05, 0.302500e+05, 0.348000e+05,
        0.399000e+05, 0.456500e+05, 0.520500e+05, 0.591000e+05,
        0.669000e+05, 0.756000e+05, 0.852000e+05, 0.957500e+05,
    ], dtype=np.float64)
    t_layer_td = np.array([
        0.216982e+03, 0.262328e+03, 0.272545e+03, 0.263059e+03,
        0.250428e+03, 0.238550e+03, 0.228094e+03, 0.223481e+03,
        0.222481e+03, 0.220962e+03, 0.219481e+03, 0.218481e+03,
        0.217481e+03, 0.216481e+03, 0.216000e+03, 0.216000e+03,
        0.216000e+03, 0.216000e+03, 0.216000e+03, 0.219116e+03,
        0.225632e+03, 0.232109e+03, 0.238624e+03, 0.245104e+03,
        0.251619e+03, 0.258100e+03, 0.264097e+03, 0.270094e+03,
        0.276092e+03, 0.282091e+03, 0.287573e+03, 0.292058e+03,
    ], dtype=np.float64)
    p_level_td = np.array([
        0.300000e-01, 0.671000e+01, 0.951000e+02, 0.176000e+03,
        0.333000e+03, 0.652000e+03, 0.132000e+04, 0.277000e+04,
        0.322000e+04, 0.376000e+04, 0.437000e+04, 0.510000e+04,
        0.595000e+04, 0.695000e+04, 0.812000e+04, 0.950000e+04,
        0.111000e+05, 0.130000e+05, 0.153000e+05, 0.179000e+05,
        0.209000e+05, 0.243000e+05, 0.281000e+05, 0.324000e+05,
        0.372000e+05, 0.426000e+05, 0.487000e+05, 0.554000e+05,
        0.628000e+05, 0.710000e+05, 0.802000e+05, 0.902000e+05,
        0.101300e+06,
    ], dtype=np.float64)
    t_level_td = np.array([
        0.210000e+03, 0.218000e+03, 0.276000e+03, 0.270000e+03,
        0.258000e+03, 0.245000e+03, 0.234000e+03, 0.224000e+03,
        0.223000e+03, 0.222000e+03, 0.220000e+03, 0.219000e+03,
        0.218000e+03, 0.217000e+03, 0.216000e+03, 0.216000e+03,
        0.216000e+03, 0.216000e+03, 0.216000e+03, 0.216000e+03,
        0.222000e+03, 0.229000e+03, 0.235000e+03, 0.242000e+03,
        0.248000e+03, 0.255000e+03, 0.261000e+03, 0.267000e+03,
        0.273000e+03, 0.279000e+03, 0.285000e+03, 0.290000e+03,
        0.294000e+03,
    ], dtype=np.float64)
    h2o_td = np.array([
        0.399688e-05, 0.399530e-05, 0.399851e-05, 0.399700e-05,
        0.399963e-05, 0.400241e-05, 0.400722e-05, 0.400994e-05,
        0.400705e-05, 0.400353e-05, 0.399929e-05, 0.399791e-05,
        0.399939e-05, 0.400000e-05, 0.400000e-05, 0.400058e-05,
        0.400152e-05, 0.402072e-05, 0.485647e-05, 0.109264e-04,
        0.349482e-04, 0.974304e-04, 0.199405e-03, 0.321272e-03,
        0.509681e-03, 0.777969e-03, 0.114820e-02, 0.182544e-02,
        0.305008e-02, 0.485372e-02, 0.722366e-02, 0.101064e-01,
    ], dtype=np.float64)
    o3_td = np.array([
        0.606562e-06, 0.252165e-05, 0.469047e-05, 0.748127e-05,
        0.957770e-05, 0.100812e-04, 0.814088e-05, 0.664711e-05,
        0.603987e-05, 0.546986e-05, 0.480064e-05, 0.397211e-05,
        0.319003e-05, 0.246208e-05, 0.181795e-05, 0.135296e-05,
        0.102925e-05, 0.808670e-06, 0.612577e-06, 0.434212e-06,
        0.328720e-06, 0.252055e-06, 0.198937e-06, 0.166297e-06,
        0.139094e-06, 0.116418e-06, 0.981116e-07, 0.850660e-07,
        0.743462e-07, 0.649675e-07, 0.577062e-07, 0.520021e-07,
    ], dtype=np.float64)

    n_layer, n_profile = 32, 1
    p_layer = p_layer_td[::-1, np.newaxis].copy()
    t_layer = t_layer_td[::-1, np.newaxis].copy()
    p_level = p_level_td[::-1, np.newaxis].copy()
    t_level = t_level_td[::-1, np.newaxis].copy()
    mass = (p_level[:-1] - p_level[1:]) / 9.80665
    density = p_layer / (287.026 * t_layer)
    cp = np.full((n_layer, n_profile), 1005.0, dtype=np.float64)

    gas_mmr = np.zeros((_socrates.NUM_GAS_IDS, n_layer, n_profile), dtype=np.float64)
    gas_mmr[0, :, 0] = h2o_td[::-1]       # ip_h2o = 1
    gas_mmr[1, :, 0] = 6.0e-4             # ip_co2 = 2
    gas_mmr[2, :, 0] = o3_td[::-1]        # ip_o3 = 3
    gas_mmr[3, :, 0] = 4.7255e-7          # ip_n2o = 4
    gas_mmr[5, :, 0] = 9.637e-7           # ip_ch4 = 6
    gas_mmr[6, :, 0] = 0.23139            # ip_o2 = 7

    zeros_layer = np.zeros((n_layer, n_profile), dtype=np.float64)
    return {
        "p_layer": p_layer,
        "t_layer": t_layer,
        "p_level": p_level,
        "t_level": t_level,
        "mass": mass,
        "density": density,
        "cp": cp,
        "gas_mmr": gas_mmr,
        "t_ground": np.array([294.0], dtype=np.float64),
        "cos_zenith_angle": np.array([np.cos(np.deg2rad(45.0))], dtype=np.float64),
        "solar_irrad": np.array([1361.0], dtype=np.float64),
        "cloud_options": np.array([0, 0, 0, 5, 8], dtype=np.int32),
        "cloud_vertical_decorr": 0.0,
        "rand_seed": np.array([1], dtype=np.int32),
        "cloud_frac": zeros_layer.copy(),
        "liq_frac": zeros_layer.copy(),
        "ice_frac": zeros_layer.copy(),
        "liq_mmr": zeros_layer.copy(),
        "ice_mmr": zeros_layer.copy(),
        "liq_dim": zeros_layer.copy(),
        "ice_dim": zeros_layer.copy(),
    }


def known_good(kind):
    """Parse SW or surface-skin LW block from gfortran_8_1_0.txt into (down, up, heating)."""
    lines = (FIXTURES / "gfortran_8_1_0.txt").read_text().splitlines()
    if kind == "SW":
        marker = "SW: flux down (Wm-2) | flux up (Wm-2) | heating rate (K/day)"
    elif kind == "LW":
        marker = "LW: flux down (Wm-2) | flux up (Wm-2) | heating rate (K/day)"
    else:
        raise ValueError(kind)
    start = lines.index(marker) + 1
    rows = []
    for line in lines[start:]:
        if not line.strip():
            break
        rows.append([float(x) for x in line.split()])
    arr = np.array(rows, dtype=np.float64)
    assert arr.shape == (32, 3)
    return arr[:, 0], arr[:, 1], arr[:, 2]


def _lw_outputs(n_layer, n_profile, n_band=None):
    out = {
        "flux_up": np.empty((n_layer + 1, n_profile), dtype=np.float64),
        "flux_down": np.empty((n_layer + 1, n_profile), dtype=np.float64),
        "heating_rate": np.empty((n_layer, n_profile), dtype=np.float64),
        "flux_up_clear": np.empty((n_layer + 1, n_profile), dtype=np.float64),
        "flux_down_clear": np.empty((n_layer + 1, n_profile), dtype=np.float64),
        "heating_rate_clear": np.empty((n_layer, n_profile), dtype=np.float64),
    }
    if n_band is not None:
        out["flux_up_band"] = np.empty((n_band, n_layer + 1, n_profile), dtype=np.float64)
        out["flux_down_band"] = np.empty((n_band, n_layer + 1, n_profile), dtype=np.float64)
    return out


def _sw_outputs(n_layer, n_profile, n_band=None):
    out = _lw_outputs(n_layer, n_profile, n_band=n_band)
    out["flux_direct"] = np.empty((n_layer + 1, n_profile), dtype=np.float64)
    if n_band is not None:
        out["flux_direct_band"] = np.empty((n_band, n_layer + 1, n_profile), dtype=np.float64)
    return out


def _lw_kwargs(col, n_band, out):
    return {
        "p_layer": col["p_layer"],
        "t_layer": col["t_layer"],
        "p_level": col["p_level"],
        "t_level": col["t_level"],
        "mass": col["mass"],
        "density": col["density"],
        "cp": col["cp"],
        "gas_mmr": col["gas_mmr"],
        "t_ground": col["t_ground"],
        "surface_albedo": np.full((n_band, col["p_layer"].shape[1]), 0.0, dtype=np.float64),
        "cloud_options": col["cloud_options"],
        "cloud_vertical_decorr": col["cloud_vertical_decorr"],
        "rand_seed": col["rand_seed"],
        "cloud_frac": col["cloud_frac"],
        "liq_frac": col["liq_frac"],
        "ice_frac": col["ice_frac"],
        "liq_mmr": col["liq_mmr"],
        "ice_mmr": col["ice_mmr"],
        "liq_dim": col["liq_dim"],
        "ice_dim": col["ice_dim"],
        **out,
    }


def _sw_kwargs(col, n_band, out):
    n_profile = col["p_layer"].shape[1]
    albedo = np.full((n_band, n_profile), 0.06, dtype=np.float64)
    return {
        "p_layer": col["p_layer"],
        "t_layer": col["t_layer"],
        "p_level": col["p_level"],
        "t_level": col["t_level"],
        "mass": col["mass"],
        "density": col["density"],
        "cp": col["cp"],
        "gas_mmr": col["gas_mmr"],
        "cos_zenith_angle": col["cos_zenith_angle"],
        "solar_irrad": col["solar_irrad"],
        "albedo_dir": albedo,
        "albedo_diff": albedo.copy(),
        "cloud_options": col["cloud_options"],
        "cloud_vertical_decorr": col["cloud_vertical_decorr"],
        "rand_seed": col["rand_seed"],
        "cloud_frac": col["cloud_frac"],
        "liq_frac": col["liq_frac"],
        "ice_frac": col["ice_frac"],
        "liq_mmr": col["liq_mmr"],
        "ice_mmr": col["ice_mmr"],
        "liq_dim": col["liq_dim"],
        "ice_dim": col["ice_dim"],
        **out,
    }


def test_load_and_info():
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        assert isinstance(h, int) and h > 0
        info = _socrates.spectrum_info(h)
        assert info.n_band == 9
        assert info.gas_ids == (1, 2, 3, 4, 6, 9, 14, 15, 16, 17, 19, 25)
        assert info.wavelength_short.shape == (9,)
        assert info.wavelength_long.shape == (9,)
        assert info.wavelength_short.dtype == np.float64
        assert info.wavelength_long.dtype == np.float64
        assert np.all(info.wavelength_short < info.wavelength_long)
        assert info.wavelength_short[0] < info.wavelength_long[0]
    finally:
        _socrates.free_spectrum(h)


def test_sw_info():
    h = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        assert isinstance(h, int) and h > 0
        info = _socrates.spectrum_info(h)
        assert info.n_band == 6
        assert info.gas_ids == (1, 2, 3, 4, 6, 7, 9, 25)
        assert info.wavelength_short.shape == (6,)
        assert info.wavelength_long.shape == (6,)
        assert np.all(info.wavelength_short < info.wavelength_long)
    finally:
        _socrates.free_spectrum(h)


def test_missing_file_raises_and_process_survives():
    assert issubclass(_socrates.SocratesError, RuntimeError)
    with pytest.raises(_socrates.SocratesError, match="sp_lw_nope"):
        _socrates.load_spectrum(str(FIXTURES / "sp_lw_nope"))


def test_missing_mcica_file_raises_and_process_survives():
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        with pytest.raises(_socrates.SocratesError, match="mcica_nope"):
            _socrates.load_mcica(str(FIXTURES / "mcica_nope"), h, is_sw=False)
    finally:
        _socrates.free_spectrum(h)


def test_long_path_rejected():
    with pytest.raises(ValueError, match="254"):
        _socrates.load_spectrum("/" + "a" * 260)
    with pytest.raises(ValueError, match="254"):
        _socrates.load_spectrum("/" + "a" * 254)  # 255 bytes
    with pytest.raises(ValueError, match="254"):
        _socrates.load_spectrum("/" + "\u00e9" * 130)  # 261 UTF-8 bytes
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        with pytest.raises(ValueError, match="254"):
            _socrates.load_mcica("/" + "a" * 260, h, is_sw=False)
    finally:
        _socrates.free_spectrum(h)


def test_error_then_success():
    with pytest.raises(_socrates.SocratesError):
        _socrates.load_spectrum(str(FIXTURES / "sp_lw_nope"))
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        assert _socrates.spectrum_info(h).n_band == 9
    finally:
        _socrates.free_spectrum(h)


def test_socrates_ereport_error_then_success(tmp_path):
    bad_spec = tmp_path / "bad_spec"
    bad_spec.write_text(
        "*BLOCK: TYPE =    0: SUBTYPE =    0: VERSION =    2\n"
        "Summary of spectral data.\n"
        "Number of spectral bands = NOT_AN_INT\n"
        "*END\n"
    )
    with pytest.raises(_socrates.SocratesError, match="READ_SPECTRUM"):
        _socrates.load_spectrum(str(bad_spec))
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        assert _socrates.spectrum_info(h).n_band == 9
    finally:
        _socrates.free_spectrum(h)


@pytest.mark.parametrize("bad_id", [38, 68])
def test_unsupported_absorber_id_rejected(tmp_path, bad_id):
    text = (FIXTURES / "sp_sw_ga9").read_text()
    old_line = "    8          25       Carbonyl sulphide   "
    new_line = f"    8         {bad_id:3d}       Unsupported         "
    assert old_line in text
    bad_spec = tmp_path / f"sp_sw_bad_{bad_id}"
    bad_spec.write_text(text.replace(old_line, new_line, 1))
    shutil.copy(FIXTURES / "sp_sw_ga9_k", tmp_path / f"sp_sw_bad_{bad_id}_k")

    with pytest.raises(_socrates.SocratesError, match=str(bad_id)):
        _socrates.load_spectrum(str(bad_spec))

    # Subsequent valid load still works and slot was not leaked.
    h = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        assert _socrates.spectrum_info(h).n_band == 6
    finally:
        _socrates.free_spectrum(h)


def test_larger_after_smaller():
    a = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    _socrates.free_spectrum(a)
    b = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        assert _socrates.spectrum_info(b).n_band == 9
    finally:
        _socrates.free_spectrum(b)


def test_handle_table_grows():
    handles = []
    try:
        for _ in range(20):
            handles.append(_socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9")))
        assert len(set(handles)) == 20
        assert all(h > 0 for h in handles)
        assert _socrates.spectrum_info(handles[0]).n_band == 6
        assert _socrates.spectrum_info(handles[-1]).n_band == 6
    finally:
        for h in handles:
            _socrates.free_spectrum(h)


def test_invalid_and_freed_handles():
    for bad in (0, -1, 999999):
        with pytest.raises(_socrates.SocratesError):
            _socrates.spectrum_info(bad)
        with pytest.raises(_socrates.SocratesError):
            _socrates.load_mcica(str(FIXTURES / "mcica_data"), bad, is_sw=False)
        _socrates.free_spectrum(bad)  # safe no-op

    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    _socrates.free_spectrum(h)
    _socrates.free_spectrum(h)  # double-free is a safe no-op
    with pytest.raises(_socrates.SocratesError):
        _socrates.spectrum_info(h)
    with pytest.raises(_socrates.SocratesError):
        _socrates.load_mcica(str(FIXTURES / "mcica_data"), h, is_sw=False)


def test_mcica_loads():
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        _socrates.load_mcica(str(FIXTURES / "mcica_data"), h_lw, is_sw=False)
        # Reloading McICA on the same handle must not fail due to pre-allocated arrays.
        _socrates.load_mcica(str(FIXTURES / "mcica_data"), h_lw, is_sw=False)
        _socrates.load_mcica(str(FIXTURES / "mcica_data"), h_sw, is_sw=True)
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_num_gas_ids():
    assert isinstance(_socrates.NUM_GAS_IDS, int)
    assert _socrates.NUM_GAS_IDS == 75


def test_thread_count_getter_setter_and_validation():
    previous = _socrates.get_max_threads()
    try:
        assert isinstance(previous, int) and previous >= 1
        _socrates.set_num_threads(1)
        assert _socrates.get_max_threads() == 1
        _socrates.set_num_threads(3)
        assert _socrates.get_max_threads() == 3
        with pytest.raises(ValueError):
            _socrates.set_num_threads(0)
        with pytest.raises(ValueError):
            _socrates.set_num_threads(-2)
        with pytest.raises(TypeError):
            _socrates.set_num_threads(True)
        with pytest.raises(TypeError):
            _socrates.set_num_threads(2.5)
    finally:
        _socrates.set_num_threads(previous)
    assert _socrates.get_max_threads() == previous


def test_cloud_constants_exported():
    assert _socrates.CLOUD_OFF == 5
    assert _socrates.CLOUD_COMBINE_ICE_WATER == 7
    assert _socrates.OVERLAP_MAX_RANDOM == 0
    assert _socrates.OVERLAP_RANDOM == 1
    assert _socrates.OVERLAP_EXPONENTIAL_RANDOM == 3
    assert _socrates.INHOM_HOMOGENEOUS == 0
    assert _socrates.INHOM_MCICA == 2


def test_shortwave_matches_known_good():
    down, up, heating = known_good("SW")
    col = runes_driver_column()
    h = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        n_band = _socrates.spectrum_info(h).n_band
        out = _sw_outputs(32, 1)
        _socrates.shortwave(h, **_sw_kwargs(col, n_band, out))
    finally:
        _socrates.free_spectrum(h)

    assert_allclose(out["flux_down"][::-1][1:, 0], down, rtol=1e-6)
    assert_allclose(out["flux_up"][::-1][1:, 0], up, rtol=1e-6)
    assert_allclose(out["heating_rate"][::-1][:, 0] * 86400.0, heating, rtol=1e-6, atol=1e-8)
    assert_array_equal(out["flux_up_clear"], out["flux_up"])
    assert_array_equal(out["flux_down_clear"], out["flux_down"])
    assert_allclose(out["heating_rate_clear"], out["heating_rate"], rtol=1e-12, atol=1e-15)
    assert np.all(out["flux_direct"] >= 0.0)
    assert np.all(out["flux_direct"] <= out["flux_down"] + 1e-12)


def test_longwave_matches_known_good():
    down, up, heating = known_good("LW")
    col = runes_driver_column()
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        n_band = _socrates.spectrum_info(h).n_band
        out = _lw_outputs(32, 1)
        _socrates.longwave(h, **_lw_kwargs(col, n_band, out))

        assert_allclose(out["flux_down"][::-1][1:, 0], down, rtol=1e-6)
        assert_allclose(out["flux_up"][::-1][1:, 0], up, rtol=1e-6)
        # runes_driver.f90 uses untyped single-precision literals (e.g. 9.80665,
        # 0.337000E+01 without _RealExt), shifting layer 18 (~-0.0044 K/day)
        # by ~9e-6 relative when entered as float64 in Python.
        assert_allclose(out["heating_rate"][::-1][:, 0] * 86400.0, heating, rtol=1e-5, atol=1e-8)
        assert_array_equal(out["flux_up_clear"], out["flux_up"])
        assert_array_equal(out["flux_down_clear"], out["flux_down"])
        assert_allclose(out["heating_rate_clear"], out["heating_rate"], rtol=1e-12, atol=1e-15)

        # With Fortran-matching float32-promoted literals, heating matches to 8 printed digits.
        col32 = {
            k: (v.astype(np.float32).astype(np.float64) if isinstance(v, np.ndarray) and v.dtype == np.float64 else v)
            for k, v in col.items()
        }
        col32["mass"] = (col32["p_level"][:-1] - col32["p_level"][1:]) / np.float64(np.float32(9.80665))
        col32["density"] = col32["p_layer"] / (np.float64(np.float32(287.026)) * col32["t_layer"])
        col32["cp"][:] = np.float64(np.float32(1005.0))
        out32 = _lw_outputs(32, 1)
        _socrates.longwave(h, **_lw_kwargs(col32, n_band, out32))
        assert_allclose(out32["flux_down"][::-1][1:, 0], down, rtol=1e-6)
        assert_allclose(out32["flux_up"][::-1][1:, 0], up, rtol=1e-6)
        assert_allclose(out32["heating_rate"][::-1][:, 0] * 86400.0, heating, rtol=1e-6, atol=1e-8)
    finally:
        _socrates.free_spectrum(h)


def test_rayleigh_is_on_for_shortwave():
    col = runes_driver_column()
    col["gas_mmr"][:] = 0.0
    h = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        n_band = _socrates.spectrum_info(h).n_band
        out = _sw_outputs(32, 1)
        kwargs = _sw_kwargs(col, n_band, out)
        kwargs["albedo_dir"][:] = 0.0
        kwargs["albedo_diff"][:] = 0.0
        _socrates.shortwave(h, **kwargs)
    finally:
        _socrates.free_spectrum(h)

    assert out["flux_up"][-1, 0] > 10.0


def test_two_handles_interleaved():
    col = runes_driver_column()
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        nb_sw = _socrates.spectrum_info(h_sw).n_band

        ref_lw = _lw_outputs(32, 1)
        _socrates.longwave(h_lw, **_lw_kwargs(col, nb_lw, ref_lw))

        ref_sw = _sw_outputs(32, 1)
        _socrates.shortwave(h_sw, **_sw_kwargs(col, nb_sw, ref_sw))

        for _ in range(3):
            out_lw = _lw_outputs(32, 1)
            _socrates.longwave(h_lw, **_lw_kwargs(col, nb_lw, out_lw))
            for key in ref_lw:
                assert_array_equal(out_lw[key], ref_lw[key])

            out_sw = _sw_outputs(32, 1)
            _socrates.shortwave(h_sw, **_sw_kwargs(col, nb_sw, out_sw))
            for key in ref_sw:
                assert_array_equal(out_sw[key], ref_sw[key])
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_band_fluxes_sum_to_broadband():
    col = runes_driver_column()
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        out_lw_bb = _lw_outputs(32, 1)
        _socrates.longwave(h_lw, **_lw_kwargs(col, nb_lw, out_lw_bb))
        out_lw = _lw_outputs(32, 1, n_band=nb_lw)
        _socrates.longwave(h_lw, **_lw_kwargs(col, nb_lw, out_lw))
        assert_allclose(out_lw["flux_up_band"].sum(axis=0), out_lw["flux_up"], rtol=1e-10, atol=1e-12)
        assert_allclose(out_lw["flux_down_band"].sum(axis=0), out_lw["flux_down"], rtol=1e-10, atol=1e-12)
        assert_array_equal(out_lw["flux_up"], out_lw_bb["flux_up"])

        nb_sw = _socrates.spectrum_info(h_sw).n_band
        out_sw_bb = _sw_outputs(32, 1)
        _socrates.shortwave(h_sw, **_sw_kwargs(col, nb_sw, out_sw_bb))
        out_sw = _sw_outputs(32, 1, n_band=nb_sw)
        _socrates.shortwave(h_sw, **_sw_kwargs(col, nb_sw, out_sw))
        assert_allclose(out_sw["flux_up_band"].sum(axis=0), out_sw["flux_up"], rtol=1e-10, atol=1e-12)
        assert_allclose(out_sw["flux_down_band"].sum(axis=0), out_sw["flux_down"], rtol=1e-10, atol=1e-12)
        assert_allclose(out_sw["flux_direct_band"].sum(axis=0), out_sw["flux_direct"], rtol=1e-10, atol=1e-12)
        assert_array_equal(out_sw["flux_up"], out_sw_bb["flux_up"])
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def _strided_copy(array, readonly=False):
    view = np.zeros(array.shape + (2,), dtype=array.dtype)[..., 0]
    view[...] = array
    if readonly:
        view.flags.writeable = False
    return view


def test_strided_and_readonly_inputs_give_same_numbers():
    col = runes_driver_column()
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        ref_lw = _lw_outputs(32, 1, n_band=nb_lw)
        _socrates.longwave(h_lw, **_lw_kwargs(col, nb_lw, ref_lw))

        out_lw_s = {k: _strided_copy(np.zeros_like(v)) for k, v in ref_lw.items()}
        kw_lw = {
            k: (_strided_copy(v, readonly=True) if isinstance(v, np.ndarray) and k not in out_lw_s else v)
            for k, v in _lw_kwargs(col, nb_lw, out_lw_s).items()
        }
        _socrates.longwave(h_lw, **kw_lw)
        for key in ref_lw:
            assert_array_equal(out_lw_s[key], ref_lw[key])

        nb_sw = _socrates.spectrum_info(h_sw).n_band
        ref_sw = _sw_outputs(32, 1, n_band=nb_sw)
        _socrates.shortwave(h_sw, **_sw_kwargs(col, nb_sw, ref_sw))

        out_sw_s = {k: _strided_copy(np.zeros_like(v)) for k, v in ref_sw.items()}
        kw_sw = {
            k: (_strided_copy(v, readonly=True) if isinstance(v, np.ndarray) and k not in out_sw_s else v)
            for k, v in _sw_kwargs(col, nb_sw, out_sw_s).items()
        }
        _socrates.shortwave(h_sw, **kw_sw)
        for key in ref_sw:
            assert_array_equal(out_sw_s[key], ref_sw[key])

        kw_ro = _lw_kwargs(col, nb_lw, _lw_outputs(32, 1))
        kw_ro["flux_up"].flags.writeable = False
        with pytest.raises(ValueError, match="read-only"):
            _socrates.longwave(h_lw, **kw_ro)
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_float32_input_raises_typeerror_naming_float64():
    col = runes_driver_column()
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        for bad_key in ("p_layer", "t_layer", "gas_mmr", "surface_albedo", "flux_up", "flux_up_band"):
            kw = _lw_kwargs(col, nb_lw, _lw_outputs(32, 1, n_band=nb_lw))
            kw[bad_key] = np.zeros(kw[bad_key].shape, dtype=np.float32)
            with pytest.raises(TypeError, match="float64"):
                _socrates.longwave(h_lw, **kw)

        nb_sw = _socrates.spectrum_info(h_sw).n_band
        for bad_key in ("p_layer", "t_layer", "gas_mmr", "albedo_dir", "flux_direct", "flux_direct_band"):
            kw = _sw_kwargs(col, nb_sw, _sw_outputs(32, 1, n_band=nb_sw))
            kw[bad_key] = np.zeros(kw[bad_key].shape, dtype=np.float32)
            with pytest.raises(TypeError, match="float64"):
                _socrates.shortwave(h_sw, **kw)
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_mcica_without_data_raises():
    col = runes_driver_column()
    col["cloud_options"] = np.array([
        _socrates.CLOUD_COMBINE_ICE_WATER,
        _socrates.OVERLAP_MAX_RANDOM,
        _socrates.INHOM_MCICA,
        5,
        8,
    ], dtype=np.int32)
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        with pytest.raises(_socrates.SocratesError, match="McICA"):
            _socrates.longwave(h_lw, **_lw_kwargs(col, nb_lw, _lw_outputs(32, 1)))

        nb_sw = _socrates.spectrum_info(h_sw).n_band
        with pytest.raises(_socrates.SocratesError, match="McICA"):
            _socrates.shortwave(h_sw, **_sw_kwargs(col, nb_sw, _sw_outputs(32, 1)))
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_invalid_handle_raises_in_lw_sw():
    col = runes_driver_column()
    with pytest.raises(_socrates.SocratesError, match="handle"):
        _socrates.longwave(-1, **_lw_kwargs(col, 9, _lw_outputs(32, 1)))
    with pytest.raises(_socrates.SocratesError, match="handle"):
        _socrates.shortwave(999999, **_sw_kwargs(col, 6, _sw_outputs(32, 1)))


def test_wrong_band_count_raises():
    col = runes_driver_column()
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        with pytest.raises(ValueError, match="surface_albedo"):
            _socrates.longwave(h_lw, **_lw_kwargs(col, 6, _lw_outputs(32, 1)))
    finally:
        _socrates.free_spectrum(h_lw)


def test_partial_band_flux_args_raises():
    col = runes_driver_column()
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        kw_lw = _lw_kwargs(col, nb_lw, _lw_outputs(32, 1))
        kw_lw["flux_up_band"] = np.empty((nb_lw, 33, 1), dtype=np.float64)
        with pytest.raises(ValueError, match="band"):
            _socrates.longwave(h_lw, **kw_lw)

        nb_sw = _socrates.spectrum_info(h_sw).n_band
        kw_sw = _sw_kwargs(col, nb_sw, _sw_outputs(32, 1))
        kw_sw["flux_direct_band"] = np.empty((nb_sw, 33, 1), dtype=np.float64)
        with pytest.raises(ValueError, match="band"):
            _socrates.shortwave(h_sw, **kw_sw)
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_multi_profile_columns():
    col1 = runes_driver_column()
    col2 = runes_driver_column()
    col2["t_layer"] = col2["t_layer"] - 10.0
    col2["t_level"] = col2["t_level"] - 10.0
    col2["t_ground"] = col2["t_ground"] - 10.0
    col2["density"] = col2["p_layer"] / (287.026 * col2["t_layer"])
    col2["cos_zenith_angle"] = np.array([0.5], dtype=np.float64)

    both = {}
    for key in col1:
        v1, v2 = col1[key], col2[key]
        if isinstance(v1, np.ndarray) and key != "cloud_options":
            both[key] = np.concatenate([v1, v2], axis=-1)
        else:
            both[key] = v1

    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        out_1_lw = _lw_outputs(32, 1, n_band=nb_lw)
        out_2_lw = _lw_outputs(32, 1, n_band=nb_lw)
        out_b_lw = _lw_outputs(32, 2, n_band=nb_lw)
        _socrates.longwave(h_lw, **_lw_kwargs(col1, nb_lw, out_1_lw))
        _socrates.longwave(h_lw, **_lw_kwargs(col2, nb_lw, out_2_lw))
        _socrates.longwave(h_lw, **_lw_kwargs(both, nb_lw, out_b_lw))
        for k in out_b_lw:
            assert_allclose(out_b_lw[k][..., 0:1], out_1_lw[k], rtol=1e-14, atol=1e-14)
            assert_allclose(out_b_lw[k][..., 1:2], out_2_lw[k], rtol=1e-14, atol=1e-14)

        nb_sw = _socrates.spectrum_info(h_sw).n_band
        out_1_sw = _sw_outputs(32, 1, n_band=nb_sw)
        out_2_sw = _sw_outputs(32, 1, n_band=nb_sw)
        out_b_sw = _sw_outputs(32, 2, n_band=nb_sw)
        _socrates.shortwave(h_sw, **_sw_kwargs(col1, nb_sw, out_1_sw))
        _socrates.shortwave(h_sw, **_sw_kwargs(col2, nb_sw, out_2_sw))
        _socrates.shortwave(h_sw, **_sw_kwargs(both, nb_sw, out_b_sw))
        for k in out_b_sw:
            assert_allclose(out_b_sw[k][..., 0:1], out_1_sw[k], rtol=1e-14, atol=1e-14)
            assert_allclose(out_b_sw[k][..., 1:2], out_2_sw[k], rtol=1e-14, atol=1e-14)

        # Fortran-contiguous 2-column inputs and outputs give identical results.
        out_f_lw = {k: np.asfortranarray(np.zeros_like(v)) for k, v in out_b_lw.items()}
        kw_f_lw = {
            k: (np.asfortranarray(v) if isinstance(v, np.ndarray) and k not in out_f_lw else v)
            for k, v in _lw_kwargs(both, nb_lw, out_f_lw).items()
        }
        assert not kw_f_lw["p_layer"].flags.c_contiguous
        assert not out_f_lw["flux_up"].flags.c_contiguous
        _socrates.longwave(h_lw, **kw_f_lw)
        for k in out_b_lw:
            assert_array_equal(out_f_lw[k], out_b_lw[k])
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_invalid_scalar_and_int32_types_rejected():
    col = runes_driver_column()
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        for bad_opt in (
            np.zeros(5, dtype=np.int64),
            np.zeros(5, dtype=np.float64),
            np.zeros(4, dtype=np.int32),
        ):
            kw = _lw_kwargs(col, nb_lw, _lw_outputs(32, 1))
            kw["cloud_options"] = bad_opt
            exc = ValueError if bad_opt.dtype == np.int32 else TypeError
            with pytest.raises(exc):
                _socrates.longwave(h_lw, **kw)

        for bad_decorr in (None, True, "1000"):
            kw = _lw_kwargs(col, nb_lw, _lw_outputs(32, 1))
            kw["cloud_vertical_decorr"] = bad_decorr
            with pytest.raises(TypeError):
                _socrates.longwave(h_lw, **kw)
    finally:
        _socrates.free_spectrum(h_lw)


def _cloudy_column(cloud_frac=1.0, liq_mmr=2e-4, liq_dim=1e-5, layer_idx=1,
                   i_overlap=None, i_inhom=None):
    """Return a copy of ``runes_driver_column()`` with one liquid cloud layer near 850 hPa."""
    col = runes_driver_column()
    if layer_idx == 1:
        assert col["p_layer"][layer_idx, 0] == 85200.0
    if i_overlap is None:
        i_overlap = _socrates.OVERLAP_MAX_RANDOM
    if i_inhom is None:
        i_inhom = _socrates.INHOM_HOMOGENEOUS
    col["cloud_options"] = np.array([
        _socrates.CLOUD_COMBINE_ICE_WATER,
        i_overlap,
        i_inhom,
        5,
        8,
    ], dtype=np.int32)
    col["cloud_frac"][layer_idx, 0] = cloud_frac
    col["liq_frac"][layer_idx, 0] = cloud_frac
    col["liq_mmr"][layer_idx, 0] = liq_mmr
    col["liq_dim"][layer_idx, 0] = liq_dim
    return col


def test_cloud_off_ignores_cloud_arrays():
    col_zero = runes_driver_column()
    col_zero["cloud_options"][0] = _socrates.CLOUD_OFF

    col_nonzero = runes_driver_column()
    col_nonzero["cloud_options"] = np.array([
        _socrates.CLOUD_OFF,
        _socrates.OVERLAP_EXPONENTIAL_RANDOM,
        _socrates.INHOM_MCICA,
        99,
        99,
    ], dtype=np.int32)
    col_nonzero["cloud_frac"][1, 0] = 0.8
    col_nonzero["liq_frac"][1, 0] = 0.5
    col_nonzero["ice_frac"][1, 0] = 0.3
    col_nonzero["liq_mmr"][1, 0] = 5e-4
    col_nonzero["ice_mmr"][1, 0] = 2e-4
    col_nonzero["liq_dim"][1, 0] = 1e-5
    col_nonzero["ice_dim"][1, 0] = 5e-5

    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        out_lw_0 = _lw_outputs(32, 1, n_band=nb_lw)
        out_lw_nz = _lw_outputs(32, 1, n_band=nb_lw)
        _socrates.longwave(h_lw, **_lw_kwargs(col_zero, nb_lw, out_lw_0))
        _socrates.longwave(h_lw, **_lw_kwargs(col_nonzero, nb_lw, out_lw_nz))
        for key in out_lw_0:
            assert_array_equal(out_lw_nz[key], out_lw_0[key])

        nb_sw = _socrates.spectrum_info(h_sw).n_band
        out_sw_0 = _sw_outputs(32, 1, n_band=nb_sw)
        out_sw_nz = _sw_outputs(32, 1, n_band=nb_sw)
        _socrates.shortwave(h_sw, **_sw_kwargs(col_zero, nb_sw, out_sw_0))
        _socrates.shortwave(h_sw, **_sw_kwargs(col_nonzero, nb_sw, out_sw_nz))
        for key in out_sw_0:
            assert_array_equal(out_sw_nz[key], out_sw_0[key])
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_liquid_cloud_reduces_olr_and_increases_sw_up():
    col_clear = runes_driver_column()
    col_cloud = _cloudy_column(cloud_frac=1.0, liq_mmr=2e-4, liq_dim=1e-5)

    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        out_lw_clr = _lw_outputs(32, 1)
        out_lw_cld = _lw_outputs(32, 1)
        _socrates.longwave(h_lw, **_lw_kwargs(col_clear, nb_lw, out_lw_clr))
        _socrates.longwave(h_lw, **_lw_kwargs(col_cloud, nb_lw, out_lw_cld))
        assert out_lw_cld["flux_up"][-1, 0] < out_lw_clr["flux_up"][-1, 0] - 5.0
        assert_allclose(out_lw_cld["flux_up_clear"], out_lw_clr["flux_up"], rtol=1e-12, atol=1e-12)

        nb_sw = _socrates.spectrum_info(h_sw).n_band
        out_sw_clr = _sw_outputs(32, 1)
        out_sw_cld = _sw_outputs(32, 1)
        _socrates.shortwave(h_sw, **_sw_kwargs(col_clear, nb_sw, out_sw_clr))
        _socrates.shortwave(h_sw, **_sw_kwargs(col_cloud, nb_sw, out_sw_cld))
        assert out_sw_cld["flux_up"][-1, 0] > out_sw_clr["flux_up"][-1, 0] + 50.0
        assert_allclose(out_sw_cld["flux_up_clear"], out_sw_clr["flux_up"], rtol=1e-12, atol=1e-12)
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_cloud_effect_linear_in_fraction():
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        nb_sw = _socrates.spectrum_info(h_sw).n_band
        lw_cre = {}
        sw_cre = {}
        for frac in (0.25, 0.5, 1.0):
            col = _cloudy_column(cloud_frac=frac, liq_mmr=frac * 2e-4, liq_dim=1e-5)
            out_lw = _lw_outputs(32, 1)
            _socrates.longwave(h_lw, **_lw_kwargs(col, nb_lw, out_lw))
            lw_cre[frac] = out_lw["flux_up_clear"][-1, 0] - out_lw["flux_up"][-1, 0]

            out_sw = _sw_outputs(32, 1)
            _socrates.shortwave(h_sw, **_sw_kwargs(col, nb_sw, out_sw))
            sw_cre[frac] = out_sw["flux_up"][-1, 0] - out_sw["flux_up_clear"][-1, 0]

        assert lw_cre[1.0] > 5.0
        assert_allclose(lw_cre[0.5] / lw_cre[1.0], 0.5, atol=1e-6, rtol=0.0)
        assert_allclose(lw_cre[0.25] / lw_cre[1.0], 0.25, atol=1e-6, rtol=0.0)
        # In SW, Rayleigh scattering above the single cloudy layer reflects cloud-upward
        # diffuse flux back down across the whole column (~2% nonlinearity), still linear
        # in fraction rather than quadratic (~0.25 at frac=0.5).
        assert sw_cre[1.0] > 50.0
        assert_allclose(sw_cre[0.5] / sw_cre[1.0], 0.5, rtol=0.03, atol=0.0)
        assert_allclose(sw_cre[0.25] / sw_cre[1.0], 0.25, rtol=0.04, atol=0.0)
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_droplet_size_matters():
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_sw = _socrates.spectrum_info(h_sw).n_band
        out_10 = _sw_outputs(32, 1)
        out_20 = _sw_outputs(32, 1)
        _socrates.shortwave(h_sw, **_sw_kwargs(_cloudy_column(liq_dim=1e-5), nb_sw, out_10))
        _socrates.shortwave(h_sw, **_sw_kwargs(_cloudy_column(liq_dim=2e-5), nb_sw, out_20))
        assert abs(out_10["flux_up"][-1, 0] - out_20["flux_up"][-1, 0]) > 1.0
        assert out_10["flux_up"][-1, 0] > out_20["flux_up"][-1, 0]
    finally:
        _socrates.free_spectrum(h_sw)


def test_mcica_seeded_reproducible_and_sampling():
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        _socrates.load_mcica(str(FIXTURES / "mcica_data"), h_lw, is_sw=False)
        _socrates.load_mcica(str(FIXTURES / "mcica_data"), h_sw, is_sw=True)
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        nb_sw = _socrates.spectrum_info(h_sw).n_band

        col_hom = _cloudy_column(
            cloud_frac=0.5, liq_mmr=0.5 * 2e-4, liq_dim=1e-5,
            i_overlap=_socrates.OVERLAP_MAX_RANDOM, i_inhom=_socrates.INHOM_HOMOGENEOUS,
        )
        out_hom = _lw_outputs(32, 1)
        _socrates.longwave(h_lw, **_lw_kwargs(col_hom, nb_lw, out_hom))
        hom_olr = out_hom["flux_up"][-1, 0]

        col_a = _cloudy_column(
            cloud_frac=0.5, liq_mmr=0.5 * 2e-4, liq_dim=1e-5,
            i_overlap=_socrates.OVERLAP_MAX_RANDOM, i_inhom=_socrates.INHOM_MCICA,
        )
        col_a["rand_seed"] = np.array([101], dtype=np.int32)
        out_a1 = _lw_outputs(32, 1)
        out_a2 = _lw_outputs(32, 1)
        _socrates.longwave(h_lw, **_lw_kwargs(col_a, nb_lw, out_a1))
        _socrates.longwave(h_lw, **_lw_kwargs(col_a, nb_lw, out_a2))
        for key in out_a1:
            assert_array_equal(out_a1[key], out_a2[key])

        olrs = []
        for seed in range(1, 51):
            col_s = _cloudy_column(
                cloud_frac=0.5, liq_mmr=0.5 * 2e-4, liq_dim=1e-5,
                i_overlap=_socrates.OVERLAP_MAX_RANDOM, i_inhom=_socrates.INHOM_MCICA,
            )
            col_s["rand_seed"] = np.array([seed * 17 + 3], dtype=np.int32)
            out_s = _lw_outputs(32, 1)
            _socrates.longwave(h_lw, **_lw_kwargs(col_s, nb_lw, out_s))
            olrs.append(out_s["flux_up"][-1, 0])

        assert len(set(olrs)) > 10
        assert abs(np.mean(olrs) - hom_olr) < 1.0

        # SW McICA: seeded reproducibility and seed sensitivity.
        sw_a1 = _sw_outputs(32, 1)
        sw_a2 = _sw_outputs(32, 1)
        sw_b = _sw_outputs(32, 1)
        _socrates.shortwave(h_sw, **_sw_kwargs(col_a, nb_sw, sw_a1))
        _socrates.shortwave(h_sw, **_sw_kwargs(col_a, nb_sw, sw_a2))
        for key in sw_a1:
            assert_array_equal(sw_a1[key], sw_a2[key])
        col_b = _cloudy_column(
            cloud_frac=0.5, liq_mmr=0.5 * 2e-4, liq_dim=1e-5,
            i_overlap=_socrates.OVERLAP_MAX_RANDOM, i_inhom=_socrates.INHOM_MCICA,
        )
        col_b["rand_seed"] = np.array([202], dtype=np.int32)
        _socrates.shortwave(h_sw, **_sw_kwargs(col_b, nb_sw, sw_b))
        assert sw_a1["flux_up"][-1, 0] != sw_b["flux_up"][-1, 0]

        # Clear-sky column with McICA active matches clear-sky fluxes cleanly.
        col_clear = runes_driver_column()
        col_clear["cloud_options"] = np.array([
            _socrates.CLOUD_COMBINE_ICE_WATER,
            _socrates.OVERLAP_MAX_RANDOM,
            _socrates.INHOM_MCICA,
            5,
            8,
        ], dtype=np.int32)
        out_clr = _lw_outputs(32, 1)
        _socrates.longwave(h_lw, **_lw_kwargs(col_clear, nb_lw, out_clr))
        assert_array_equal(out_clr["flux_up"], out_clr["flux_up_clear"])
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)


def test_overlap_options_and_invalid_cloud_types_rejected():
    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        # Contiguous cloudy layers so max-random, random, and exponential-random differ.
        col_max = _cloudy_column(cloud_frac=0.5, liq_mmr=0.5 * 2e-4, liq_dim=1e-5, layer_idx=1)
        for k in (2, 3, 4):
            col_max["cloud_frac"][k, 0] = 0.5
            col_max["liq_frac"][k, 0] = 0.5
            col_max["liq_mmr"][k, 0] = 0.5 * 2e-4
            col_max["liq_dim"][k, 0] = 1e-5

        col_rnd = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in col_max.items()}
        col_rnd["cloud_options"][1] = _socrates.OVERLAP_RANDOM

        col_exp = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in col_max.items()}
        col_exp["cloud_options"][1] = _socrates.OVERLAP_EXPONENTIAL_RANDOM
        col_exp["cloud_vertical_decorr"] = 2.0e4

        out_max, out_rnd, out_exp = _lw_outputs(32, 1), _lw_outputs(32, 1), _lw_outputs(32, 1)
        _socrates.longwave(h_lw, **_lw_kwargs(col_max, nb_lw, out_max))
        _socrates.longwave(h_lw, **_lw_kwargs(col_rnd, nb_lw, out_rnd))
        _socrates.longwave(h_lw, **_lw_kwargs(col_exp, nb_lw, out_exp))
        assert out_rnd["flux_up"][-1, 0] < out_max["flux_up"][-1, 0]
        assert out_rnd["flux_up"][-1, 0] < out_exp["flux_up"][-1, 0] < out_max["flux_up"][-1, 0]

        for idx, bad_type in ((3, 0), (3, 99), (4, 0), (4, 99)):
            bad_col = _cloudy_column()
            bad_col["cloud_options"][idx] = bad_type
            with pytest.raises(_socrates.SocratesError):
                _socrates.longwave(h_lw, **_lw_kwargs(bad_col, nb_lw, _lw_outputs(32, 1)))
    finally:
        _socrates.free_spectrum(h_lw)


def test_matches_giri_h2o_only_column():
    with np.load(FIXTURES / "giri_h2o_column.npz") as data:
        p_layer = np.array(data["p_layer"], dtype=np.float64)
        n_layer, n_profile = p_layer.shape
        assert (n_layer, n_profile) == (30, 1)
        assert not bool(data["lw_l_rayleigh"])
        assert bool(data["sw_l_rayleigh"])

        zeros_layer = np.zeros((n_layer, n_profile), dtype=np.float64)
        gas_mmr = np.zeros((_socrates.NUM_GAS_IDS, n_layer, n_profile), dtype=np.float64)
        gas_mmr[0] = data["h2o"]  # ip_h2o = 1; every other gas is zero

        col = {
            "p_layer": p_layer,
            "t_layer": np.array(data["t_layer"], dtype=np.float64),
            "p_level": np.array(data["p_level"], dtype=np.float64),
            "t_level": np.array(data["t_level"], dtype=np.float64),
            "mass": np.array(data["mass"], dtype=np.float64),
            "density": np.array(data["density"], dtype=np.float64),
            "cp": np.array(data["cp"], dtype=np.float64),
            "gas_mmr": gas_mmr,
            "t_ground": np.array(data["t_ground"], dtype=np.float64),
            "cos_zenith_angle": np.array(data["cos_zenith_angle"], dtype=np.float64),
            "solar_irrad": np.array(data["solar_irrad"], dtype=np.float64),
            "cloud_options": np.array([_socrates.CLOUD_OFF, 0, 0, 5, 8], dtype=np.int32),
            "cloud_vertical_decorr": 0.0,
            "rand_seed": np.array([1], dtype=np.int32),
            "cloud_frac": zeros_layer.copy(),
            "liq_frac": zeros_layer.copy(),
            "ice_frac": zeros_layer.copy(),
            "liq_mmr": zeros_layer.copy(),
            "ice_mmr": zeros_layer.copy(),
            "liq_dim": zeros_layer.copy(),
            "ice_dim": zeros_layer.copy(),
        }
        albedo_lw = float(data["albedo_lw"])
        albedo_sw = float(data["albedo_sw"])
        lw_flux_down_ref = np.array(data["lw_flux_down"], dtype=np.float64)
        lw_flux_up_ref = np.array(data["lw_flux_up"], dtype=np.float64)
        lw_hr_ref = np.array(data["lw_heating_rate"], dtype=np.float64)
        sw_flux_down_ref = np.array(data["sw_flux_down"], dtype=np.float64)
        sw_flux_up_ref = np.array(data["sw_flux_up"], dtype=np.float64)
        sw_hr_ref = np.array(data["sw_heating_rate"], dtype=np.float64)

    h_lw = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    h_sw = _socrates.load_spectrum(str(FIXTURES / "sp_sw_ga9"))
    try:
        nb_lw = _socrates.spectrum_info(h_lw).n_band
        out_lw = _lw_outputs(n_layer, n_profile)
        kw_lw = _lw_kwargs(col, nb_lw, out_lw)
        kw_lw["surface_albedo"][:] = albedo_lw
        _socrates.longwave(h_lw, **kw_lw)

        nb_sw = _socrates.spectrum_info(h_sw).n_band
        out_sw = _sw_outputs(n_layer, n_profile)
        kw_sw = _sw_kwargs(col, nb_sw, out_sw)
        kw_sw["albedo_dir"][:] = albedo_sw
        kw_sw["albedo_diff"][:] = albedo_sw
        _socrates.shortwave(h_sw, **kw_sw)
    finally:
        _socrates.free_spectrum(h_lw)
        _socrates.free_spectrum(h_sw)

    assert_allclose(out_lw["flux_down"], lw_flux_down_ref, rtol=1e-6)
    assert_allclose(out_lw["flux_up"], lw_flux_up_ref, rtol=1e-6)
    assert_allclose(out_lw["heating_rate"], lw_hr_ref, rtol=1e-6)
    assert_allclose(out_sw["flux_down"], sw_flux_down_ref, rtol=1e-6)
    assert_allclose(out_sw["flux_up"], sw_flux_up_ref, rtol=1e-6)
    assert_allclose(out_sw["heating_rate"], sw_hr_ref, rtol=1e-6)


@pytest.mark.parametrize("call", ["socrates_lw", "socrates_sw"])
def test_socrates_bare_call_does_the_wrappers_work(call):
    assert call in BARE_CALLS
    run_bare, _, bare = bare_call(call)
    run_bare()

    col = runes_driver_column()
    spec_name = "sp_lw_ga9" if call == "socrates_lw" else "sp_sw_ga9"
    h = _socrates.load_spectrum(str(FIXTURES / spec_name))
    try:
        n_band = _socrates.spectrum_info(h).n_band
        if call == "socrates_lw":
            kw = _lw_kwargs(col, n_band, _lw_outputs(32, 1))
            _socrates.longwave(h, **kw)
        else:
            kw = _sw_kwargs(col, n_band, _sw_outputs(32, 1))
            _socrates.shortwave(h, **kw)
    finally:
        _socrates.free_spectrum(h)

    wrapper = {name: val for name, val in kw.items() if isinstance(val, np.ndarray)}
    assert set(wrapper) == set(bare)
    for name in wrapper:
        assert_array_equal(bare[name], wrapper[name], err_msg=name)
    assert np.all(wrapper["flux_up"] > 0)


@pytest.mark.skipif(
    os.environ.get("CLIMT_SPEED_GATES") != "1",
    reason="speed gate against bare cffi call; set CLIMT_SPEED_GATES=1 to run it",
)
def test_socrates_not_slower_than_bare():
    calls = ("socrates_lw", "socrates_sw")
    assert all(c in BARE_CALLS for c in calls)
    wrapper, bare = time_calls_and_bare_min_of_runs(runs=5, calls=calls)
    failures = []
    for call in calls:
        ratio = wrapper[call] / bare[call]
        if ratio > 1.10:
            failures.append(
                "%s: wrapper %.2f us / bare %.2f us = %.3f > 1.10"
                % (call, wrapper[call], bare[call], ratio)
            )
    assert not failures, "; ".join(failures)


def _raw_spectrum_info(h, capacity, buf_len):
    """Call the binder's spectrum_info directly with a given wavelength capacity."""
    ffi, lib = _socrates.ffi, _socrates.lib
    wl_short = np.full(buf_len, -7.0)
    wl_long = np.full(buf_len, -7.0)
    gas_ids = np.zeros(_socrates.NUM_GAS_IDS, dtype=np.int32)
    n_band = ffi.new("int32_t *", capacity)
    n_gases = ffi.new("int32_t *")
    msg_buf, msg_len, status = _socrates._message_buffer()
    lib.socrates_spectrum_info(
        ffi.new("int32_t *", h), n_band,
        ffi.from_buffer("double[]", wl_short), ffi.from_buffer("double[]", wl_long),
        ffi.new("int32_t *", _socrates.NUM_GAS_IDS), ffi.from_buffer("int32_t[]", gas_ids),
        n_gases, status, msg_buf, msg_len,
    )
    msg = ffi.string(msg_buf, max(0, int(msg_len[0]))).decode()
    return int(status[0]), int(n_band[0]), wl_short, wl_long, msg


def test_spectrum_info_size_query_and_capacity():
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        for cap in (0, -5):
            status, nb, ws, wl, _ = _raw_spectrum_info(h, cap, 1)
            assert status == 0 and nb == 9
            assert ws[0] == -7.0 and wl[0] == -7.0  # buffers untouched
        status, nb, ws, wl, msg = _raw_spectrum_info(h, 8, 9)
        assert status == 1 and "smaller than n_band" in msg
        assert np.all(ws == -7.0) and np.all(wl == -7.0)
        status, nb, ws, _, _ = _raw_spectrum_info(h, 9, 9)
        assert status == 0 and nb == 9 and np.all(ws > 0)
    finally:
        _socrates.free_spectrum(h)


def test_spectrum_info_unknown_handle_raises():
    h = _socrates.load_spectrum(str(FIXTURES / "sp_lw_ga9"))
    try:
        del _socrates._handle_bands[h]
        with pytest.raises(_socrates.SocratesError, match="invalid spectrum handle"):
            _socrates.spectrum_info(h)
    finally:
        _socrates._handle_bands[h] = 9
        _socrates.free_spectrum(h)


def _run_isolated(code, timeout=60):
    """Run code in a fresh interpreter so a hang or Fortran abort cannot kill pytest."""
    import subprocess
    return subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, timeout=timeout
    )


def _expect_file_error(code):
    proc = _run_isolated(code)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "RAISED" in proc.stdout, proc.stdout + proc.stderr


def _mcica_code(fixtures, mcica_path):
    return (
        "from climt_fortran import _socrates\n"
        "h = _socrates.load_spectrum(%r)\n"
        "try:\n"
        "    _socrates.load_mcica(%r, h, is_sw=False)\n"
        "except ValueError as e:\n"
        "    assert isinstance(e, _socrates.SocratesError)\n"
        "    assert %r in str(e)\n"
        "    print('RAISED', e)\n"
        % (str(fixtures / "sp_lw_ga9"), str(mcica_path), str(mcica_path))
    )


def test_empty_mcica_file_raises(tmp_path):
    bad = tmp_path / "mcica_empty"
    bad.write_text("")
    _expect_file_error(_mcica_code(FIXTURES, bad))


def test_spectral_file_as_mcica_raises():
    _expect_file_error(_mcica_code(FIXTURES, FIXTURES / "sp_sw_ga9"))


def test_mcica_without_end_raises(tmp_path):
    bad = tmp_path / "mcica_noend"
    text = (FIXTURES / "mcica_data").read_text()
    bad.write_text(text[: text.index("\n*END")])
    _expect_file_error(_mcica_code(FIXTURES, bad))


def test_truncated_spectral_file_raises(tmp_path):
    bad = tmp_path / "sp_lw_trunc"
    bad.write_bytes((FIXTURES / "sp_lw_ga9").read_bytes()[:3000])
    shutil.copy(FIXTURES / "sp_lw_ga9_k", tmp_path / "sp_lw_trunc_k")
    code = (
        "from climt_fortran import _socrates\n"
        "try:\n"
        "    _socrates.load_spectrum(%r)\n"
        "except ValueError as e:\n"
        "    assert 'not closed by *END' in str(e)\n"
        "    print('RAISED', e)\n" % str(bad)
    )
    _expect_file_error(code)


def test_k_file_without_directives_raises(tmp_path):
    shutil.copy(FIXTURES / "sp_lw_ga9", tmp_path / "sp_lw_x")
    (tmp_path / "sp_lw_x_k").write_text("")
    code = (
        "from climt_fortran import _socrates\n"
        "try:\n"
        "    _socrates.load_spectrum(%r)\n"
        "except ValueError as e:\n"
        "    assert 'sp_lw_x_k' in str(e)\n"
        "    print('RAISED', e)\n" % str(tmp_path / "sp_lw_x")
    )
    _expect_file_error(code)
