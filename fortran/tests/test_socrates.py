"""Tests for climt_fortran._socrates handle management, metadata, and error paths."""

from pathlib import Path
import shutil

import numpy as np
import pytest

from climt_fortran import _socrates

FIXTURES = Path(__file__).parent / "fixtures" / "socrates"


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
