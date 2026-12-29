"""absorption_coefficient and cross_section, the functions a student calls."""
import re

import numpy as np
import pytest

hapi = pytest.importorskip("hapi")

from climt.lbl import absorption_coefficient, cross_section, molar_mass  # noqa: E402
from climt.lbl.absorption import gas_settings, load_gas_lines  # noqa: E402
from climt.lbl.lines import adjust_lines, load_lines  # noqa: E402
from tests.lbl.conftest import one_line_par  # noqa: E402

NU = np.arange(660.0, 674.0, 0.001)


def test_single_line_integrates_to_its_strength(tmp_path):
    par = one_line_par(tmp_path / "one.par")
    nu = np.arange(567.0, 767.0, 0.001)
    k = absorption_coefficient("CO2", nu, 1e5, 296.0, 4e-4, source=par, chi_factor=None)
    strength = adjust_lines(load_lines("CO2", 0.0, 2000.0, par), 296.0, 1e5, 4e-4)[1][0]
    # the Lorentz wings beyond the 100 cm-1 cut-off hold 0.04 %
    assert k.sum() * 0.001 == pytest.approx(strength, rel=1e-3)


def test_co2_chi_factor_is_on_by_default(tmp_path):
    par = one_line_par(tmp_path / "one.par")
    nu = np.arange(690.0, 700.0, 0.01)          # 23-33 cm-1 from the line
    args = ("CO2", nu, 1e5, 296.0, 4e-4)
    on = absorption_coefficient(*args, source=par)
    off = absorption_coefficient(*args, source=par, chi_factor=None)
    assert np.all(on < 0.5 * off)


def test_halving_the_pressure_doubles_the_peak(tmp_path):
    par = one_line_par(tmp_path / "one.par")
    peak = [absorption_coefficient("CO2", NU, p, 296.0, 4e-4, source=par).max()
            for p in (1e5, 5e4)]
    assert peak[1] / peak[0] == pytest.approx(2.0, rel=0.02)


def test_cross_section_is_k_per_molecule(tmp_path):
    par = one_line_par(tmp_path / "one.par", S=1e-20)
    sigma = cross_section("CO2", NU, 1e4, 296.0, 4e-4, source=par, chi_factor=None)
    # cm2 per molecule: its integral is HITRAN's own line intensity
    wings = 2 * 0.07 * 1e4 / 101325.0 / np.pi / 7.0
    assert sigma.sum() * 0.001 == pytest.approx(1e-20 * (1.0 - wings), rel=1e-3)


def test_molar_mass_is_the_main_isotopologues():
    assert molar_mass("co2") == pytest.approx(43.98983e-3, rel=1e-6)


def test_default_isotopologue_is_the_main_one(synthetic_hitran):
    absorption_coefficient("H2O", np.arange(1000.0, 1010.0, 0.01), 1e5, 280.0, 0.01,
                           continuum=False)
    assert [ids for _, ids, _, _ in synthetic_hitran.calls] == [[hapi.ISO[(1, 1)][0]]]


def test_all_isotopologues_on_request(synthetic_hitran):
    absorption_coefficient("H2O", np.arange(1000.0, 1010.0, 0.01), 1e5, 280.0, 0.01,
                           continuum=False, isotopologues="all")
    assert len(synthetic_hitran.calls[0][1]) > 1


def test_lines_beyond_the_grid_reach_in(synthetic_hitran):
    load_gas_lines("H2O", np.arange(1000.0, 1010.0, 0.01))
    load_gas_lines("H2O", np.arange(10.0, 12.0, 0.01))
    ranges = [(lo, hi) for _, _, lo, hi in synthetic_hitran.calls]
    assert ranges[0] == pytest.approx((975.0, 1034.99))
    assert ranges[1][0] == 0.0


def test_water_continuum_adds_self_and_foreign(synthetic_hitran, synthetic_mtckd):
    nu = np.arange(1000.0, 1010.0, 0.01)

    def continuum(p, vmr):
        k = [absorption_coefficient("H2O", nu, p, 280.0, vmr, continuum=c) for c in (True, False)]
        return (k[0] - k[1]).mean()
    foreign = continuum(1e5, 0.0)
    assert foreign > 0
    assert continuum(5e4, 0.0) == pytest.approx(0.5 * foreign, rel=1e-6)
    # per kg of vapour: self part proportional to the vapour, foreign to the rest
    self_part = continuum(1e5, 1.0)
    assert continuum(1e5, 0.3) == pytest.approx(0.3 * self_part + 0.7 * foreign, rel=1e-6)


def test_gas_settings():
    assert gas_settings("H2O") == (25.0, True, None, True)
    assert gas_settings("co2") == (100.0, False, "co2_perrin_hartmann_1989", False)
    assert gas_settings("O3") == (25.0, False, None, False)


def test_uneven_grid_rejected():
    with pytest.raises(ValueError, match="uniform"):
        absorption_coefficient("H2O", np.array([1000.0, 1000.1, 1000.3]), 1e5, 280.0, 0.01)


def test_unknown_gas_rejected():
    with pytest.raises(ValueError, match="XY"):
        absorption_coefficient("XY", NU, 1e5, 280.0, 0.01)


def test_offline_empty_cache_message(tmp_path, monkeypatch):
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path))
    monkeypatch.setenv("CLIMT_HITRAN_OFFLINE", "1")
    with pytest.raises(FileNotFoundError) as err:
        absorption_coefficient("CO2", np.arange(600.0, 700.0, 0.01), 1e5, 280.0, 4e-4)
    assert re.search(r"CO2.*500-799.99 cm-1.*" + re.escape(str(tmp_path)), str(err.value))
    assert "CLIMT_HITRAN_DIR" in str(err.value)
