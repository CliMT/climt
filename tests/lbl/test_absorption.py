"""absorption_coefficient and cross_section, the functions a student calls."""
import re

import numpy as np
import pytest

hapi = pytest.importorskip("hapi")

from climt.lbl import absorption_coefficient, cross_section, kernel, molar_mass  # noqa: E402
from climt.lbl.absorption import gas_settings, load_gas_lines  # noqa: E402
from climt.lbl.lines import HITRAN_MOLECULE_ID, adjust_lines, load_lines  # noqa: E402
from tests.lbl.conftest import one_line_par, synthetic_record  # noqa: E402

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
    assert sigma.sum() * 0.001 / 1e-20 == pytest.approx(1.0 - wings, rel=1e-3)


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


@pytest.mark.parametrize("spacing", [0.01, 0.05, 0.1, 0.5])
def test_k_is_the_line_sum_on_a_grid_of_any_spacing(synthetic_hitran, spacing):
    nu = 900.0 + spacing * np.arange(round(200.0 / spacing) + 1)
    lines = load_gas_lines("H2O", nu)
    k = absorption_coefficient("H2O", nu, 2e4, 220.0, 1e-3, continuum=False, lines=lines)
    every_line = kernel.absorption(900.0, spacing, nu.size, adjust_lines(lines, 220.0, 2e4, 1e-3),
                                   25.0, subtract_cutoff=True, T=220.0, brute=True)
    error = np.abs(k / every_line - 1.0)
    assert np.median(error) < 0.003 and np.percentile(error, 99) < 0.05


@pytest.mark.parametrize("gas, iso", [("H2O", 2), ("CO2", 3), ("CH4", 3)])
def test_cross_section_of_a_minor_isotopologue(tmp_path, gas, iso):
    # k is per kg of the gas, taken to weigh what its main isotopologue does
    path = tmp_path / "one.par"
    path.write_text(synthetic_record(HITRAN_MOLECULE_ID[gas], iso, 667.0, 1e-20) + "\n")
    sigma = cross_section(gas, NU, 1e4, 296.0, 4e-4, source=str(path), chi_factor=None,
                          isotopologues="all", continuum=False)
    wings = 2 * 0.07 * 1e4 / 101325.0 / np.pi / 7.0
    assert sigma.sum() * 0.001 / 1e-20 == pytest.approx(1.0 - wings, rel=2e-3)


def test_a_par_file_gives_the_isotopologues_asked_for(tmp_path):
    path = tmp_path / "two.par"
    path.write_text(synthetic_record(2, 1, 667.0, 1e-20) + "\n"
                    + synthetic_record(2, 2, 670.0, 1e-20) + "\n")
    for wanted, found in (((1,), [1]), ((2,), [2]), ("all", [1, 2])):
        lines = load_gas_lines("CO2", NU, source=str(path), isotopologues=wanted)
        assert list(lines.iso_id) == found


def test_a_par_file_without_the_gas_is_an_error(tmp_path):
    par = one_line_par(tmp_path / "one.par")
    with pytest.raises(ValueError, match="no lines of O3.*one.par"):
        load_gas_lines("O3", NU, source=par)
    # the gas is there, but far away: nothing to absorb, and no error
    assert load_gas_lines("CO2", np.arange(2000.0, 2010.0, 0.1), source=par).nu.size == 0
