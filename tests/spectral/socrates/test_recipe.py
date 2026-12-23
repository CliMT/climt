"""Recipe loading and validation (recipe.py)."""
import textwrap

import pytest

from scripts.spectral.socrates.recipe import Recipe

BASE = """
format = "socrates"
kind = "lw"
name = "toy"
[bands]
edges_cm1 = [[600.0, 700.0], [700.0, 800.0]]
[weighting]
kind = "planck"
[socrates.grid]
pressures_pa = [1.0e2, 1.0e4, 1.0e5]
temperatures_k = [200.0, 280.0]
continuum_temperatures_k = [200.0, 250.0, 300.0]
"""


def _load(tmp_path, text):
    path = tmp_path / "r.toml"
    path.write_text(textwrap.dedent(text))
    return Recipe.load(str(path))


def test_recipe_rejects_unknown_key(tmp_path):
    good = BASE + """
[lines.CO2]
cutoff_cm1 = 25.0
[lines.CO2.socrates]
max_path_kg_m2 = 1.0e5
"""
    _load(tmp_path, good)
    for bad, key in [
        ("colour = 'blue'\n" + good, "colour"),
        (good + "tolerence = 1.0e-3\n", "lines.CO2.socrates.tolerence"),
        (good.replace("cutoff_cm1 = 25.0", "cutoff_cm1 = 25.0\ncut_off = 3.0"),
         "lines.CO2.cut_off"),
        (good.replace("kind = \"planck\"", "kind = \"planck\"\nenhanse = true"),
         "weighting.enhanse"),
    ]:
        with pytest.raises(ValueError, match=key.replace(".", r"\.")):
            _load(tmp_path, bad)


def test_overlap_default(tmp_path, monkeypatch):
    # Parsing only resolves the socrates: path; the file is not read.
    monkeypatch.setenv("SOCRATES_SRC", str(tmp_path))
    text = BASE + """
[lines.CO2]
cutoff_cm1 = 25.0
[lines.CO2.socrates]
max_path_kg_m2 = 1.0e5
[lines.H2O]
cutoff_cm1 = 25.0
[lines.H2O.socrates]
max_path_kg_m2 = 1.1e3
[continua.H2O-H2O]
source = "mt_ckd_self"
[continua.H2O-H2O.socrates]
max_path_kg2_m5 = 1.1e3
use_line_weights_of = "H2O"
[continua.CO2-CO2]
source = "hitran_cia"
file = "socrates:continua/CO2-CO2_2018.cia"
[continua.CO2-CO2.socrates]
max_path_kg2_m5 = 1.0e6
"""
    r = _load(tmp_path, text)
    assert r.gas_index("H2O") == 2
    assert r.continua["H2O-H2O"].overlap == r.gas_index("H2O")
    assert r.continua["CO2-CO2"].overlap == 0
    # An explicit overlap wins (Giri's TRAPPIST file uses 0).
    r0 = _load(tmp_path, text.replace('use_line_weights_of = "H2O"',
                                      'use_line_weights_of = "H2O"\noverlap = 0'))
    assert r0.continua["H2O-H2O"].overlap == 0


def test_continuum_bands(tmp_path):
    """`continuum_bands`: the bands where -k and -x apply (Giri's TRAPPIST SW
    and the Mars SW scripts fit H2O in the visible bands without them)."""
    text = BASE + """
[lines.H2O]
cutoff_cm1 = 25.0
[lines.H2O.socrates]
max_path_kg_m2 = 1.1e3
subtract_cutoff_value = true
foreign_continuum = "mt_ckd"
"""
    r = _load(tmp_path, text)
    assert r.lines["H2O"].continuum_bands == [1, 2]
    assert r.lines["H2O"].options(1) == (True, "mt_ckd")
    r = _load(tmp_path, text + "continuum_bands = [2]\n")
    assert r.lines["H2O"].options(1) == (False, None)
    assert r.lines["H2O"].options(2) == (True, "mt_ckd")
    with pytest.raises(ValueError, match="subset"):
        _load(tmp_path, text.replace("[lines.H2O.socrates]", "bands = [1]\n[lines.H2O.socrates]")
              + "continuum_bands = [2]\n")
    with pytest.raises(ValueError, match="continuum_bands"):
        _load(tmp_path, text + "continuum_bands = [3]\n")
