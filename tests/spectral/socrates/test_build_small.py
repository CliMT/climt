"""End-to-end build of a toy spectral file (build.py), checked in SOCRATES."""
import json
from pathlib import Path
import os
import textwrap

import numpy as np
import pytest

from scripts.spectral.socrates.build import build  # noqa: E402
from scripts.spectral.socrates.harness import harness  # noqa: E402
from scripts.spectral.socrates.recipe import Recipe  # noqa: E402
from scripts.spectral.socrates.specfile import read_spectral_file  # noqa: E402
from tests.spectral.conftest import R_AIR, standard_column  # noqa: E402

TOY = """
format = "socrates"
kind = "lw"
name = "sp_lw_toy_co2"
[bands]
edges_cm1 = [[600.0, 700.0], [700.0, 800.0]]
[weighting]
kind = "planck"
[socrates.grid]
pressures_pa = [1.0e2, 1.0e4, 1.0e5]
temperatures_k = [200.0, 280.0]
[socrates.planck_table]
t_min = 1.0
t_max = 500.0
n = 500
[lines.CO2]
source = "hitran"
cutoff_cm1 = 25.0
self_broadening_fractions = [0.0, 1.0]
line_profile = "co2_perrin_hartmann_1989"
[lines.CO2.socrates]
max_path_kg_m2 = 1.0e5
resolution_cm1 = 0.01
tolerance = 1.0e-3
"""


@pytest.mark.socrates_harness
def test_build_two_band_toy(tmp_path, synthetic_hitran):
    rpath = tmp_path / "toy.toml"
    rpath.write_text(textwrap.dedent(TOY))
    recipe = Recipe.load(str(rpath))
    out = str(tmp_path / "out")
    path = build(recipe, out)
    assert os.path.exists(path) and os.path.exists(path + "_k")

    spec = read_spectral_file(path)
    assert spec.n_band == 2
    assert spec.gases == [2]
    assert spec.band_gases == [[1], [1]]
    assert spec.lookup_t.shape == (3, 2)
    for g in spec.gas_k:
        assert len(g.k) >= 1
        assert g.lookup.shape == (len(g.k), 3, 2, 2)
        assert np.all(np.isfinite(g.lookup)) and np.all(g.lookup >= 0.0)

    p, t, gases = standard_column()
    with_co2 = harness.column_fluxes("lw", path, p, t, gases, r_gas=R_AIR)
    no_co2 = harness.column_fluxes("lw", path, p, t, {"co2": 0.0}, r_gas=R_AIR)
    olr, olr0 = with_co2["flux_up"][0], no_co2["flux_up"][0]
    print(f"toy OLR with CO2 {olr:.3f}, without {olr0:.3f} W m-2")
    assert np.isfinite(olr) and np.isfinite(olr0)
    assert olr0 - olr > 1.0

    log = json.loads(Path(os.path.join(out, "sp_lw_toy_co2.build.json")).read_text())
    assert [b["band"] for b in log["bands"]] == [1, 2]
    assert os.path.exists(os.path.join(out, "cache", "CO2_b1.npz"))

    # A rebuild reuses the cache and writes the same file.
    text = Path(path).read_text() + Path(path + "_k").read_text()
    build(recipe, out)
    log = json.loads(Path(os.path.join(out, "sp_lw_toy_co2.build.json")).read_text())
    assert all(a["cached"] for b in log["bands"] for a in b["absorbers"])
    assert Path(path).read_text() + Path(path + "_k").read_text() == text


@pytest.mark.socrates_harness
def test_cache_miss_when_fit_input_changes(tmp_path, synthetic_hitran):
    """A changed input that drives a fit (here the line cut-off) refits; an
    unchanged recipe is all cache hits."""
    out = str(tmp_path / "out")
    rpath = tmp_path / "toy.toml"
    rpath.write_text(textwrap.dedent(TOY))
    log_path = os.path.join(out, "sp_lw_toy_co2_bands_1.build.json")

    def cached(text):
        rpath.write_text(textwrap.dedent(text))
        build(Recipe.load(str(rpath)), out, bands=[1])
        return [a["cached"] for b in json.loads(Path(log_path).read_text())["bands"]
                for a in b["absorbers"]]

    assert cached(TOY) == [False]
    assert cached(TOY) == [True]
    assert cached(TOY.replace("cutoff_cm1 = 25.0", "cutoff_cm1 = 20.0")) == [False]


def test_hash_sees_active_sources_of_gas_with_lines_and_xsc(tmp_path):
    """Review I1: for a gas with both [lines.X] and [xsc.X], which source is
    active in a band drives the fit, so it must be in the hash; for a gas with
    one source, editing `bands` must leave the hash of other bands alone."""
    from scripts.spectral.socrates.build import _gas_hash
    base = textwrap.dedent(TOY) + textwrap.dedent("""
    [lines.O3]
    cutoff_cm1 = 25.0
    bands = BANDS
    [lines.O3.socrates]
    max_path_kg_m2 = 10.0
    [socrates.xsc.O3]
    file = "missing.xsc"
    """)

    def hashes(o3_bands, co2_bands="[1, 2]"):
        text = base.replace("BANDS", o3_bands).replace(
            "[lines.CO2.socrates]", f"bands = {co2_bands}\n[lines.CO2.socrates]")
        r = Recipe.from_dict(__import__("tomllib").loads(text), str(tmp_path / "r.toml"))
        return {g: _gas_hash(r, g, 2, []) for g in ("CO2", "O3")}

    both, lines_b1 = hashes("[1, 2]"), hashes("[1]")
    assert both["O3"] != lines_b1["O3"]          # band 2: lines+xsc vs xsc only
    assert both["CO2"] == lines_b1["CO2"]
    assert hashes("[1, 2]", co2_bands="[2]")["CO2"] == both["CO2"]


def test_continuum_bands_options_and_hash(tmp_path):
    """Outside `continuum_bands` the fit runs without -k and -x and hashes
    differently; inside, the hash equals that of a recipe without the key, so
    existing caches stay valid. The cut-off subtraction stays H2O-only."""
    from scripts.spectral.socrates.build import _gas_hash, _line_options
    text = textwrap.dedent(TOY) + textwrap.dedent("""
    [lines.H2O]
    cutoff_cm1 = 25.0
    [lines.H2O.socrates]
    max_path_kg_m2 = 1.1e3
    subtract_cutoff_value = true
    foreign_continuum = "mt_ckd"
    """)
    tl = __import__("tomllib")
    full = Recipe.from_dict(tl.loads(text), str(tmp_path / "r.toml"))
    split = Recipe.from_dict(tl.loads(text + "continuum_bands = [2]\n"),
                             str(tmp_path / "r.toml"))
    assert _line_options(full, "H2O", 1) == (True, "mt_ckd")
    assert _line_options(split, "H2O", 1) == (False, None)
    assert _line_options(split, "H2O", 2) == (True, "mt_ckd")
    assert _gas_hash(split, "H2O", 2, []) == _gas_hash(full, "H2O", 2, [])
    assert _gas_hash(split, "H2O", 1, []) != _gas_hash(full, "H2O", 1, [])
    assert _gas_hash(split, "CO2", 1, []) == _gas_hash(full, "CO2", 1, [])
    co2_sub = Recipe.from_dict(tl.loads(text.replace(
        "[lines.CO2.socrates]",
        "[lines.CO2.socrates]\nsubtract_cutoff_value = true")),
        str(tmp_path / "r.toml"))
    assert _line_options(co2_sub, "CO2", 1) == (False, None)


def test_source_by_band_hash_and_loader(tmp_path, monkeypatch):
    """`source_by_band` changes the line source of one band only: that band's
    fit loads lines from the given file and hashes differently; every other
    band hashes exactly as a recipe without the key, so its cached fit is
    reused."""
    from scripts.spectral.socrates import build as build_mod
    from scripts.spectral.data import lines as lines_mod
    from scripts.spectral.socrates.build import _gas_hash
    par = tmp_path / "co2_all_iso.par"
    par.write_text(" 21  750.000000 1.000E-20 1.000E+00.07000.090  100.00000.75 0.000000\n")
    tl = __import__("tomllib")
    base = textwrap.dedent(TOY)
    plain = Recipe.from_dict(tl.loads(base), str(tmp_path / "r.toml"))
    over = Recipe.from_dict(tl.loads(base.replace(
        'line_profile = "co2_perrin_hartmann_1989"',
        f'line_profile = "co2_perrin_hartmann_1989"\nsource_by_band = {{2 = "{par.name}"}}')),
        str(tmp_path / "r.toml"))
    assert over.lines["CO2"].source_for(1) == "hitran"
    assert over.lines["CO2"].source_for(2) == str(par)
    assert _gas_hash(over, "CO2", 1, []) == _gas_hash(plain, "CO2", 1, [])
    assert _gas_hash(over, "CO2", 2, []) != _gas_hash(plain, "CO2", 2, [])

    seen = []

    def fake_load(gas, lo, hi, source, **kw):
        seen.append(source)
        return lines_mod._load_par(str(par), 2, 1e9, 1e9 + 1)      # no lines

    monkeypatch.setattr(lines_mod, "load_lines", fake_load)
    for band, (lo, hi) in ((1, (600.0, 700.0)), (2, (700.0, 800.0))):
        build_mod._fit_gas(over, "CO2", band, lo, hi, [], None, {})
    assert seen == ["hitran", str(par)]

    with pytest.raises(ValueError, match="source_by_band"):
        Recipe.from_dict(tl.loads(base.replace(
            "self_broadening_fractions", 'bands = [1]\nsource_by_band = {2 = "x.par"}\n'
            "self_broadening_fractions")), str(tmp_path / "r.toml"))
