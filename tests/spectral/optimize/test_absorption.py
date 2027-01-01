"""Per-gas absorption on a column (optimize/absorption.py). Line lists and the
MT_CKD coefficients are synthetic: no network, no shared cache."""
import dataclasses

import numpy as np
import pytest

from scripts.spectral.cork.build import add_cia, kappa_call_args, nu_grid, resolve_data
from scripts.spectral.data import lbl, mtckd
from scripts.spectral.data.kappa import kappa_grid
from scripts.spectral.optimize import absorption
from scripts.spectral.optimize.absorption import resolve_recipe
from scripts.spectral.optimize.profiles import Profile

from ..conftest import SyntheticFetch
from .conftest import recipe_from

RECIPE = """
format = "cork"
kind = "lw"
name = "three_gases"
[bands]
edges_cm1 = [600.0, 700.0]
[lines.H2O]
cutoff_cm1 = 25.0
[lines.CO2]
cutoff_cm1 = 100.0
[lines.O2]
cutoff_cm1 = 25.0
[cork]
ngpt = 4
dnu_cm1 = 0.1
background_gas = "air"
composition = {}
T_grid_K = [200.0, 300.0]
p_grid_Pa = [1e3, 1e5]
[optimize]
profiles_search = ["a.npz"]
"""
CIA = """
[continua.N2-N2]
source = "hitran_cia"
file = "N2-N2.cia"
[continua.N2-N2.cork]
vmr = [0.7, 0.8]
"""


@pytest.fixture(autouse=True)
def synthetic_data(synthetic_absorption):
    pass


def load_absorption(recipe, profile, cache_dir):
    """As the command does, but finding the line files again for every column."""
    return absorption.load_absorption(resolve_recipe(recipe), profile, cache_dir)


@pytest.fixture
def recipe3(tmp_path):
    return recipe_from(tmp_path, RECIPE)


@pytest.fixture
def profile3():
    p_int = np.array([100.0, 2e4, 6e4, 1e5])
    return Profile(name="three", p_mid=np.array([1e4, 4e4, 8e4]), p_int=p_int,
                   T_mid=np.array([210.0, 250.0, 290.0]), T_surface=295.0,
                   vmr={"H2O": np.array([1e-5, 2e-3, 2e-2]), "CO2": np.full(3, 4e-4),
                        "O2": np.full(3, 0.2)},
                   gravity=9.8, heat_capacity=1004.0, zenith_angle=None, surface_albedo=None)


@pytest.fixture
def ab(recipe3, profile3, tmp_path):
    return load_absorption(recipe3, profile3, tmp_path / "cache")


def _kappa_grid_layer(recipe, profile, i, fixed=(), **changes):
    """kappa_grid at layer i, every gas at its amount there."""
    recipe, _ = resolve_data(recipe)
    (kw,) = kappa_call_args(recipe)
    vmr = {**dict(fixed), **{g: float(profile.vmr[g][i]) for g in recipe.lines
                             if g not in dict(fixed)}}
    kw.update(composition=vmr, T_grid=profile.T_mid[[i]], p_grid=profile.p_mid[[i]],
              h2o_vmr_grid=None, co2_vmr_grid=None, **changes)
    k = kappa_grid(**kw)
    here = dataclasses.replace(recipe, T_grid=kw["T_grid"], p_grid=kw["p_grid"])
    return add_cia(here, k, kw["nu_grid"]).ravel()


def test_sum_matches_kappa_grid(ab, profile3, recipe3):
    np.testing.assert_array_equal(ab.nu, nu_grid(600.0, 700.0, 0.1))
    assert ab.total({}).dtype == np.float64
    for i in range(3):
        np.testing.assert_allclose(ab.total({})[i], _kappa_grid_layer(recipe3, profile3, i),
                                   rtol=2e-6)
    np.testing.assert_allclose(ab.air_mass, np.diff(profile3.p_int) / 9.8)


def test_composition_gas_and_cia_are_background(tmp_path, profile3):
    (tmp_path / "N2-N2.cia").write_text("".join(
        f"N2-N2 500.0 800.0 4 {T}\n500.0 {s}e-44\n650.0 {3 * s}e-44\n700.0 {s}e-44\n800.0 0.0\n"
        for T, s in ((200.0, 3.0), (300.0, 1.0))))
    recipe = recipe_from(tmp_path, RECIPE.replace(
        "composition = {}", "composition = {CO2 = 0.01}").replace("[cork]\n", CIA + "[cork]\n"))
    ab = load_absorption(recipe, profile3, tmp_path / "cache")
    assert set(ab.gas) == {"H2O", "O2"}
    for i in range(3):      # the recipe's CO2 amount, not the profile's
        want = _kappa_grid_layer(recipe, profile3, i, fixed={"CO2": 0.01}.items())
        np.testing.assert_allclose(ab.total({})[i], want, rtol=2e-6)
    no_cia = load_absorption(dataclasses.replace(recipe, cia=[]), profile3, tmp_path / "cache")
    assert np.all(ab.background[:, :900] > no_cia.background[:, :900])


def test_water_at_a_fixed_amount_brings_its_continuum(tmp_path, profile3):
    recipe = recipe_from(tmp_path, RECIPE.replace("composition = {}",
                                                  "composition = {H2O = 0.01}"))
    ab = load_absorption(recipe, profile3, tmp_path / "cache")
    assert np.all(ab.h2o_continuum(1.0) == 0)
    want = _kappa_grid_layer(recipe, profile3, 2, fixed={"H2O": 0.01}.items())
    np.testing.assert_allclose(ab.total({})[2], want, rtol=2e-6)


def test_continuum_is_not_scaled_linearly(ab):
    assert ab.h2o_continuum(2.0).max() > 2.05 * ab.h2o_continuum(1.0).max()


def test_multipliers(ab):
    base, co2 = ab.total({}), ab.gas["CO2"].astype(float)
    np.testing.assert_allclose(ab.total({"CO2": 2.0}), base + co2, rtol=1e-12)
    np.testing.assert_array_equal(ab.total({"H2O": 0.0}), ab.total({"H2O": 0.0, "O2": 5.0}))
    np.testing.assert_allclose(ab.total({"H2O": 0.0}), ab.background + co2, rtol=1e-12)
    assert np.all(ab.h2o_continuum(0.0) == 0)
    assert np.all(ab.total({"H2O": 0.0, "CO2": 0.0}) == ab.background)
    np.testing.assert_allclose(ab.lines({"H2O": 2.0}) + ab.h2o_continuum(2.0),
                               ab.total({"H2O": 2.0}), rtol=1e-12)
    with pytest.raises(ValueError, match="SO2"):
        ab.total({"SO2": 2.0})


def test_doubling_water_is_close_to_recomputing(ab, recipe3, profile3):
    """The approximation: line widths and the mean molar mass are held."""
    twice = dataclasses.replace(profile3, vmr={**profile3.vmr, "H2O": 2 * profile3.vmr["H2O"]})
    want = _kappa_grid_layer(recipe3, twice, 1)
    np.testing.assert_allclose(ab.total({"H2O": 2.0})[1], want, rtol=0.02)


def test_dry_layer_and_lineless_gas_are_zero_and_finite(recipe3, profile3, tmp_path):
    profile3.vmr["H2O"][:2] = 1e-73, 0.0
    ab = load_absorption(recipe3, profile3, tmp_path / "cache")
    for m in ({}, {"H2O": 2.0}, {"H2O": 0.0}):
        assert np.all(np.isfinite(ab.total(m)))
    assert np.all(ab.gas["O2"] == 0) and np.all(ab.gas["H2O"][:2] == 0)
    assert np.all(ab.h2o_continuum(1.0)[1] == 0)


def test_no_water_in_the_recipe(tmp_path, profile3, monkeypatch):
    del profile3.vmr["H2O"]
    monkeypatch.setattr(mtckd, "mtckd_path", lambda offline=None: pytest.fail("MT_CKD read"))
    recipe = recipe_from(tmp_path, RECIPE.replace("[lines.H2O]\ncutoff_cm1 = 25.0\n", ""))
    ab = load_absorption(recipe, profile3, tmp_path / "cache")
    assert ab.h2o_continuum(1.0).shape == (3, ab.nu.size) and np.all(ab.h2o_continuum(2.0) == 0)
    np.testing.assert_allclose(ab.total({}), ab.gas["CO2"], rtol=1e-12)


def test_no_continuum_when_the_recipe_leaves_it_out(tmp_path, profile3):
    recipe = recipe_from(tmp_path, RECIPE.replace(
        "[cork]\n", "[cork]\ninclude_mtckd_continuum = false\n"))
    ab = load_absorption(recipe, profile3, tmp_path / "cache")
    assert np.all(ab.h2o_continuum(1.0) == 0)
    np.testing.assert_allclose(ab.total({})[2], _kappa_grid_layer(recipe, profile3, 2),
                               rtol=2e-6)


def test_gas_missing_from_the_profile_is_an_error(recipe3, profile3, tmp_path):
    del profile3.vmr["CO2"]
    with pytest.raises(ValueError, match="three.*CO2"):
        load_absorption(recipe3, profile3, tmp_path / "cache")


@pytest.fixture
def count(monkeypatch):
    """How many columns have been computed: one call of the line-by-line
    engine per layer and gas with lines."""
    n = [0]
    real = lbl.absorption

    def counted(*a, **kw):
        n[0] += 1
        return real(*a, **kw)
    monkeypatch.setattr(lbl, "absorption", counted)

    def columns():
        assert n[0] % 6 == 0
        return n[0] // 6
    return columns


def test_cache_reused_then_invalidated(tmp_path, profile3, count):
    warmer = dataclasses.replace(profile3, T_mid=profile3.T_mid + [0.0, 0.0, 0.01])
    calls, results = [], []
    for text, profile in ((RECIPE, profile3), (RECIPE, profile3),
                          (RECIPE.replace("cutoff_cm1 = 100.0", "cutoff_cm1 = 50.0"), profile3),
                          (RECIPE.replace("dnu_cm1 = 0.1", "dnu_cm1 = 0.2"), profile3),
                          (RECIPE, warmer)):
        results.append(load_absorption(recipe_from(tmp_path, text), profile, tmp_path / "cache"))
        calls.append(count())
    assert calls == [1, 1, 2, 3, 4]
    first, second = results[:2]
    np.testing.assert_array_equal(first.total({"H2O": 2.0}), second.total({"H2O": 2.0}))
    assert second.gas["CO2"].dtype == first.gas["CO2"].dtype == np.float32
    assert len(list((tmp_path / "cache").iterdir())) == 4


def test_changed_line_file_or_continuum_is_recomputed(tmp_path, recipe3, profile3, count,
                                                      monkeypatch):
    recipe = dataclasses.replace(recipe3,
                                 lines={g: recipe3.lines[g] for g in ("H2O", "CO2")})
    load_absorption(recipe, profile3, tmp_path / "cache")
    import hapi
    monkeypatch.setattr(hapi, "fetch_by_ids", SyntheticFetch(seed=1))
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path / "other_lines"))
    load_absorption(recipe, profile3, tmp_path / "cache")
    assert count() == 2
    monkeypatch.setattr(mtckd, "MTCKD_SHA256", "0" * 64)
    load_absorption(recipe, profile3, tmp_path / "cache")
    assert count() == 3


def test_another_hapi_version_is_recomputed(tmp_path, recipe3, profile3, count, monkeypatch):
    """hapi supplies the partition sums."""
    import hapi
    load_absorption(recipe3, profile3, tmp_path / "cache")
    monkeypatch.setattr(hapi, "HAPI_VERSION", "0.0")
    load_absorption(recipe3, profile3, tmp_path / "cache")
    assert count() == 2


def test_the_line_files_are_found_once(tmp_path, recipe3, profile3, capsys, monkeypatch):
    resolved = resolve_recipe(recipe3)
    assert capsys.readouterr().out.count("cite:") == 1
    monkeypatch.setattr(absorption, "resolve_data", lambda r: pytest.fail("looked up again"))
    for name in ("a", "b"):
        absorption.load_absorption(resolved, dataclasses.replace(profile3, name=name),
                                   tmp_path / "cache")
    assert "cite:" not in capsys.readouterr().out


def test_a_recipe_with_no_line_files_pinned_is_an_error(tmp_path, recipe3, profile3):
    """Its cache key would not say which lines were used."""
    with pytest.raises(ValueError, match="resolve_recipe"):
        absorption.load_absorption(recipe3, profile3, tmp_path / "cache")
    in_pieces = dataclasses.replace(resolve_recipe(recipe3), kappa_split_cm1=650.0)
    with pytest.raises(ValueError, match="resolve_recipe"):
        absorption.load_absorption(in_pieces, profile3, tmp_path / "cache")


def test_interrupted_write_leaves_no_cache_file(tmp_path, recipe3, profile3, monkeypatch):
    def fail(f, **arrays):
        f.write(b"half")
        raise OSError("disk full")
    monkeypatch.setattr(absorption.np, "savez", fail)
    with pytest.raises(OSError, match="disk full"):
        load_absorption(recipe3, profile3, tmp_path / "cache")
    assert list((tmp_path / "cache").iterdir()) == []


def test_gases_the_recipe_stores_apart_are_runtime_gases_too(tmp_path, profile3):
    """A table's separate gases are in ``minor_lines``, not in ``lines``."""
    profile3.vmr["O3"] = np.full(3, 1e-5)
    grid = "h2o_vmr_grid = [1e-6, 1e-2]\n"
    lines = RECIPE.replace("[lines.CO2]", "[lines.O3]\ncutoff_cm1 = 25.0\n[lines.CO2]").replace(
        "[optimize]", grid + "[optimize]")
    here = lines.replace("[optimize]", "minor_gases = {O3 = [[600.0, 700.0]]}\n[optimize]")
    apart, plain = (load_absorption(recipe_from(tmp_path, x), profile3, tmp_path / "cache")
                    for x in (here, lines))
    assert list(apart.gas) == list(plain.gas) == ["H2O", "O3", "CO2", "O2"]
    np.testing.assert_array_equal(apart.gas["O3"], plain.gas["O3"])
    assert apart.gas["O3"].max() > 0
