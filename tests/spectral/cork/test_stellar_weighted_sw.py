"""Shortwave recipes whose g-points count sunlight, fitted band by band."""
import numpy as np
import pytest

from scripts.spectral.cork import build as build_mod
from scripts.spectral.cork.k_distribution import kappa_to_k_coeffs
from scripts.spectral.cork.solar_source import (build_rayleigh_air,
                                                build_solar_source_per_gpoint)
from scripts.spectral.recipe import load

RECIPE = '''format = "cork"
kind = "sw"
name = "toy_sw"
[bands]
edges_cm1 = [2000.0, 3000.0, 5000.0, 8000.0]
[weighting]
kind = "stellar"
file = "sun.npz"
[lines.H2O]
cutoff_cm1 = 25.0
[lines.CO2]
cutoff_cm1 = 100.0
[cork]
ngpt = 3
dnu_cm1 = 10.0
background_gas = "air"
composition = {}
T_grid_K = [200.0, 300.0]
p_grid_Pa = [100.0, 1.0e5]
h2o_vmr_grid = [1e-6, 1e-2]
toa_irradiance_W_m2 = 1000.0
k_interpolation = "log"
g_split = [[0.5, 1], [0.9, 2], [0.8, 2]]
minor_gases = {CO2 = [[2000.0, 5000.0]], O3 = [[5000.0, 8000.0]]}
stellar_weighted_k = true
lines_to_cm1 = 4000.0
cross_sections = {O3 = "o3.xsc"}
rayleigh = "air"
stellar_tails = "edge_bands"
'''


@pytest.fixture
def recipe_path(tmp_path):
    np.savez(tmp_path / "sun.npz", wavenumber=[1000.0, 9000.0], irradiance=[1.0, 3.0])
    header = f"{'O3':>20}{4000.0:10.3f}{9000.0:10.3f}{6:7d}{250.0:7.1f}"
    (tmp_path / "o3.xsc").write_text(
        header + "\n" + " " + " ".join(f"{v:.3E}" for v in [1e-20] * 6) + "\n")

    def write(text=RECIPE):
        p = tmp_path / "toy_sw.toml"
        p.write_text(text)
        return str(p)
    return write


def test_weighted_k_counts_the_weight():
    """Two values of k: g splits where the weight does, not where the width does."""
    nu = np.arange(100.0)
    kappa = np.where(nu < 50, 1.0, 5.0)
    weight = np.where(nu < 50, 9.0, 1.0)
    k, _ = kappa_to_k_coeffs(kappa, nu, [0.0, 100.0], 2, split=(0.8, 1), weight=weight)
    np.testing.assert_allclose(k[0], [1.0, np.interp(0.9, [0.89, 0.901], [1.0, 5.0])], rtol=0.1)
    k, _ = kappa_to_k_coeffs(kappa, nu, [0.0, 100.0], 2, split=(0.8, 1))
    np.testing.assert_allclose(k[0], [1.0, 5.0])


def test_uniform_weight_changes_nothing():
    rng = np.random.default_rng(0)
    nu, kappa = np.arange(300.0), rng.lognormal(0, 3, (2, 300))
    args = (kappa, nu, [0.0, 100.0, 300.0], 4)
    a, wa = kappa_to_k_coeffs(*args, split=(0.9, 2))
    b, wb = kappa_to_k_coeffs(*args, split=[(0.9, 2)] * 2, weight=np.full(300, 2.0))
    np.testing.assert_allclose(a, b, rtol=1e-12)
    np.testing.assert_array_equal(wa, wb)


def test_solar_tails():
    sun = {"wavenumber": np.array([0.0, 10.0]), "irradiance": np.array([1.0, 1.0])}
    s = build_solar_source_per_gpoint(sun, [2.0, 4.0, 5.0], 2, 100.0)
    np.testing.assert_allclose(s[:, 0], [200 / 3, 100 / 3])
    s = build_solar_source_per_gpoint(sun, [2.0, 4.0, 5.0], 2, 100.0, tails="edge_bands")
    np.testing.assert_allclose(s, [[40.0, 40.0], [60.0, 60.0]])


def test_rayleigh_air_matches_the_optical_depth_of_the_atmosphere():
    """Bodhaine et al. (1999): 0.0973 at 0.55 um for a dry column of 1013 hPa."""
    sun = {"wavenumber": np.array([1.0, 1e5]), "irradiance": np.array([1.0, 1.0])}
    nu = 1e4 / 0.55
    k = build_rayleigh_air(sun, [nu - 10, nu + 10])
    np.testing.assert_allclose(k * 101325 / 9.807, 0.0973, rtol=0.02)


def test_co2_axis(recipe_path, monkeypatch, tmp_path):
    """CO2 on an axis of the main k: k(..., H2O, CO2) of each band's own wavenumbers."""
    co2 = [1e-5, 1e-4, 1e-3]

    def fake(**kw):
        scale = 1.0 if kw.get("co2_vmr_grid") is None else np.asarray(kw["co2_vmr_grid"])[:, None]
        shape = (2, 2) + tuple(len(kw[f"{g}_vmr_grid"]) for g in ("h2o", "co2")
                               if kw.get(f"{g}_vmr_grid") is not None)
        return np.broadcast_to(scale * kw["nu_grid"], shape + kw["nu_grid"].shape).copy()
    monkeypatch.setattr(build_mod, "kappa_grid", fake)
    text = RECIPE.replace("h2o_vmr_grid = [1e-6, 1e-2]",
                          f"h2o_vmr_grid = [1e-6, 1e-2]\nco2_vmr_grid = {co2}")
    text = text.replace("CO2 = [[2000.0, 5000.0]], ", "")
    r = load(recipe_path(text))
    assert set(r.lines) == {"H2O", "CO2"} and not r.minor_lines
    out = tmp_path / "toy.nc"
    build_mod.build_table(r, str(out))

    from climt._components.cork.optics.correlated_k import load_k_table
    t = load_k_table(str(out))
    np.testing.assert_allclose(t["co2_vmr_grid"], co2, rtol=1e-6)
    k = np.asarray(t["k_coefficients"], float)
    assert k.shape == (1, 3, 3, 2, 2, 2, 3)
    np.testing.assert_allclose(k[0, 0, ..., 1:] / k[0, 0, ..., :-1], 10.0, rtol=1e-6)
    assert np.all(k[0, 0, 0, ..., 0] > 0.02) and np.all(k[0, 2] == 0.0)


def test_toy_build(recipe_path, monkeypatch, tmp_path):
    calls = []

    def fake(**kw):
        calls.append(kw)
        nu = kw["nu_grid"]
        shape = (2, 2) + (() if kw.get("h2o_vmr_grid") is None else (2,))
        return np.broadcast_to(nu / 1000.0, shape + nu.shape).copy()
    monkeypatch.setattr(build_mod, "kappa_grid", fake)
    r = load(recipe_path())
    out = tmp_path / "toy.nc"
    build_mod.build_table(r, str(out))
    # main: bands 1 and 2 (lines stop at 4000), minor: CO2 in the same two
    assert [set(c["lines"]) for c in calls] == [{"H2O"}, {"H2O"}, {"CO2"}, {"CO2"}]
    assert max(c["nu_grid"][-1] for c in calls) == 4000.0

    from climt._components.cork.optics.correlated_k import k_log_tp, load_k_table
    from climt._components.cork.optics.minor_gases import band_mask, minor_gas_names
    t = load_k_table(str(out))
    assert k_log_tp(t) and minor_gas_names(t) == ["CO2", "O3"]
    np.testing.assert_array_equal(band_mask(t), [[1, 1, 0], [0, 0, 1]])
    k = np.asarray(t["k_coefficients"])
    assert np.all(k[0, 0] > 2.0) and np.all(k[0, 2] == 0.0)
    assert np.all(k[0, 1, 0] == 0.0)          # half the band lies above the lines
    o3 = np.asarray(t["minor_k_coefficients"])[1, 2]
    np.testing.assert_allclose(o3, 1e-20 * 6.02214076e23 / 0.047998 * 1e-4, rtol=1e-3)
    np.testing.assert_allclose(np.asarray(t["gpoint_weights"]).sum(axis=1), 1.0, rtol=1e-6)
    np.testing.assert_allclose(np.asarray(t["solar_source_per_gpoint"])[:, 0].sum(), 1000.0)


@pytest.mark.parametrize("old, new, match", [
    ("stellar_weighted_k = true\n", "", "needs cork.stellar_weighted_k"),
    ("[0.8, 2]]", "]", "2 pairs for 3 bands"),
    ("O3 = [[5000.0", "N2O = [[5000.0", "runtime takes only"),
    ('rayleigh = "air"', 'rayleigh = "air"\nmean_molar_mass_g = 29.0', "replaces it"),
    ('"edge_bands"', '"drop"', "stellar_tails"),
    ('{O3 = "o3.xsc"}', '{CH4 = "o3.xsc"}', "not in cork.minor_gases"),
])
def test_refusals(recipe_path, old, new, match):
    text = RECIPE.replace(old, new)
    if old == "[0.8, 2]]":
        text = RECIPE.replace(", [0.8, 2]]", "]")
    assert text != RECIPE
    with pytest.raises(ValueError, match=match):
        load(recipe_path(text))
