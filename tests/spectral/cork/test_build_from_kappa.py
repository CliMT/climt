"""Builder split: sample kappa once, write tables for any edges / ngpt.

Uses a synthetic kappa, so linepyline is not needed.
"""
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from scripts.spectral.cork import build as gen
from scripts.spectral.recipe import load

REPO = Path(__file__).resolve().parents[3]
NU = np.arange(10.0, 100.0 + 0.5, 1.0)

SYNTHETIC = """
format = "cork"
kind = "{kind}"
name = "synthetic_{kind}"
[bands]
edges_cm1 = [10.0, 40.0, 100.0]
[weighting]
kind = "stellar"
file = "{star}"
[cork]
ngpt = 2
dnu_cm1 = 1.0
line_shape = "pseudovoigt"
binning = false
background_gas = "N2"
composition = {{CO2 = 1e-3}}
T_grid_K = [200.0, 300.0]
p_grid_Pa = [1e3, 1e5]
toa_irradiance_W_m2 = 1000.0
mean_molar_mass_g = 28.0
rayleigh_refractivity = 2.97e-4
"""


def _recipe(tmp_path, kind):
    text = SYNTHETIC.format(kind=kind, star=REPO / "climt/_data/cork/stellar_spectra/sun.npz")
    if kind == "lw":
        text = text.split("[weighting]")[0] + "[cork]" + text.split("[cork]")[1]
        text = "\n".join(line for line in text.splitlines()
                         if not line.startswith(("toa_", "mean_molar", "rayleigh_")))
    path = tmp_path / f"synthetic_{kind}.toml"
    path.write_text(text)
    return load(str(path))


@pytest.fixture
def synth():
    rng = np.random.default_rng(0)
    # kappa linear in nu within the grid: the sorted-k quantile function is
    # then linear in g, so Gauss-Legendre at any ngpt integrates it exactly
    # and the band mean k is quadrature-independent.
    a = rng.uniform(1e-4, 1e-2, size=(2, 2, 1))
    b = rng.uniform(1e-6, 1e-4, size=(2, 2, 1))
    return a + b * NU


def _band_mean(path):
    with xr.open_dataset(path) as ds:
        k = ds["k_coefficients"].values[0]      # (nband, ngpt, nT, nP)
        w = ds["gpoint_weights"].values          # (nband, ngpt)
    return np.einsum("bg,bgtp->btp", w, k)


def test_edges_subset_of_grid(synth, tmp_path):
    r = _recipe(tmp_path, "lw")
    gen.write_table_from_kappa(r, synth, NU, [10, 40, 100], 2, str(tmp_path / "a.nc"))
    gen.write_table_from_kappa(r, synth, NU, [20, 60], 2, str(tmp_path / "b.nc"))
    with pytest.raises(ValueError):
        gen.write_table_from_kappa(r, synth, NU, [5, 40], 2, str(tmp_path / "c.nc"))


def test_one_sample_two_ngpt(synth, tmp_path):
    edges = [10, 40, 100]
    r = _recipe(tmp_path, "lw")
    for n in (2, 8):
        gen.write_table_from_kappa(r, synth, NU, edges, n, str(tmp_path / f"t{n}.nc"))
    np.testing.assert_allclose(_band_mean(tmp_path / "t2.nc"),
                               _band_mean(tmp_path / "t8.nc"), rtol=1e-6)


def test_solar_band_flux_override(synth, tmp_path):
    p = tmp_path / "sw.nc"
    gen.write_table_from_kappa(_recipe(tmp_path, "sw"), synth, NU, [10, 40, 100], 8,
                               str(p), solar_band_flux=[100.0, 300.0])
    with xr.open_dataset(p) as ds:
        S = ds["solar_source_per_gpoint"].values
        w = ds["gpoint_weights"].values
    np.testing.assert_allclose((S * w).sum(axis=1), [100.0, 300.0], rtol=1e-6)


def test_mars_scenario_values():
    """The Mars recipes carry the values of the old driver's SCENARIOS["mars"]."""
    for stem in ("mars_lw", "mars_lw_g2", "mars_lw_g8", "mars_sw", "mars_sw_g2", "mars_sw_g8"):
        r = load(str(REPO / "scripts/spectral/recipes/cork" / f"{stem}.toml"))
        assert r.background_gas == "N2"
        assert r.composition == {"CO2": 0.9532}
        np.testing.assert_array_equal(r.h2o_vmr_grid, np.logspace(-7, -3, 9))
        np.testing.assert_array_equal(r.T_grid, np.linspace(100.0, 320.0, 10))
        np.testing.assert_array_equal(r.p_grid, np.logspace(-2.0, 3.5, 15))
        assert r.cia == []
        if r.kind == "lw":
            np.testing.assert_array_equal(r.band_edges, [10, 500, 800, 1800, 3250])
        else:
            assert Path(r.stellar_file).name == "sun.npz"
            assert r.toa_irradiance_W_m2 == 1361.0
            assert r.mean_molar_mass_g == 43.34
            assert r.rayleigh_refractivity == 4.50e-4
            np.testing.assert_array_equal(r.band_edges, [3250, 8000, 14000, 30000])
