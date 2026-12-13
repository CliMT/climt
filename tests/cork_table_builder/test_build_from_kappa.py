"""Builder split: sample kappa once, write tables for any edges / ngpt.

Uses a synthetic kappa, so linepyline is not needed.
"""
import os
import sys

import numpy as np
import pytest
import xarray as xr

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "scripts"))
import generate_cork_tables_linepyline as gen  # noqa: E402

NU = np.arange(10.0, 100.0 + 0.5, 1.0)


@pytest.fixture
def synth(monkeypatch):
    monkeypatch.setitem(gen.SCENARIOS, "synthetic", dict(
        background_gas="N2", absorbers={"CO2": 1e-3}, h2o_vmr_grid=None,
        T_grid=np.array([200.0, 300.0]), p_grid=np.array([1e3, 1e5]),
        stellar_spectrum="sun", toa_irradiance_W_m2=1000.0,
        mean_molar_mass_g=28.0, rayleigh_refractivity=2.97e-4, cia_files=[],
    ))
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
    gen.write_table_from_kappa("synthetic", "lw", synth, NU, [10, 40, 100], 2,
                               str(tmp_path / "a.nc"))
    gen.write_table_from_kappa("synthetic", "lw", synth, NU, [20, 60], 2,
                               str(tmp_path / "b.nc"))
    with pytest.raises(ValueError):
        gen.write_table_from_kappa("synthetic", "lw", synth, NU, [5, 40], 2,
                                   str(tmp_path / "c.nc"))


def test_one_sample_two_ngpt(synth, tmp_path):
    edges = [10, 40, 100]
    for n in (2, 8):
        gen.write_table_from_kappa("synthetic", "lw", synth, NU, edges, n,
                                   str(tmp_path / f"t{n}.nc"))
    np.testing.assert_allclose(_band_mean(tmp_path / "t2.nc"),
                               _band_mean(tmp_path / "t8.nc"), rtol=1e-6)


def test_solar_band_flux_override(synth, tmp_path):
    p = tmp_path / "sw.nc"
    gen.write_table_from_kappa("synthetic", "sw", synth, NU, [10, 40, 100], 8,
                               str(p), solar_band_flux=[100.0, 300.0])
    with xr.open_dataset(p) as ds:
        S = ds["solar_source_per_gpoint"].values
        w = ds["gpoint_weights"].values
    np.testing.assert_allclose((S * w).sum(axis=1), [100.0, 300.0], rtol=1e-6)


def test_mars_scenario_values():
    m = gen.SCENARIOS["mars"]
    assert m["background_gas"] == "N2"
    assert m["absorbers"] == {"CO2": 0.9532}
    np.testing.assert_array_equal(m["h2o_vmr_grid"], [1e-7, 1e-6, 1e-5, 1e-4, 1e-3])
    np.testing.assert_array_equal(m["T_grid"], np.linspace(100.0, 320.0, 10))
    np.testing.assert_array_equal(m["p_grid"], np.logspace(-2.0, 3.5, 15))
    assert m["stellar_spectrum"] == "sun"
    assert m["toa_irradiance_W_m2"] == 1361.0
    assert m["mean_molar_mass_g"] == 43.34
    assert m["rayleigh_refractivity"] == 4.50e-4
    assert m["cia_files"] == []
    np.testing.assert_array_equal(m["lw_band_edges"], [10, 500, 800, 1800, 3250])
    np.testing.assert_array_equal(m["sw_band_edges"], [3250, 8000, 14000, 30000])
