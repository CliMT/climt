"""Spectra and paths of overcast clouds (optimize/clouds.py)."""
import dataclasses

import numpy as np
import pytest

from scripts.cork_cloud_optics import build_table
from scripts.spectral.optimize import clouds
from scripts.spectral.optimize.clouds import (BandAbsorption, cloud_paths, load_spectra,
                                              load_spectrum)
from scripts.spectral.optimize.settings import Cloud, CloudLayer

from .conftest import write_spectrum
from .test_intervals import make_profile, make_settings

GRID = np.linspace(400.0, 1500.0, 23)       # cm-1
VALUES = 20.0 + 15.0 * np.sin(GRID / 90.0)


def with_clouds(*entries):
    return dataclasses.replace(make_settings(), clouds=tuple(
        Cloud(name, tuple(CloudLayer(*x) for x in layers)) for name, layers in entries))


def test_the_band_mean_is_that_of_the_cloud_optics_table(tmp_path):
    """The same number for a size distribution's own block, whatever its density
    and scattering; and a Planck-weighted mean."""
    r = np.random.default_rng(0)
    order = np.argsort(0.01 / GRID)
    block = {"volume_fraction": 2e-7, "data": np.column_stack([
        0.01 / GRID, 2e-7 * 917.0 * VALUES, r.uniform(1, 2, GRID.size), r.uniform(0, 1, GRID.size)
    ])[order]}
    edges = np.array([500.0, 560.0, 900.0, 1300.0])
    want = build_table.band_average(block, 917.0, np.stack([edges[:-1], edges[1:]], 1),
                                    "longwave")["absorption"]
    k = BandAbsorption([load_spectrum(write_spectrum(tmp_path / "s.npz", GRID, VALUES))], edges)
    np.testing.assert_allclose([k(i, i + 1)[0] for i in range(3)], want, rtol=1e-13)

    nu = np.linspace(500.0, 1300.0, 4000)
    w = nu ** 3 / np.expm1(1.438777 * nu / 250.0)
    assert k(0, 3)[0] == pytest.approx((w * np.interp(nu, GRID, VALUES)).sum() / w.sum(), rel=1e-6)


def test_each_band_mean_is_computed_once(tmp_path, monkeypatch):
    calls, real = [], clouds.band_average
    monkeypatch.setattr(clouds, "band_average", lambda *a: calls.append(1) or real(*a))
    spectrum = load_spectrum(write_spectrum(tmp_path / "s.npz", GRID, VALUES))
    k = BandAbsorption([spectrum, spectrum], [500.0, 700.0, 900.0])
    np.testing.assert_array_equal(k(0, 2), k(np.int64(0), np.int64(2)))
    assert len(calls) == 2                  # one per spectrum
    assert k(0, 1).shape == (2,) and len(calls) == 4


def test_a_file_shared_by_clouds_is_one_spectrum(tmp_path):
    a, b = (write_spectrum(tmp_path / f"{n}.npz", GRID, x) for n, x in (("a", 1.0), ("b", 2.0)))
    s = with_clouds(("low", [(a, 6e4, 1e5, 0.1)]),
                    ("deep", [(b, 0.0, 3e4, 0.3), (a, 1e4, 1e5, 0.9), (a, 6e4, 1e5, 0.1)]))
    assert [x.absorption[0] for x in load_spectra(s, 500.0, 1300.0)] == [1.0, 2.0]
    p = make_profile()                      # layers of 100, 200, 300 and 400 hPa
    paths = cloud_paths(p, s)
    assert paths.shape == (2, 2, 4)         # (cloud, spectrum, layer)
    np.testing.assert_allclose(paths[0], [[0, 0, 0, 0.1], [0, 0, 0, 0]])
    np.testing.assert_allclose(paths[1], [[0, 0.2, 0.3, 0.5], [0.1, 0.2, 0, 0]])


def test_no_clouds():
    assert load_spectra(make_settings(), 500.0, 1300.0) == []
    assert cloud_paths(make_profile(), make_settings()).shape == (0, 0, 4)


@pytest.mark.parametrize("layers", [[(2.1e4, 2.2e4)], [(6e4, 1e5), (1.1e5, 1.2e5)]])
def test_a_cloud_outside_the_column_is_an_error(layers):
    s = with_clouds(("anvil", [("s.npz", top, bottom, 0.1) for top, bottom in layers]))
    with pytest.raises(ValueError, match="cloud anvil.*no layer.*profile dry"):
        cloud_paths(make_profile("dry"), s)


@pytest.mark.parametrize("nu, k, match", [
    (GRID[::-1], VALUES, "ascending"), (GRID, -VALUES, "0 or more"),
    (GRID, np.full(GRID.size, np.nan), "finite"), (GRID, VALUES[None, :], "one value")])
def test_wrong_spectra_are_errors(tmp_path, nu, k, match):
    np.savez(tmp_path / "bad.npz", wavenumber_cm1=nu, mass_absorption_coefficient_m2_kg1=k)
    with pytest.raises(ValueError, match=rf"bad\.npz.*{match}"):
        load_spectrum(tmp_path / "bad.npz")


def test_a_spectrum_file_without_its_arrays_is_an_error(tmp_path):
    np.savez(tmp_path / "bad.npz", wavenumber_cm1=GRID)
    with pytest.raises(ValueError, match="bad.*no mass_absorption_coefficient_m2_kg1"):
        load_spectrum(tmp_path / "bad.npz")


@pytest.mark.parametrize("lo, hi", [(390.0, 1300.0), (500.0, 1501.0)])
def test_a_spectrum_that_does_not_cover_the_bands_is_an_error(tmp_path, lo, hi):
    s = with_clouds(("low", [(write_spectrum(tmp_path / "s.npz", GRID, 1.0), 6e4, 1e5, 0.1)]))
    with pytest.raises(ValueError, match=r"s\.npz.*400 to 1500"):
        load_spectra(s, lo, hi)
