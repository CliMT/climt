"""Band wavenumber grids with exclusions, and band-limit conversion."""
import numpy as np

from scripts.socrates_spectral import bands


def test_band_grid_with_exclusion():
    nu, keep = bands.band_grid(550.0, 800.0, 1.0, [(590.0, 750.0)])
    assert nu.size == 250
    np.testing.assert_allclose(nu[:2], [550.5, 551.5])
    assert keep.dtype == bool
    assert keep.sum() == 90
    assert not keep[(nu > 590) & (nu < 750)].any()


def test_band_grid_no_exclusion():
    nu, keep = bands.band_grid(0.0, 10.0, 0.5)
    assert nu.size == 20 and keep.all()


def test_wavelength_to_cm1_rounds_to_8_sig_figs():
    # GA9 LW band 3: 12.5 um to 25 um -> 400 to 800 cm-1
    out = bands.wavelength_to_cm1(np.array([[12.5e-6, 25.0e-6], [1.0 / 3e4, 1.0 / 1e4]]))
    np.testing.assert_allclose(out[0], [400.0, 800.0], rtol=0, atol=1e-9)
    np.testing.assert_allclose(out[1], [100.0, 300.0], rtol=0, atol=1e-9)
    # 1/7e-6 m = 142857.1428... m-1; SOCRATES keeps 1e8/10**AINT(log10) scale -> 142857.143 m-1
    out = bands.wavelength_to_cm1(np.array([[7e-6, 7e-6]]))
    np.testing.assert_allclose(out[0, 0], 1428.57143, rtol=0, atol=1e-9)
