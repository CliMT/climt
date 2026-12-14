"""Band wavenumber grids (with excluded ranges) and band-limit conversion."""
import numpy as np


def band_grid(lo_cm1, hi_cm1, dnu, excluded=()):
    """Bin-centre grid ``lo + (i + 1/2) dnu`` over [lo, hi] in cm-1.

    Returns ``(nu, keep)``; ``keep`` is False for points strictly inside any
    excluded ``(a, b)`` range (same sense as ``lbl.absorption(mask=...)``).
    """
    n = int(round((hi_cm1 - lo_cm1) / dnu))
    nu = lo_cm1 + (np.arange(n) + 0.5) * dnu
    keep = np.ones(n, dtype=bool)
    for a, b in excluded:
        a, b = min(a, b), max(a, b)
        keep &= ~((nu > a) & (nu < b))
    return nu, keep


def _anint(x):
    """Fortran ANINT: round half away from zero."""
    return np.sign(x) * np.floor(np.abs(x) + 0.5)


def _round8(wl):
    # corr_k_single.f90 lines 743-752 (in m-1)
    scale = 1.0e8 / 10.0 ** np.trunc(np.log10(1.0 / wl))
    return _anint(scale / wl) / scale


def wavelength_to_cm1(bands_m):
    """Band limits in metres, rows (short, long) in any order -> (lo, hi) in cm-1.

    1/wavelength is rounded to 8 significant figures as SOCRATES does.
    """
    b = np.atleast_2d(np.asarray(bands_m, dtype=float))
    lo = _round8(b.max(axis=1)) * 0.01
    hi = _round8(b.min(axis=1)) * 0.01
    return np.stack([lo, hi], axis=1)
