"""Analytic thickness distributions for the sea-ice ITD tests.

TW17: Toppaladoddi & Wettlaufer (2017) eqs. 15-16; TW15: steady state h^q e^(-h/H).
"""
import numpy as np


def _trapz(y, x, axis=-1):
    return np.trapezoid(y, x, axis=axis) if hasattr(np, "trapezoid") else np.trapz(y, x, axis=axis)


def _subgrid(bins, n_sub=200):
    e = bins.edges
    frac = np.linspace(0.0, 1.0, n_sub)
    return e[:-1, None] + frac[None, :] * np.diff(e)[:, None]       # (N, n_sub)


def _g0(y, decay):
    return decay**2 * y * np.exp(-decay * y)


def tw17_reference_bins(bins, phi, k2, decay, t):
    """Bin area and volume of TW17 eq. 16 at time ``t`` (each (N,))."""
    h = _subgrid(bins)
    if t == 0:
        g = _g0(h, decay)
    else:
        y0 = np.linspace(0.0, 12.0, 20000)
        y = (h + phi * t).ravel()[:, None]
        s = t
        G = (4 * np.pi * k2 * s) ** -0.5 * (
            np.exp(-(y - y0) ** 2 / (4 * k2 * s))
            - np.exp(-(y + y0) ** 2 / (4 * k2 * s) + phi * y0 / k2))
        g = _trapz(G * _g0(y0, decay)[None, :], y0, axis=1).reshape(h.shape)
    area = _trapz(g, h, axis=1)
    volume = _trapz(h * g, h, axis=1)
    return area, volume


def tw15_steady_bins(bins, q, H):
    """Bin areas of h^q e^(-h/H), normalised to sum 1 (N,)."""
    h = _subgrid(bins)
    area = _trapz(h**q * np.exp(-h / H), h, axis=1)
    return area / area.sum()
