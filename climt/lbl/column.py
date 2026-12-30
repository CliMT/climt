"""Clear-sky longwave fluxes through one column, wavenumber by wavenumber.

Schwarzschild's equation without scattering, integrated layer by layer along a
few directions. Arrays are surface first: interface 0 is the surface, layer k
lies between interfaces k and k + 1.
"""
import math

import numba as nb
import numpy as np

from .._components.cork.common import compute_heating_rate
from .planck import planck

_CHUNK = 1024      # wavenumbers integrated together by one thread
_THIN = 1e-4       # below this slant optical depth, a series to x^2 replaces the exponential


@nb.njit(cache=True, inline="always")
def _through_layer(intensity, x, b_exit, b_entry):
    """Intensity leaving a layer of slant optical depth ``x``. The source varies
    linearly in optical depth from ``b_entry`` to ``b_exit``."""
    if x < _THIN:
        return (intensity * (1.0 - x + 0.5 * x * x) + b_exit * x * (0.5 - x / 6.0)
                + b_entry * x * (0.5 - x / 3.0))
    absorbed = -math.expm1(-x)
    transmitted = 1.0 - absorbed
    return (intensity * transmitted + b_exit - transmitted * b_entry
            - (b_exit - b_entry) * absorbed / x)


@nb.njit(parallel=True, cache=True)
def _integrate(tau, b_level, b_surface, emissivity, slant, weight):
    n_layers, n_nu = tau.shape
    up = np.zeros((n_layers + 1, n_nu))
    down = np.zeros((n_layers + 1, n_nu))
    for c in nb.prange((n_nu + _CHUNK - 1) // _CHUNK):
        first = c * _CHUNK
        last = min(n_nu, first + _CHUNK)
        ray = np.empty(last - first)
        for a in range(slant.size):
            ray[:] = 0.0
            for k in range(n_layers - 1, -1, -1):
                for i in range(first, last):
                    ray[i - first] = _through_layer(ray[i - first], tau[k, i] * slant[a],
                                                    b_level[k, i], b_level[k + 1, i])
                    down[k, i] += weight[a] * ray[i - first]
            for i in range(first, last):
                ray[i - first] = emissivity * b_surface[i] + (1.0 - emissivity) * ray[i - first]
                up[0, i] += weight[a] * ray[i - first]
            for k in range(n_layers):
                for i in range(first, last):
                    ray[i - first] = _through_layer(ray[i - first], tau[k, i] * slant[a],
                                                    b_level[k + 1, i], b_level[k, i])
                    up[k + 1, i] += weight[a] * ray[i - first]
    return up, down


def longwave_fluxes(nu, tau, T_interface, T_surface, *, emissivity=1.0, n_angles=4,
                    diffusivity=None):
    """Upward and downward spectral fluxes, W m-2 per cm-1, on the interfaces.

    Args:
        nu: wavenumbers, cm-1.
        tau: vertical optical depth of each layer, (layers, wavenumbers).
        T_interface: air temperature on the interfaces, K, (layers + 1,).
        T_surface: temperature of the surface, K. It may differ from the air's.
        emissivity: of the surface; the rest of the downward flux is reflected.
        n_angles: directions per hemisphere (Gauss-Legendre in the cosine).
        diffusivity: such as 1.66: one direction, along which the path is this
            many times the vertical one, in place of ``n_angles``.

    Returns:
        (up, down), each (layers + 1, wavenumbers). No flux enters at the top.
    """
    nu = np.asarray(nu, dtype=float)
    tau = np.ascontiguousarray(tau, dtype=float)
    T_interface = np.asarray(T_interface, dtype=float)
    if tau.ndim != 2 or tau.shape[1] != nu.size:
        raise ValueError(f"tau must be (layers, {nu.size} wavenumbers), got {tau.shape}")
    if T_interface.shape != (tau.shape[0] + 1,):
        raise ValueError(f"T_interface must have {tau.shape[0] + 1} values, one more than "
                         f"tau has layers; got {T_interface.shape}")
    if diffusivity is None:
        node, weight = np.polynomial.legendre.leggauss(int(n_angles))
        mu = 0.5 * (node + 1.0)
        slant, weight = 1.0 / mu, np.pi * weight * mu
    else:
        slant, weight = np.array([float(diffusivity)]), np.array([np.pi])
    return _integrate(tau, planck(nu, T_interface[:, None]), planck(nu, float(T_surface)),
                      float(emissivity), slant, weight)


def heating_rate(net_flux, p_interface, g, cp):
    """Heating of each layer, K day-1, from the net upward flux on the interfaces,
    (layers + 1,) or (layers + 1, wavenumbers); per cm-1 if the flux is."""
    net = np.asarray(net_flux, dtype=float)
    flat = net.reshape(net.shape[0], -1)
    p = np.repeat(np.asarray(p_interface, dtype=float)[:, None], flat.shape[1], axis=1)
    return 86400.0 * compute_heating_rate(flat, p, g, cp).reshape(-1, *net.shape[1:])
