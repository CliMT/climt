"""Subsurface column step and evaporation efficiency kernels for SecondBEST."""

import numpy as np
from climt_fv import column_diffusion

from ..._core.jax_support import array_namespace


def _best_subsurface_step(T, X_w, X_i, surface_flux_bc, dt, dz,
                          kappa, cv, Tf, Lf, rho_w, flux_coefficient=0.0,
                          reference_temperature=0.0):
    """``(T, X_w, X_i, applied)`` after ``dt``: heat diffuses implicitly, then the soil freezes or melts.

    ``T``, ``X_w`` and ``X_i`` are ``(n,)`` or ``(n, ncol)`` with the surface
    last; the others are numbers or one value per column. NumPy or JAX.

    The surface flux is ``surface_flux_bc - flux_coefficient * (T_top_new -
    reference_temperature)``: with a coefficient the top row is implicit in
    the flux too. ``applied`` is this flux, downward, as the solve had it.
    No heat crosses the bottom.
    """
    xp = array_namespace(T, X_w, X_i, surface_flux_bc, kappa, cv, flux_coefficient, reference_temperature)
    none = xp.zeros_like(T[:1])
    T_diff, fluxes = column_diffusion(
        T, cv * dz + xp.zeros_like(T), kappa / dz + xp.zeros_like(T[1:]),
        xp.concatenate([xp.zeros_like(T), none - surface_flux_bc]), dt,      # positive is upward
        last=(flux_coefficient, reference_temperature))

    # Freeze or melt (kg m^-3 of ice), limited by the water or the ice there is.
    frozen = cv / Lf * (Tf - T_diff)
    frozen = xp.minimum(xp.maximum(frozen, -rho_w * X_i), rho_w * X_w)
    X_i_new = xp.maximum(X_i + frozen / rho_w, 0.0)
    X_w_new = xp.maximum(X_w - frozen / rho_w, 0.0)
    return T_diff + Lf * frozen / cv, X_w_new, X_i_new, -fluxes[-1]


def evaporation_efficiency(
    liquid_fraction,
    ice_fraction,
    potential_evaporation,
    porosity,
    retention_exponent,
    saturated_conductivity_mass_flux,
    saturated_suction_head,
    timestep,
    rho_w,
    Lv,
    Lf,
):
    """Soil evaporation efficiency ``beta`` (BEST Section 8), clamped to [0, 1].

    Uses the same operations as the former ``BestSurfaceFluxes``: ``Theta`` is
    clamped to ``[1e-3, 1]`` with ``1 - ice_fraction`` floored at ``1e-6``,
    and the exfiltration ratio ``E_usmax / E_usP`` is taken as ``0`` where
    ``|potential_evaporation| <= 1e-12``.
    """
    Li = Lv + Lf
    B = retention_exponent
    K_H0 = saturated_conductivity_mass_flux
    psi0 = saturated_suction_head
    Xv = porosity
    W_Lu = liquid_fraction
    W_Fu = ice_fraction
    E_usP = potential_evaporation

    Theta = np.clip((W_Lu - 0.01) / np.maximum(1.0 - W_Fu, 1e-6), 1e-3, 1.0)
    K_HD = (-4.0 * K_H0 * B * psi0 * rho_w * Xv * (1.0 - W_Fu)) / (np.pi * timestep)
    E_usmax = K_HD * Theta ** (0.5 * B + 2.0) - K_H0 * Theta ** (2.0 * B + 3.0)
    frozen_term = (W_Fu * Lv / Li) if Li > 0.0 else 0.0
    nonzero = np.abs(E_usP) > 1e-12
    safe_E_usP = np.where(nonzero, E_usP, 1.0)
    ratio = np.where(nonzero, np.clip(E_usmax / safe_E_usP, 0.0, 1.0), 0.0)
    return np.clip(frozen_term + ratio, 0.0, 1.0)
