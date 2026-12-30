"""Subsurface column step and evaporation efficiency kernels for SecondBEST."""

import numpy as np

from ..._core.backend import jit_compile
from ..._core.tridiagonal import solve_tridiagonal


@jit_compile
def _best_subsurface_step(T, X_w, X_i, surface_flux_bc, dt, dz,
                          kappa, cv, Tf, Lf, rho_w, flux_coefficient=0.0,
                          reference_temperature=0.0):
    """Jitable implicit-diffusion + explicit freeze/melt subsurface step.

    ``sparse.diags`` used the standard banded layout (sub-diagonal =
    ``off[1:]``, super-diagonal = ``off[:-1]``), which for the constant
    ``off = -rr`` is just ``-rr`` on both off-diagonals; the two Neumann
    boundary rows only alter the first/last main-diagonal entries.

    The surface flux is ``surface_flux_bc - flux_coefficient * (T_top_new -
    reference_temperature)``: with a coefficient the top row is implicit in
    the flux too. A zero coefficient is the plain flux, bit for bit.
    """
    n = T.shape[0]
    rr = kappa * dt / (cv * dz * dz)

    lower = np.full(n - 1, -rr)
    upper = np.full(n - 1, -rr)
    main = np.full(n, 1.0 + 2.0 * rr)
    # Neumann bottom (node 0) and surface (node n-1)
    main[0] = 1.0 + rr
    main[-1] = 1.0 + rr + flux_coefficient * dt / (cv * dz)

    rhs = T.copy()
    rhs[-1] = T[-1] + (surface_flux_bc + flux_coefficient * reference_temperature) * dt / (cv * dz)
    T_diff = solve_tridiagonal(lower, main, upper, rhs)
    applied = surface_flux_bc - flux_coefficient * (T_diff[-1] - reference_temperature)

    # --- freeze/melt source Gamma (explicit) ---
    Gamma = (cv / Lf) * (Tf - T_diff) / dt   # kg/m^3/s of ice
    # limit by available water (freezing) or ice (melting)
    max_freeze = rho_w * X_w / dt
    max_melt = rho_w * X_i / dt
    Gamma = np.minimum(np.maximum(Gamma, -max_melt), max_freeze)

    X_i_new = X_i + Gamma * dt / rho_w
    X_w_new = X_w - Gamma * dt / rho_w
    # latent heat release/absorption adjusts temperature back
    T_new = T_diff + Lf * Gamma * dt / cv
    if applied <= 0:
        T_new = np.minimum(T_new, Tf)
    return T_new, np.maximum(X_w_new, 0.0), np.maximum(X_i_new, 0.0), applied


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
