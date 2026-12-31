"""Subsurface column step and evaporation efficiency kernels for SecondBEST."""

import numpy as np
from climt_fv import column_diffusion, settle_column

from ..._core.jax_support import array_namespace

EVAPORATION_RESERVE = 0.01    # share of the pores whose liquid the soil keeps from evaporating (BEST's 1 %)
LEAST_PORE_SPACE = 1e-6      # m^3/m^3, stands in for no room in the pores where something is divided by it
LEAST_WETNESS = 1e-9         # below it the speed of the draining water no longer falls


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


def soil_water_step(X_w, X_i, dz, dt, rain, evaporation, porosity, retention_exponent,
                    saturated_conductivity, saturated_suction_head, drains=True):
    """``(X_w, runoff, drainage)`` after ``dt``: liquid water enters, leaves and moves in the soil.

    ``X_w`` and ``X_i`` are liquid and ice, m^3/m^3, ``(n, ncol)`` with the surface last; ``dz`` is the thickness
    of a layer, m. ``rain``, ``evaporation`` (negative for dew), ``runoff`` and ``drainage`` are m/s of liquid,
    ``(ncol,)``. The suction head at saturation is positive, m. The ice does not move. NumPy or JAX.

    With W = liquid / (porosity - ice), the wetness of the free pores between 0 and 1, B the retention exponent, K0 the
    conductivity and psi0 the suction head at saturation:

    1. Rain enters at no more than K0 [1 + B psi0 / (dz/2) (1 - W_top)], beside what evaporates in the step. The rest
       runs off.
    2. The top layer takes what entered less what evaporated. A layer below 0 takes what it lacks from the one below.
    3. Diffusion with D = B K0 psi0 / porosity W^(B + 2), by ``climt_fv.column_diffusion``. It evens out W, and
       the share of the pores that ice leaves free in the fuller of two layers slows it down: a layer full of ice
       takes nothing. Without ice this is the diffusion of the liquid itself.
    4. Drainage at K = K0 (liquid / porosity)^(2B + 3), by ``climt_fv.settle_column``. Here the wetness is that of all
       pores: beside ice, the liquid conducts as the same amount would in soil without ice (freezing acts as drying),
       so a frozen soil hardly drains. What a layer can neither hold nor pass on, even full, stays above it, so K
       is never more than that of a full layer. What passes the bottom is ``drainage``; with ``drains=False`` it
       stays in the lowest layer.
    5. What does not fit in a layer moves to the one above, and from the top layer it runs off.

    Water closes to round-off whatever the arguments, sum(X_w) dz changing by (rain - evaporation - runoff - drainage)
    dt, and liquid stays between 0 and porosity - ice. If more evaporates than the column holds, the rest
    comes in through the bottom, as negative drainage: limit the evaporation beforehand.

    Step 4 solves each layer with ``settle_column``'s 10 Newton steps. They reach round-off while
    K0 dt / (porosity dz) is below 0.6: always in clay, in sand for steps up to 20 s for each cm of a layer. Beyond
    that a column of thin sand layers that is full of water lets out too little, by 0.3 % in its first step at 1.2, by
    14 % at 1.8 and by up to 70 % at 11 (10 cm, one hour). If no more rain comes, it makes up for that in the next hours.
    While it rains on full sand it does not, and rain that the sand could take runs off: with 36 mm/h, a tenth of what
    full sand conducts, on layers of 2 cm in steps of one hour, 25 mm in every hour; with layers of 10 cm or steps
    of 10 minutes, none. https://github.com/CliMT/climt-fv/issues/181 has a better start for the Newton steps.
    """
    xp = array_namespace(X_w, X_i, dz, rain, evaporation, porosity, retention_exponent, saturated_conductivity,
                         saturated_suction_head)
    B, K0, psi0 = retention_exponent, saturated_conductivity, saturated_suction_head
    n = X_w.shape[0]
    room = xp.maximum(porosity - X_i, 0.0)
    size = xp.maximum(room, LEAST_PORE_SPACE)

    # 1. infiltration
    top = X_w[-1]
    capacity = K0 * (1.0 + B * psi0 / (0.5 * dz) * (1.0 - xp.clip(top / size[-1], 0.0, 1.0)))
    infiltration = xp.minimum(rain, capacity + xp.maximum(evaporation, 0.0))
    runoff = rain - infiltration

    # 2. the top layer's balance, and what a layer lacks from the one below
    layers = [X_w[k] for k in range(n)]
    layers[-1] = top + (infiltration - evaporation) * dt / dz
    for k in range(n - 1, 0, -1):
        lack = xp.minimum(layers[k], 0.0)
        layers[k], layers[k - 1] = layers[k] - lack, layers[k - 1] + lack
    from_below = xp.minimum(layers[0], 0.0)
    layers[0] = layers[0] - from_below

    # 3. diffusion of the wetness of the free pores
    W = xp.stack(layers) / size
    D = B * K0 * psi0 / porosity * xp.clip(W, 0.0, 1.0) ** (B + 2.0)
    W, _ = column_diffusion(W, size * dz, 0.5 * (D[1:] + D[:-1]) * xp.minimum(room[1:], room[:-1]) / dz,
                            xp.zeros((n + 1,) + X_w.shape[1:]), dt)
    X = W * size

    # 4. drainage, in metres of layer filled with water
    def hold_back(most, held, available):
        over = xp.maximum(available - most, 0.0)
        return -over, over

    depth = dz + xp.zeros_like(X)
    full = room / porosity
    settled = settle_column(X / porosity * depth, depth, dt,
                            (K0 / porosity + xp.zeros_like(X), 2.0 * B + 2.0, LEAST_WETNESS),
                            exchange=hold_back, passes=1,
                            layers=full * depth + dt * K0 / porosity * full ** (2.0 * B + 3.0))
    X = (settled.held + settled.report) / depth * porosity
    through = settled.through[0] * porosity
    layers = [X[k] for k in range(n)]
    if not drains:
        layers[0], through = layers[0] + through / dz, 0.0 * through

    # 5. what does not fit moves up
    for k in range(n):
        excess = xp.maximum(layers[k] - room[k], 0.0)
        layers[k] = layers[k] - excess
        if k + 1 < n:
            layers[k + 1] = layers[k + 1] + excess
    return xp.stack(layers), runoff + excess * dz / dt, (through + from_below * dz) / dt


def limited_evaporation_efficiency(beta, potential_evaporation, X_w, X_i, rain, porosity, dz, dt, rho_w):
    """``beta`` no larger than lets the potential evaporation (kg m^-2 s^-1) take, in ``dt``, the top layer's liquid
    above ``EVAPORATION_RESERVE`` of the pores, its ice and the rain of the step (m/s)."""
    xp = array_namespace(beta, potential_evaporation, X_w, X_i, rain, porosity)
    supply = (xp.maximum(X_w[-1] - EVAPORATION_RESERVE * porosity, 0.0) + X_i[-1]) * dz / dt
    supply = supply + xp.maximum(rain, 0.0)
    up = potential_evaporation > 0.0
    return xp.where(up, xp.minimum(beta, rho_w * supply / xp.where(up, potential_evaporation, 1.0)), beta)


def take_evaporation(T, X_w, X_i, rain, evaporation, dz, dt, cv, Lv, Lf, rho_w):
    """``(T, X_w, X_i, evaporation)``: ice melts where the evaporation (m/s) needs it, and the soil pays for it.

    The evaporation takes the rain of the step and the top layer's liquid first, then its ice, which becomes liquid
    here at the cost of its heat of fusion. The liquid itself leaves in ``soil_water_step``. More than rain, liquid
    and ice of the top layer cannot evaporate. That can be asked for only where the implicit surface flux raised the
    evaporation after its efficiency was limited; the heat it would have taken stays in the top layer.
    """
    xp = array_namespace(T, X_w, X_i, rain, evaporation)
    possible = xp.minimum(evaporation, (X_w[-1] + X_i[-1]) * dz / dt + rain)
    melted = xp.clip((possible - rain) * dt / dz - X_w[-1], 0.0, X_i[-1])
    warming = rho_w * (Lv * (evaporation - possible) * dt / dz - Lf * melted) / cv

    def with_top(field, change):
        return xp.concatenate([field[:-1], (field[-1] + change)[None]])

    return with_top(T, warming), with_top(X_w, melted), with_top(X_i, -melted), possible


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

    The soil passes on at most ``E_usmax = K_HD Theta^(B/2 + 2) - K_H0 Theta^(2B + 3)`` (Eq. 8.8), with
    ``K_HD = [-4 K_H0 B psi0 rho_w porosity (1 - ice_fraction) / (pi timestep)]^(1/2)`` (Eq. 8.9), the mean over
    the step of what diffuses to a dry surface from a soil that is evenly wet at its start.

    ``Theta`` is clamped to ``[1e-3, 1]`` with ``1 - ice_fraction`` floored at ``1e-6``, and
    the ratio ``E_usmax / E_usP`` is taken as ``0`` where ``|potential_evaporation| <= 1e-12``.
    This is the soil's limit on evaporation, beta_g of Eq. 8.6. Where the potential evaporation is not positive it is the
    ice's share only; that beta is 1 there (dew, Eq. 8.5) is up to ``SecondBEST``. NumPy or JAX.
    """
    Li = Lv + Lf
    B = retention_exponent
    K_H0 = saturated_conductivity_mass_flux
    psi0 = saturated_suction_head
    Xv = porosity
    W_Lu = liquid_fraction
    W_Fu = ice_fraction
    E_usP = potential_evaporation

    xp = array_namespace(liquid_fraction, ice_fraction, potential_evaporation, porosity)
    Theta = xp.clip((W_Lu - 0.01) / xp.maximum(1.0 - W_Fu, 1e-6), 1e-3, 1.0)
    squared = (-4.0 * K_H0 * B * psi0 * rho_w * Xv * (1.0 - W_Fu)) / (np.pi * timestep)
    free = squared > 0.0        # no root at 0, where its gradient is infinite, or below by round-off: solid ice
    K_HD = xp.where(free, xp.sqrt(xp.where(free, squared, 1.0)), 0.0)
    E_usmax = K_HD * Theta ** (0.5 * B + 2.0) - K_H0 * Theta ** (2.0 * B + 3.0)
    frozen_term = (W_Fu * Lv / Li) if Li > 0.0 else 0.0
    nonzero = xp.abs(E_usP) > 1e-12
    safe_E_usP = xp.where(nonzero, E_usP, 1.0)
    ratio = xp.where(nonzero, xp.clip(E_usmax / safe_E_usP, 0.0, 1.0), 0.0)
    return xp.clip(frozen_term + ratio, 0.0, 1.0)
