"""One step of the thickness-distribution sea ice over sea columns.

Composes the surface coupling, thermodynamics, basal flux and thickness-space
transport into a step whose energy budget closes exactly (Global Constraint G1):

    F̄ + H_precip = (E_new - E_old)/Δt + heat_to_ocean,
    E = -L_f (ρ_i Σ v + ρ_s V_s),  H_precip = -ρ_liq L_f s_frozen.

Every surface k (open water, bins) sees F_k = S_k + R + D (T_ref - T_k), with
R = F̄ - S. Since Σ f_k S_k = S, Σ f_k F_k = F̄ + D (T_ref - T̄) with
T̄ = Σ f_k T_k; the closure D (T_ref - T̄) is routed into the ocean. Handing T̄
back to the atmosphere as the next T_ref makes it telescope.
"""
from typing import NamedTuple, Optional

import numpy as np

from climt._components.sea_ice_itd.ocean_coupling import basal_heat_flux
from climt._components.sea_ice_itd.surface_coupling import (
    bin_albedos, broadband_albedo, net_downward_fluxes, split_shortwave)
from climt._components.sea_ice_itd.thermodynamics import (
    conductance, ice_and_snow_change, surface_temperature_and_melt)
from climt._components.sea_ice_itd.transport import step_thickness_space


class IceState(NamedTuple):
    open_water: np.ndarray        # (ncol,)
    area: np.ndarray              # (ncol, N)
    volume: np.ndarray            # (ncol, N), m
    snow_volume: np.ndarray       # (ncol,), m
    bin_temperature: np.ndarray   # (ncol, N), K


class ColumnForcing(NamedTuple):
    sw_down: np.ndarray
    sw_up: np.ndarray
    lw_down: np.ndarray
    lw_up: np.ndarray
    sensible: np.ndarray
    latent: np.ndarray
    surface_temperature: np.ndarray      # T_ref, used by the atmosphere
    sea_surface_temperature: np.ndarray  # T_1
    air_temperature: np.ndarray
    air_pressure: np.ndarray
    surface_pressure: np.ndarray
    wind_speed: np.ndarray
    snowfall_liquid: np.ndarray          # m s-1 of liquid, freezes on the ice
    snowfall_frozen: np.ndarray          # m s-1 of liquid, arrives frozen
    tau_x: np.ndarray
    tau_y: np.ndarray
    flux_derivative: np.ndarray          # D = d(LW↑ + SH + LH)/dT at T_ref, W m-2 K-1
    #: Part of D that the atmosphere does not get back as a correction, W m-2 K-1: the
    #: longwave 4 σ T_ref³. None (default) is D itself: the atmosphere takes no correction,
    #: so the whole closure D (T_ref - T̄) goes to the ocean. With the turbulent
    #: corrections d (T̄ - T_ref) given to the atmosphere, only the longwave part does.
    closure_derivative: Optional[np.ndarray] = None


class ColumnOutputs(NamedTuple):
    surface_temperature: np.ndarray
    albedo_visible: np.ndarray
    albedo_near_infrared: np.ndarray
    heat_to_ocean: np.ndarray
    surface_melt_heat: np.ndarray
    basal_heat: np.ndarray
    snowfall_heat: np.ndarray
    frozen_snowfall_heat: np.ndarray
    closure_heat: np.ndarray
    energy_residual: np.ndarray
    mechanical_volume_loss_heat: np.ndarray   # W m-2, >= 0; 0 unless mechanical_growth_rate


def _safe_ratio(num, den):
    ok = den > 0
    return np.where(ok, num / np.where(ok, den, 1.0), 0.0)


def _albedos(open_water, area, volume, snow_volume, params):
    """Visible and NIR albedo of open water (column 0) and each bin, (ncol, N+1)."""
    ice_cover = 1.0 - open_water
    hs = _safe_ratio(snow_volume, ice_cover)
    vis, nir = bin_albedos(_safe_ratio(volume, area), hs[:, None] * np.ones_like(area), params)
    ow = np.full((area.shape[0], 1), params.open_water_albedo)
    return np.concatenate([ow, vis], 1), np.concatenate([ow, nir], 1)


def _energy(volume, snow_volume, params):
    return -params.latent_heat_of_fusion * (params.ice_density * volume.sum(-1)
                                            + params.snow_density * snow_volume)


def step_columns(ice, forcing, bins, params, dt, coupling_interval, *,
                 mechanical_growth_rate=None):
    """Advance the ice over ``dt`` in every column given; returns (IceState, ColumnOutputs).

    ``coupling_interval`` is the ocean's interval (caps the basal flux).
    ``mechanical_growth_rate`` (ncol, N), m s-1 of thickness per unit ice area,
    <= 0, is a thinning that removes ice volume without its latent heat
    (TW17's literal mechanics). It is added to the bins' volume change before
    the thickness-space step, at most down to zero volume in each bin. The
    latent heat of the volume it removes, ``mechanical_volume_loss_heat``
    (W m-2, >= 0), enters the budget, F̄ + H_precip + that = ΔE/Δt +
    heat_to_ocean, so ``energy_residual`` still closes; it is not charged to
    ``heat_to_ocean``. None (default) removes nothing.
    ``heat_to_ocean`` is a mean over ``dt``. The returned ``bin_temperature`` is
    T_n of the start-of-step bin n where the end-of-step bin n is non-empty
    (a > minimum_area, v > 0), T_f elsewhere; rebin may have reshuffled bins, so
    this is only a diagnostic and initial guess, never used for energy.
    """
    p = params
    f = forcing
    A = np.asarray(ice.open_water, dtype=float)
    a = np.asarray(ice.area, dtype=float)
    v = np.asarray(ice.volume, dtype=float)
    vs = np.asarray(ice.snow_volume, dtype=float)
    lf = p.latent_heat_of_fusion
    rho_liq_lf = p.liquid_water_density * lf
    D = np.asarray(f.flux_derivative, dtype=float)
    t_ref = np.asarray(f.surface_temperature, dtype=float)
    t1 = np.asarray(f.sea_surface_temperature, dtype=float)

    # 1. Albedos from the start-of-step state; broadband for the split.
    vis, nir = _albedos(A, a, v, vs, p)
    albedo = broadband_albedo(vis, nir, p)
    fractions = np.concatenate([A[:, None], a], 1)

    # 2. Fluxes, shortwave split and basal flux.
    fbar, shortwave = net_downward_fluxes(f.sw_down, f.sw_up, f.lw_down, f.lw_up,
                                          f.sensible, f.latent)
    rest = fbar - shortwave
    s_k = split_shortwave(shortwave, fractions, albedo)
    f_b = basal_heat_flux(t1, f.tau_x, f.tau_y, p, coupling_interval)

    # 3. Surface temperature and melt of each bin.
    q = rho_liq_lf * np.asarray(f.snowfall_liquid, dtype=float)
    ice_cover = 1.0 - A
    hs = _safe_ratio(vs, ice_cover)
    K = conductance(_safe_ratio(v, a), hs[:, None], p)
    t_bins, melt = surface_temperature_and_melt(s_k[:, 1:], rest, D, t_ref, K, q, p)

    # 4. Ice and snow change.
    th = ice_and_snow_change(a, v, vs, A, K, t_bins, melt, f_b, f.snowfall_liquid,
                             f.snowfall_frozen, p, dt)

    # 5. Open water and the closure.
    f0 = s_k[:, 0] + rest + D * (t_ref - t1)
    t_mean = A * t1 + (a * t_bins).sum(-1)
    closure_D = D if f.closure_derivative is None else np.asarray(
        f.closure_derivative, dtype=float)
    closure = closure_D * (t_ref - t_mean)

    # 6. Merged heat into the ocean.
    frozen_heat = -rho_liq_lf * np.asarray(f.snowfall_frozen, dtype=float)
    heat = A * f0 - ice_cover * f_b + th.heat_to_ocean - closure + A * frozen_heat

    # 7. Thickness space, with the literal mechanics' thinning if given.
    dvolume = th.dvolume
    if mechanical_growth_rate is not None:
        rate = np.asarray(mechanical_growth_rate, dtype=float)
        if np.any(rate > 0):
            raise ValueError("step_columns: mechanical_growth_rate must be <= 0")
        # v + dvolume >= 0 holds exactly, since the new volume is formed first.
        after = np.maximum(v + th.dvolume + a * rate * dt, 0.0)
        dvolume = after - v
        mechanical_heat = -p.ice_density * lf * (dvolume - th.dvolume).sum(-1) / dt
    else:
        mechanical_heat = np.zeros_like(A)
    a_new, v_new, opened = step_thickness_space(a, v, dvolume, bins,
                                                p.thickness_diffusivity, dt)
    A_new = A + opened

    # 8. Snow left on a cell without ice melts with ocean heat.
    no_ice = a_new.sum(-1) == 0
    orphan = np.where(no_ice, th.snow_volume, 0.0)
    heat = heat - p.snow_density * lf * orphan / dt
    vs_new = th.snow_volume - orphan

    # 9. Outputs.
    vis_e, nir_e = _albedos(A_new, a_new, v_new, vs_new, p)
    cover_e = np.concatenate([A_new[:, None], a_new], 1)
    alb_vis = (cover_e * vis_e).sum(-1)
    alb_nir = (cover_e * nir_e).sum(-1)
    budget = fbar + frozen_heat
    if f.closure_derivative is not None:
        # The atmosphere gets the turbulent corrections (D - closure_D)(T̄ - T_ref) of
        # upward flux, so the surface was given that much less downward flux.
        budget = budget + (D - closure_D) * (t_ref - t_mean)
    if mechanical_growth_rate is not None:
        budget = budget + mechanical_heat
    residual = budget - (_energy(v_new, vs_new, p) - _energy(v, vs, p)) / dt - heat
    non_empty = (a_new > p.minimum_area) & (v_new > 0)
    t_out = np.where(non_empty, t_bins, p.freezing_temperature)

    new = IceState(A_new, a_new, v_new, vs_new, t_out)
    out = ColumnOutputs(
        surface_temperature=t_mean, albedo_visible=alb_vis, albedo_near_infrared=alb_nir,
        heat_to_ocean=heat, surface_melt_heat=th.surface_melt_heat,
        basal_heat=th.basal_heat, snowfall_heat=ice_cover * q,
        frozen_snowfall_heat=frozen_heat, closure_heat=closure,
        energy_residual=residual, mechanical_volume_loss_heat=mechanical_heat)
    return new, out
