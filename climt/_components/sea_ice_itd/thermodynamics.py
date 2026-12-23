"""Zero-layer thermodynamics of the ice bins.

Energy bookkeeping: E = -L_f (rho_i Σ v + rho_s V_s). Every change of ice or snow
volume made here is paid for by a flux into the step, and whatever cannot be
spent on the ice (melt beyond a bin's volume, the full melt of a vanishing bin)
goes to, or comes from, ``heat_to_ocean``.
"""
from typing import NamedTuple

import numpy as np


def _bins(x):
    x = np.asarray(x, dtype=float)
    return x[:, None] if x.ndim == 1 else x


def conductance(thickness, snow_depth, params):
    """K = 1/(h/k_i + h_s/k_s); h is floored at ``minimum_thickness`` so K stays finite."""
    h = np.maximum(thickness, params.minimum_thickness)
    return 1.0 / (h / params.ice_conductivity + snow_depth / params.snow_conductivity)


def surface_temperature_and_melt(shortwave_bins, rest, D, t_ref, K, snowfall_heat, params):
    """Surface temperature and melt flux from the linearised balance.

    S_n + R + D (T_ref - T) + Q + K (T_f - T) = M, with M = 0 below T_m.
    """
    s, r, d, tr, q = (_bins(x) for x in (shortwave_bins, rest, D, t_ref, snowfall_heat))
    tf, tm = params.freezing_temperature, params.melting_temperature
    t = (s + r + d * tr + q + K * tf) / (d + K)
    melt = s + r + d * (tr - tm) + q + K * (tf - tm)
    hot = t > tm
    return np.where(hot, tm, t), np.where(hot, melt, 0.0)


class ThermoChange(NamedTuple):
    dvolume: np.ndarray           # (ncol, N), m
    snow_volume: np.ndarray       # (ncol,), new V_s, m
    heat_to_ocean: np.ndarray     # (ncol,), W m-2
    surface_melt_heat: np.ndarray  # (ncol,), Σ a_n M_n, W m-2
    basal_heat: np.ndarray        # (ncol,), Σ a_n [K_n (T_f - T_n) - F_B], W m-2 (> 0 grows ice)


def ice_and_snow_change(area, volume, snow_volume, open_water, K, T, melt_flux, basal_flux,
                        snowfall_liquid, snowfall_frozen, params, dt):
    p = params
    rli = p.ice_density * p.latent_heat_of_fusion            # J m-3 of ice
    rls = p.snow_density * p.latent_heat_of_fusion           # J m-3 of snow
    a = np.asarray(area, dtype=float)
    v = np.asarray(volume, dtype=float)
    ice_cover = 1.0 - np.asarray(open_water, dtype=float)
    has_ice = ice_cover > 0
    fb = _bins(basal_flux)

    # Snowfall of both kinds lands on the ice, then snow depth is uniform over it.
    vs = snow_volume + (p.liquid_water_density / p.snow_density
                        * (snowfall_liquid + snowfall_frozen) * ice_cover * dt)
    hs = np.where(has_ice, vs / np.where(has_ice, ice_cover, 1.0), 0.0)
    snow_share = a * hs[:, None]

    # Surface melt: snow first, at most the bin's share, then ice from the top.
    melt_energy = a * melt_flux * dt
    snow_melt = np.minimum(melt_energy / rls, snow_share)
    ice_melt = (melt_energy - snow_melt * rls) / rli

    basal = a * (K * (p.freezing_temperature - T) - fb)       # W m-2 per cell area
    dv_raw = basal * dt / rli - ice_melt
    dv = np.maximum(dv_raw, -v)                                # loss capped at v_n
    excess = (dv - dv_raw) * rli                               # J m-2, unspent melt energy

    # Vanishing bins melt completely, ice and remaining snow, latent heat from the ocean.
    v_new = v + dv
    snow_left = snow_share - snow_melt
    thin = v_new < p.minimum_thickness * a
    tiny = (a > 0) & (a < p.minimum_area)
    gone = (a > 0) & (thin | tiny)
    full_melt = np.where(gone, v_new * rli + snow_left * rls, 0.0)
    dv = np.where(gone, -v, dv)
    snow_left = np.where(gone, 0.0, snow_left)

    # Snow on a cell without ice (should not occur) melts with ocean heat as well.
    orphan = np.where(has_ice, 0.0, vs * rls)
    new_vs = np.where(has_ice, snow_left.sum(-1), 0.0)

    heat = (excess.sum(-1) - full_melt.sum(-1) - orphan) / dt
    return ThermoChange(dv, new_vs, heat, (a * melt_flux).sum(-1), basal.sum(-1))
