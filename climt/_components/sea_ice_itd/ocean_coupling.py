"""Ice-ocean coupling: basal heat flux and frazil formation (pure numpy)."""
from typing import NamedTuple

import numpy as np


def basal_heat_flux(sea_surface_temperature, tau_x, tau_y, params,
                    coupling_interval):
    """Ocean-to-ice basal heat flux (W m-2 per unit ice area, >= 0).

    min(c rho_w c_w u* (T1 - Tf)+, rho_w c_w H1 (T1 - Tf)+ / coupling_interval),
    u* = max(u*_min, sqrt(|tau| / rho_w)). ``coupling_interval`` is the
    ocean's interval, so the ice steps within one ocean window together draw
    at most the mixed layer's heat above freezing.
    """
    rho_w = params.sea_water_density
    rho_c = rho_w * params.sea_water_heat_capacity
    excess = np.maximum(
        np.asarray(sea_surface_temperature, dtype=float)
        - params.freezing_temperature, 0.0)
    tau = np.hypot(np.asarray(tau_x, dtype=float),
                   np.asarray(tau_y, dtype=float))
    u_star = np.maximum(params.minimum_friction_velocity, np.sqrt(tau / rho_w))
    flux = params.ice_ocean_heat_transfer * rho_c * u_star * excess
    cap = rho_c * params.mixed_layer_depth * excess / coupling_interval
    return np.minimum(flux, cap)


class Frazil(NamedTuple):
    open_water: np.ndarray
    area: np.ndarray
    volume: np.ndarray
    t1: np.ndarray
    t2: np.ndarray
    heat: np.ndarray   # J m-2 per unit cell area


def form_frazil(open_water, area, volume, t1, t2, bins, params):
    """Freeze supercooled ocean layers into new ice.

    E = rho_w c_w [H1 (Tf - T1)+ + H2 (Tf - T2)+]; dV = E / (rho_i L_f).
    New area dA = min(A, dV / h_new) goes into the bin containing h_new with
    volume dA h_new; the remaining volume thickens the thinnest non-empty
    bin (area > minimum_area and volume > 0), or the h_new bin if none.
    Layers below Tf are reset to Tf. Inputs are not modified.
    """
    open_water = np.asarray(open_water, dtype=float)
    area = np.array(area, dtype=float)
    volume = np.array(volume, dtype=float)
    t1 = np.asarray(t1, dtype=float)
    t2 = np.asarray(t2, dtype=float)
    tf = params.freezing_temperature
    h_new = params.frazil_thickness

    rho_c = params.sea_water_density * params.sea_water_heat_capacity
    heat = rho_c * (params.mixed_layer_depth * np.maximum(tf - t1, 0.0)
                    + params.deep_layer_depth * np.maximum(tf - t2, 0.0))
    d_volume = heat / (params.ice_density * params.latent_heat_of_fusion)
    d_area = np.minimum(open_water, d_volume / h_new)
    rest = d_volume - d_area * h_new

    n = bins.n
    k_new = int(np.clip(np.searchsorted(bins.edges, h_new, side="right") - 1,
                        0, n - 1))

    non_empty = (area > params.minimum_area) & (volume > 0.0)
    has_ice = non_empty.any(axis=1)
    k_thin = np.where(has_ice, np.argmax(non_empty, axis=1), k_new)

    area[:, k_new] += d_area
    volume[:, k_new] += d_area * h_new
    cols = np.arange(area.shape[0])
    volume[cols, k_thin] += rest

    return Frazil(open_water=open_water - d_area, area=area, volume=volume,
                  t1=np.maximum(t1, tf), t2=np.maximum(t2, tf), heat=heat)
