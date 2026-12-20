"""Vectorised NumPy kernels for the Codron (2012) two-layer ocean.

These are the reference ("oracle") implementation. All arrays are in ocean
(south-to-north) order, shape (nlat, nlon) for cells, (nlat+1, nlon) for
meridional faces and (nlat, nlon) for zonal faces (face i between columns
i and i+1). Closed faces are handled by multiplying by the open-face masks;
no Python loops over cells.
"""
from typing import NamedTuple, Optional

import numpy as np
from sympl import get_constant

from ..._core.atmospheric_properties import get_active_condensible

#: Fields that default (None) to climt's constant registry: {field: (name, units)}.
REGISTRY_DEFAULTS = {
    "sea_water_density": ("density_of_sea_water", "kg m^-3"),
    "sea_water_heat_capacity": ("heat_capacity_of_sea_water", "J kg^-1 K^-1"),
}

#: Registry defaults for non-water oceans (e.g. Titan's liquid methane seas).
CONDENSIBLE_REGISTRY_DEFAULTS = {
    "sea_water_density": ("density_of_liquid_phase", "kg m^-3"),
    "sea_water_heat_capacity": ("heat_capacity_of_liquid_phase", "J kg^-1 K^-1"),
}


class _OceanParameterFields(NamedTuple):
    mixed_layer_depth: float = 50.0
    deep_layer_depth: float = 150.0
    sea_water_density: Optional[float] = None
    sea_water_heat_capacity: Optional[float] = None
    ekman_friction: float = 1e-5
    ekman: bool = True
    sverdrup: bool = True
    gent_mcwilliams: bool = True
    substep_seconds: float = 3600.0
    gm_diffusivity: float = 2000.0
    gm_max_slope: float = 2e-3
    gm_vertical_scale: float = 500.0
    gm_minimum_stratification: float = 0.25
    horizontal_diffusivity: float = 8000.0
    diffusivity_reference_depth: float = 50.0
    diffusion: bool = True
    convective_adjustment: bool = True
    minimum_temperature: float = float("-inf")


class OceanParameters(_OceanParameterFields):
    """The ocean's parameters. ``sea_water_density`` and ``sea_water_heat_capacity``
    given as None (the default) take the registry's ``density_of_sea_water`` and
    ``heat_capacity_of_sea_water`` when the instance is created."""
    __slots__ = ()

    def __new__(cls, *args, **kwargs):
        self = super().__new__(cls, *args, **kwargs)
        defaults = (
            REGISTRY_DEFAULTS
            if get_active_condensible() == "water"
            else CONDENSIBLE_REGISTRY_DEFAULTS
        )
        missing = {name: get_constant(*defaults[name])
                   for name in defaults if getattr(self, name) is None}
        return self._replace(**missing) if missing else self


_SWITCH_FIELDS = ("ekman", "sverdrup", "gent_mcwilliams", "diffusion",
                  "convective_adjustment", "substep_seconds")


# --- face-value reconstruction: the seam for future schemes ---------------

def face_value_centred(t_south, t_north):
    """Centred face value between two adjacent cells."""
    return 0.5 * (t_south + t_north)


def face_value_upstream(t_from, t_to, mass_flux):
    """Upstream face value; positive ``mass_flux`` runs from ``t_from`` to ``t_to``."""
    return np.where(mass_flux >= 0, t_from, t_to)


# --- helpers ----------------------------------------------------------------

def _safe_f(f, eps):
    sign = np.where(f >= 0, 1.0, -1.0)
    return sign * np.maximum(np.abs(f), eps / 100.0)


def _weight(f, eps, sverdrup):
    if sverdrup:
        return np.exp(-(f / eps) ** 2)
    return eps**2 / (f**2 + eps**2)


def _pad_poles(interior):
    """Put interior meridional-face values (nlat-1, nlon) between zero polar faces."""
    zero = np.zeros_like(interior[:1])
    return np.concatenate([zero, interior, zero], axis=0)


# --- mass fluxes ------------------------------------------------------------

def wind_mass_fluxes(tau_x, tau_y, grid, params):
    """Ekman (+ Sverdrup) surface-layer mass fluxes, kg m^-1 s^-1."""
    eps = params.ekman_friction
    sv = bool(params.sverdrup)

    # meridional (interior faces 1..nlat-1)
    a_s, a_n = grid.area[:-1], grid.area[1:]
    tx_s, tx_n = tau_x[:-1], tau_x[1:]
    tx = (a_s * tx_s + a_n * tx_n) / (a_s + a_n)
    ty = (a_s * tau_y[:-1] + a_n * tau_y[1:]) / (a_s + a_n)
    f = grid.f_m[1:-1, None]
    w = _weight(f, eps, sv)
    m = (1 - w) * (-tx / _safe_f(f, eps)) + w * ty / eps
    if sv:
        dtx_dy = (tx_n - tx_s) / grid.dy_m[1:-1, None]
        m = m - w * dtx_dy / grid.beta_m[1:-1, None]
    m_merid = _pad_poles(m) * grid.open_m

    # zonal (face i between columns i and i+1), f at the row latitude
    txz = 0.5 * (tau_x + np.roll(tau_x, -1, axis=1))
    tyz = 0.5 * (tau_y + np.roll(tau_y, -1, axis=1))
    fc = grid.f_c[:, None]
    wz = _weight(fc, eps, sv)
    m_zonal = ((1 - wz) * tyz / _safe_f(fc, eps) + wz * txz / eps) * grid.open_z
    return m_merid, m_zonal


def gm_mass_flux(ts, td, grid, params):
    """Gent-McWilliams surface-layer meridional mass flux, kg m^-1 s^-1."""
    tbar = 0.5 * (ts + td)
    dz = ts - td
    dzt = np.maximum(0.5 * (dz[:-1] + dz[1:]), params.gm_minimum_stratification)
    slope = ((tbar[1:] - tbar[:-1]) / grid.dy_m[1:-1, None]
             * params.gm_vertical_scale / dzt)
    slope = np.clip(slope, -params.gm_max_slope, params.gm_max_slope)
    m = -params.sea_water_density * params.gm_diffusivity * slope
    return _pad_poles(m) * grid.open_m


# --- heat fluxes and tendencies -----------------------------------------------

def _horizontal(ts, td, m_merid, m_zonal, grid):
    """Net inflow of H1, H2 (K kg s^-1) and outward surface mass flux W (kg s^-1)."""
    ml = m_merid * grid.len_m[:, None]                    # (nlat+1, nlon)
    h1_m = _pad_poles(ml[1:-1] * face_value_centred(ts[:-1], ts[1:]))
    h2_m = _pad_poles(-ml[1:-1] * face_value_centred(td[:-1], td[1:]))

    mz = m_zonal * grid.len_z[:, None]                     # (nlat, nlon)
    ts_e, td_e = np.roll(ts, -1, axis=1), np.roll(td, -1, axis=1)
    h1_z = mz * face_value_upstream(ts, ts_e, m_zonal)
    # deep flow is -M_z: its upstream cell is east when M_z >= 0 (spec tie rule)
    h2_z = -mz * face_value_upstream(td_e, td, m_zonal)

    in1 = (h1_m[:-1] - h1_m[1:]) + (np.roll(h1_z, 1, axis=1) - h1_z)
    in2 = (h2_m[:-1] - h2_m[1:]) + (np.roll(h2_z, 1, axis=1) - h2_z)
    w = (ml[1:] - ml[:-1]) + (mz - np.roll(mz, 1, axis=1))
    return in1, in2, w


def transport_tendencies(ts, td, tau_x, tau_y, grid, params):
    """Ekman and GM tendencies (K s^-1) and upward mass flux (kg m^-2 s^-1)."""
    zeros = np.zeros_like(ts)
    if params.ekman:
        m_m, m_z = wind_mass_fluxes(tau_x, tau_y, grid, params)
        ek1, ek2, w_ek = _horizontal(ts, td, m_m, m_z, grid)
    else:
        ek1 = ek2 = w_ek = zeros
    if params.gent_mcwilliams:
        m_gm = gm_mass_flux(ts, td, grid, params)
        gm1, gm2, w_gm = _horizontal(ts, td, m_gm, np.zeros_like(ts), grid)
    else:
        gm1 = gm2 = w_gm = zeros

    t_hat = np.where(w_ek + w_gm > 0, td, ts)
    rho = params.sea_water_density
    c1 = grid.sea / (grid.area * rho * params.mixed_layer_depth)
    c2 = grid.sea / (grid.area * rho * params.deep_layer_depth)

    def pair(in1, in2, w):
        return (in1 + w * t_hat) * c1, (in2 - w * t_hat) * c2

    return {
        "ekman": pair(ek1, ek2, w_ek),
        "gent_mcwilliams": pair(gm1, gm2, w_gm),
        "upward_mass_flux": (w_ek + w_gm) / grid.area * grid.sea,
    }


# --- diffusion, convection and the full step ---------------------------------

def _effective_diffusivity(params):
    return (params.horizontal_diffusivity * params.diffusivity_reference_depth
            / (params.mixed_layer_depth + params.deep_layer_depth))


def max_stable_substep(grid, params):
    """Largest explicit diffusion sub-step (s) that keeps the update positive.

    min over sea cells of A / (D_eff * sum over open faces of length/spacing);
    +inf when no sea cell has an open face.
    """
    d_eff = _effective_diffusivity(params)
    g_m = (grid.len_m / grid.dy_m)[:, None] * grid.open_m        # (nlat+1, nlon)
    g_z = (grid.len_z / grid.dx_z)[:, None] * grid.open_z        # (nlat, nlon)
    total = g_m[:-1] + g_m[1:] + g_z + np.roll(g_z, 1, axis=1)
    active = (grid.sea > 0) & (total > 0)
    if not np.any(active):
        return float("inf")
    return float(np.min(grid.area[active] / (d_eff * total[active])))


def diffusion_tendencies(ts, td, grid, params):
    """Horizontal diffusion tendencies (K s^-1) of each layer, closed faces masked."""
    d_eff = _effective_diffusivity(params)
    coef_m = (d_eff * grid.len_m[1:-1] / grid.dy_m[1:-1])[:, None] * grid.open_m[1:-1]
    coef_z = (d_eff * grid.len_z / grid.dx_z)[:, None] * grid.open_z

    def one(t):
        # northward flux through interior meridional faces, eastward through zonal
        f_m = _pad_poles(-coef_m * (t[1:] - t[:-1]))
        f_z = -coef_z * (np.roll(t, -1, axis=1) - t)
        inflow = (f_m[:-1] - f_m[1:]) + (np.roll(f_z, 1, axis=1) - f_z)
        return inflow / grid.area * grid.sea

    return one(ts), one(td)


def convective_adjustment(ts, td, sea, params):
    """Mix the two layers wherever Td > Ts on sea cells, conserving heat."""
    hs, hd = params.mixed_layer_depth, params.deep_layer_depth
    unstable = (td > ts) & (sea > 0)
    mix = (hs * ts + hd * td) / (hs + hd)
    return np.where(unstable, mix, ts), np.where(unstable, mix, td)


def ocean_step(ts, td, forcing, grid, params, dt):
    """Advance (Ts, Td) by one coupling interval ``dt``; returns (ts, td, diagnostics)."""
    ts0 = np.array(ts, dtype=float, copy=True)
    td0 = np.array(td, dtype=float, copy=True)
    # Closed faces are masked by multiplying with 0, and 0 * NaN = NaN: zero
    # every input on non-sea cells so non-finite land values cannot leak.
    sea_cell = grid.sea > 0
    ts = np.where(sea_cell, ts0, 0.0)
    td = np.where(sea_cell, td0, 0.0)
    tau_x = np.where(sea_cell, np.asarray(forcing["tau_x"], dtype=float), 0.0)
    tau_y = np.where(sea_cell, np.asarray(forcing["tau_y"], dtype=float), 0.0)
    heat_flux = np.where(sea_cell,
                         np.asarray(forcing["net_downward_heat_flux"], dtype=float), 0.0)
    has_q = "prescribed_heat_convergence" in forcing
    if has_q:
        prescribed = np.where(
            sea_cell, np.asarray(forcing["prescribed_heat_convergence"], dtype=float), 0.0)
    ts_start = ts
    rho, c = params.sea_water_density, params.sea_water_heat_capacity
    hs, hd = params.mixed_layer_depth, params.deep_layer_depth

    n = max(int(np.ceil(dt / params.substep_seconds)), 1)
    sub = dt / n
    acc = {k: np.zeros_like(ts) for k in
           ("ekman", "gent_mcwilliams", "diffusion", "upward_mass_flux")}
    transport = params.ekman or params.gent_mcwilliams
    for _ in range(n):
        if transport:
            out = transport_tendencies(ts, td, tau_x, tau_y, grid, params)
            for key in ("ekman", "gent_mcwilliams"):
                dts, dtd = out[key]
                ts = ts + sub * dts
                td = td + sub * dtd
                acc[key] += hs * dts + hd * dtd
            acc["upward_mass_flux"] += out["upward_mass_flux"]
        if params.diffusion:
            dts, dtd = diffusion_tendencies(ts, td, grid, params)
            ts = ts + sub * dts
            td = td + sub * dtd
            acc["diffusion"] += hs * dts + hd * dtd

    surface = heat_flux + prescribed if has_q else heat_flux
    ts = ts + grid.sea * dt * surface / (rho * c * hs)
    if params.convective_adjustment:
        ts, td = convective_adjustment(ts, td, grid.sea, params)

    # Everything that changed the mixed layer except the surface flux.
    mixed_layer = np.where(sea_cell, rho * c * hs * (ts - ts_start) / dt - heat_flux, 0.0)
    t_min = params.minimum_temperature
    deficit_s = np.where(sea_cell, np.maximum(t_min - ts, 0.0), 0.0)
    deficit_d = np.where(sea_cell, np.maximum(t_min - td, 0.0), 0.0)
    floor = rho * c * (hs * deficit_s + hd * deficit_d) / dt
    ts = ts + deficit_s
    td = td + deficit_d

    land = grid.sea == 0
    ts = np.where(land, ts0, ts)
    td = np.where(land, td0, td)

    diagnostics = {k: rho * c * acc[k] / n
                   for k in ("ekman", "gent_mcwilliams", "diffusion")}
    diagnostics["upward_mass_flux"] = acc["upward_mass_flux"] / n
    diagnostics["mixed_layer"] = mixed_layer
    diagnostics["floor"] = floor
    return ts, td, diagnostics
