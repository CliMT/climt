"""JAX port of the Codron (2012) ocean step. Imported lazily by the component.

An op-for-op port of ``kernels.ocean_step`` (the NumPy oracle), so the two
agree to round-off. Arrays are in ocean (south-to-north) order. Masks are
applied by multiplication or ``jnp.where``; nothing branches on array values.

``OceanGrid.flipped`` is a Python bool that the host-side helpers
``to_ocean_order``/``to_model_order`` branch on, so it never enters ``jit``:
``ocean_step_jax`` hands only the grid's arrays to the jitted step.
"""
import math
from functools import partial
from typing import NamedTuple

import jax
import jax.numpy as jnp

from climt._core.jax_support import require_x64

from .geometry import OceanGrid
from .kernels import OceanParameters


_SWITCH_FIELDS = ("ekman", "sverdrup", "gent_mcwilliams", "diffusion",
                  "convective_adjustment", "substep_seconds")


class OceanSwitches(NamedTuple):
    """Static (hashable) part of ``OceanParameters``: Python control flow only."""
    ekman: bool
    sverdrup: bool
    gent_mcwilliams: bool
    diffusion: bool
    convective_adjustment: bool
    substep_seconds: float


OceanNumbers = NamedTuple("OceanNumbers", [
    (name, float) for name in OceanParameters._fields if name not in _SWITCH_FIELDS])
OceanNumbers.__doc__ = ("Traced part of ``OceanParameters``: floats or JAX scalars, "
                        "so gradients with respect to them exist.")


def split_parameters(params):
    """Split ``OceanParameters`` into (static ``OceanSwitches``, traced ``OceanNumbers``)."""
    switches = OceanSwitches(**{n: getattr(params, n) for n in OceanSwitches._fields})
    numbers = OceanNumbers(**{n: getattr(params, n) for n in OceanNumbers._fields})
    return switches, numbers


class _GridArrays(NamedTuple):
    """The array fields of ``OceanGrid``: what the jitted step may trace."""
    lat: jax.Array
    area: jax.Array
    len_m: jax.Array
    dy_m: jax.Array
    f_m: jax.Array
    beta_m: jax.Array
    len_z: jax.Array
    dx_z: jax.Array
    f_c: jax.Array
    open_m: jax.Array
    open_z: jax.Array
    sea: jax.Array


def grid_to_jax(grid):
    """The same ``OceanGrid`` with ``jnp`` arrays; ``flipped`` stays a Python bool.

    The arrays are concrete even when called under a ``jit`` trace, so the
    result can be cached across calls without leaking tracers.
    """
    with jax.ensure_compile_time_eval():
        arrays = {name: jnp.asarray(getattr(grid, name), dtype=float)
                  for name in _GridArrays._fields}
    return OceanGrid(flipped=bool(grid.flipped), **arrays)


# --- face-value reconstruction: the seam for future schemes ---------------

def face_value_centred(t_south, t_north):
    """Centred face value between two adjacent cells."""
    return 0.5 * (t_south + t_north)


def face_value_upstream(t_from, t_to, mass_flux):
    """Upstream face value; positive ``mass_flux`` runs from ``t_from`` to ``t_to``."""
    return jnp.where(mass_flux >= 0, t_from, t_to)


# --- helpers ----------------------------------------------------------------

def _safe_f(f, eps):
    sign = jnp.where(f >= 0, 1.0, -1.0)
    return sign * jnp.maximum(jnp.abs(f), eps / 100.0)


def _weight(f, eps, sverdrup):
    if sverdrup:
        return jnp.exp(-(f / eps) ** 2)
    return eps**2 / (f**2 + eps**2)


def _pad_poles(interior):
    zero = jnp.zeros_like(interior[:1])
    return jnp.concatenate([zero, interior, zero], axis=0)


# --- mass fluxes ------------------------------------------------------------

def _wind_mass_fluxes(tau_x, tau_y, grid, params, sverdrup):
    eps = params.ekman_friction
    sv = bool(sverdrup)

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

    txz = 0.5 * (tau_x + jnp.roll(tau_x, -1, axis=1))
    tyz = 0.5 * (tau_y + jnp.roll(tau_y, -1, axis=1))
    fc = grid.f_c[:, None]
    wz = _weight(fc, eps, sv)
    m_zonal = ((1 - wz) * tyz / _safe_f(fc, eps) + wz * txz / eps) * grid.open_z
    return m_merid, m_zonal


def _gm_mass_flux(ts, td, grid, params):
    tbar = 0.5 * (ts + td)
    dz = ts - td
    dzt = jnp.maximum(0.5 * (dz[:-1] + dz[1:]), params.gm_minimum_stratification)
    slope = ((tbar[1:] - tbar[:-1]) / grid.dy_m[1:-1, None]
             * params.gm_vertical_scale / dzt)
    slope = jnp.clip(slope, -params.gm_max_slope, params.gm_max_slope)
    m = -params.sea_water_density * params.gm_diffusivity * slope
    return _pad_poles(m) * grid.open_m


# --- heat fluxes and tendencies -----------------------------------------------

def _horizontal(ts, td, m_merid, m_zonal, grid):
    ml = m_merid * grid.len_m[:, None]
    h1_m = _pad_poles(ml[1:-1] * face_value_centred(ts[:-1], ts[1:]))
    h2_m = _pad_poles(-ml[1:-1] * face_value_centred(td[:-1], td[1:]))

    mz = m_zonal * grid.len_z[:, None]
    ts_e, td_e = jnp.roll(ts, -1, axis=1), jnp.roll(td, -1, axis=1)
    h1_z = mz * face_value_upstream(ts, ts_e, m_zonal)
    # deep flow is -M_z: its upstream cell is east when M_z >= 0 (spec tie rule)
    h2_z = -mz * face_value_upstream(td_e, td, m_zonal)

    in1 = (h1_m[:-1] - h1_m[1:]) + (jnp.roll(h1_z, 1, axis=1) - h1_z)
    in2 = (h2_m[:-1] - h2_m[1:]) + (jnp.roll(h2_z, 1, axis=1) - h2_z)
    w = (ml[1:] - ml[:-1]) + (mz - jnp.roll(mz, 1, axis=1))
    return in1, in2, w


def _transport_tendencies(ts, td, tau_x, tau_y, grid, params, switches):
    zeros = jnp.zeros_like(ts)
    if switches.ekman:
        m_m, m_z = _wind_mass_fluxes(tau_x, tau_y, grid, params, switches.sverdrup)
        ek1, ek2, w_ek = _horizontal(ts, td, m_m, m_z, grid)
    else:
        ek1 = ek2 = w_ek = zeros
    if switches.gent_mcwilliams:
        m_gm = _gm_mass_flux(ts, td, grid, params)
        gm1, gm2, w_gm = _horizontal(ts, td, m_gm, jnp.zeros_like(ts), grid)
    else:
        gm1 = gm2 = w_gm = zeros

    t_hat = jnp.where(w_ek + w_gm > 0, td, ts)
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


def _diffusion_tendencies(ts, td, grid, params):
    d_eff = _effective_diffusivity(params)
    coef_m = (d_eff * grid.len_m[1:-1] / grid.dy_m[1:-1])[:, None] * grid.open_m[1:-1]
    coef_z = (d_eff * grid.len_z / grid.dx_z)[:, None] * grid.open_z

    def one(t):
        f_m = _pad_poles(-coef_m * (t[1:] - t[:-1]))
        f_z = -coef_z * (jnp.roll(t, -1, axis=1) - t)
        inflow = (f_m[:-1] - f_m[1:]) + (jnp.roll(f_z, 1, axis=1) - f_z)
        return inflow / grid.area * grid.sea

    return one(ts), one(td)


def _convective_adjustment(ts, td, sea, params):
    hs, hd = params.mixed_layer_depth, params.deep_layer_depth
    unstable = (td > ts) & (sea > 0)
    mix = (hs * ts + hd * td) / (hs + hd)
    return jnp.where(unstable, mix, ts), jnp.where(unstable, mix, td)


@partial(jax.jit, static_argnames=("switches", "dt"))
def _ocean_step(ts0, td0, tau_x, tau_y, heat_flux, q_prescribed, grid, numbers,
                switches, dt):
    params = numbers
    prescribed = q_prescribed
    sea_cell = grid.sea > 0
    ts = jnp.where(sea_cell, ts0, 0.0)
    td = jnp.where(sea_cell, td0, 0.0)
    tau_x = jnp.where(sea_cell, tau_x, 0.0)
    tau_y = jnp.where(sea_cell, tau_y, 0.0)
    heat_flux = jnp.where(sea_cell, heat_flux, 0.0)
    if prescribed is not None:
        prescribed = jnp.where(sea_cell, prescribed, 0.0)
    ts_start = ts
    rho, c = params.sea_water_density, params.sea_water_heat_capacity
    hs, hd = params.mixed_layer_depth, params.deep_layer_depth

    n = max(int(math.ceil(dt / switches.substep_seconds)), 1)
    sub = dt / n
    transport = switches.ekman or switches.gent_mcwilliams

    def substep(_, carry):
        ts, td, acc_ek, acc_gm, acc_diff, acc_w = carry
        if transport:
            out = _transport_tendencies(ts, td, tau_x, tau_y, grid, params, switches)
            dts, dtd = out["ekman"]
            ts = ts + sub * dts
            td = td + sub * dtd
            acc_ek = acc_ek + (hs * dts + hd * dtd)
            dts, dtd = out["gent_mcwilliams"]
            ts = ts + sub * dts
            td = td + sub * dtd
            acc_gm = acc_gm + (hs * dts + hd * dtd)
            acc_w = acc_w + out["upward_mass_flux"]
        if switches.diffusion:
            dts, dtd = _diffusion_tendencies(ts, td, grid, params)
            ts = ts + sub * dts
            td = td + sub * dtd
            acc_diff = acc_diff + (hs * dts + hd * dtd)
        return ts, td, acc_ek, acc_gm, acc_diff, acc_w

    zeros = jnp.zeros_like(ts)
    ts, td, acc_ek, acc_gm, acc_diff, acc_w = jax.lax.fori_loop(
        0, n, substep, (ts, td, zeros, zeros, zeros, zeros))

    surface = heat_flux if prescribed is None else heat_flux + prescribed
    ts = ts + grid.sea * dt * surface / (rho * c * hs)
    if switches.convective_adjustment:
        ts, td = _convective_adjustment(ts, td, grid.sea, params)

    mixed_layer = jnp.where(sea_cell, rho * c * hs * (ts - ts_start) / dt - heat_flux, 0.0)
    t_min = params.minimum_temperature
    deficit_s = jnp.where(sea_cell, jnp.maximum(t_min - ts, 0.0), 0.0)
    deficit_d = jnp.where(sea_cell, jnp.maximum(t_min - td, 0.0), 0.0)
    floor = rho * c * (hs * deficit_s + hd * deficit_d) / dt
    ts = ts + deficit_s
    td = td + deficit_d

    land = grid.sea == 0
    ts = jnp.where(land, ts0, ts)
    td = jnp.where(land, td0, td)

    diagnostics = {"ekman": rho * c * acc_ek / n,
                   "gent_mcwilliams": rho * c * acc_gm / n,
                   "diffusion": rho * c * acc_diff / n,
                   "upward_mass_flux": acc_w / n,
                   "mixed_layer": mixed_layer,
                   "floor": floor}
    return ts, td, diagnostics


def ocean_step_jax(ts, td, forcing, grid, params, dt):
    """Advance (Ts, Td) by one coupling interval ``dt``; returns (ts, td, diagnostics).

    The JAX counterpart of ``kernels.ocean_step``, with the same arguments,
    diagnostic keys and meaning. ``params`` is split by ``split_parameters``:
    its switches and ``dt`` are static (each new pair compiles once), its
    numbers are traced. ``grid`` may hold
    NumPy or ``jnp`` arrays; only its array fields are passed to ``jit``.
    """
    require_x64(ts, td, *forcing.values())
    prescribed = forcing.get("prescribed_heat_convergence")
    if prescribed is not None:
        prescribed = jnp.asarray(prescribed, dtype=float)
    switches, numbers = split_parameters(params)
    arrays = _GridArrays(**{name: getattr(grid, name) for name in _GridArrays._fields})
    return _ocean_step(
        jnp.asarray(ts, dtype=float), jnp.asarray(td, dtype=float),
        jnp.asarray(forcing["tau_x"], dtype=float),
        jnp.asarray(forcing["tau_y"], dtype=float),
        jnp.asarray(forcing["net_downward_heat_flux"], dtype=float),
        prescribed, arrays, numbers, switches, float(dt))


def q_sat_jax(surf_temp, surf_press, Rd, Rv):
    """``climt._core.util.calculate_q_sat`` with ``jnp.where`` in place of the
    boolean-mask assignments, which JAX arrays do not support."""
    eps = Rd / Rv
    above = (
        (1.0007 + 3.46e-8 * surf_press)
        * 611.21
        * jnp.exp(17.966 * (surf_temp - 273.0) / (247.15 + (surf_temp - 273.0)))
    )
    below = (
        (1.0003 + 4.18e-8 * surf_press)
        * 611.15
        * jnp.exp(22.452 * (surf_temp - 273.0) / (272.5 + (surf_temp - 273.0)))
    )
    sat_vap_press = jnp.where(surf_temp > 273, above, below)
    return eps * sat_vap_press / (surf_press - (1 - eps) * sat_vap_press)
