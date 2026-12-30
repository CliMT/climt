"""Differentiable JAX shortwave kernels (delta-Eddington two-stream with adding).

Mirrors ``climt._components.cork.sw.kernels`` element by element.
Not imported by ``climt`` on package import so ``import climt`` stays free of JAX.
"""
from typing import NamedTuple

import jax
import jax.numpy as jnp
import numpy as np
from jax import lax

from ..optics.correlated_k import _CO2_INTERP_LOGK, k_log_tp
from ..optics.correlated_k_jax import compute_tau_jax
from ..optics.minor_gases import minor_gas_tau, table_arrays as minor_table_arrays

_MIN_K = 1.0e-12
_MIN_MU0 = 1.0e-8


def delta_scale_jax(tau, ssa, g):
    """Apply delta-Eddington scaling elementwise over arrays."""
    f = g * g
    denom1 = 1.0 - ssa * f
    tau_s = tau * denom1
    denom1_safe = jnp.where(denom1 > 1e-30, denom1, 1.0)
    ssa_s = jnp.where(denom1 > 1e-30, ssa * (1.0 - f) / denom1_safe, 0.0)
    denom2 = 1.0 - f
    denom2_safe = jnp.where(denom2 > 1e-30, denom2, 1.0)
    g_s = jnp.where(denom2 > 1e-30, (g - f) / denom2_safe, 0.0)
    return tau_s, ssa_s, g_s


def sw_dif_and_source_jax(tau, w0, g, mu0):
    """Per-layer diffuse R/T and direct-beam source terms (Meador & Weaver 1980)."""
    gamma1 = (8.0 - w0 * (5.0 + 3.0 * g)) * 0.25
    gamma2 = 3.0 * (w0 * (1.0 - g)) * 0.25

    k_sq = (gamma1 - gamma2) * (gamma1 + gamma2)
    k = jnp.sqrt(jnp.maximum(k_sq, _MIN_K))
    exp_minusktau = jnp.exp(-tau * k)
    exp_minus2ktau = exp_minusktau * exp_minusktau

    RT_term = 1.0 / (k * (1.0 + exp_minus2ktau) + gamma1 * (1.0 - exp_minus2ktau))

    Rdif = RT_term * gamma2 * (1.0 - exp_minus2ktau)
    Tdif = RT_term * 2.0 * k * exp_minusktau

    mu0_s = jnp.maximum(mu0, _MIN_MU0)
    Tnoscat = jnp.exp(-tau / mu0_s)

    k_mu = k * mu0_s
    denom_dir_raw = 1.0 - k_mu * k_mu
    denom_dir = jnp.where(jnp.abs(denom_dir_raw) < 1e-30, 1e-30, denom_dir_raw)
    RT_term_dir = w0 * RT_term / denom_dir

    gamma3 = (2.0 - 3.0 * mu0_s * g) * 0.25
    gamma4 = 1.0 - gamma3
    alpha1 = gamma1 * gamma4 + gamma2 * gamma3
    alpha2 = gamma1 * gamma3 + gamma2 * gamma4

    k_gamma3 = k * gamma3
    k_gamma4 = k * gamma4

    Rdir = RT_term_dir * (
        (1.0 - k_mu) * (alpha2 + k_gamma3)
        - (1.0 + k_mu) * (alpha2 - k_gamma3) * exp_minus2ktau
        - 2.0 * (k_gamma3 - alpha2 * k_mu) * exp_minusktau * Tnoscat
    )
    Tdir = -RT_term_dir * (
        (1.0 + k_mu) * (alpha1 + k_gamma4) * Tnoscat
        - (1.0 - k_mu) * (alpha1 - k_gamma4) * exp_minus2ktau * Tnoscat
        - 2.0 * (k_gamma4 + alpha1 * k_mu) * exp_minusktau
    )

    Rdir = jnp.maximum(0.0, jnp.minimum(Rdir, 1.0 - Tnoscat))
    Tdir = jnp.maximum(0.0, jnp.minimum(Tdir, 1.0 - Tnoscat - Rdir))

    return Rdif, Tdif, Rdir, Tdir, Tnoscat


def adding_jax(sfc_albedo, Rdif, Tdif, src_up, src_dn, src_sfc):
    """Adding method for diffuse fluxes (Shonk & Hogan 2008).

    The layer axis is axis 0 (index 0 = surface, index nlev = TOA).
    """
    def up_step(carry, layer):
        alb_k, src_k = carry
        rdif_k, tdif_k, su_k, sd_k = layer
        den_k = 1.0 / (1.0 - rdif_k * alb_k)
        alb_next = rdif_k + tdif_k * tdif_k * alb_k * den_k
        src_next = su_k + tdif_k * den_k * (src_k + alb_k * sd_k)
        return (alb_next, src_next), (alb_k, src_k, den_k)

    (alb_toa, src_toa), (alb_low, src_low, denom) = lax.scan(
        up_step,
        (sfc_albedo, src_sfc),
        (Rdif, Tdif, src_up, src_dn),
    )

    flux_dn_toa = jnp.zeros_like(alb_toa)
    flux_up_toa = flux_dn_toa * alb_toa + src_toa

    def dn_step(flux_dn_next, layer):
        rdif_k, tdif_k, sd_k, alb_k, src_k, den_k = layer
        flux_dn_k = (tdif_k * flux_dn_next + rdif_k * src_k + sd_k) * den_k
        flux_up_k = flux_dn_k * alb_k + src_k
        return flux_dn_k, (flux_up_k, flux_dn_k)

    _, (flux_up_low, flux_dn_low) = lax.scan(
        dn_step,
        flux_dn_toa,
        (Rdif, Tdif, src_dn, alb_low, src_low, denom),
        reverse=True,
    )

    flux_up = jnp.concatenate([flux_up_low, flux_up_toa[None, ...]], axis=0)
    flux_dn = jnp.concatenate([flux_dn_low, flux_dn_toa[None, ...]], axis=0)
    return flux_up, flux_dn


def sw_two_stream_jax(tau, ssa, asymmetry, zenith, albedo, solar_flux, weights):
    """Multi-band, multi-g-point SW radiative transfer on JAX.

    Args:
        tau, ssa, asymmetry: (nband, ngpt, nlev, ncol)
        zenith: (ncol,) solar zenith angle, radians
        albedo: (ncol,) surface albedo
        solar_flux: (nband, ngpt, ncol) TOA solar flux per g-point and column
        weights: (nband, ngpt) g-point weights

    Returns:
        up_band: (nband, nlev+1, ncol)
        down_band: (nband, nlev+1, ncol)
        up_broad: (nlev+1, ncol)
        down_broad: (nlev+1, ncol)
    """
    nband, ngpt, nlev, ncol = tau.shape
    mu0 = jnp.cos(zenith)
    day = mu0 > 1e-4
    mu0_safe = jnp.where(day, mu0, 1.0)

    tau_s, ssa_s, g_s = delta_scale_jax(tau, ssa, asymmetry)
    Rdif, Tdif, Rdir, Tdir, Tnoscat = sw_dif_and_source_jax(
        tau_s, ssa_s, g_s, mu0_safe[None, None, None, :]
    )

    Tnoscat_lev = jnp.moveaxis(Tnoscat, 2, 0)
    flux_dn_dir_bot = jnp.cumprod(Tnoscat_lev[::-1], axis=0)[::-1]
    ones_toa = jnp.ones((1, nband, ngpt, ncol), dtype=tau.dtype)
    flux_dn_dir_lev = jnp.concatenate([flux_dn_dir_bot, ones_toa], axis=0)

    src_up_lev = jnp.moveaxis(Rdir, 2, 0) * flux_dn_dir_lev[1:]
    src_dn_lev = jnp.moveaxis(Tdir, 2, 0) * flux_dn_dir_lev[1:]
    alb_bc = jnp.broadcast_to(albedo[None, None, :], (nband, ngpt, ncol))
    src_sfc = flux_dn_dir_lev[0] * alb_bc

    Rdif_lev = jnp.moveaxis(Rdif, 2, 0)
    Tdif_lev = jnp.moveaxis(Tdif, 2, 0)
    flux_up_dif_lev, flux_dn_dif_lev = adding_jax(
        alb_bc, Rdif_lev, Tdif_lev, src_up_lev, src_dn_lev, src_sfc
    )

    mu0_day = jnp.where(day, mu0, 0.0)
    scale = solar_flux * mu0_day[None, None, :] * weights[:, :, None]

    up_g = jnp.moveaxis(flux_up_dif_lev, 0, 2) * scale[:, :, None, :]
    dn_g = jnp.moveaxis(flux_dn_dir_lev + flux_dn_dif_lev, 0, 2) * scale[:, :, None, :]

    up_band = jnp.sum(up_g, axis=1)
    down_band = jnp.sum(dn_g, axis=1)
    up_broad = jnp.sum(up_band, axis=0)
    down_broad = jnp.sum(down_band, axis=0)
    return up_band, down_band, up_broad, down_broad


class CorkSWTable(NamedTuple):
    k: jnp.ndarray
    T_grid: jnp.ndarray
    p_grid_log: jnp.ndarray
    log_x_grid: jnp.ndarray
    log_c_grid: jnp.ndarray
    co2_logk: bool
    ndim: int
    gpoint_weights: jnp.ndarray
    solar_source: jnp.ndarray
    rayleigh: jnp.ndarray
    log_tp: bool
    minor: dict = None     # gases stored apart (minor_gases.table_arrays), or None


def build_cork_sw_table(table):
    """Host-side: pack a loaded numpy SW k-table dict into static jnp arrays."""
    k = np.asarray(table["k_coefficients"])
    if k.ndim not in (5, 6, 7):
        raise ValueError(
            f"JAX SW path requires a 5-, 6- or 7-D correlated-k table; got {k.ndim}-D"
        )
    if k.ndim >= 6:
        x_grid = np.asarray(table["h2o_vmr_grid"], dtype=np.float64)
        log_x_grid = np.log(np.maximum(x_grid, 1e-30))
    else:
        log_x_grid = np.zeros(2, dtype=np.float64)
    if k.ndim == 7:
        c_grid = np.asarray(table["co2_vmr_grid"], dtype=np.float64)
        log_c_grid = np.log(np.maximum(c_grid, 1e-30))
    else:
        log_c_grid = np.zeros(2, dtype=np.float64)

    nband = k.shape[1]
    rayleigh = table.get("rayleigh_coefficient", None)
    if rayleigh is None:
        rayleigh_arr = np.zeros((nband,), dtype=np.float64)
    else:
        rayleigh_arr = np.asarray(rayleigh, dtype=np.float64)

    with jax.ensure_compile_time_eval():
        return CorkSWTable(
            k=jnp.asarray(k, dtype=jnp.float64),
            T_grid=jnp.asarray(table["temperature_grid"], dtype=jnp.float64),
            p_grid_log=jnp.asarray(table["pressure_grid_log"], dtype=jnp.float64),
            log_x_grid=jnp.asarray(log_x_grid, dtype=jnp.float64),
            log_c_grid=jnp.asarray(log_c_grid, dtype=jnp.float64),
            co2_logk=bool(_CO2_INTERP_LOGK),
            ndim=int(k.ndim),
            gpoint_weights=jnp.asarray(table["gpoint_weights"], dtype=jnp.float64),
            solar_source=jnp.asarray(table["solar_source_per_gpoint"], dtype=jnp.float64),
            rayleigh=jnp.asarray(rayleigh_arr, dtype=jnp.float64),
            log_tp=k_log_tp(table),
            minor=minor_table_arrays(jnp, table),
        )


def _heating_rate_jax(net_flux, p_int, g, cpd):
    dp = p_int[1:] - p_int[:-1]
    dflux = net_flux[1:] - net_flux[:-1]
    return g / cpd * dflux / dp


def cork_sw_jax(
    T,
    p,
    p_int,
    h2o,
    zenith,
    albedo,
    earth_sun_factor,
    tau_cloud,
    ssa_cloud,
    g_cloud,
    jtable,
    g,
    cpd,
    h2o_molar_mass_ratio,
    minor_mmr=None,
    co2=None,
):
    """Differentiable SW orchestrator: optics -> Rayleigh -> clouds -> two-stream -> heating.

    minor_mmr: (nminor, nlev, ncol) kg per kg of air of the gases the table stores
    apart, in its order; needed when ``jtable.minor`` is set.
    co2: (nlev, ncol) mole fraction; needed when the table has a CO2 axis.
    """
    dp_abs = jnp.abs(p_int[1:] - p_int[:-1])
    air = dp_abs / g
    gas_amounts = air[None, :, :]

    log_p = jnp.log(jnp.maximum(p, 1.0))
    if jtable.ndim >= 6:
        h2o_vmr = h2o / jnp.maximum(h2o + (1.0 - h2o) * h2o_molar_mass_ratio, 1e-30)
        x_lo = jnp.exp(jtable.log_x_grid[0])
        x_hi = jnp.exp(jtable.log_x_grid[-1])
        log_x = jnp.log(jnp.maximum(jnp.clip(h2o_vmr, x_lo, x_hi), 1e-30))
    else:
        log_x = None
    if jtable.ndim == 7:
        c_lo = jnp.exp(jtable.log_c_grid[0])
        c_hi = jnp.exp(jtable.log_c_grid[-1])
        log_c = jnp.log(jnp.maximum(jnp.clip(co2, c_lo, c_hi), 1e-30))
    else:
        log_c = None

    tau_abs = compute_tau_jax(
        T,
        log_p,
        log_x,
        log_c,
        gas_amounts,
        jtable.k,
        jtable.T_grid,
        jtable.p_grid_log,
        jtable.log_x_grid,
        jtable.log_c_grid,
        False,
        None,
        jtable.co2_logk,
        jtable.log_tp,
        ndim=jtable.ndim,
    )

    if jtable.minor is not None:
        tau_abs = minor_gas_tau(jnp, jtable.minor, tau_abs, T, log_p, minor_mmr,
                                air, jtable.log_tp)

    tau_ray = jtable.rayleigh[:, None, None, None] * air[None, None, :, :]
    tau_gas = tau_abs + tau_ray
    tau_gas_safe = jnp.where(tau_gas > 0.0, tau_gas, 1.0)
    ssa_gas = jnp.where(tau_gas > 0.0, tau_ray / tau_gas_safe, 0.0)

    tau_c = jnp.transpose(tau_cloud, (2, 0, 1))[:, None, :, :]
    ssa_c = jnp.transpose(ssa_cloud, (2, 0, 1))[:, None, :, :]
    g_c = jnp.transpose(g_cloud, (2, 0, 1))[:, None, :, :]

    tau_total = tau_gas + tau_c
    scat_gas = tau_gas * ssa_gas
    scat_cloud = tau_c * ssa_c
    scat_total = scat_gas + scat_cloud

    tau_total_safe = jnp.where(tau_total > 0.0, tau_total, 1.0)
    ssa_total = jnp.where(tau_total > 0.0, scat_total / tau_total_safe, 0.0)
    scat_total_safe = jnp.where(scat_total > 0.0, scat_total, 1.0)
    g_total = jnp.where(scat_total > 0.0, (scat_cloud * g_c) / scat_total_safe, 0.0)

    solar_flux = jtable.solar_source[:, :, None] * earth_sun_factor[None, None, :]

    up_band, down_band, up_broad, down_broad = sw_two_stream_jax(
        tau_total,
        ssa_total,
        g_total,
        zenith,
        albedo,
        solar_flux,
        jtable.gpoint_weights,
    )

    net_flux = up_broad - down_broad
    tendency = _heating_rate_jax(net_flux, p_int, g, cpd)
    return tendency, up_broad, down_broad, up_band, down_band, tau_total
