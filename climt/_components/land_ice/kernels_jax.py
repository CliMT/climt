# -*- coding: utf-8 -*-
"""JAX twin of ``_land_ice_columns`` in :mod:`.component`.

Not imported by ``climt`` on package import so ``import climt`` stays free of JAX.
"""
import jax.numpy as jnp

from ..._core.snow_ice_column import _BC_DIRICHLET, _BC_FLUX
from ..._core.snow_ice_column_jax import solve_column_jax


def land_ice_columns_jax(
    active, temperature_in, land_ice_thickness_in, surface_snow_thickness_in,
    height_in, soil_surface_temperature, net_flux, flux_coefficient, dt,
    rho_ice, rho_snow, C_ice, C_snow, Kice, Ksnow, Lf, T_melt, eps,
    albedo_snow, albedo_ice, albedo_melt,
):
    """``_land_ice_columns`` on JAX arrays, all columns at once.

    Arguments as there (``active`` is boolean, ``temperature_in`` is
    ``(num_layers, num_cols)``), with ``height_in`` the input heights that
    pass through on inactive columns. Returns the kernel's output arrays in a
    dict. Columns that are not ``active`` hold the pass-through values (the
    inputs; 0 for ``ground_flux``, ``albedo`` and ``top_change``) and are solved
    on placeholder inputs, so that nothing in them can produce a NaN.

    Where the melting guess fails, the numba kernel solves again; here both
    solves are done for every column and ``where`` picks one.
    """
    temperature_in = jnp.asarray(temperature_in)
    num_layers = temperature_in.shape[0]
    n_iface = height_in.shape[0]

    thickness = jnp.where(active, land_ice_thickness_in, 1.0)
    snow = jnp.where(active, surface_snow_thickness_in, 0.0)
    total_height = thickness + snow
    snow_height_fraction = snow / total_height

    temp_profile = jnp.where(active, temperature_in, T_melt - 10.0).T
    soil = jnp.where(active, soil_surface_temperature, T_melt - 10.0)
    net_flux = jnp.where(active, net_flux, 0.0)
    beta = jnp.where(active, flux_coefficient, 0.0)

    dz = total_height / (num_layers - 1)
    snow_level = ((1.0 - snow_height_fraction) * num_layers).astype(jnp.int32) - 1
    is_snow = jnp.arange(num_layers - 1)[None, :] > snow_level[:, None]
    rho = jnp.where(is_snow, rho_snow, rho_ice)
    heat_capacity = jnp.where(is_snow, C_snow, C_ice)
    kappa = jnp.where(is_snow, Ksnow, Kice)

    old_top = temp_profile[:, -1]
    check_melting = old_top >= T_melt - eps
    flux_at_melt = net_flux - beta * (T_melt - old_top)
    implicit_top = net_flux + beta * old_top

    def conducted_to_top(T):
        return (T[:, -1] - T[:, -2]) * (kappa[:, -1] + kappa[:, -2]) * 0.5 / dz

    first = solve_column_jax(
        rho, heat_capacity, kappa, temp_profile, dt, dz,
        jnp.where(check_melting, _BC_DIRICHLET, _BC_FLUX),
        jnp.where(check_melting, T_melt, implicit_top),
        _BC_DIRICHLET, soil, beta,
    )
    redo = (old_top > T_melt - eps) & (conducted_to_top(first) > flux_at_melt)
    second = solve_column_jax(
        rho, heat_capacity, kappa,
        temp_profile.at[:, -1].set(old_top - 10.0 * eps), dt, dz,
        _BC_FLUX, implicit_top, _BC_DIRICHLET, soil, beta,
    )
    new_temperature = jnp.where(redo[:, None], second, first)
    melting = check_melting & ~redo

    ground_flux = (
        (new_temperature[:, 0] - new_temperature[:, 1]) * kappa[:, 0] / dz
    )
    heat_flux_through_ice = conducted_to_top(new_temperature)

    # Match the numba kernel's round(x, 6).
    energy_to_melt_ice = jnp.round(
        (flux_at_melt - heat_flux_through_ice) * dt * 1e6) / 1e6
    energy_to_melt_ice = jnp.where(energy_to_melt_ice < 0.0, 0.0, energy_to_melt_ice)
    height_of_melting_ice = jnp.where(
        melting, energy_to_melt_ice / (rho[:, -1] * Lf), 0.0)
    into_ice = melting & (height_of_melting_ice > snow)
    ice_out = jnp.where(
        into_ice, thickness - (height_of_melting_ice - snow), thickness)
    snow_out = jnp.where(
        into_ice, 0.0,
        jnp.where(melting, snow - height_of_melting_ice, snow))
    ice_out = jnp.where(ice_out < 0.0, 0.0, ice_out)
    snow_out = jnp.where(snow_out < 0.0, 0.0, snow_out)

    total_height_out = ice_out + snow_out
    height = total_height_out[None, :] * jnp.arange(n_iface)[:, None] / (n_iface - 1)

    albedo = jnp.where(snow_out > 0, albedo_snow, albedo_ice)
    albedo = jnp.where(height_of_melting_ice > 0, albedo_melt, albedo)

    return {
        "land_ice_thickness": jnp.where(active, ice_out, land_ice_thickness_in),
        "surface_snow_thickness": jnp.where(active, snow_out, surface_snow_thickness_in),
        "temperature": jnp.where(active, new_temperature.T, temperature_in),
        "surface_temperature": jnp.where(active, new_temperature[:, -1], temperature_in[-1]),
        "height": jnp.where(active, height, height_in),
        "ground_flux": jnp.where(active, ground_flux, 0.0),
        "albedo": jnp.where(active, albedo, 0.0),
        "top_change": jnp.where(active, new_temperature[:, -1] - old_top, 0.0),
    }
