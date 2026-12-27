"""The drag of ``LouisDrag`` on JAX arrays, differentiable.

Not imported by ``climt`` on package import so ``import climt`` stays free of JAX.
"""
import jax.numpy as jnp

from .diffusivity import bulk_richardson_number, stability_function, surface_c


def louis_drag_jax(
    T0,
    q0,
    u0,
    v0,
    p0,
    ps,
    Ts,
    qs,
    z0,
    Rd,
    Cp,
    g,
    k,
    eps_v,
    P0,
    b,
    c_star_m,
    c_star_h,
    R,
    gust,
    long_tail,
):
    """Louis (1979) surface drag coefficients (eqs. 11-14, 20) on JAX arrays."""
    z1, _, Ri_B = bulk_richardson_number(
        T0, q0, u0, v0, p0, ps, Ts, qs, Rd, Cp, g, eps_v, P0, gust, jnp
    )
    log_z = jnp.log(z1 / z0)
    a2 = k * k / (log_z * log_z)
    C_m = a2 * stability_function(
        Ri_B, surface_c(a2, z1, z0, b, c_star_m, jnp), b, long_tail, jnp
    )
    C_h = (
        a2
        * stability_function(
            Ri_B, surface_c(a2, z1, z0, b, c_star_h, jnp), b, long_tail, jnp
        )
        / R
    )
    return C_m, C_h
