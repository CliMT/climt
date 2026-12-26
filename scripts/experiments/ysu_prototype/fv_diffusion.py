"""Can one finite-volume function do YSU's implicit mixing and return its fluxes? NumPy and JAX from one source, against
climt's numba solver, with timing at the size of a GCM. Level 0 at the ground here."""
import time, sys, numpy as np

def column_diffusion(c, mass, conductance, flux, dt, xp=np, exchange=0., target=0., far_exchange=0., far_target=0.):
    """(new c, upward flux through the n + 1 interfaces): mass (c' - c)/dt = -d(F), F = flux - conductance (c'_above - c'_below).
    conductance on the n - 1 interior interfaces (kg/m2/s); flux (n + 1) is explicit: the ground's, the nonlocal ones, 0 at the top.
    exchange (kg/m2/s): an implicit bulk flux exchange (target - c'_0) at the ground."""
    n = c.shape[0]; zero = xp.zeros_like(c[:1])
    a = dt * conductance
    lo, up = xp.concatenate([zero, a]), xp.concatenate([a, zero])
    diag = mass + lo + up
    diag = xp.concatenate([diag[:1] + dt * exchange, diag[1:-1], diag[-1:] + dt * far_exchange])
    rhs = mass * c + dt * (flux[:-1] - flux[1:])
    rhs = xp.concatenate([rhs[:1] + dt * exchange * target, rhs[1:-1], rhs[-1:] + dt * far_exchange * far_target])
    if xp is np:
        cp, d = np.empty_like(rhs), np.empty_like(rhs); cp[0] = up[0] / diag[0]; d[0] = rhs[0] / diag[0]
        for k in range(1, n):
            m = diag[k] - lo[k] * cp[k - 1]; cp[k] = up[k] / m; d[k] = (rhs[k] + lo[k] * d[k - 1]) / m
        x = d
        for k in range(n - 2, -1, -1): x[k] += cp[k] * x[k + 1]
    else:
        import jax
        def f(s, i):
            m = i[0] - i[1] * s[0]; o = (i[2] / m, (i[3] + i[1] * s[1]) / m); return o, o
        z = xp.zeros_like(c[0]); _, (cp, d) = jax.lax.scan(f, (z, z), (diag, lo, up, rhs))
        _, x = jax.lax.scan(lambda s, i: (i[1] + i[0] * s,) * 2, z, (cp, d), reverse=True)
    inner = flux[1:-1] - conductance * (x[1:] - x[:-1])
    return x, xp.concatenate([flux[:1] + exchange * (target - x[:1]), inner, flux[-1:] + far_exchange * (x[-1:] - far_target)])

if __name__ == '__main__':
    import jax; jax.config.update('jax_enable_x64', True); import jax.numpy as jnp
    from climt._components.simple_boundary_layer.component import _diffuse_profile
    from numba import njit, prange
    rng = np.random.default_rng(0); n, nc = 28, 192 * 94; g = 9.81; dt = 900.
    pi = np.linspace(1e5, 2e3, n + 1)[:, None] + 0 * rng.random(nc); p = .5 * (pi[1:] + pi[:-1]); mass = (pi[:-1] - pi[1:]) / g
    T = 280 + rng.random((n, nc)); rho = .5 + rng.random((n - 1, nc)); K = 100 * rng.random((n - 1, nc))
    cond = g * rho**2 * K / (p[:-1] - p[1:]); fl = np.zeros((n + 1, nc)); fl[0] = .05; fl[1:8] = .01 * rng.random((7, nc))
    new, F = column_diffusion(T, mass, cond, fl, dt)
    print('layer budget, largest residual relative to the flux:', abs(mass * (new - T) / dt + F[1:] - F[:-1]).max() / abs(F).max())
    f0 = 0 * fl; f0[0] = .05; new0, _ = column_diffusion(T, mass, cond, f0, dt)
    @njit(parallel=True)
    def nb(T, src):
        o = np.empty_like(T)
        for i in prange(T.shape[1]): o[:, i] = _diffuse_profile(T[:, i], p_[:, i], pi_[:, i], rho_[:, i], K_[:, i], dt, g, 0., src * g * dt / (pi_[0, i] - pi_[1, i]))
        return o
    p_, pi_, rho_, K_ = p, pi, rho, K
    print('against climt _diffuse_profile, largest difference (K):', abs(nb(T, .05) - new0).max())
    jf = jax.jit(lambda *a: column_diffusion(*a, dt, jnp)); a = [jnp.asarray(x) for x in (T, mass, cond, fl)]; xj, Fj = jf(*a)
    print('JAX against NumPy, relative:', float(abs(np.asarray(xj) - new).max() / 280), float(abs(np.asarray(Fj) - F).max() / abs(F).max()))
    def t(f, m=20):
        f(); s = time.perf_counter(); [f() for _ in range(m)]; return 1e3 * (time.perf_counter() - s) / m
    print(f"per field, {nc} columns x {n} levels, one thread: NumPy {t(lambda: column_diffusion(T, mass, cond, fl, dt)):.1f} ms, numba {t(lambda: nb(T, .05)):.1f} ms, JAX {t(lambda: jf(*a)[0].block_until_ready()):.1f} ms")
    print(f"one column: NumPy {1e3*t(lambda: column_diffusion(T[:, :1], mass[:, :1], cond[:, :1], fl[:, :1], dt), 200):.0f} us")
