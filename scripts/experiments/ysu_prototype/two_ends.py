import numpy as np; from fv_diffusion import column_diffusion
import jax; jax.config.update('jax_enable_x64', True); import jax.numpy as jnp
r = np.random.default_rng(2); n = 12; c, m, C, f = r.random(n), 1 + r.random(n), 50 * r.random(n - 1), r.random(n + 1)
a, F = column_diffusion(c, m, C, f, 3., exchange=2., target=5., far_exchange=.7, far_target=-1.)
b, G = column_diffusion(c[::-1], m[::-1], C[::-1], -f[::-1], 3., exchange=.7, target=-1., far_exchange=2., far_target=5.)
print('turned upside down:', abs(a - b[::-1]).max(), abs(F + G[::-1]).max(), ' budget', abs(m * (a - c) / 3. + np.diff(F)).max())
j, H = column_diffusion(*map(jnp.asarray, (c, m, C, f)), 3., jnp, 2., 5., .7, -1.); print('JAX', abs(j - a).max(), abs(H - F).max())
# fixed temperatures at both faces, layered medium: exact steady state (straight lines, one flux)
k = np.where(np.arange(20) < 8, 2.2, .31); d = .1; cond = 1 / (.5 * d / k[1:] + .5 * d / k[:-1]); T, Q = column_diffusion(np.zeros(20), np.ones(20), cond, np.zeros(21), 1e12, exchange=2 * k[0] / d, target=271., far_exchange=2 * k[-1] / d, far_target=250.)
print('snow over ice, both faces held: flux error', abs(Q / (21 / (.8 / 2.2 + 1.2 / .31)) - 1).max())
