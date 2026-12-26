import numpy as np, jax; jax.config.update('jax_enable_x64', True); import jax.numpy as jnp
from corr import closure; from fv_diffusion import column_diffusion
rng = np.random.default_rng(0); N = 20000
for n, tag in ((25, '25 lev'), (50, '50 lev')):
    sig = np.linspace(1, .02, n + 1)**1.4; sig = sig / sig[0]; pi_ = 1e5 * sig[:, None] * np.ones(N); p = .5 * (pi_[1:] + pi_[:-1]); g, rd, cp, lv, eps = 9.12, 287.05, 1004.6, 2.5e6, .608
    ex = (p / 1e5)**(rd / cp); ztop = rng.uniform(300, 2500, N); t0 = rng.uniform(270, 310, N); H = 8000 * t0 / 280; z = H * np.log(1e5 / p); zi = H * np.log(1e5 / np.maximum(pi_, 1.))
    th = t0 + np.where(z > ztop, rng.uniform(.2, 8, N) + rng.uniform(1e-3, 6e-3, N) * (z - ztop), 0.); q0 = 1e-3 * np.exp(rng.uniform(np.log(.5), np.log(20), N)); q = np.where(z > ztop, q0 * rng.uniform(0, .3, N), q0); thv = th * (1 + eps * q)
    U = rng.uniform(1, 25, N); u = np.ones_like(z) * U; v = 0 * u; rho = 1e5 / (rd * t0); C = rng.uniform(1e-3, 4e-3, N); ust = np.sqrt(C) * U; fm = .4 / np.sqrt(C)
    sh, lh = 10**rng.uniform(0, 2.8, N), 10**rng.uniform(0, 2.6, N); wth, wq = sh / rho / cp, lh / rho / lv; br = -g * z[0] * wth / (C * U) / (t0 * U**2)
    A = (th * ex + g * z / cp, th, thv, q, u, v, z, zi, rho, ust, U, br, fm, fm, wth, wq, np.full_like(z[1:], .01), np.full_like(z[1:], .1))
    m = closure(*A, g, eps); zero = dict(frac=0 * z, lift=0 * z + .3, heating=0 * z, T=th * ex); c = closure(*A, g, eps, cloud=zero)
    diff = [k for k in m if not np.array_equal(np.broadcast_to(m[k], np.shape(c[k])), c[k])]
    cj = closure(*map(jnp.asarray, A), g, eps, cloud={k: jnp.asarray(x) for k, x in zero.items()}, xp=jnp); mj = closure(*map(jnp.asarray, A), g, eps, xp=jnp)
    mass = -np.diff(pi_, axis=0) / g; per = -np.diff(p, axis=0) / (g * np.diff(z, axis=0)**2); d = per * np.diff(z, axis=0); O = np.zeros((1, N)); out = []
    for dt in (300., 900., 1800., 3600.):
        ml = closure(*A, g, eps, limit=dict(d=d, dt=dt, mass=mass)); new = column_diffusion(q, mass, per * ml['Kq'], np.concatenate([(lh / lv)[None], d * ml['q'], O]), dt)[0]; bad = (new < 0).any(0); out.append(f"{dt:.0f}s {bad.mean()*100:.2f}% (worst {new.min()*1e3:.1e} g/kg), limiter acts in {ml['lim'].mean()*100:.2f}%")
    print(tag, 'convective', f"{m['conv'].mean():.2f}", 'max we', f"{m['we'].max():.2f}", '| negative q:', ', '.join(out), '| zero cloud differs in', diff, '| jax', [k for k in mj if not np.array_equal(np.broadcast_to(mj[k], np.shape(cj[k])), cj[k])])
f = lambda s: closure(*[jnp.asarray(a)[..., :3] for a in A[:14]], jnp.full(3, s), jnp.asarray(A[15])[:3], *[jnp.asarray(a)[:, :3] for a in A[16:]], g, eps, xp=jnp)['heat'].sum()
h_=1e-6; print('finite difference', (f(.1+h_)-f(.1-h_))/2/h_)
print('grad at wth 0.1, 0:', jax.grad(f)(.1), jax.grad(f)(0.))
f2 = lambda s: closure(*[jnp.asarray(a)[..., :3] for a in A[:14]], jnp.full(3, s), 0 * jnp.asarray(A[15])[:3], *[jnp.asarray(a)[:, :3] for a in A[16:]], g, eps, xp=jnp)['heat'].sum(); print('grad with no flux at all', jax.grad(f2)(0.))
