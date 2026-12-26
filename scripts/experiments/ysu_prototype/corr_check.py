import sys, numpy as np; from check_fixtures_lib import load; from corr import closure; from fv_diffusion import column_diffusion
import jax; jax.config.update('jax_enable_x64', True); import jax.numpy as jnp
root = sys.argv[1]
from ysu_column import ysu_column, FORTRAN; from check_fixtures_lib import free
for s in ('unstable', 'cloudy', 'ocean', 'multitracer'):
    a, r = load(f'{root}/{s}_inputs'), load(f'{root}/{s}'); c = {k: float(v[0]) for k, v in a.items() if v.shape == (1,)}
    t = lambda k: a[k].T; g, cp, rd = c['g'], c['cp'], c['rd']; T, q, u, v, p, pi_, ex = t('tx'), a['qx'][:, :, 0].T, t('ux'), t('vx'), t('p2d'), t('p2di'), t('pi2d')
    z, zi = t('phil') / g, t('phii') / g; th = T / ex; eps = c['ep1']; thv = th * (1 + eps * q); rho = a['psfcpa'] / (rd * T[0] * (1 + eps * q[0]))
    ust, wspd = np.sqrt(a['stress']), a['wspd']; Kh, Km = free(a, c)
    dza = np.diff(z, axis=0); per = -np.diff(p, axis=0) / (g * dza**2); mass = -np.diff(pi_, axis=0) / g; dt = 2 * c['dt']
    def go(xp):
        X = lambda *l: [xp.asarray(x) for x in l]
        m = closure(*X(th, th, thv, q, u, v, z, zi, rho, ust, wspd, a['br'], a['psim'], a['psih'], a['heat'], a['evap'], Kh, Km), g, eps, c['karman'], xp=xp); O = xp.zeros((1, th.shape[1])); d = xp.asarray(per * dza)
        w1 = np.hypot(u[0], v[0]) + 1e-9; drag = ust**2 / w1 * rho * (w1 / wspd)**2; res = []
        for y, K, nl, gr, e in ((th, m['Kh'], m['heat'], rho * a['heat'], 0.), (q, m['Kq'], m['q'], rho * a['evap'], 0.), (u, m['Km'], m['u'], 0 * rho, drag), (v, m['Km'], m['v'], 0 * rho, drag)):
            res.append((column_diffusion(xp.asarray(y), xp.asarray(mass), per * K, xp.concatenate([xp.asarray(gr)[None], d * nl, O]), dt, xp, exchange=e)[0] - y) / dt)
        return [np.asarray(x) for x in (res[0] * ex, *res[1:])], m
    o, m = go(np); j, _ = go(jnp); ref = [r['ten_t'].T, r['ten_q'][:, :, 0].T, r['ten_u'].T, r['ten_v'].T]
    print(f"{s:12s} h {float(m['h'][0]):.3f}/{r['hpbl'][0]:.3f}", 'Fortran', ' '.join(f'{abs(x - y).max() / abs(y).max():.1e}' for x, y in zip(o, ref)), ' JAX', f'{max(abs(x - y).max() / abs(y).max() for x, y in zip(j, o)):.1e}')
