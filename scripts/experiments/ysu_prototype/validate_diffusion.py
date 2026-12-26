"""Exact solutions for column_diffusion (fv_diffusion.py): order of accuracy, boundaries, layered media, stiffness, budgets.
NumPy and JAX. Coordinates: z from the ground (m), index 0 at the ground, flux positive upward."""
import numpy as np
from scipy.special import erfc, eval_legendre
import jax; jax.config.update('jax_enable_x64', True); import jax.numpy as jnp
from fv_diffusion import column_diffusion

def grid(n, H, stretch=False):
    s = np.linspace(0, 1, n + 1); e = H * ((np.exp(3 * s) - 1) / (np.exp(3) - 1) if stretch else s)
    return e, .5 * (e[1:] + e[:-1]), np.diff(e)

def march(c, mass, cond, flux, dt, nt, xp=np, **k):
    if xp is np:
        for _ in range(nt): c, F = column_diffusion(c, mass, cond, flux, dt, **k)
        return c, F
    a = [jnp.asarray(x) for x in (mass, cond, flux)]
    c, F = jax.lax.scan(lambda s, _: ((lambda r: (r[0], r[1]))(column_diffusion(s, *a, dt, jnp, **k))), jnp.asarray(c), None, length=nt)
    return np.asarray(c), np.asarray(F[-1])

def order(errs): return ' '.join(f'{e:.1e}' for e in errs) + '   order ' + ' '.join(f'{np.log2(a / b):.2f}' for a, b in zip(errs, errs[1:]))
mean = lambda P, e: np.diff(P(e)) / np.diff(e)                       # exact layer means from an antiderivative

# 1 cosine mode, constant K, closed ends, uniform and stretched layers; layer means. Space: dt small. Time: many layers.
H, K, T = 1000., 10., 2e4; rate = K * (np.pi / H)**2
def cosine(n, nt, stretch=False, xp=np):
    e, z, d = grid(n, H, stretch); P = lambda z: H / np.pi * np.sin(np.pi * z / H)
    c, _ = march(mean(P, e), d, K / np.diff(z), np.zeros(n + 1), T / nt, nt, xp); return abs(c - mean(P, e) * np.exp(-rate * T)).max()
def be(n, nt, stretch=False):                                       # space error alone: remove backward Euler's own by Richardson
    e, z, d = grid(n, H, stretch); P = lambda z: H / np.pi * np.sin(np.pi * z / H); r = []
    for m in (nt, 2 * nt, 4 * nt): r.append(march(mean(P, e), d, K / np.diff(z), np.zeros(n + 1), T / m, m)[0])
    x = [2 * r[1] - r[0], 2 * r[2] - r[1]]; return abs((4 * x[1] - x[0]) / 3 - mean(P, e) * np.exp(-rate * T)).max()
print('cosine, layers 10 20 40 80, uniform  :', order([be(n, 200) for n in (10, 20, 40, 80)]))
print('cosine, layers 10 20 40 80, stretched:', order([be(n, 200, True) for n in (10, 20, 40, 80)]))
print('cosine, steps 10 20 40 80            :', order([cosine(640, m) for m in (10, 20, 40, 80)]))
print('cosine, JAX, steps 10 20 40 80       :', order([cosine(640, m, xp=jnp) for m in (10, 20, 40, 80)]))
# 2 a boundary layer's own K: K = K0 4 x(1-x), zero at ground and top; Legendre mode l = 3 decays at 4 K0/H2 l(l+1)
def legendre(n, nt=200, l=3):
    e, z, d = grid(n, H); x = e / H; Kz = 40. * 4 * x * (1 - x); r = []
    P = lambda s: H / 2 * (eval_legendre(l + 1, 2 * s / H - 1) - eval_legendre(l - 1, 2 * s / H - 1)) / (2 * l + 1)
    for m in (nt, 2 * nt, 4 * nt): r.append(march(mean(P, e), d, Kz[1:-1] / np.diff(z), np.zeros(n + 1), 2000. / m, m)[0])
    y = [2 * r[1] - r[0], 2 * r[2] - r[1]]; return abs((4 * y[1] - y[0]) / 3 - mean(P, e) * np.exp(-160. / H**2 * l * (l + 1) * 2000.)).max()
print('K profile of a boundary layer        :', order([legendre(n) for n in (10, 20, 40, 80)]))
# 3 nonlocal flux: K(1-x)^2 profile, steady state under surface flux and uniform sink; the local gradient follows from the total flux
def nonlocal_(n):
    e, z, d = grid(n, H); x = e / H; Kz = 1e-9 + 200 * x * (1 - x)**2; S = .1; cg = Kz * 3e-4; f = np.where((x > 0) & (x < 1), cg, 0.); f[0] = S
    sink = -S * d / H; c = np.zeros(n)
    for _ in range(400): c, F = column_diffusion(c + sink * 1e5 / d, d, Kz[1:-1] / np.diff(z), f, 1e5)
    return abs(F - S * (1 - x)).max() / S
print('nonlocal flux, steady total flux linear in height: largest departure / surface flux', f'{nonlocal_(40):.1e}')
# 4 half-space heated by a steady flux; Carslaw & Jaeger (1959) sec 2.9
def flux_(n, nt, F0=100., rc=1.93e6, k=2.2, L=8., t=2 * 86400.):
    e, z, d = grid(n, L, True); a = k / rc; ierfc = lambda x: np.exp(-x * x) / np.sqrt(np.pi) - x * erfc(x); f = np.zeros(n + 1); f[0] = F0
    c, _ = march(np.zeros(n), rc * d, k / np.diff(z), f, t / nt, nt); ex = 2 * F0 * np.sqrt(a * t) / k * ierfc(z / (2 * np.sqrt(a * t))); return abs(c - ex).max() / (2 * F0 * np.sqrt(a * t / np.pi) / k)
print('steady flux into ice, layers+steps x2 x4:', order([flux_(20 * m, 100 * m * m) for m in (1, 2, 4)]))
# 5 implicit bulk flux h(1 - c) at the ground; C&J sec 2.7
def bulk(n, nt, h=20., rc=1.93e6, k=2.2, L=8., t=2 * 86400.):
    e, z, d = grid(n, L, True); a = k / rc; r = 2 * np.sqrt(a * t)
    he = 1 / (1 / h + .5 * d[0] / k)                                # skin and half a layer in series
    c, F = march(np.zeros(n), rc * d, k / np.diff(z), np.zeros(n + 1), t / nt, nt, exchange=he, target=1.)
    ex = erfc(z / r) - np.exp(h * z / k + h * h * a * t / k**2) * erfc(z / r + h * np.sqrt(a * t) / k); Fx = h * np.exp(h * h * a * t / k**2) * erfc(h * np.sqrt(a * t) / k)
    return max(abs(c - ex).max(), abs(F[0] / Fx - 1))
print('bulk flux at the ground, x2 x4          :', order([bulk(20 * m, 100 * m * m) for m in (1, 2, 4)]))
# 6 two materials, contact of two half-spaces (snow on ice): interface temperature set by the effusivities; harmonic mean at the interface
def layered(n, nt, t=86400., L=2.):
    e = np.linspace(-L, L, 2 * n + 1); z = .5 * (e[1:] + e[:-1]); d = np.diff(e); s = z > 0
    k, rc = np.where(s, .31, 2.2), np.where(s, 330 * 2106., 917 * 2106.); a = k / rc
    cond = 1 / (.5 * d[:-1] / k[:-1] + .5 * d[1:] / k[1:]); c, _ = march(s * 1., rc * d, cond, np.zeros(2 * n + 1), t / nt, nt)
    E = np.sqrt(k * rc); Ti = E[-1] / (E[0] + E[-1]); ex = np.where(s, Ti + (1 - Ti) * (1 - erfc(z / (2 * np.sqrt(a * t)))), Ti * erfc(-z / (2 * np.sqrt(a * t)))); return abs(c - ex).max()
print('snow on ice, x2 x4                      :', order([layered(20 * m, 50 * m * m) for m in (1, 2, 4)]))
# 7 stiff steps: a step profile, K dt/dz2 from 1 to 1e8: bounds kept, no ringing, content kept
bad = 0; drift = 0
for r in 10.**np.arange(0, 9):
    c0 = (np.arange(40) < 13) * 1.; c, F = column_diffusion(c0, np.ones(40), np.full(39, r), np.zeros(41), 1.)
    bad = max(bad, c.max() - 1, -c.min(), np.diff(c).max()); drift = max(drift, abs(c.sum() - 13))
print(f'stiff steps to K dt/dz2 = 1e8: largest overshoot or reversal {bad:.1e}, content drift {drift:.1e} of 13')
