"""Which climt column solves could be column_diffusion? Uses climt's own kernels, jit off, recording what they solve."""
import os; os.environ['NUMBA_DISABLE_JIT'] = '1'
import numpy as np, datetime
from scipy.special import erfc
import climt
from climt._components.second_best.kernels import _best_subsurface_step
import climt._components.simple_physics.kernel as sp
from climt._core.snow_ice_column import solve_column, Flux, Dirichlet
from climt._core.tridiagonal import solve_tridiagonal
from fv_diffusion import column_diffusion
rng = np.random.default_rng(0)

# soil: SecondBEST's own step with no water, against column_diffusion with the linearised flux as `exchange`. Top is last there.
n, dz, dt, kap, cv, beta, T0, F0 = 12, .1, 1800., 1.2, 2e6, 25., 285., 80.
T = 280 + 5 * rng.random(n); a = _best_subsurface_step(T, np.zeros(n), np.zeros(n), F0, dt, dz, kap, cv, 273.15, 3.34e5, 1000., beta, T0)
b, F = column_diffusion(T[::-1], np.full(n, cv * dz), np.full(n - 1, kap / dz), np.zeros(n + 1), dt, exchange=beta, target=T0 + F0 / beta)
print('SecondBEST soil : largest difference', abs(a[0] - b[::-1]).max(), 'K, flux', abs(a[3] - F[0]), 'W/m2')

# SimplePhysics: record its four systems, rebuild each as mass and conductance
seen = []
sp.solve_tridiagonal = lambda lo, d, up, r: (seen.append([np.array(x) for x in (lo, d, up, r)]), solve_tridiagonal(lo, d, up, r))[1]
sp._simple_physics_serial = sp._simple_physics_parallel = sp._simple_physics_columns
c = climt.SimplePhysics(); s = climt.get_default_state([c]); s['air_temperature'].values[:] = np.linspace(295, 220, 28)[:, None, None]; s['surface_temperature'].values[:] = 300.; s['eastward_wind'].values[:] = np.linspace(5, 25, 28)[:, None, None]; s['specific_humidity'].values[:] = np.linspace(.012, 0, 28)[:, None, None]
c(s, datetime.timedelta(seconds=900))
pi = s['air_pressure_on_interface_levels'].values[::-1, 0, 0]; mass = np.diff(pi) / 9.80665; worst = 0
for lo, d, up, r in seen:
    cond = -up * mass[:-1] / 900.; sym = abs(-lo * mass[1:] / 900. - cond).max() / cond.max()
    x, _ = column_diffusion(r, mass, cond, np.zeros(len(r) + 1), 900.); worst = max(worst, abs(x - solve_tridiagonal(lo, d, up, r)).max() / abs(r).max())
print(f'SimplePhysics   : {len(seen)} systems, asymmetry {sym:.1e}, largest relative difference {worst:.1e}')

# Ice: climt's solve_column (Crank-Nicolson, massless end nodes) and column_diffusion on the same nodes: interior nodes are the
# cells, the skin is massless and dz away, so its flux and the surface flux are in series.
def fv_ice(T, rc, k, dz, dt, top, beta, bottom):
    """top: flux into the ice at T_skin = 0 when beta given (top - beta T_skin); returns T, flux in, flux out at the base"""
    Kn = k / dz; cells = T[1:-1][::-1]; m = (.5 * (rc[:-1] + rc[1:]) * dz)[::-1]
    if beta > 0: ex, tg, f = 1 / (1 / beta + 1 / Kn[-1]), top / beta, 0.
    else: ex, tg, f = 0., 0., top
    fl = np.zeros(len(cells) + 1); fl[0] = f; diag_extra = Kn[0]
    # base held at `bottom`: a last cell of huge mass, kept at that temperature
    c, F = column_diffusion(np.append(cells, bottom), np.append(m, 1e30), Kn[:-1][::-1], np.append(fl, 0.), dt, exchange=ex, target=tg)
    return np.concatenate([[bottom], c[:-1][::-1], [c[0] + F[0] / Kn[-1]]]), F[0], F[-2]
rho, cp, ki, ks, rs = 917., 2106., 2.2, .31, 330.
def media(n, snow):                                                  # snow: fraction of the layers, from the top
    s = np.arange(n - 1) >= round((1 - snow) * (n - 1)); return np.where(s, rs, rho), np.full(n - 1, cp), np.where(s, ks, ki)
content = lambda T, rc, dz: (.5 * (rc[:-1] + rc[1:]) * dz * T[1:-1]).sum()

def cycle(H, n, dt, snow, beta, days=6, amp=100.):
    r, c_, k = media(n, snow); rc = r * c_; dz = H / n; out = {}
    for name in ('climt', 'fv'):
        T = np.full(n, 260.); worst = 0.; Ts = []; 
        for i in range(int(days * 86400 / dt)):
            S = max(0., np.sin(2 * np.pi * i * dt / 86400.)) * amp - amp / np.pi; E = content(T, rc, dz)
            if name == 'climt':
                N = solve_column(r, c_, k, T, dt, dz, Flux(S + beta * 260., beta), Dirichlet(260.)); Fin = S - beta * (N[-1] - 260.); Fout = k[0] * (N[1] - N[0]) / dz
            else: N, Fin, Fout = fv_ice(T, rc, k, dz, dt, S + beta * 260., beta, 260.)
            res = (content(N, rc, dz) - E) / dt - Fin + Fout; worst = max(worst, abs(res)); T = N; Ts.append(T[-1])
        out[name] = worst, np.array(Ts)
    return out
for H, n, dt, snow in ((2., 30, 900., 0.), (2., 30, 3600., 0.), (.3, 30, 900., .3), (.1, 30, 900., .5)):
    o = cycle(H, n, dt, snow, 20.); j = lambda x: abs(np.diff(x[-96:], 2)).max()
    print(f"ice {H} m, snow share {snow}, dt {dt:.0f}: budget error climt {o['climt'][0]:.1f}, fv {o['fv'][0]:.1e} W/m2; skin range climt {np.ptp(o['climt'][1][-96:]):.2f} fv {np.ptp(o['fv'][1][-96:]):.2f} K; largest 2nd difference {j(o['climt'][1]):.3f} {j(o['fv'][1]):.3f} K")
# a sudden change of flux (cloud passing, first step after snowfall): ringing below the skin
for H, snow in ((.3, .3), (.1, .5), (.05, 1.)):
    r, c_, k = media(30, snow); rc = r * c_; dz = H / 30; A = B = np.full(30, 260.); wa = wb = 0
    for i in range(48):
        A1 = solve_column(r, c_, k, A, 900., dz, Flux(-60. + 20. * 260., 20.), Dirichlet(260.)); B1, *_ = fv_ice(B, rc, k, dz, 900., -60. + 20. * 260., 20., 260.)
        if i: wa, wb = max(wa, (A1 - A).max()), max(wb, (B1 - B).max())        # cooling only: any warming is ringing
        A, B = A1, B1
    print(f'sudden cooling, {H} m, snow share {snow}: spurious warming climt {wa:.3f} K, fv {wb:.1e} K; diffusion number {(k / (rc)).max() * 900 / dz**2:.0f}')
# accuracy: sudden flux into thick ice, exact skin temperature 2 F sqrt(a t/pi)/k
for dt in (900., 3600.):
    r, c_, k = media(30, 0.); rc = r * c_; dz = 3. / 30; A = B = np.zeros(30); t = 86400.
    for i in range(int(t / dt)): A = solve_column(r, c_, k, A, dt, dz, Flux(50.), Dirichlet(0.)); B, *_ = fv_ice(B, rc, k, dz, dt, 50., 0., 0.)
    ex = 2 * 50 * np.sqrt(ki / (rho * cp) * t / np.pi) / ki; print(f'skin after 1 day of 50 W/m2, dt {dt:.0f}: exact {ex:.2f} K, climt {A[-1]:.2f}, fv {B[-1]:.2f}')
