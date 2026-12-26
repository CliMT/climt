"""Ice again: (1) does climt's per-step budget error add up, without and with a melting skin? (2) skin half a layer from the first
cell instead of a whole one, against the exact solution."""
import numpy as np
from reuse import solve_column, Flux, Dirichlet, column_diffusion, media, content, ki, rho, cp
Tm = 273.15
def climt_days(mean, amp, days, H=2., n=30, dt=900., beta=20.):
    r, c, k = media(n, 0.); rc = r * c; dz = H / n; T = np.linspace(271., 268., n); T0 = T.copy(); tot = melt = 0.; daily = []
    for i in range(int(days * 86400 / dt)):
        S = mean + amp * np.sin(2 * np.pi * i * dt / 86400.); old = T[-1]; imp = Flux(S + beta * 268., beta); base = Dirichlet(271.)
        at_melt = S - beta * (Tm - 268.); melting = old >= Tm - 1e-6
        N = solve_column(r, c, k, T, dt, dz, Dirichlet(Tm) if melting else imp, base); q = k[-1] * (N[-1] - N[-2]) / dz
        if melting and q > at_melt:                                  # as in SeaIce and LandIce: solve again with the flux
            T[-1] -= 1e-5; N = solve_column(r, c, k, T, dt, dz, imp, base); melting = False
        F = at_melt if melting else S - beta * (N[-1] - 268.); m = at_melt - k[-1] * (N[-1] - N[-2]) / dz if melting else 0.
        tot += (F - m - k[0] * (N[1] - N[0]) / dz) * dt - (content(N, rc, dz) - content(T, rc, dz)); melt += m * dt; T = N.copy()
        if (i + 1) % 96 == 0: daily.append(tot / 86400.)
    return np.diff([0.] + daily), melt / days / 86400.
for name, mean, amp in (('frozen skin', 0., 100.), ('skin melts by day', 60., 250.)):
    d, m = climt_days(mean, amp, 20); print(f'{name}: heat missing from the budget, daily mean: day 1 {d[0]:.2f}, days 11-20 {d[10:].mean():.3f} W/m2; melt {m:.1f} W/m2')
for H, n in ((3., 30), (3., 10)):
    d = H / n; T = np.zeros(n); f = np.zeros(n + 1); f[0] = 50.; dt = 900.
    for i in range(96): T, F = column_diffusion(T, np.full(n, rho * cp * d), np.full(n - 1, ki / d), f, dt)
    A = np.zeros(n); r, c, k = media(n, 0.)
    for i in range(96): A = solve_column(r, c, k, A, dt, d, Flux(50.), Dirichlet(0.))
    ex = 100 * np.sqrt(ki / (rho * cp) * 86400 / np.pi) / ki; print(f'skin after a day of 50 W/m2, layers of {d:.1f} m: exact {ex:.2f}, climt {A[-1]:.2f}, skin half a layer from the first cell {T[0] + 50 * d / 2 / ki:.2f} K')
