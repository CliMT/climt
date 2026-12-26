"""Does the friction heat from the solve's own momentum fluxes close the column's energy (cp T + g z + L q + u2/2)?"""
import numpy as np
from fv_diffusion import column_diffusion
rng = np.random.default_rng(1); n = 30; g, cp, L = 9.81, 1004.6, 2.5e6
pi = np.linspace(1e5, 2e4, n + 1); mass = (pi[:-1] - pi[1:]) / g; z = np.linspace(100, 11000, n)
for wind in (5., 20.):
    for dt in (90., 900.):
        u = wind * (1 - np.exp(-z / 500)) + rng.random(n); v = 2 * rng.random(n); T = 290 - .0065 * z; q = 8e-3 * np.exp(-z / 2500)
        K = np.where(z[1:] < 1500, 50., .1); C = K * .5 * (1.1 + .9) / (z[1:] - z[:-1])
        def f(ground, nonlocal_):
            F = np.zeros(n + 1); F[0] = ground; F[1:5] = nonlocal_ * np.array([1, .7, .4, .1]); return F
        s = cp * T + g * z; speed = np.hypot(u[0], v[0]); drag = 1.2 * 1.5e-3 * max(speed, 1.)
        s1, S = column_diffusion(s, mass, C, f(30., 8.), dt); q1, J = column_diffusion(q, mass, C, f(5e-5, 0), dt)
        heat = np.zeros(n); ke = 0.
        for w in (u, v):
            w1, M = column_diffusion(w, mass, C, f(0., -.01), dt, exchange=drag)      # M upward; ground at rest
            m = .5 * (w + w1); inside = -M[1:-1] * (m[1:] - m[:-1])
            heat[:-1] += .5 * inside; heat[1:] += .5 * inside; heat[0] += -M[0] * m[0]
            ke += (mass * (w1**2 - w**2) / 2).sum() / dt
        gain = (mass * (s1 - s)).sum() / dt + heat.sum() + L * (mass * (q1 - q)).sum() / dt + ke
        print(f"wind {wind:.0f} dt {dt:.0f}: column gain - (SH + LH) = {gain - 30 - L*5e-5:.1e} W/m2; without friction heat {gain - heat.sum() - 30 - L*5e-5:.2f}; least layer heat {heat.min():.1e}")
