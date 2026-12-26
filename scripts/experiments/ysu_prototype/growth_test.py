"""THROWAWAY spike: a boundary layer growing for 12 h under fixed surface fluxes, no other physics.
Takes the scheme apart: same buoyancy flux made of heat or of vapour, and each moisture term switched."""
import sys
import numpy as np
from numba import njit
from climt._components.stable_boundary_layer.stability import interface_c, mixing_length, stability_function
from ysu_column import *

g, rd, cp, rv, lv, kar = 9.12, 287.0, 1004.64, 461.5, 2.5e6, 0.4
FULL = G_THETA | G_Q_THERMAL | ENTRAIN | G_MOM | DSE | CLOUD_TOP     # qc=0: cloud part idle


@njit
def louis_k(u, v, t, q, p, pi, za, g, ep1):
    km = len(t) - 1
    K = np.zeros(km + 2)
    for k in range(1, km):
        dz = za[k + 1] - za[k]
        z = 0.5 * (za[k] + za[k + 1])
        s = np.sqrt(((u[k+1]-u[k])**2 + (v[k+1]-v[k])**2) / dz**2 + 1e-6)
        a, b = t[k] / pi[k] * (1 + ep1*q[k]), t[k+1] / pi[k+1] * (1 + ep1*q[k+1])
        Ri = g * (b - a) / (0.5 * (a + b) * s * s * dz)
        l = mixing_length(z, 0.4, 100.0)
        K[k] = l*l*s*stability_function(Ri, interface_c(l, za[k], za[k+1], 9.4, 5.3), 9.4, True)
    return K


def grid(dz, ztop=8000.):
    zq = np.arange(0., ztop + dz, dz)
    return zq, 0.5 * (zq[1:] + zq[:-1])


def run(scheme, sh, lh, hours=12, dt=300., dz=100., q0=8e-3, wind=5., terms=FULL, ep1b=None, hist=False,
        gamma_th=4e-3, qtop=0.5):
    ep1 = rv / rd - 1
    zq, z = grid(dz)
    km = len(z)
    th = 295. + gamma_th * z
    q = q0 * np.exp(-z / 3000.)
    pfun = lambda zz: 1e5 * (1 - g * zz / (cp * 295.)) ** (cp / rd)      # close enough to hydrostatic
    p, pint = pfun(z), pfun(zq)
    pi = (p / 1e5) ** (rd / cp)
    t = th * pi
    P = lambda a: np.concatenate([[0.], a, [0.]])[:len(a) + 1]
    u, v = np.full(km, wind), np.zeros(km)
    rho0 = 1e5 / (rd * t[0])
    wth, wq = sh / (rho0 * cp), lh / (rho0 * lv)
    ust, out = 0.05 * wind, []
    z1, fm = z[0], 0.4 / 0.05
    H0 = (cp * t * -np.diff(pint) / g).sum()
    Q0 = (q * -np.diff(pint) / g).sum()
    peak = 0.
    for n in range(int(hours * 3600 / dt)):
        tv = t * (1 + ep1 * q)                    # heights follow the air as it warms
        lo = rd * tv / g * np.log(pint[:-1] / p); th_ = rd * tv / g * np.log(pint[:-1] / pint[1:])
        zq = np.concatenate([[0.], np.cumsum(th_)]); z = zq[:-1] + lo
        kf = louis_k(P(u), P(v), P(t), P(q), P(p), P(pi), P(z), g, ep1)
        if scheme == "louis":
            E2 = lambda a: np.concatenate([[0.], a, [0.]])
            K2 = np.concatenate([kf[:km + 1], [0.]])
            gz = g * z / cp
            ts, f0 = k_diffuse(E2(t + gz), K2, E2(p), E2(pint), E2(z), wth * rho0, 0., g, dt)
            qs, f1 = k_diffuse(E2(q), K2, E2(p), E2(pint), E2(z), wq * rho0, 0., g, dt)
            tend = np.zeros((2, km + 2))
            tend[0, 1:km+1], tend[1, 1:km+1] = (ts[1:km+1] - gz - t) / dt, (qs[1:km+1] - q) / dt
            info, flux, kh, kq = np.zeros(12), np.array([f0, f1]), K2, K2
        else:
            br = -g * z1 * 1.0 / (295. * wind**2)
            tend, info, flux, kh, kq = ysu_column(P(u), P(v), P(t), P(q), P(0*q), P(0*q), P(p), P(pint), P(pi),
                P(zq), P(z), P(0*q), 1e5, ust, 1e-3, fm, fm, False, wth, wq, wind, br, wind, g, rd, cp, rv, lv,
                kar, dt, 1.0, terms, ep1 if ep1b is None else ep1b, kf, True)
            peak = max(peak, info[2] * -1)
        t += dt * tend[0, 1:km+1]
        q += dt * tend[1, 1:km+1]
    th = t / pi
    dH = ((cp * t * -np.diff(pint) / g).sum() - H0) / (hours * 3600)
    dQ = ((q * -np.diff(pint) / g).sum() - Q0) / (hours * 3600) * lv
    thv = th * (1 + ep1 * q)
    k = int(np.argmax(np.gradient(thv[: km // 2 + 10], z[: km // 2 + 10])))
    return dict(z=z, th=th, q=q, thv=thv, h=z[k], hd=info[0], dH=dH, dQ=dQ, info=info, flux=flux, peak=peak, kf=kf, kh=kh)
