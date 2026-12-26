"""The closure as the design writes it: published YSU (no cloud-top term) + cloud corrections that vanish with no cloud and no
radiative heating. Whole arrays, level 0 at the ground, one source for NumPy and JAX. Mixes `heat` (s/cp or theta)."""
import numpy as np
rd, cp, rv, lv = 287.05, 1004.6, 461.5, 2.5e6

def take(a, i, xp): return xp.take_along_axis(a, i[None], axis=0)[0]

def search(Ri, crit, z, xp):
    """index k of the first layer with Ri > crit (last if none), and the interpolated height"""
    n = Ri.shape[0]; over = Ri[1:] > crit; k = xp.where(over.any(axis=0), xp.argmax(over, axis=0) + 1, n - 1)
    dn, up = take(Ri, k - 1, xp), take(Ri, k, xp); d = up - dn
    b = xp.where(dn >= crit, 0., xp.where(up <= crit, 1., (crit - dn) / xp.where(d == 0, 1., d)))
    return k, take(z, k - 1, xp) + b * (take(z, k, xp) - take(z, k - 1, xp))

def root(x, e, xp):
    """x**e for x > 0 and 0 otherwise, with a finite derivative everywhere"""
    ok = x > 0; return xp.where(ok, xp.where(ok, x, 1.)**e, 0.)

def closure(heat, th, thv, q, u, v, z, zi, rho_s, ust, wspd, br, fm, fh, wth, wq, Kfree_h, Kfree_m, g, eps, kar=.4, cloud=None, xp=np, cg=True, ent=True, limit=None):
    n = z.shape[0]; third = .33333335; idx = xp.arange(n)[:, None]
    wind2 = xp.maximum(u**2 + v**2, 1.); gz = g * z / thv[0]
    Ri = lambda thermal: xp.concatenate([br[None], ((thv - thermal) * gz / wind2)[1:]])
    sflux = wth + wq * eps * th[0]
    k, h = search(Ri(thv[0]), 0., z, xp); k = xp.where(h < zi[1], 0, k)
    zol = xp.minimum(xp.maximum(br * fm * fm / fh, -100.), -1e-8); govrth = g / th[0]
    hol = zol * h / z[0] * .1; phim, phih = (1 - 16 * hol)**-.25, (1 - 16 * hol)**-.5
    w3 = govrth * xp.maximum(sflux, 0.) * h; u3 = ust**3
    ws = lambda w3: xp.maximum(xp.minimum(root(u3 + 8 * kar * w3 * .5, third, xp), 16 * ust), ust / 5)
    wsc = ws(w3); conv = (br <= 0) & (sflux > 0) & (k > 0)
    hgt, hgq = xp.minimum(6.8 * wth / wsc, 3.), xp.minimum(6.8 * wq / wsc, 2e-3)
    ex = xp.maximum(hgt + eps * th[0] * hgq, 0.) * xp.minimum(z[0] / (.1 * h), 1.); hgt = xp.maximum(hgt, 0.)
    therm = thv[0] + ex
    if cloud is not None: therm = therm + cloud['frac'] * cloud['lift']                    # lift: theta_v gained by the saturated parcel
    k2, h2 = search(Ri(therm), 0., z, xp); k = xp.where(conv, k2, k); h1, h = h, xp.where(conv, h2, h); k = xp.where(h < zi[1], 0, k); conv = conv & (k > 0)
    kk = xp.maximum(k, 1); jump = lambda a: take(a, kk, xp) - take(a, kk - 1, xp)
    dthv = xp.maximum(jump(thv), .01); wm3 = w3 + 5 * u3; A = D = 0.
    zt = take(zi, kk, xp)                                                                   # the interface at the top
    if cloud is not None:
        zc = xp.minimum(zi, zt); x = zc / zt; dz = zc[1:] - zc[:-1]; O = 0 * dz[:1]
        w = .5 * (xp.concatenate([dz, O]) + xp.concatenate([O, dz]))
        R = xp.concatenate([O, xp.cumsum(-cloud['heating'] * dz, axis=0)]); r = R - x * R[-1:]
        inside = idx < kk                                                                   # layers below the top
        lo = lambda a: xp.concatenate([a[:1], a]); hi = lambda a: xp.concatenate([xp.where(inside, a, xp.concatenate([a[:1], a[:-1]])), a[-1:]])
        me = lambda a: .5 * (lo(a) + hi(a))
        f, T, t, qq = map(me, (cloud['frac'] * inside, cloud['T'], th, q)); G = lv * qq / (rv * T * T)
        cs = (1 - qq + (1 + eps) * qq * lv / (rv * T)) / (1 + lv / cp * G); cq = cs * lv / cp * t / T - t
        c0, q0 = 1 + eps * qq, eps * t; c1, q1 = f * (cs - c0), f * (cq - q0)              # cloudy minus clear
        top = zi >= zt; H0, Q0 = wth * (1 - x), wq * (1 - x); c = 2 / .85 * g / thv[0]
        A = c * (w * (c1 * H0 + q1 * Q0 - (c0 + c1) * xp.where(top, 0., r))).sum(axis=0)
        D = c * (w * x * (c1 * jump(heat) + q1 * jump(q))).sum(axis=0)
    fac = .15 * thv[0] / (g * h * dthv)
    we = xp.maximum(fac * (wm3 + A), 0.) / xp.maximum(1 + fac * D, .5); we = xp.where(conv & ent, xp.minimum(we, root(wm3, .33333335, xp)), 0.)
    if limit is not None:                                   # no layer loses more vapour to entrainment in the step than it holds
        frac_ = xp.concatenate([0. * h[None], xp.where(xp.arange(1, n + 1)[:, None] <= kk, (1 - xp.clip(1 - (zi[1:] - z[0]) / (h - z[0]), 1e-8, 1.))**3, 0.)]); per_ = xp.concatenate([frac_[:1], limit['d'] * frac_[1:-1], frac_[:1]])
        loss = xp.maximum(per_[1:] - per_[:-1], 0.) * limit['dt'] * xp.maximum(-jump(q), 0.)          # kg/m2 per unit w_e
        cap_ = xp.where(loss > 0, limit['mass'] * xp.maximum(q, 0.) / xp.where(loss > 0, loss, 1.), 1e30).min(axis=0); lim = we > cap_; we = xp.minimum(we, cap_)
    else: lim = 0 * we
    w3t = xp.maximum(A - we * D, 0.) if cloud is not None else 0. * w3; wsc = xp.where(conv, ws(w3 + w3t), wsc)
    hgt = xp.where(conv, xp.maximum(xp.minimum(6.8 * wth / wsc, 3.), 0.), 0.) if cloud is not None else hgt
    # K at the n - 1 interior interfaces
    zz = zi[1:-1]; i = xp.arange(n - 1)[:, None]; below = conv & (i < k)
    zf = xp.clip(1 - (zz - z[0]) / (h - z[0]), 1e-8, 1.); shape = (1 - zf)**3
    wz = root(u3 + 8 * kar * w3 * (1 - zf), third, xp); Kp = wz * kar * zz * zf**2 + root(8 * kar * w3t * zf, third, xp) * kar * (h - zz) * (1 - zf)**2
    X = (w3 + w3t) / u3; pf, pf2 = 6.8 * kar * .1, 15.9 * X / (1 + 4 * kar * X); e = xp.exp(-3 * xp.maximum(zz - .1 * h, 0.)**2 / h**2)
    hol = zol * h1 / z[0] * .1; phim, phih = (1 - 16 * hol)**-.25, (1 - 16 * hol)**-.5; P = xp.maximum(xp.minimum(phih / phim + pf, 4.), .25)
    pr = lambda P: 1 + (P - 1) * e
    cap = lambda a, m: xp.minimum(a + m, 1000.); Kq, Kh, Km = cap(Kp / pr(P), .01), cap(Kp / pr(P / (1 + pf2 * kar * .1)), .01), cap(Kp, .1)
    wm2 = root(wm3, .6666667, xp); delta = xp.minimum(.02 * h + .05 * wm2 / (govrth * .001 * h), 100.); ef = ((zz - h) / delta)**2
    zone = conv & ent & (i >= k) & (ef < 4.6); dzt = take(z, kk, xp) - take(z, kk - 1, xp)
    Ke = xp.clip(root(we * dzt * xp.exp(-ef) * Kfree_h, .5, xp), .01, 1000.); Ke_m = xp.clip(root(Ke * Kfree_m, .5, xp), .1, 1000.)
    pick = lambda a, b, c: xp.where(below, a, xp.where(zone, b, c))
    Kh, Kq, Km = pick(Kh, Ke, Kfree_h), pick(Kq, Ke, Kfree_h), pick(Km, Ke_m, Kfree_m)
    b = -15.9 * ust**2 / wspd * (w3 + w3t) / wsc**4
    def eu(a):
        d = jump(a); return xp.where(d > .01, xp.maximum(-we * d, -ust**2), xp.where(d < -.01, xp.minimum(-we * d, ust**2), 0.))
    N = lambda K, gam, e_: xp.where(below, K * gam * cg + e_ * shape, 0.)                  # upward nonlocal flux / density
    return dict(lim=lim, h=h, k=k, conv=conv, we=we, Kh=Kh, Kq=Kq, Km=Km, w3=w3, w3t=w3t, heat=N(Kh, hgt / h, -we * xp.maximum(jump(heat), .01)),
                q=N(Kq, 0., -we * xp.minimum(jump(q), 0.)), u=N(Km, b * u[0] / h, eu(u)), v=N(Km, b * v[0] / h, eu(v)))
