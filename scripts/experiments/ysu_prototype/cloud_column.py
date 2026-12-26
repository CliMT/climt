"""THROWAWAY spike: cloud inside the boundary layer. One column on fixed heights with subsidence, a longwave flux set by
the cloud water, and one of several boundary-layer schemes. Case: DYCOMS-II RF01 as specified by Stevens & Moeng (2003),
atmos.washington.edu/~breth/GCSS/DYCOMS_RF01.pdf (their kappa is printed per g, meant per kg).

Schemes: louis | blind (YSU, no cloud terms) | cloudtop (YSU with its cloud-top term) | moist (YSU's profile and closure,
but mixing s - L q_c and q + q_c, with the buoyancy flux taken in cloud where there is cloud)."""
import numpy as np
from numba import njit
from ysu_column import *
from growth_test import louis_k

rd, cp, rv, lv, kar, p00 = 287., 1015., 461.5, 2.47e6, .4, 1e5
eps = rd / rv
TWO = 2 / .85        # makes the closure YSU's own in clear air: w*^3 = surface buoyancy flux x g h/theta_v


@njit(cache=True)
def qsat(T, p):
    c = T - 273.15
    e = np.exp(34.494 - 4924.99 / (c + 237.1)) / (c + 105.)**1.57
    return eps * e / (p - (1 - eps) * e)


@njit(cache=True)
def adjust(Tl, qt, p):
    """Temperature and cloud water from Tl = T - L q_c / cp and the total water (all or nothing)."""
    qs = qsat(Tl, p)
    if qt <= qs:
        return Tl, 0.
    T = Tl
    for _ in range(12):
        qs = qsat(T, p)
        dq = (qsat(T + .01, p) - qs) / .01
        T -= (T - Tl - lv / cp * (qt - qs)) / (1 + lv / cp * dq)
    return T, max(qt - qsat(T, p), 0.)


@njit(cache=True)
def moist_step(s, qt, T, qc, pi, zq, z, rho, Fr, sh, lh, ust, g, dt, enhance, terms, cf, p, kf):
    """s = T + g z/cp - L q_c/cp (K). Fr: net upward longwave flux at interfaces (W/m2). All 0-based."""
    n = len(z)
    dz, dzi = zq[1:] - zq[:-1], np.zeros(n + 1)
    dzi[1:n] = z[1:] - z[:-1]
    thl, qv = (T - lv / cp * qc) / pi, qt - qc
    thv = T / pi * (1 + (rv / rd - 1) * qv - qc)
    thvl = thl * (1 + (rv / rd - 1) * qt)
    r0 = rho[0]
    wth, wq = sh / (r0 * cp), lh / (r0 * lv)
    b0 = wth + .608 * thl[0] * wq
    # top: the first level whose liquid-water virtual temperature exceeds that of the surface air and its excess
    ki = n
    ws0 = (ust**3 + 8 * kar * g / thv[0] * max(b0, 0.) * 500. * .5)**(1 / 3)
    exc = min(6.8 * max(b0, 0.) / ws0, 3.) * min(z[0] / 50., 1.) + .1
    parcel = cf[0] >= 0.                                     # cloud fraction given: lift a parcel, saturated where cloudy
    for k in range(1, n):
        if parcel:
            Tp = s[0] - g * z[k] / cp
            Tm_, qcp = adjust(Tp, qt[0], p[k])
            dry_ = Tp / pi[k] * (1 + (rv / rd - 1) * qt[0])
            wet_ = Tm_ / pi[k] * (1 + (rv / rd - 1) * (qt[0] - qcp))
            top = thv[k] > cf[k] * wet_ + (1 - cf[k]) * dry_ + exc
        else:
            top = thvl[k] > thvl[0] + exc
        if top:
            ki = k
            break
    h = zq[ki]
    K, nlh, nlq = np.zeros(n + 1), np.zeros(n + 1), np.zeros(n + 1)
    we = wstot = 0.
    # buoyancy flux at each interface = c_s * F_s + c_q * F_q; F linear in height between surface and top.
    # total heat flux (turbulence + radiation) is linear, so the turbulent one is linear minus the radiation's departure.
    if ki >= 2:
        ds, dq = s[ki] - s[ki - 1], qt[ki] - qt[ki - 1]
        R = Fr / (rho[0] * cp)
        a = b = 0.
        for k in range(ki + 1):
            x = zq[k] / h
            j, jj = max(k - 1, 0), min(k, ki - 1)
            cloudy = .5 * (cf[j] + cf[jj]) if parcel else .5 * ((qc[j] > 1e-6) + (qc[jj] > 1e-6))
            Tm, th, q_ = .5 * (T[j] + T[jj]), .5 * (T[j] / pi[j] + T[jj] / pi[jj]), .5 * (qv[j] + qv[jj])
            G = lv * q_ / (rv * Tm * Tm)
            cs = (1 - q_ + (1 + .608) * q_ * lv / (rv * Tm)) / (1 + lv / cp * G)        # d thv / d thl in cloud
            cq = cs * lv / cp * th / Tm - th
            Cs, Cq = cloudy * cs + (1 - cloudy) * (1 + .608 * q_), cloudy * cq + (1 - cloudy) * .608 * th
            hs = wth * (1 - x) - ((R[k] - R[0]) - x * (R[ki] - R[0]))      # with no entrainment
            hs = hs if k < ki else 0.
            w = (.5 * (dz[k] if k < n else 0.) * (k < ki) + .5 * dz[k - 1] * (k > 0))
            a += w * (Cs * hs + Cq * wq * (1 - x))
            b += w * (Cs * x * ds + Cq * x * dq)                          # flux at the top is -we * jump
        dthv = max(thvl[ki] - thvl[ki - 1] , .1)
        dthv = max(thv[ki] - thv[ki - 1], .1)
        eff = .15 * (1 + (8 * lv / cp * qc[ki - 1] / (pi[ki - 1] * dthv) if enhance else 0.))
        # we = eff * TWO (a - we b) / (h dthv) + shear part
        we = (eff * TWO * a / (h * dthv) + .15 * 5 * ust**3 * thv[0] / (g * h * dthv)) / (1 + max(eff * TWO * b / (h * dthv), -.5))
        we = max(we, 0.)
        w3 = TWO * g / thv[0] * (a - we * b)
        w3s = g / thv[0] * max(b0, 0.) * h
        w3s = min(w3s, max(w3, 0.))
        w3t = max(w3 - w3s, 0.)
        wstot = max(w3, 0.)**(1 / 3)
        wsc = max((ust**3 + 8 * kar * (w3s + w3t) * .5)**(1 / 3), ust / 5)
        gam = min(6.8 * wth / wsc, 3.) / h if terms & 1 else 0.
        for k in range(1, ki):
            x = zq[k] / h
            K[k] = kar * zq[k] * (1 - x)**2 * (ust**3 + 8 * kar * w3s * x)**(1 / 3) \
                + kar * (h - zq[k]) * x**2 * (8 * kar * w3t * (1 - x))**(1 / 3) + .01
            nlh[k] = K[k] * gam - we * ds * x**3
            nlq[k] = -we * dq * x**3
        nlh[ki], nlq[ki] = -we * ds, -we * dq
    for k in range(ki + 1 if ki >= 2 else 1, n):
        K[k] = max(kf[k], .01) if parcel else .01
    out = np.zeros((2, n))
    for v in range(2):
        x_ = (s, qt)[v]
        src, nl = (wth, wq)[v], (nlh, nlq)[v]
        al, ad, au, r = np.zeros(n + 2), np.ones(n + 2), np.zeros(n + 2), np.zeros(n + 2)
        f = nl.copy()
        f[0] = src
        for k in range(n):
            rlo, rhi = (rho[k] if k == 0 else .5 * (rho[k] + rho[k - 1])), (.5 * (rho[k] + rho[k + 1]) if k < n - 1 else 0.)
            m = rho[k] * dz[k] if k else rho[0] * dz[0]
            r[k + 1] = x_[k] + dt / m * (rlo * f[k] - rhi * (f[k + 1] if k < n - 1 else 0.))
            if k < n - 1:
                c = rhi * K[k + 1] / dzi[k + 1]
                au[k + 1] = -dt / m * c
                al[k + 1] = -dt / (rho[k + 1] * dz[k + 1]) * c
        for k in range(1, n):
            ad[k] -= au[k]
            ad[k + 1] -= al[k]
        y = tridiag(al, ad, au, r, n)
        out[v] = y[1:n + 1]
    return out, h, we, wstot


def longwave(z, zq, rho, qc, zi, F0, F1, D, kappa=85.):
    """Net upward flux at interfaces (W/m2), equation 3 of the case."""
    dm = kappa * rho * qc * np.diff(zq)
    below = np.concatenate([[0.], np.cumsum(dm)])
    F = F0 * np.exp(-(below[-1] - below)) + F1 * np.exp(-below)
    d = np.maximum(zq - zi, 0.)
    return F + 1.13 * cp * D * (d**(4 / 3) / 4 + zi * d**(1 / 3))


def run(scheme, dz=25., dt=60., hours=4., ztop=1600., g=9.81, ps=101780., D=3.75e-6, F0=70., F1=22., sh=20., lh=115.,
        speed=7.35, ust=None, zi0=840., thl0=289., jump=10., qt0=9e-3, qtop=1.5e-3, sst=None, enhance=True, rain=False,
        zgrid=None, terms=G_THETA | G_Q_THERMAL | ENTRAIN | DSE, every=600., radiate=True, cd=1.1e-3, edge=None, drizzle=None, smooth=False):
    zq = np.arange(0., ztop + dz, dz) if zgrid is None else np.asarray(zgrid, float)
    z, n = .5 * (zq[1:] + zq[:-1]), len(zq) - 1
    ust = np.sqrt(cd) * speed if ust is None else ust
    prof = lambda x: np.where(x <= zi0, thl0, thl0 + jump + np.maximum(x - zi0, 0.)**(1 / 3))
    frac = np.clip((zi0 - zq[:-1]) / np.diff(zq), 0, 1)               # the inversion may lie inside a layer
    up = np.maximum(z, zi0)
    thl = frac * thl0 + (1 - frac) * prof(np.maximum(up, zi0 + 1e-6))
    qt = frac * qt0 + (1 - frac) * qtop
    # reference pressure and density, hydrostatic with the starting virtual temperature
    def pressure(thl, qt):
        lnp = np.log(ps); pint, p = [ps], []
        for k in range(n):
            tv = thl[k] * (np.exp(lnp) / p00)**(rd / cp) * (1 + .608 * qt[k])
            pm = np.exp(lnp - g * (z[k] - zq[k]) / (rd * tv)); tv = thl[k] * (pm / p00)**(rd / cp) * (1 + .608 * qt[k])
            p.append(pm); lnp -= g * (zq[k + 1] - zq[k]) / (rd * tv); pint.append(np.exp(lnp))
        return np.array(p), np.array(pint)
    p, pint = pressure(thl, qt)
    pi = (p / p00)**(rd / cp)
    rho = -np.diff(pint) / (g * np.diff(zq))
    gz = g * z / cp
    s = thl * pi + gz
    T, qc = np.array([adjust(a, b, c) for a, b, c in zip(s - gz, qt, p)]).T
    P = lambda a: np.concatenate([[0.], a])
    E = lambda a: np.concatenate([[0.], a, [0.]])
    u, v = np.full(n, speed), np.zeros(n)
    hist, zi, lost = [], zi0, 0.
    if edge is not None:                                          # free air theta = edge[0] + edge[1] z, held by relaxation
        fr = (edge[0] + edge[1] * z) * pi + gz
        s = np.where(z > zi0, fr, s)
        T, qc = np.array([adjust(a, b, c) for a, b, c in zip(s - gz, qt, p)]).T
    qr = np.where(qc > 0, 2e-4, 0.) if rain == 'seen' else qc.copy()
    s_free, q_free = (fr if edge is not None else s.copy()), qt.copy()
    col = lambda x: (rho * x * np.diff(zq)).sum()
    for i in range(int(round(hours * 3600 / dt)) + 1):
        qc_, qv = qc, qt - qc
        # inversion height: where total water falls through half way to the free air, linear between levels
        j = int(np.argmax(qt < .5 * (qt[0] + qtop)))
        zi = z[j - 1] + (z[j] - z[j - 1]) * (qt[j - 1] - .5 * (qt[0] + qtop)) / max(qt[j - 1] - qt[j], 1e-9) if j else zq[-1]
        if i * dt % every < dt / 2:
            hist.append((i * dt / 3600, zi, 1e3 * col(qc), qc.max() * 1e3, z[np.argmax(qc > 1e-6)] if qc.max() > 1e-6 else np.nan,
                         qt[0] * 1e3, sh, lh, hist and we_ or 0., hist and h_ or 0.))
        if i == int(round(hours * 3600 / dt)):
            break
        F = longwave(z, zq, rho, qr if rain == 'seen' else qc, zi, F0, F1, D if edge is None else 0.) if radiate else 0 * zq
        if edge is not None:                                      # clear-sky cooling below the inversion where no cloud overlies
            lwp = col(qr if rain == 'seen' else qc); s = s - edge[2] * dt / 86400 * np.exp(-85. * lwp) * (z < zi)
        if sst is not None:                                       # bulk fluxes
            sh = rho[0] * cp * cd * speed * (sst - s[0])
            lh = rho[0] * lv * cd * speed * (qsat(sst, ps) - qt[0])
        wth, wq = sh / (rho[0] * cp), lh / (rho[0] * lv)
        if scheme == 'moist':
            cf = np.full(n, -1.)
            if rain == 'seen':
                cf = np.where((z < zi + 50.), np.clip((qt / qsat(T, p) - .8) / .2, 0, 1)**2, 0.) if smooth else (qr > 0) * 1.
            kf = louis_k(P(u), P(v), P(T), P(qv), P(p), P(pi), P(z), g, .608)
            o, h_, we_, _ = moist_step(s, qt, T, qc, pi, zq, z, rho, F, sh, lh, ust, g, dt, enhance, terms, cf, p, kf)
            s, qt = o
        elif scheme in ('corr', 'corr0'):
            from corr import closure
            from fv_diffusion import column_diffusion
            C = lambda a: np.asarray(a, float)[:, None]; o_ = lambda a: np.array([float(a)])
            kf = np.maximum(louis_k(P(u), P(v), P(T), P(qv), P(p), P(pi), P(z), g, .608)[1:n], .01)
            br = -g * z[0] * (max(sst - s[0], .1) if sst is not None else 2.1) / (289. * speed**2); fm = kar / np.sqrt(cd)
            th_, tv_ = T / pi, T / pi * (1 + .608 * qv); cl = None
            if scheme == 'corr':
                Tm_ = np.array([adjust(th_[0] * a, qv[0], b) for a, b in zip(pi, p)]); wet = Tm_[:, 0] / pi * (1 + .608 * (qv[0] - Tm_[:, 1]))
                cl = dict(frac=C((qr > 0) * 1.), lift=C(wet - tv_[0]), heating=C(np.where(z > zi + dz, 0., -np.diff(F) / (rho * cp * np.diff(zq)))), T=C(T))
            m_ = closure(C((T + gz)), C(th_), C(tv_), C(qv), C(u), C(v), C(z), C(zq), o_(rho[0]), o_(ust), o_(speed), o_(br), o_(fm), o_(fm), o_(wth), o_(wq), C(kf), C(kf), g, .608, cloud=cl)
            rh = .5 * (rho[1:] + rho[:-1])[:, None]; per = rh / np.diff(z)[:, None]; O = np.zeros((1, 1)); ms = C(rho * np.diff(zq))
            mixd = lambda y, K, nl, gr: column_diffusion(C(y), ms, per * K, np.concatenate([[[gr]], rh * nl, O]), dt)[0][:, 0]
            s, qt = mixd(T + gz, m_['Kh'], m_['heat'], rho[0] * wth), mixd(qv, m_['Kq'], m_['q'], rho[0] * wq); h_, we_ = float(m_['h'][0]), float(m_['we'][0])
        else:
            kf = louis_k(P(u), P(v), P(T), P(qv), P(p), P(pi), P(z), g, .608)
            if scheme == 'louis':
                K2 = np.append(kf[:n + 1], 0.)
                f = lambda x, src: k_diffuse(E(x), K2, E(p), P(pint), E(z), src, 0., g, dt)[0][1:n + 1]
                sd, qv, qcn = f(T + gz, rho[0] * wth), f(qv, rho[0] * wq), f(qc, 0.)
                h_ = we_ = 0.
            else:
                br = -g * z[0] * max(sst - s[0], .1) / (289. * speed**2) if sst is not None else -g * z[0] * 2.1 / (289. * speed**2)
                fm = kar / np.sqrt(cd)
                hr = -np.diff(F) / (rho * cp * np.diff(zq))
                hr = np.where(z > zi + dz, 0., hr)
                o, info, *_ = ysu_column(P(u), P(v), P(T), P(qv), P(qc), P(0 * qv), P(p), P(pint), P(pi), P(zq), P(z), P(hr),
                                         ps, ust, 1e-4, fm, fm, False, wth, wq, speed, br, speed, g, rd, cp, rv, lv, kar, dt, 1.,
                                         terms | (CLOUD_TOP if scheme == 'cloudtop' else 0), .608, kf, True)
                sd, qv, qcn = T + gz + dt * o[0, 1:n + 1], qv + dt * o[1, 1:n + 1], qc + dt * o[2, 1:n + 1]
                h_, we_ = info[0], -info[2]
            s, qt = sd - lv / cp * qcn, qv + qcn
        s = s - dt * np.diff(F) / (rho * cp * np.diff(zq))
        # subsidence, w = -D z, upwind; the top layer keeps its values
        for x in (s, qt):
            w = D * zq[1:-1]
            x[:-1] += dt * w / np.diff(zq)[:-1] * (x[1:] - x[:-1])
        if D > 0:
            s[-1], qt[-1] = s_free[-1], q_free[-1]
        if edge is not None:                                      # free air, from 200 m above the inversion
            a_ = np.where(z > zi + 200., dt / (6 * 3600.), 0.); s = s + a_ * (s_free - s); qt = qt + a_ * (qtop - qt)
        T, qc = np.array([adjust(a, b, c) for a, b, c in zip(s - gz, qt, p)]).T
        if drizzle:                                               # cloud water above `drizzle` leaves within an hour
            out = np.maximum(qc - drizzle, 0.) * min(dt / 3600., 1.); lost += col(out); qt = qt - out; s = s + lv / cp * out; qc = qc - out
        qr = qc.copy()                                           # what radiation sees
        if rain == 'seen':                                       # diagnosed cloud: 0.2 g/kg wherever the air is near saturation
            qr = np.where((qt >= .95 * qsat(T, p)) & (z < zi), 2e-4, 0.)
        if rain:                                                 # what a condensation scheme without cloud water does
            lost += col(qc); s += lv / cp * qc; qt = qt - qc; qc = 0 * qc
    return dict(z=z, zq=zq, p=p, T=T, thl=(s - gz) / pi, qt=qt, qc=qc, hist=np.array(hist), rain=lost * 24 / max(hours, 1e-9), D=D)


def score(r, last=2.):
    """Over the last hours: inversion height, its entrainment rate dzi/dt + D zi (mm/s), cloud water path and base."""
    H = r['hist']; k = H[:, 0] >= H[-1, 0] - last
    slope = np.polyfit(H[k, 0] * 3600, H[k, 1], 1)[0]
    return dict(zi=H[-1, 1], we=1e3 * (slope + r['D'] * H[k, 1].mean()), lwp=H[k, 2].mean(), base=np.nanmean(H[k, 4]) if np.isfinite(H[k, 4]).any() else np.nan,
                qcmax=H[k, 3].mean(), q1=H[-1, 5], sh=H[-1, 6], lh=H[-1, 7])
