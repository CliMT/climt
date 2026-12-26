"""THROWAWAY spike: YSU (Hong, Noh & Dudhia 2006; ccpp-physics ysuvdif.F90) for one column.

A direct translation with 1-based level indices (slot 0 of every array is unused), plus switches
that take the scheme apart. With every switch at its default and ``dt_factor=2`` it is the Fortran
(checked by check_fixtures.py). Nothing here is the design of the real port.
"""
import numpy as np
from numba import njit

G_THETA, G_Q, G_Q_THERMAL = 1, 2, 4       # bits of `terms`
ENTRAIN, CLOUD_TOP, DSE, G_MOM = 8, 16, 32, 64
FORTRAN = G_THETA | G_Q_THERMAL | ENTRAIN | CLOUD_TOP | G_MOM


@njit(cache=True)
def tridiag(al, ad, au, r, km):
    """al[k] couples k+1 to k, au[k] couples k to k+1."""
    c = np.zeros(km + 1)
    x = np.zeros(km + 1)
    c[1] = au[1] / ad[1]
    x[1] = r[1] / ad[1]
    for k in range(2, km + 1):
        m = ad[k] - al[k - 1] * c[k - 1]
        c[k] = au[k] / m
        x[k] = (r[k] - al[k - 1] * x[k - 1]) / m
    for k in range(km - 1, 0, -1):
        x[k] -= c[k] * x[k + 1]
    return x


@njit(cache=True)
def interp_h(kpbl, brdn, brup, brcr, za, zq):
    if brdn >= brcr:
        b = 0.0
    elif brup <= brcr:
        b = 1.0
    else:
        b = (brcr - brdn) / (brup - brdn)
    h = za[kpbl - 1] + b * (za[kpbl] - za[kpbl - 1])
    if h < zq[2]:
        kpbl = 1
    return kpbl, h


@njit(cache=True)
def ysu_column(u, v, t, q, qc, qi, p, pint, pi, zq, za, heat_rate, psfc, ust, znt, psim, psih,
               land, wth, wq, wspd, br, wspd10, g, rd, cp, rv, xlv, karman, dt, dt_factor, terms,
               ep1_buoy, k_free, use_k_free):
    """All arrays 1-based. wth, wq: kinematic surface fluxes. ep1_buoy: the virtual coefficient used
    for buoyancy (0 makes the scheme blind to vapour). k_free: diffusivity at interfaces k+1/2 used
    above the boundary layer when use_k_free (keeps stable mixing the same as another scheme)."""
    km = t.shape[0] - 1
    ep1, ep2 = ep1_buoy, rd / rv
    g_theta, g_q = bool(terms & 1), bool(terms & 2)
    thermal_q, entrain = bool(terms & 4), bool(terms & 8)
    cloud_top, dse, g_mom = bool(terms & 16), bool(terms & 32), bool(terms & 64)
    xkzom, xkzoh, xkzmax, rimin = 0.1, 0.01, 1000., -100.
    h1, h2 = 0.33333335, 0.6666667
    afac = bfac = 6.8
    phifac, sfcfrac, zfmin, tmin, gamcrt, gamcrq = 8., 0.1, 1e-8, 1e-2, 3., 2e-3
    conpr = bfac * karman * sfcfrac
    rovcp = rd / cp
    n = km + 2
    th, thli, thv = np.zeros(n), np.zeros(n), np.zeros(n)
    rho2, dza, delp = np.zeros(n), np.zeros(n), np.zeros(n)
    for k in range(1, km + 1):
        th[k] = t[k] / pi[k]
        thli[k] = (t[k] - xlv * qc[k] / cp - 2.834e6 * qi[k] / cp) / pi[k]
        thv[k] = th[k] * (1. + ep1 * q[k])
        rho2[k] = p[k] / (rd * t[k] * (1. + ep1 * q[k]))
        delp[k] = pint[k] - pint[k + 1]
        dza[k] = za[k] - za[k - 1] if k > 1 else za[1]
    rho = psfc / (rd * t[1] * (1. + ep1 * q[1]))
    govrth = g / th[1]
    hfx, qfx = wth * rho * cp, wq * rho
    wspd1 = np.sqrt(u[1]**2 + v[1]**2) + 1e-9
    dt2 = dt_factor * dt

    # ---- boundary-layer height -------------------------------------------------------------------
    sfcflg = not br > 0.
    pblflg = True
    thermal, thermalli = thv[1], thli[1]
    sflux = wth + wq * ep1 * th[1]
    brcr, brup, brdn, stable, kpbl = 0., br, 0., False, 1
    for k in range(2, km + 1):
        if not stable:
            brdn = brup
            brup = (thv[k] - thermal) * (g * za[k] / thv[1]) / max(u[k]**2 + v[k]**2, 1.)
            kpbl = k
            stable = brup > brcr
    kpbl, hpbl = interp_h(kpbl, brdn, brup, brcr, za, zq)
    if kpbl <= 1:
        pblflg = False
    zl1 = za[1]
    zol1 = max(br * psim * psim / psih, rimin)
    zol1 = min(zol1, -zfmin) if sfcflg else max(zol1, zfmin)
    hol1 = zol1 * hpbl / zl1 * sfcfrac
    if sfcflg:
        phim, phih = (1. - 16. * hol1)**(-0.25), (1. - 16. * hol1)**(-0.5)
        wstar3 = govrth * max(sflux, 0.) * hpbl
    else:
        phim = phih = 1. + 5. * hol1
        wstar3 = 0.
    ust3 = ust**3
    wscale = (ust3 + phifac * karman * wstar3 * 0.5)**h1
    wscale = max(min(wscale, ust * 16.), ust / 5.)
    hgamt = hgamq = hgamu = hgamv = 0.
    if sfcflg and sflux > 0.:
        gamfac = bfac / rho / wscale
        hgamt = min(gamfac * hfx / cp, gamcrt)
        hgamq = min(gamfac * qfx, gamcrq)
        vpert = (hgamt + (ep1 * th[1] * hgamq if thermal_q else 0.)) / bfac * afac
        extra = max(vpert, 0.) * min(za[1] / (sfcfrac * hpbl), 1.)
        thermal += extra
        thermalli += extra
        hgamt, hgamq = max(hgamt, 0.), max(hgamq, 0.)
        b = -15.9 * ust * ust / wspd * wstar3 / wscale**4
        hgamu, hgamv = b * u[1], b * v[1]
    else:
        pblflg = False
    if pblflg:
        kpbl, stable, brup = 1, False, br
        for k in range(2, km + 1):
            if not stable:
                brdn = brup
                brup = (thv[k] - thermal) * (g * za[k] / thv[1]) / max(u[k]**2 + v[k]**2, 1.)
                kpbl = k
                stable = brup > brcr
    if cloud_top:                                   # enhance by theta_li
        define = False
        for k in range(kpbl, km):
            tmp = (thli[k] - thermalli) * (g * za[k] / thli[1]) / max(u[k]**2 + v[k]**2, 1.)
            stable = tmp >= brcr
            if define:
                kpbl, brup, define = k, tmp, False
            if not stable:
                brdn, define, pblflg = tmp, True, True
    if pblflg:
        kpbl, hpbl = interp_h(kpbl, brdn, brup, brcr, za, zq)
        if kpbl <= 1:
            pblflg = False
    if (not sfcflg) and hpbl < zq[2]:               # stable boundary layer
        brcr = 0.25 if land else min(0.16 * (1e-7 * wspd10 / (1e-4 * znt))**(-0.18), .3)
        brup, stable = br, False
        for k in range(2, km + 1):
            if not stable:
                brdn = brup
                brup = (thv[k] - thermal) * (g * za[k] / thv[1]) / max(u[k]**2 + v[k]**2, 1.)
                kpbl = k
                stable = brup > brcr
        kpbl, hpbl = interp_h(kpbl, brdn, brup, brcr, za, zq)
        if kpbl <= 1:
            pblflg = False

    # ---- entrainment -----------------------------------------------------------------------------
    we = delta = wstar3_2 = hfxpbl = qfxpbl = ufxpbl = vfxpbl = 0.
    cloudflg = False
    if pblflg:
        k = kpbl - 1
        wm3 = wstar3 + 5. * ust3
        wm2 = wm3**h2
        bfxpbl = -0.15 * thv[1] / g * wm3 / hpbl
        dthv = max(thv[k + 1] - thv[k], tmin)
        we = max(bfxpbl / dthv, -np.sqrt(wm2))
        if cloud_top and qc[k] + qi[k] > 0.01e-3 and kpbl >= 2:
            cloudflg = True
            templ = thli[k] * (pint[k + 1] / 1e5)**rovcp
            rvls = 100. * 6.112 * np.exp(17.67 * (templ - 273.16) / (templ - 29.65)) * (ep2 / pint[k + 1])
            temps = templ + ((q[k] + qc[k]) - rvls) / (cp / xlv + ep2 * xlv * rvls / (rd * templ**2))
            rvls = 100. * 6.112 * np.exp(17.67 * (temps - 273.15) / (temps - 29.65)) * (ep2 / pint[k + 1])
            rcldb = max((q[k] + qc[k]) - rvls, 0.)
            dthv = ((thli[k + 2] + th[k + 2] * ep1 * (q[k + 2] + qc[k + 2]))
                    - (thli[k] + th[k] * ep1 * (q[k] + qc[k])))
            dthv = max(dthv, 0.1)
            ent_eff = 0.2 * 8. * (xlv / cp * rcldb / (pi[k] * dthv)) + 0.2
            radsum = 0.
            for kk in range(1, kpbl):
                f = heat_rate[kk] * cp / g * delp[kk]
                if f < 0.:
                    radsum += abs(f)
            wm3 = govrth * max(sflux, 0.) * hpbl + 5. * ust3
            wm2 = wm3**h2
            bfxpbl = -0.15 * thv[1] / g * wm3 / hpbl
            dthv = max(thv[k + 1] - thv[k], tmin)
            we = max(bfxpbl / dthv, -np.sqrt(wm2))
            bfx0 = max(radsum / rho2[k] / cp, 0.)
            wm3 = g / thv[k] * bfx0 * hpbl
            wm2 = wm2 + wm3**h2
            bfxpbl = -ent_eff * bfx0
            dthv = max(thv[k + 1] - thv[k], 0.1)
            we = we + max(bfxpbl / dthv, -np.sqrt(wm3**h2))
            wstar3_2 = g / thv[k] * bfx0 * hpbl
            wscale = (ust3 + phifac * karman * (wstar3 + wstar3_2) * 0.5)**h1
            wscale = max(min(wscale, ust * 16.), ust / 5.)
            gamfac = bfac / rho / wscale
            hgamt = min(gamfac * hfx / cp, gamcrt)
            hgamq = max(min(gamfac * qfx, gamcrq), 0.)
            hgamt = max(hgamt, 0.) + max(min(bfac / rho2[k] / wscale * radsum / cp, gamcrt), 0.)
            b = -15.9 * ust * ust / wspd * (wstar3 + wstar3_2) / wscale**4
            hgamu, hgamv = b * u[1], b * v[1]
        hfxpbl = we * max(th[k + 1] - th[k], tmin)
        qfxpbl = we * min(q[k + 1] - q[k], 0.)
        du, dv = u[k + 1] - u[k], v[k + 1] - v[k]
        if du > tmin:
            ufxpbl = max(we * du, -ust * ust)
        elif du < -tmin:
            ufxpbl = min(we * du, ust * ust)
        if dv > tmin:
            vfxpbl = max(we * dv, -ust * ust)
        elif dv < -tmin:
            vfxpbl = min(we * dv, ust * ust)
        delta = min(0.02 * hpbl + 0.05 * wm2 / (govrth * 0.001 * hpbl), 100.)
    if not entrain:
        hfxpbl = qfxpbl = ufxpbl = vfxpbl = 0.

    # ---- diffusivities ---------------------------------------------------------------------------
    km_, kh, kq, kml, khl, zfe = (np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n),
                                  np.zeros(n))
    for k in range(1, km):
        if k < kpbl:
            zf = min(max(1. - (zq[k + 1] - zl1) / (hpbl - zl1), zfmin), 1.)
            zfe[k] = (1. - zf)**3
            w2 = (phifac * karman * wstar3_2 * zf)**h1
            if sfcflg:
                w = (ust3 + phifac * karman * wstar3 * (1. - zf))**h1
                x = (wstar3 + wstar3_2) / ust3
                prfac, prfac2 = conpr, 15.9 * x / (1. + 4. * karman * x)
                e = np.exp(-3. * max(zq[k + 1] - sfcfrac * hpbl, 0.)**2 / hpbl**2)
            else:
                w = max(ust / (1. + 5. * zol1 * zq[k + 1] / zl1), 0.001)
                prfac = prfac2 = 0.
                e = 1.
            pr0 = max(min(phih / phim + prfac, 4.), 0.25)
            kk_ = w * karman * zq[k + 1] * zf**2 + w2 * karman * (hpbl - zq[k + 1]) * (1. - zf)**2
            if k == kpbl - 1 and cloudflg and we < 0.:
                kk_ = 0.
            kq[k] = min(kk_ / (1. + (pr0 - 1.) * e) + xkzoh, xkzmax)
            pr0 = pr0 / (1. + prfac2 * karman * sfcfrac)
            kh[k] = min(kk_ / (1. + (pr0 - 1.) * e) + xkzoh, xkzmax)
            km_[k] = min(kk_ + xkzom, xkzmax)
        else:
            ss = ((u[k + 1] - u[k])**2 + (v[k + 1] - v[k])**2) / dza[k + 1]**2 + 1e-9
            ri = g / (0.5 * (thv[k + 1] + thv[k])) * (thv[k + 1] - thv[k]) / (ss * dza[k + 1])
            if qc[k] + qi[k] > 0.01e-3 and qc[k + 1] + qi[k + 1] > 0.01e-3:
                qm, tm = 0.5 * (q[k] + q[k + 1]), 0.5 * (t[k] + t[k + 1])
                alph, chi = xlv * qm / rd / tm, xlv * xlv * qm / cp / rv / tm / tm
                ri = (1. + alph) * (ri - g * g / ss / tm / cp * ((chi - alph) / (1. + chi)))
            zk = karman * zq[k + 1]
            rl = min(dza[k + 1], min(max(0.1 * dza[k + 1], 30.), 300.))
            dk = (zk * rl / (rl + zk))**2 * np.sqrt(ss)
            if ri < 0.:
                ri = max(ri, rimin)
                s = np.sqrt(-ri)
                km_[k] = dk * (1 + 8. * (-ri) / (1 + 1.746 * s))
                kh[k] = dk * (1 + 8. * (-ri) / (1 + 1.286 * s))
            else:
                kh[k] = dk / (1 + 5. * ri)**2
                km_[k] = kh[k] * min(1. + 2.1 * ri, 4.)
            km_[k] = min(km_[k] + xkzom, xkzmax)
            kh[k] = min(kh[k] + xkzoh, xkzmax)
            if use_k_free:
                km_[k] = kh[k] = k_free[k]
            kml[k], khl[k] = km_[k], kh[k]
            kq[k] = kh[k]

    # ---- implicit solves -------------------------------------------------------------------------
    def_dse = np.zeros(n)
    x_h = np.zeros(n)
    for k in range(1, km + 1):
        def_dse[k] = g * za[k] / cp
        x_h[k] = t[k] + def_dse[k] if dse else th[k]
    out = np.zeros((6, n))
    flux = np.zeros((2, n))
    cor_h = hgamt / hpbl if (g_theta and hpbl > 0) else 0.
    cor_q = hgamq / hpbl if (g_q and hpbl > 0) else 0.
    cor_u = hgamu / hpbl if (g_mom and hpbl > 0) else 0.
    cor_v = hgamv / hpbl if (g_mom and hpbl > 0) else 0.
    kh_ent = np.zeros(n)
    for var in range(6):                            # heat, vapour, liquid, ice, u, v
        x = (x_h, q, qc, qi, u, v)[var]
        kk = (kh, kq, kq, kq, km_, km_)[var].copy()
        cor = (cor_h, cor_q, 0., 0., cor_u, cor_v)[var]
        ent = (hfxpbl, qfxpbl, 0., 0., ufxpbl, vfxpbl)[var]
        src = (hfx / cp, qfx, 0., 0., 0., 0.)[var]
        al, ad, au, r = np.zeros(n), np.ones(n), np.zeros(n), np.zeros(n)
        for k in range(1, km + 1):
            r[k] = x[k]
        r[1] += src * g / delp[1] * dt2
        if var >= 4:
            ad[1] += ust**2 / wspd1 * rho * g / delp[1] * dt2 * (wspd1 / wspd)**2
        for k in range(1, km):
            dd, du_ = dt2 / delp[k], dt2 / delp[k + 1]
            tem = (p[k] - p[k + 1]) / dza[k + 1]
            nl = 0.
            if pblflg and k < kpbl:
                nl = tem * kk[k] * (-cor - ent * zfe[k] / kk[k])
                r[k] += dd * nl
                r[k + 1] -= du_ * nl
            elif pblflg and entrain and k >= kpbl:
                ef = ((zq[k + 1] - hpbl) / delta)**2
                if ef < 4.6:
                    if var < 4:
                        a = np.sqrt(-we * dza[kpbl] * np.exp(-ef) * khl[k])
                        kk[k] = min(max(a, xkzoh), xkzmax)
                        if var == 0:
                            kh_ent[k] = kk[k]
                    else:
                        kk[k] = min(max(np.sqrt(kh_ent[k] * kml[k]), xkzom), xkzmax)
            c = tem * kk[k] / dza[k + 1]
            au[k], al[k] = -dd * c, -du_ * c
            ad[k] -= au[k]
            ad[k + 1] = 1. - al[k]
            if var < 2:
                flux[var, k] = nl * 1.0             # explicit (nonlocal) downward dp-flux
        y = tridiag(al, ad, au, r, km)
        for k in range(1, km + 1):
            out[var, k] = (y[k] - x[k]) / dt2 * (1. if (var > 0 or dse) else pi[k])
        if var < 2:                                 # flux at k+1/2, upward, kinematic x density
            for k in range(1, km):
                loc = -(p[k] - p[k + 1]) / dza[k + 1]**2 * kk[k] * (y[k + 1] - y[k])
                nl = flux[var, k]
                flux[var, k] = (loc - nl) / g
    info = np.array([hpbl, kpbl, we, hgamt, hgamq, wscale, wstar3, hfxpbl, qfxpbl, 1.0 if pblflg else 0.0,
                     sflux, thermal - thv[1]])
    return out, info, flux, kh, kq


@njit(cache=True)
def k_diffuse(x, K, p, pint, za, src, drag, g, dt):
    """Plain implicit diffusion of x with a prescribed surface source (K kg m^-2 s^-1) and drag."""
    n = x.shape[0]
    km = n - 1 if False else n - 2
    al, ad, au, r = np.zeros(n), np.ones(n), np.zeros(n), x.copy()
    r[1] += src * g / (pint[1] - pint[2]) * dt
    ad[1] += drag * g / (pint[1] - pint[2]) * dt
    for k in range(1, km):
        c = (p[k] - p[k + 1]) / (za[k + 1] - za[k])**2 * K[k]
        au[k] = -dt / (pint[k] - pint[k + 1]) * c
        al[k] = -dt / (pint[k + 1] - pint[k + 2]) * c
        ad[k] -= au[k]
        ad[k + 1] = 1. - al[k]
    y = tridiag(al, ad, au, r, km)
    f = np.zeros(n)
    for k in range(1, km):
        f[k] = -(p[k] - p[k + 1]) / (za[k + 1] - za[k])**2 * K[k] * (y[k + 1] - y[k]) / g
    out = np.zeros(n)
    out[1:km + 1] = y[1:km + 1]
    return out, f
