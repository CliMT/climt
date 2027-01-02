# (C) Copyright 1988- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
#
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#
# Changed for climt, December 2026: rewritten from cloudsc_py.py of ecmwf-ifs/dwarf-p-cloudsc (commit f7ba9f85) for arrays
# of columns, in one source for NumPy and JAX, with level 0 at the ground. Only the branches that ECMWF's options
# (iwarmrain=2, ievaprain=2, ievapsnow=1, idepice=1, nssopt=1, no aerosols) leave open are here, and the 5 x 5 solver is
# replaced by four divisions. LICENSE-APACHE-2.0 in this folder is the licence.
"""ECMWF's cloud scheme CLOUDSC: cloud liquid, cloud ice, rain, snow and a cloud cover in a column.

A layer first works out what each process moves from one species to another, then solves for all species together, and
what falls out of it goes to the layer below. The numbers in the comments of ``layer`` are those
of ECMWF's sections.

The heat that closes is c_pd T + L_v q - L_f (ice + snow), summed over the mass of the column: it changes by L_f times
what lands frozen. Convection adds the water that it detrains, and takes L_f for the detrained ice. ECMWF's code leaves
detrained snow out of its energy sum: it adds the water, and heats the air by L_v for each kg of it. That is kept.
"""
from types import SimpleNamespace
from typing import Any, NamedTuple

import numpy as np

from ..._core.jax_support import array_namespace

L, I, R, S, V = range(5)            # liquid, ice, rain, snow, vapour
EPS = 1e-14                         # ZEPSEC and ZEPSILON


class Convection(NamedTuple):
    """What a convection scheme hands over. The mass flux belongs to the top of each layer, so ``mass_flux[0]``, at the
    ground, is not read. A layer's cover from detrainment uses the ``updraught_liquid`` of the layer below it. Nothing is
    detrained into the lowest layer."""
    active: Any                 # (n_col), bool
    kind: Any                   # (n_col), above 0 where there is convection
    detrained: Any              # (n, n_col), condensate, kg m-2 s-1
    detrained_snow: Any         # (n, n_col), kg m-2 s-1
    updraught_liquid: Any       # (n, n_col), kg/kg
    mass_flux: Any              # (n + 1, n_col), kg m-2 s-1, updraught plus (negative) downdraught


class TiedtkeForbesStep(NamedTuple):
    """The step's result. Temperature and vapour are changes, so that air in which nothing happens stays bit for bit; the
    rest are values, so that what is gone is exactly 0."""
    temperature_change: Any     # (n, n_col), K
    vapour_change: Any          # (n, n_col), kg/kg
    liquid: Any
    ice: Any
    rain: Any
    snow: Any
    cover: Any
    rain_flux: Any              # (n + 1, n_col), kg m-2 s-1, [0] at the ground
    snow_flux: Any              # the same, with the cloud ice that falls


class Tidied(NamedTuple):
    """The state that the scheme works on, (n, n_col)."""
    T: Any
    q: Any
    liquid: Any
    ice: Any
    rain: Any
    snow: Any
    cover: Any


# ---- before the layers --------------------------------------------------------------------------------------------

def tidy(T, q, liquid, ice, rain, snow, cover, p, constants, params):
    """Cover to 0..1; condensate that is negative, below ``least_condensate`` or without cover to vapour, which takes its
    heat from the air. ``p`` is not needed: all layers are tidied up."""
    xp = array_namespace(T, q, liquid, ice, rain, snow, cover)
    dT0, *state = _tidy(xp, [liquid, ice, rain, snow, q], cover, _derived(constants, params), params)
    return Tidied(T + dT0, *state)


def _tidy(xp, q, a, k, d):
    """(warming, vapour, liquid, ice, rain, snow, cover)."""
    where = xp.where
    none = (q[L] + q[I] < d.least_condensate) | (a < d.least_cover)
    gone = [where(none, q[L], 0.), where(none, q[I], 0.), 0., 0.]
    a = xp.clip(where(none, 0., a), 0., 1.)
    clean = []
    for m in range(4):
        y = q[m] - gone[m]
        y = where(none, 0., y) if m < 2 else y
        small = y < d.least_condensate
        gone[m] = gone[m] + where(small, y, 0.)
        clean.append(where(small, 0., y))
    vap = q[V] + gone[L] + gone[I] + gone[R] + gone[S]
    dT0 = -k.lvcp * (gone[L] + gone[R]) - k.lscp * (gone[I] + gone[S])
    return dT0, vap, *clean, a


def excess_vapour(T, q, cover, p, constants, params):
    """Vapour above what the layer can hold, less what the warming by its condensation makes room for, kg/kg (3.1).

    ``T``, ``q`` and ``cover`` are a tidied state. Clear air can be supersaturated over ice, at most to saturation over
    liquid. Layers above ``top_pressure`` have none."""
    xp = array_namespace(T, q, cover, p)
    k, d, a = _derived(constants, params), params, cover
    where, mx = xp.where, xp.maximum
    s = saturation(xp, T, p, k, d)
    qsice, cori, koop = s.qsice, s.cori, s.koop
    above = T >= k.tt
    fac = where(above, 1., a + koop * (1 - a))
    full = a > 1 - d.least_cover
    qenv = (q - a * qsice) / mx(1 - a, EPS)
    sup = where(full, mx((q - fac * qsice) / cori, 0.), mx((1 - a) * (qenv - fac * qsice) / cori, 0.))
    return where((sup > EPS) & (p > d.top_pressure), sup, 0.)


def saturation(xp, T, p, k, d):
    """Saturation humidities over liquid, ice and the mixture, and what 3.1 needs."""
    where, mn = xp.where, xp.minimum
    eliq, eice, facw, faci = k.curves(T, xp)
    eliq, eice = k.rd / k.rv * eliq, k.rd / k.rv * eice
    fa = alfa(xp, k, T)
    emix = mn((fa * eliq + (1 - fa) * eice) / p, .5)
    qsmix = emix / (1 - k.retv * emix)
    esi = mn(where(T > k.tt, eliq, eice) / p, .5)
    qsice = esi / (1 - k.retv * esi)
    esl = mn(eliq / p, .5)
    qsliq = esl / (1 - k.retv * esl)
    dqsmixdt = (fa * facw + (1 - fa) * faci) / (1 - k.retv * emix) * qsmix
    cori = 1 + k.lscp * faci / (1 - k.retv * esi) * qsice
    koop = mn(d.supersaturation_intercept - d.supersaturation_slope * T, eliq / eice)
    return SimpleNamespace(eliq=eliq, eice=eice, facw=facw, faci=faci, fa=fa, qsmix=qsmix, qsice=qsice, qsliq=qsliq,
                           dqsmixdt=dqsmixdt, cori=cori, koop=koop)


def alfa(xp, k, T):
    """Share of liquid in saturation, from 0 at the cold end of the mixed range to 1 at the melting point (FOEALFA)."""
    return xp.minimum(1., ((xp.clip(T, k.rtice, k.tt) - k.rtice) / k.range)**2)


def power(xp, x, n):
    """x**n, and 0 with a finite slope where x is not positive."""
    ok = x > 0
    return xp.where(ok, xp.where(ok, x, 1.)**n, 0.)


def _derived(constants, params):
    """The planet's constants under the short names of ``layer``, with what follows from them."""
    c = constants
    lvcp, lscp = c.latent_vapour / c.cp_dry, (c.latent_vapour + c.latent_fusion) / c.cp_dry
    return SimpleNamespace(
        g=c.gravity, rd=c.r_dry, rv=c.r_vap, cp=c.cp_dry, ls=c.latent_vapour + c.latent_fusion, tt=c.melting, curves=c.curves,
        retv=c.r_vap / c.r_dry - 1, lvcp=lvcp, lscp=lscp, rldcp=1 / (lscp - lvcp), range=params.mixed_phase_range,
        rtice=c.melting - params.mixed_phase_range, rthomo=c.melting - params.instant_freezing_depth)


# ---- one layer ----------------------------------------------------------------------------------------------------

def layer(xp, dt, k, d, up, x):
    """up: what comes from the layer above. x: this layer. Returns (down, out).

    F[a][b] > 0 is a flow from species a to b, and F[b][a] is minus that; ext is what comes from outside the layer; fg is a
    species with the processes so far; solac and solab are the gain and the implicit loss of cover."""
    where, mx, mn = xp.where, xp.maximum, xp.minimum
    T, p, dp, active, land = x["T"], x["p"], x["dp"], x["active"], x["land"]
    q = [x["ql"], x["qi"], x["qr"], x["qs"], x["qv"]]           # tidied up
    zero = xp.zeros_like(T)
    a = x["a"]
    # ---- saturation
    s = saturation(xp, T, p, k, d)
    eliq, eice, fa, qsmix, qsice, qsliq = s.eliq, s.eice, s.fa, s.qsmix, s.qsice, s.qsliq
    facw, faci, dqsmixdt, cori, koop = s.facw, s.faci, s.dqsmixdt, s.cori, s.koop
    warm = T > k.tt
    li = q[L] + q[I]
    has = li > d.least_condensate
    liqfrac = where(has, q[L] / where(has, li, 1.), 0.)
    icefrac = where(has, 1 - liqfrac, 0.)

    fg = list(q)
    F = [[zero] * 5 for _ in range(5)]

    def flow(m, n, amount):
        F[m][n] = F[m][n] + amount
        F[n][m] = F[n][m] - amount

    ext = [zero] * 5                    # from outside
    dtg = dt * k.g / dp
    rho = p / (k.rd * T)
    ldcpm = fa * k.lvcp + (1 - fa) * k.lscp
    cormix = 1 + ldcpm * dqsmixdt
    limmix = mx((qsmix - q[V]) / cormix, 0.)
    inva = 1 / mx(a, EPS)
    licld = q[L] * inva + q[I] * inva
    icecld0 = q[I] * inva
    solac, solab = zero, zero
    # (F for very small l and i: 0 after tidying)
    # ---- 3.1 supersaturation
    above = T >= k.tt
    faci_ = where(above, 1., dt / d.supersaturation_time)
    sup = x["sup"]
    cold = T <= k.rthomo

    def condense(amount):
        flow(V, L, where(cold, 0., amount))
        flow(V, I, where(cold, amount, 0.))
        fg[L] = fg[L] + where(cold, 0., amount)
        fg[I] = fg[I] + where(cold, amount, 0.)
    condense(sup)
    solac = where(sup > 0, (1 - a) * faci_, solac)
    ps = where(x["supsat"] > EPS, x["supsat"], 0.)
    for m, w in ((L, where(cold, 0., ps)), (I, where(cold, ps, 0.))):
        ext[m] = ext[m] + w
        fg[m] = fg[m] + w
    solac = where(ps > 0, (1 - a) * faci_, solac)
    # ---- 3.2 detrainment
    lude = where(x["last"], x["lude"], x["lude"] * dtg)
    on = (~x["last"]) & x["conv"] & (lude > d.least_condensate) & (x["lu_below"] > EPS)
    lude_in = where(on, lude, 0.)
    lude = where(x["last"], lude, lude_in)
    solac = solac + lude_in / where(on, x["lu_below"], 1.)
    ext[L] = ext[L] + fa * lude_in
    ext[I] = ext[I] + (1 - fa) * lude_in
    snde = where((~x["last"]) & x["conv"], x["snde"] * dtg, 0.)       # water that the energy sum leaves out
    ext[S] = ext[S] + snde
    # ---- 3.3 subsidence
    mf = where(up["first"], 0., mx(0., x["mf"] * dtg))
    acust = mf * up["anew"]
    dtdp = k.rd / k.cp * .5 * (up["T"] + T) / x["ptop"]
    dqs = up["anew"] * dtdp * (p - up["p"]) * dqsmixdt
    fin = zero
    for m in (L, I):
        came = mf * up["q"][m]
        end = mx(0., came - dqs)
        ev = mn(came - end, limmix)
        fin = fin + came - ev
        ext[m] = ext[m] + came
        flow(m, V, where(up["first"], 0., ev))
    solac = solac + where(fin < EPS, 0., acust)
    mfdn = where(x["last"], 0., mx(0., x["mf_below"] * dtg))
    solab = solab + mfdn
    # ---- 3.4 erosion
    ld = d.erosion_rate * dt * where((x["ktype"] > 0) & (lude > EPS), d.convective_erosion_factor, 1.)
    cloudy = li > EPS
    ero = mn(mn(a * ld * mx(qsmix - q[V], 0.), limmix), li)
    ero = where(cloudy, ero, 0.)
    solac = solac - ero / where(cloudy, licld, 1.)
    flow(L, V, liqfrac * ero)
    flow(I, V, icefrac * ero)
    # ---- 3.4 dqsat/dt
    dtdp = k.rd / k.cp * T / p
    most = dp / dt
    w = xp.clip(x["omega"] + .5 * k.g * (x["mf"] + where(x["last"], 0., x["mf_below"])), -most, most)
    dtdiab = xp.clip(x["heating"], -most * dtdp, most * dtdp) * dt
    T1 = mx(T + dtdp * w * dt + dtdiab, 160.)
    qs1 = qsmix
    for _ in range(2):
        el, ei, sl, si = k.curves(T1, xp)
        el, ei = k.rd / k.rv * el, k.rd / k.rv * ei
        f1 = alfa(xp, k, T1)
        qsat = mn(.5, (f1 * el + (1 - f1) * ei) / p)
        cor = 1 / (1 - k.retv * qsat)
        qsat = qsat * cor
        dem = f1 * k.lvcp * sl + (1 - f1) * k.lscp * si
        cond = (qs1 - qsat) / (1 + qsat * cor * dem)
        T1 = T1 + (f1 * k.lvcp + (1 - f1) * k.lscp) * cond
        qs1 = qs1 - cond
    dqs = qs1 - qsmix
    ev = mn(mn(a * mn(dqs, licld), limmix), mx(qsmix - q[V], 0.))
    ev = where(dqs > 0, ev, 0.)
    flow(L, V, liqfrac * ev)
    flow(I, V, icefrac * ev)
    # (1) in existing cloud
    grows = (a > EPS) & (dqs <= -d.least_condensate)
    dem = fa * k.lvcp * facw + (1 - fa) * k.lscp * faci
    cor = 1 / (1 - k.retv * qsmix)
    most = where(a > .99, (q[V] - qsmix) / (1 + cor * qsmix * dem), (q[V] - a * qsmix) * inva)
    c1 = a * mx(mn(mx(-dqs, 0.), most), 0.)
    condense(where(grows & (c1 >= d.least_condensate), c1, 0.))
    # (2) new cloud
    sig = p / x["psurf"]
    rhc = d.critical_humidity + where(sig > .8, (1 - d.critical_humidity) * ((sig - .8) / .2)**2, 0.)
    qe = mx(0., (q[V] - a * qsice) / mx(EPS, 1 - a))
    fk = where(above, 1., koop)
    new = (dqs <= -d.least_condensate) & (a < 1 - EPS) & (qe >= rhc * qsice * fk) & (qe < qsice * fk)
    acond = mn(-(1 - a) * fk * dqs / mx(2 * (fk * qsice - qe), EPS), 1 - a)
    c2 = -fk * dqs * .5 * acond
    zdl = 2 * (fk * qsice - qe) / mx(EPS, 1 - a)
    c2 = where(fk * dqs < -zdl, mn(c2, (a - 1) * fk * dqs - fk * qsice + q[V]), c2)
    c2 = mx(c2, 0.)
    new = new & (c2 >= d.least_condensate)
    solac = solac + where(new, acond, 0.)
    condense(where(new, c2, 0.))
    # ---- 3.7 deposition
    top = (up["a"] < d.cloud_top_cover) & (a >= d.cloud_top_cover)
    dist = where(top, 0., up["dist"] + dp / (rho * k.g))
    grow = (T < k.tt) & (fg[L] > d.least_condensate)
    vpi = eice * k.rv / k.rd
    vpl = vpi * koop
    nuclei = 1000. * xp.exp(12.96 * (vpl - vpi) / vpl - .639)
    add = k.ls * (k.ls / (k.rv * T) - 1) / (2.4e-2 * T)
    bdd = k.rv * T * p / (2.21 * vpi)
    cvds = d.ice_growth_factor * (nuclei / rho)**.666 * (vpl - vpi) / (8.87 * (add + bdd) * vpi)
    ice0 = mx(icecld0, nuclei * d.first_crystal_mass / rho)
    inew = power(xp, .666 * cvds * dt + ice0**.666, 1.5)
    dep = mn(mx(a * (inew - ice0), 0.), fg[L])
    infac = mn(nuclei / 15000., 1.)
    dep = dep * mn(infac + (1 - infac) * (d.cloud_top_growth + dist / d.cloud_top_depth), 1.)
    dep = where(grow, dep, 0.)
    flow(L, I, dep)
    fg[I] = fg[I] + dep
    fg[L] = fg[L] - dep
    # ---- 4 precipitation
    liqcld, icecld = fg[L] * inva, fg[I] * inva
    speeds = (0., d.ice_fall_speed, d.rain_fall_speed, d.snow_fall_speed)
    fall = [dtg * v * rho for v in speeds]
    came = [zero] * 4
    pre = zero
    for m in (I, R, S):
        came[m] = where(up["first"], 0., up["flux"][m] * dtg)
        ext[m] = ext[m] + came[m]
        fg[m] = fg[m] + came[m]
        pre = pre + where(up["first"], 0., fg[m])
    wet = pre > EPS
    cov = 1 - (1 - up["cov"]) * (1 - mx(a, up["a"])) / (1 - mn(up["a"], 1 - 1e-6))
    cov = where(wet, mx(cov, d.least_precipitation_cover), 0.)
    clr = where(wet, mx(0., cov - a), 0.)
    scov = where(wet, cov, 1.)
    raincld, snowcld = where(wet, fg[R] / scov, 0.), where(wet, fg[S] / scov, 0.)
    covmax = where(wet, mx(cov, up["covmax"]), 0.)
    freezing = T <= k.tt
    # 4.3a snow from ice (implicit)
    b_is = where(freezing & (icecld > EPS),
                 dt * d.snow_rate * xp.exp(d.snow_rate_slope * (T - k.tt)) * (1 - xp.exp(-(icecld / d.snow_threshold)**2)), 0.)
    # 4.3b warm rain, Khairoutdinov and Kogan
    num = where(land, d.droplets_land, d.droplets_sea)
    crit = where(land, d.rain_threshold_land, d.rain_threshold_sea)
    rains = liqcld > crit
    aut = mn(1.5 * a * dt * d.autoconversion_factor * power(xp, liqcld, d.autoconversion_water_power)
             * num**d.autoconversion_droplet_power, fg[L])
    acc = mn(2. * a * dt * d.accretion_factor * power(xp, liqcld * raincld, d.accretion_power), fg[L])
    aut, acc = where(rains & (aut >= EPS), aut, 0.), where(rains & (acc >= EPS), acc, 0.)
    flow(L, S, where(freezing, aut + acc, 0.))
    flow(L, R, where(freezing, 0., aut + acc))
    # riming (implicit)
    corr = (d.reference_density / rho)**.4
    rim = .3 * cov * dt * d.riming_factor * corr * power(xp, rho * snowcld * d.riming_size_factor, d.riming_power)
    b_ls = where(freezing & (liqcld > EPS) & (snowcld > EPS) & (cov > .01), mn(rim, 1.), 0.)
    # 4.4a melting
    icetot = fg[I] + fg[S]
    melts = (icetot > EPS) & warm
    sub = mx(qsice - q[V], 0.)
    tdmtw0 = T - k.tt - sub * (1329.31 + 0.0074615 * (p - 0.85e5) - 40.637 * (T - 275.))
    meltmax = where(melts, mx(tdmtw0 * xp.abs(dt * (1 + .5 * tdmtw0) / d.melting_time) * k.rldcp, 0.), 0.)
    melts = melts & (meltmax > EPS)
    stot = where(melts, icetot, 1.)
    for m in (I, S):
        melt = where(melts, mn(fg[m], fg[m] / stot * meltmax), 0.)
        fg[m] = fg[m] - melt
        fg[R] = fg[R] + melt
        flow(m, R, melt)
    # 4.4b freezing of rain
    rain = q[R] > EPS
    base = rain & freezing & (up["T"] > k.tt)
    toprfz = where(base, q[R] / mx(q[S] + q[R], EPS), up["toprfz"])
    rainy = where(rain, q[R], 1.)
    lam = (d.rain_size_factor / (rho * rainy))**d.rain_size_power
    slow = mx(dt * d.rain_freezing_factor / rho * (xp.exp(d.rain_freezing_slope * (T - k.tt)) - 1)
              * lam**d.rain_freezing_power, 0.)
    fast = mx((k.tt - T) * xp.abs(dt * (1 + .5 * (k.tt - T)) / d.refreezing_time) * k.rldcp, 0.)
    frz = where(toprfz > d.mostly_rain, slow, fast)
    flow(R, S, where(rain & (T < k.tt) & (frz > EPS), mn(q[R], frz), 0.))
    # 4.4c freezing of liquid
    frz = mx((k.rthomo - T) * k.rldcp, 0.)
    flow(L, I, where((frz > EPS) & (fg[L] > EPS), mn(fg[L], frz), 0.))
    # 4.5 evaporation of rain, Abel and Boutle
    rh = xp.clip(d.precipitation_humidity + (1 - d.precipitation_humidity) * covmax / mx(EPS, 1 - a),
                 d.precipitation_humidity, 1.)
    rhr = mn(d.most_humidity_for_rain, rh)
    qe = xp.clip(q[V], 0., qsliq)
    dry = (clr > EPS) & (fg[R] > EPS) & (qe < rhr * qsliq)
    esat = k.rv / k.rd * eliq
    pr = where(dry, fg[R] / scov, 1.)
    lam = (d.rain_size_factor / (rho * pr))**d.rain_size_power
    den = d.evaporation_resistance_1 * esat - d.evaporation_resistance_2 * T * esat + d.evaporation_resistance_3 * T**3 * p
    cor2 = (T / 273.)**1.5 * 393. / (T + 120.)
    beta = (.5 / qsliq * T**2 * esat * d.rain_evaporation_factor * (cor2 / den)
            * (.78 / lam**d.diffusion_power + d.ventilation_factor * (rho * corr)**.5 / (cor2**.5 * lam**d.ventilation_power)))
    ev = mn(clr * beta * dt * mx(rhr * qsliq - qe, 0.) / (1 + beta * dt), fg[R])
    ev = where(dry, ev, 0.)
    flow(R, V, ev)
    cov = where(dry, mx(d.least_precipitation_cover, cov - mx(0., (cov - a) * ev / where(dry, fg[R], 1.))), cov)
    fg[R] = fg[R] - ev
    # evaporation of snow, Sundqvist
    qe = xp.clip((q[V] - a * qsice) / mx(EPS, 1 - a), 0., qsice)
    dry = (clr > EPS) & (fg[S] > EPS) & (qe < rh * qsice)
    flux = fg[S] / mx(xp.abs(where(dry, cov, 1.) * dtg), EPS)
    beta = k.g * d.snow_evaporation_factor * power(xp, xp.sqrt(sig) / d.snow_evaporation_flux * flux, .5777)
    ev = mn(clr * beta * (qsice - qe) / (1 + beta * dt * cori) * dt, fg[S])
    ev = where(dry, ev, 0.)
    flow(S, V, ev)
    cov = where(dry, mx(d.least_precipitation_cover, cov - mx(0., (cov - a) * ev / where(dry, fg[S], 1.))), cov)
    fg[S] = fg[S] - ev
    for m in (R, S):
        flow(m, V, where(fg[m] < d.least_condensate, fg[m], 0.))
    # ---- 5.1 cover
    anew = mn((a + solac) / (1 + solab), 1.)
    anew = where(anew < d.least_cover, 0., anew)
    # ---- 5.2 sinks can take no more than there is, species by species
    for m in range(5):
        have = mx(q[m], EPS)
        sink = -(sum(F[n][m] for n in range(5) if n != m) + ext[m])
        ratio = have / mx(sink, have)
        for n in range(5):
            if n != m:
                lose = F[n][m] < 0
                F[n][m] = where(lose, F[n][m] * ratio, F[n][m])
                F[m][n] = where(lose, F[m][n] * ratio, F[m][n])
    rhs = [q[m] + ext[m] + sum(F[n][m] for n in range(5) if n != m) for m in range(5)]
    # ECMWF's 5 x 5 matrix is triangular: only liquid -> snow, ice -> snow, the fall and the sinking are implicit
    end = [None] * 5
    end[L] = rhs[L] / (1 + b_ls + mfdn)
    end[I] = rhs[I] / (1 + fall[I] + b_is + mfdn)
    end[R] = rhs[R] / (1 + fall[R])
    end[S] = (rhs[S] + b_ls * end[L] + b_is * end[I]) / (1 + fall[S])
    end[V] = rhs[V]
    for m in range(4):
        small = end[m] < EPS
        end[V] = end[V] + where(small, end[m], 0.)
        end[m] = where(small, 0., end[m])
    flux = [fall[m] * end[m] / dtg for m in range(4)]
    cov = where(flux[S] + flux[R] < EPS, 0., cov)
    # ---- 6 changes
    sink = (mfdn, fall[I] + mfdn, fall[R], fall[S])
    dT = zero
    for m, lat in zip(range(4), (k.lvcp, k.lscp, k.lvcp, k.lscp)):
        dT = dT + lat * (end[m] - q[m] - (ext[m] - snde if m == S else ext[m]) + sink[m] * end[m])
    on = active
    out = dict(temperature_change=x["dT0"] + where(on, dT, 0.), vapour_change=where(on, end[V], q[V]) - x["qv0"],
               cover=where(on, anew, a))
    for m, name in enumerate(("liquid", "ice", "rain", "snow")):
        out[name] = where(on, end[m], q[m])
    keep = lambda new, old: where(on, new, old)                                                  # noqa: E731
    down = dict(first=~on, T=T, p=p, a=a, anew=keep(anew, 0.), cov=keep(cov, 0.), covmax=keep(covmax, 0.),
                dist=keep(dist, 0.), toprfz=keep(toprfz, 0.), q=[keep(end[m], 0.) for m in range(2)],
                flux=[keep(flux[m], 0.) for m in range(4)])
    out["rain_flux"], out["snow_flux"] = down["flux"][R] + down["flux"][L], down["flux"][S] + down["flux"][I]
    return down, out


# ---- the column ---------------------------------------------------------------------------------------------------

def tiedtke_forbes(T, q, liquid, ice, rain, snow, cover, p, p_int, omega, heating, land, dt, constants, params, convection=None,
                   clipped=None) -> TiedtkeForbesStep:
    """A step of ``dt`` seconds of ECMWF's cloud scheme, for columns with level 0 at the ground.

    ``T`` (K), the five water species (kg/kg), ``cover`` and ``p`` (Pa) are (n, n_col), ``p_int`` (n + 1, n_col). ``omega``
    (Pa/s) and ``heating`` (K/s, by radiation) tell the scheme how fast saturation changes; their effect on ``T`` is
    already in the state or is added elsewhere. ``land`` is a boolean per column. ``clipped`` is vapour, kg/kg, that was
    taken out of the state because it was in excess, with its heat already given to the air (ECMWF's PSUPSAT).
    """
    given = () if convection is None else tuple(convection)
    xp = array_namespace(T, q, liquid, ice, rain, snow, cover, p, p_int, omega, heating, land, clipped, dt, *given, *params)
    k = _derived(constants, params)
    zero = xp.zeros_like(T)
    if convection is None:
        convection = Convection(zero[0] > 0, zero[0], zero, zero, zero, xp.zeros_like(p_int))
    dT0, vapour, ql, qi, qr, qs, a = _tidy(xp, [liquid, ice, rain, snow, q], cover, k, params)
    b = lambda v: xp.broadcast_to(v, T.shape)                                                    # noqa: E731
    # As in ECMWF's code, the rates are those of the temperature before tidying up.
    layers = dict(
        T=T, qv=vapour, a=a, ql=ql, qi=qi, qr=qr, qs=qs, qv0=q, dT0=dT0, sup=excess_vapour(T, vapour, a, p, constants, params),
        p=p, dp=p_int[:-1] - p_int[1:], ptop=xp.where(p_int[1:] > 0, p_int[1:], 1.), psurf=b(p_int[0]),
        active=p > params.top_pressure, last=b(xp.arange(T.shape[0])[:, None] == 0), land=b(land), conv=b(convection.active),
        ktype=b(convection.kind), lude=convection.detrained, snde=convection.detrained_snow,
        lu_below=xp.concatenate([zero[:1], convection.updraught_liquid[:-1]]), mf=convection.mass_flux[1:],
        mf_below=xp.concatenate([zero[:1], convection.mass_flux[1:-1]]), omega=omega, heating=heating,
        supsat=zero if clipped is None else clipped)
    out = _run_down(xp, lambda up, x: layer(xp, dt, k, params, up, x), start(xp, T[-1], p[-1]), layers)
    for name in ("rain_flux", "snow_flux"):
        out[name] = xp.concatenate([out[name], zero[:1]])
    return TiedtkeForbesStep(**out)


def start(xp, T, p):
    z = xp.zeros_like(T)
    return dict(first=xp.ones_like(T, dtype=bool), T=T, p=p, a=z, anew=z, cov=z, covmax=z, dist=z, toprfz=z, q=[z, z],
                flux=[z] * 4)


def _run_down(xp, layer, up, layers):
    """``layer`` from the top down; its results stacked with the ground first."""
    if xp is not np:
        import jax
        return jax.lax.scan(layer, up, layers, reverse=True)[1]
    results = []
    with np.errstate(all="ignore"):                     # both sides of a choice are computed
        for k in reversed(range(layers["T"].shape[0])):
            up, result = layer(up, {name: value[k] for name, value in layers.items()})
            results.append(result)
    return {name: np.stack([result[name] for result in reversed(results)]) for name in results[0]}
