"""Feasibility tests for the correlated-k table optimizer (plan of 23 Dec 2026).

The idea under test. A band exchanges no radiation with another band, so with
F_b(layout) the net flux of band b on every interface, the error of a layout is

    e(layout) = Σ_b [F_b^ck − F_b^lbl] = Σ_b e(lo_b, hi_b, treatment_b),

exactly, as a vector over (column, gas state, interface). Heating-rate errors and
forcing errors are linear in it. So evaluate e once for every interval between
fine edges and every g quadrature, and any layout is a sum of table rows.

    intervals  build that table (H2O + CO2, the prototype's two columns)
    search     prototype score: greedy+swap against dynamic programming, a beam
               search and exhaustive enumeration
    fine       twice as many candidate edges (after ``intervals --fine``)
    june       re-test June's rules (g-points no knob; do not split the window)
    gases      interval table with O3 and CH4 under the additive overlap rules, one column
    overlap    compare all overlap rules on two layouts, four columns
    converge   the searched objective against beam width
    front      search on two columns, judge on two held-out ones
    scaling    doubling a gas with its line shapes held fixed, against recomputing them

    PYTHONPATH=$PWD nice python scripts/experiments/spectral/optimizer_feasibility.py intervals
"""
import argparse
import itertools
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import earth_kfit_ladder as L  # noqa: E402
import kfit_screen as S  # noqa: E402

lc = L.lc
OUT = HERE.parents[2] / "spectral_build" / "optimizer_feasibility"
# the table session's cache of the prototype columns' kappa, read only
PROTO_CACHE = HERE.parents[3] / "earth-cork-kfit-a8856a" / "spectral_build" / "kfit_ladder"
QUADS = ("gl1", "gl2", "gl3", "gl4", "gl5", "gl6", "gl8", "gl16", "split2+1", "split3+1")
NG = {q: len(S.quad(q)[0]) for q in QUADS}


def net_flux(src, srcs, tau):
    up, dn = L.rt(src, srcs, tau)
    return up - dn


class Column:
    """Planck sources and cumulative line-by-line net flux of one column."""

    def __init__(self, nu, T, Ts, p_int, g, states):
        self.nu, self.dm, self.states = nu, np.diff(p_int) / g, states
        self.piB = np.pi * lc.planck(nu, T) * lc.DNU
        self.piBs = np.pi * lc.planck(nu, float(Ts))[0] * lc.DNU
        self.cum = {s: np.concatenate([np.zeros((T.size + 1, 1)), np.cumsum(
            net_flux(self.piB, self.piBs, k * self.dm[:, None]), axis=1)], axis=1)
            for s, k in states.items()}

    def sources(self, sl):
        return self.piB[:, sl].sum(1), self.piBs[sl].sum()

    def error(self, state, sl, kg, w):
        """Net-flux error (nlay + 1,) of k (nlay, ng) with weights w on slice sl."""
        B, Bs = self.sources(sl)
        ng = kg.shape[1]
        f = net_flux(np.repeat(B[:, None], ng, 1), np.repeat(Bs, ng), kg * self.dm[:, None]) @ w
        c = self.cum[state]
        return f - (c[:, sl.stop] - c[:, sl.start])


def cells(nu, base):
    return np.searchsorted(nu, np.asarray(base, float))


def at_nodes(sorted_k, nodes):
    n = sorted_k.shape[1]
    x = np.clip(nodes * n - 0.5, 0, n - 1)
    i = np.minimum(x.astype(int), max(n - 2, 0))
    f = x - i
    return sorted_k[:, i] * (1 - f) + sorted_k[:, np.minimum(i + 1, n - 1)] * f


def bin_mean(k_ordered, w):
    n = k_ordered.shape[1]
    e = np.rint(np.concatenate(([0.0], np.cumsum(w))) * n).astype(int)
    cs = np.concatenate([np.zeros((k_ordered.shape[0], 1)), np.cumsum(k_ordered, axis=1, dtype=float)], 1)
    hi = np.maximum(e[1:], e[:-1] + 1)
    return (cs[:, np.minimum(hi, n)] - cs[:, e[:-1]]) / (hi - e[:-1])


# --------------------------------------------------------------------------- H2O + CO2

def cmd_intervals(a):
    L.CACHE = PROTO_CACHE
    base = list(S.BASE)
    if a.fine:
        base = sorted(set(base) | {(x + y) / 2 for x, y in zip(base[:-1], base[1:])})
    t0 = time.time()
    e = None
    for ic, case in enumerate(S.CASES):
        c = L.column(case)
        nu, kl, kc = L.exact_kappa(case, cache=PROTO_CACHE)
        kco2 = np.load(PROTO_CACHE / f"kappa_{case}_co2.npz")["kl"]
        lines = {1: kl, 2: kl + kco2}
        C = Column(nu, c["T_mid"], c["Ts"], c["p_lay_int"], float(c["g"]),
                   {s: k + kc for s, k in lines.items()})
        ed = cells(nu, base)
        n = len(base) - 1
        if e is None:
            e = np.zeros((n, n + 1, len(QUADS), len(S.CASES), 2, kl.shape[0] + 1))
            t0 = time.time()
        for i in range(n):
            for j in range(i + 1, n + 1):
                sl = slice(ed[i], ed[j])
                cont = kc[:, sl].mean(1)[:, None]
                for si, s in enumerate((1, 2)):
                    srt = np.sort(lines[s][:, sl], axis=1)
                    for iq, q in enumerate(QUADS):
                        g, w = S.quad(q)
                        e[i, j, iq, ic, si] = C.error(s, sl, at_nodes(srt, g) + cont, w)
    np.savez(OUT / f"intervals_{'fine' if a.fine else 'base'}.npz", e=e, base=base)
    print(f"{n * (n + 1) // 2} intervals x {len(QUADS)} quadratures x 2 columns x 2 CO2 in "
          f"{time.time() - t0:.0f} s; {e.nbytes / 1e6:.0f} MB")


def proto_vectors(e):
    """Signed components and the per-band penalty of the prototype's score:
    J = Σ_m |Σ_b v_bm| + Σ_b s_b, for every interval and quadrature."""
    olr, sfc = e[..., 0], -e[..., -1]                     # (.., col, state)
    v = np.concatenate([olr[..., 0], sfc[..., 0], 2 * (olr[..., 0] - olr[..., 1]),
                        2 * (sfc[..., 1] - sfc[..., 0])], axis=-1)
    s = 0.5 * (np.abs(olr[..., 0]).sum(-1) + np.abs(sfc[..., 0]).sum(-1))
    return v, s


def score_layout(v, s, path):
    """path: [(i, j, iq)]"""
    return np.abs(sum(v[p] for p in path)).sum() + sum(s[p] for p in path)


def dp_separable(sep, cost, n, max_cost):
    """min Σ_b sep[i, j, q] at every total cost. Returns {cost: (value, path)}."""
    best = np.full((n + 1, max_cost + 1), np.inf)
    back = {}
    best[0, 0] = 0.0
    for j in range(1, n + 1):
        for i in range(j):
            for q, cq in enumerate(cost):
                if cq > max_cost:
                    continue
                cand = best[i, :max_cost + 1 - cq] + sep[i, j, q]
                imp = cand < best[j, cq:]
                for k in np.nonzero(imp)[0]:
                    back[j, k + cq] = (i, q)
                best[j, cq:][imp] = cand[imp]
    out = {}
    for c in range(max_cost + 1):
        if np.isfinite(best[n, c]):
            path, j, k = [], n, c
            while j:
                i, q = back[j, k]
                path.append((i, j, q))
                j, k = i, k - cost[q]
            out[c] = (best[n, c], path[::-1])
    return out


def beam(v, s, cost, n, max_cost, width):
    """Left-to-right dynamic programming that keeps, at every (edge, cost), the
    ``width`` partial layouts with the lowest J so far instead of one."""
    st = {(0, 0): (np.zeros((1, v.shape[-1])), np.zeros(1), [()])}
    for j in range(1, n + 1):
        acc = {}
        for i in range(j):
            for q, cq in enumerate(cost):
                for c in range(max_cost + 1 - cq):
                    if (i, c) in st:
                        acc.setdefault(c + cq, []).append((i, q, c))
        for c, src in acc.items():
            V = np.concatenate([st[i, c0][0] + v[i, j, q] for i, q, c0 in src])
            P = np.concatenate([st[i, c0][1] + s[i, j, q] for i, q, c0 in src])
            J = np.abs(V).sum(1) + P
            own = [(m, r) for m, (i, q, c0) in enumerate(src) for r in range(len(st[i, c0][1]))]
            keep = np.argsort(J)[:width]
            paths = []
            for o in keep:
                m, r = own[o]
                i, q, c0 = src[m]
                paths.append(st[i, c0][2][r] + ((i, j, q),))
            st[j, c] = (V[keep], P[keep], paths)
    return {c: ((np.abs(st[n, c][0]).sum(1) + st[n, c][1]).min(),
                st[n, c][2][int(np.argmin(np.abs(st[n, c][0]).sum(1) + st[n, c][1]))])
            for c in range(max_cost + 1) if (n, c) in st}


def fmt(path, base):
    return " ".join(f"{base[i]:g}|{NG_NOW[q]}" for i, j, q in path) + f" {base[path[-1][1]]:g}"


def cmd_search(a):
    global NG_NOW
    d = np.load(OUT / "intervals_base.npz")
    e, base = d["e"], list(d["base"])
    n = len(base) - 1
    v, s = proto_vectors(e)
    iq = {q: k for k, q in enumerate(QUADS)}
    ix = {round(b): k for k, b in enumerate(base)}

    def layout(edges, q):
        return [(ix[x], ix[y], iq[q]) for x, y in zip(edges[:-1], edges[1:])]
    print("sum of interval rows against the prototype's own evaluation (score in its log):")
    for q, sc, ed in [("gl4", 8.78, [10, 250, 350, 500, 667, 750, 1250, 1320, 1400, 2000, 3250]),
                      ("split2+1", 7.77, [10, 250, 420, 500, 630, 700, 750, 800, 1250, 1320, 1400, 2000, 3250]),
                      ("gl3", 8.28, [10, 250, 350, 420, 630, 700, 800, 980, 1180, 1250, 1320, 1400, 2000, 3250])]:
        print(f"  {q:9s} {len(ed) - 1:2d} bands  sum {score_layout(v, s, layout(ed, q)):.2f}  log {sc}")

    # exhaustive truth: every 10-band gl4 layout on the 26 cells
    q, nb = iq["gl4"], 10
    t0 = time.time()
    best = (np.inf, None)
    combos = itertools.combinations(range(1, n), nb - 1)
    while True:
        ch = np.array(list(itertools.islice(combos, 200000)))
        if ch.size == 0:
            break
        ed = np.concatenate([np.zeros((len(ch), 1), int), ch, np.full((len(ch), 1), n)], 1)
        J = np.abs(v[ed[:, :-1], ed[:, 1:], q].sum(1)).sum(1) + s[ed[:, :-1], ed[:, 1:], q].sum(1)
        k = int(np.argmin(J))
        if J[k] < best[0]:
            best = (J[k], ed[k])
    print(f"10 bands x gl4: exhaustive optimum {best[0]:.2f} ({time.time() - t0:.0f} s) "
          f"{[base[k] for k in best[1]]}; prototype greedy+swap 8.78")
    only = [q]
    sep = s + np.abs(v).sum(-1)
    NG_NOW = [4]
    r = dp_separable(sep[:, :, only], [4], n, 40)[40]
    p = [(i, j, q) for i, j, _ in r[1]]
    print(f"  dynamic programming on Σ_b|e_b| (no credit for cancellation): score {score_layout(v, s, p):.2f}")
    for wd in (1, 10, 100, 1000):
        t0 = time.time()
        b = beam(v[:, :, only], s[:, :, only], [4], n, 40, wd)[40]
        print(f"  beam width {wd:4d}: {b[0]:.2f} ({time.time() - t0:.1f} s)")

    # one quadrature for the whole table against a choice per band
    qs = [k for k, x in enumerate(QUADS) if 2 <= NG[x] <= 8]
    NG_NOW = [NG[QUADS[k]] for k in qs]
    t0 = time.time()
    mixed = beam(v[:, :, qs], s[:, :, qs], NG_NOW, n, 72, a.width)
    tm = time.time() - t0
    uni = {}
    for k in qs:
        for c, r in beam(v[:, :, [k]], s[:, :, [k]], [NG[QUADS[k]]], n, 72, a.width).items():
            if c not in uni or r[0] < uni[c][0]:
                uni[c] = (r[0], QUADS[k], r[1])
    print(f"front, beam width {a.width} ({tm:.0f} s for the per-band choice):")
    print("  cost  one g for all bands            g chosen per band")
    lo_u = lo_m = np.inf
    for c in range(12, 73):
        if c in uni:
            lo_u = min(lo_u, uni[c][0])
        if c in mixed:
            lo_m = min(lo_m, mixed[c][0])
        if c % 6 == 0 or c in (20, 28, 32, 40, 56):
            print(f"  {c:3d}   {lo_u:6.2f} {uni[c][1] if c in uni else '':9s} "
                  f"{len(uni[c][2]) if c in uni else 0:2d} bands      {lo_m:6.2f}  {fmt(mixed[c][1], base)}")


def cmd_fine(a):
    """26 candidate cells against 52 (every cell halved), and the beam's convergence."""
    for nm in ("base", "fine"):
        d = np.load(OUT / f"intervals_{nm}.npz")
        n = len(d["base"]) - 1
        v, s = proto_vectors(d["e"])
        for q in ("gl4", "split2+1"):
            k, ng = QUADS.index(q), NG[q]
            for wd in (10, 100, 400):
                t0 = time.time()
                r = beam(v[:, :, [k]], s[:, :, [k]], [ng], n, 60, wd)
                print(f"  {nm} ({n} cells) {q:9s} width {wd:3d}: " + "  ".join(
                    f"{c}: {r[c][0]:.2f}" for c in (24, 36, 48, 60)) + f"   ({time.time() - t0:.1f} s)")


def cmd_june(a):
    d = np.load(OUT / "intervals_base.npz")
    e, base = d["e"], [round(b) for b in d["base"]]
    iq = {q: k for k, q in enumerate(QUADS)}

    def tot(edges, q):
        r = sum(e[base.index(x), base.index(y), iq[q]] for x, y in zip(edges[:-1], edges[1:]))
        ab = sum(np.abs(e[base.index(x), base.index(y), iq[q]]) for x, y in zip(edges[:-1], edges[1:]))
        return r[:, 0, 0], -r[:, 0, -1], ab[:, 0, 0]
    small = [10, 250, 420, 600, 750, 1250, 1400, 2000, 3250]
    wide = [10, 350, 500, 630, 700, 800, 980, 1080, 1180, 1250, 1400, 1800, 2250, 3250]
    print("error of OLR | surface down | Σ_b|OLR error|, W m^-2 (RCE, MLS)")
    for name, ed in (("8 bands", small), ("13 bands", wide), ("26 bands", base)):
        for q in ("gl1", "gl2", "gl3", "gl4", "gl6", "gl8", "gl16"):
            o, sf, ab = tot(ed, q)
            print(f"  {name:9s} {q:5s} {o[0]:+6.2f} {o[1]:+6.2f} | {sf[0]:+6.2f} {sf[1]:+6.2f} | {ab[0]:5.2f} {ab[1]:5.2f}")
    print("window 800-1250, exact layer state")
    for ed in ([800, 1250], [800, 980, 1080, 1250], [800, 900, 980, 1080, 1180, 1250]):
        for q in ("gl2", "gl4", "gl8"):
            o, sf, ab = tot(ed, q)
            print(f"  {len(ed) - 1} band(s) {q}: OLR {o[0]:+.2f} {o[1]:+.2f}  surface {sf[0]:+.2f} {sf[1]:+.2f}")


# --------------------------------------------------------------------------- four gases

CASES4 = ("earth_rce", "earth_mls", "tropical", "polar")
STATES4 = {"base": {}, "2xCO2": {"CO2": 2.0}, "2xCH4": {"CH4": 2.0}, "noO3": {"O3": 0.0}}
# how the minor gases (O3, CH4) join the H2O + CO2 k-distribution
CHEAP = ("all gases sorted together", "same g", "increment, layer's own H2O", "increment, reference H2O")
AVERAGED = ("mean in H2O+CO2 order", "mean in O3 order", "mean in CH4 order")
QUADS4 = ("gl2", "gl3", "gl4", "gl5", "gl6", "gl8", "split2+1", "split3+1")
X_REF = 1e-3
MINOR = ("O3", "CH4")
LAYOUTS = {"17 bands gl8": ([10, 250, 350, 420, 500, 560, 630, 700, 750, 800, 980, 1080, 1180, 1250,
                             1400, 1800, 2250, 3250], "gl8"),
           "11 bands gl4": ([10, 250, 420, 500, 600, 750, 980, 1080, 1250, 1400, 2000, 3250], "gl4")}


class Gases4:
    """Error of any interval under each overlap rule, for one column.

    The increment rule stores, for a minor gas m at a reference state,
        dk_m(g) = [sort(k_main + x_m k_m)(g) - sort(k_main)(g)] / x_m   (>= 0)
    and adds x_m dk_m(g) at runtime: exact at the reference amounts, zero with the gas."""

    def __init__(self, case):
        self.nu = L.builder_nu()
        self.ed = cells(self.nu, S.BASE)
        d = self.d = dict(np.load(OUT / f"kappa_{case}.npz"))
        self.amt = {s: {g: f.get(g, 1.0) for g in ("H2O", "CO2", "O3", "CH4")}
                    for s, f in STATES4.items()}
        x = np.maximum(d["x_h2o"], 1e-30)
        self.kref = d["H2O"] * np.where(d["x_h2o"] > 1e-12, X_REF / x, 0.0)[:, None] + d["CO2"]
        tot = {s: sum(m[g] * d[g] for g in m) + d["H2O_cont"] for s, m in self.amt.items()}
        self.C = Column(self.nu, d["T_mid"], d["Ts"], d["p_int"], float(d["g"]), tot)

    def errors(self, i, j, quads, averaged=False):
        """(rule, quad, state, interface)"""
        sl = slice(self.ed[i], self.ed[j])
        k = {g: self.d[g][:, sl] for g in ("H2O", "CO2", "O3", "CH4")}
        cont = self.d["H2O_cont"][:, sl].mean(1)[:, None]
        srt = lambda y: np.sort(y, 1)                                       # noqa: E731
        main = {x: srt(k["H2O"] + x * k["CO2"]) for x in (1.0, 2.0)}
        k1, kr = k["H2O"] + k["CO2"], self.kref[:, sl]
        own = {g: srt(k[g]) for g in MINOR}
        inc = {g: srt(k1 + k[g]) - main[1.0] for g in MINOR}
        incr = {g: srt(kr + k[g]) - srt(kr) for g in MINOR}
        tot = {s: srt(sum(m[g] * k[g] for g in k)) for s, m in self.amt.items()}
        if averaged:
            od = {}
            for nm, key in (("main", k1), ("O3", k["O3"]), ("CH4", k["CH4"])):
                o = np.argsort(key, 1)
                od[nm] = {h: np.take_along_axis(k[h], o, 1) for h in k}
        out = []
        for q in quads:
            gn, w = S.quad(q)
            for s, m in self.amt.items():
                kn = at_nodes(main[m["CO2"]], gn)
                kk = [at_nodes(tot[s], gn)] + [
                    kn + sum(m[g] * at_nodes(t[g], gn) for g in MINOR) for t in (own, inc, incr)]
                if averaged:
                    kk.append(kn + sum(m[g] * bin_mean(od["main"][g], w) for g in MINOR))
                    kk += [sum(m[h] * bin_mean(od[g][h], w) for h in k) for g in MINOR]
                out.append([self.C.error(s, sl, x + cont, w) for x in kk])
        return np.array(out).reshape(len(quads), len(self.amt), -1, cont.shape[0] + 1).transpose(2, 0, 1, 3)


def cmd_gases(a):
    G = Gases4(a.case)
    n = len(S.BASE) - 1
    e = np.zeros((n, n + 1, len(CHEAP), len(QUADS4), len(STATES4), G.C.dm.size + 1))
    t0 = time.time()
    for i in range(n):
        for j in range(i + 1, n + 1):
            e[i, j] = G.errors(i, j, QUADS4)
    lbl = np.stack([G.C.cum[s][:, -1] for s in STATES4])
    np.savez(OUT / f"intervals4_{a.case}.npz", e=e, lbl=lbl, p_int=G.d["p_int"], p_mid=G.d["p_mid"],
             g=G.d["g"], cp=G.d["cp"])
    print(f"{a.case}: {time.time() - t0:.0f} s, OLR " + str(dict(zip(STATES4, lbl[:, 0].round(2)))))


def cmd_overlap(a):
    lab = [round(b) for b in S.BASE]
    cols = [Gases4(c) for c in CASES4]
    print("errors, W m^-2; columns:", CASES4)
    for nm, (ed, q) in LAYOUTS.items():
        iv = [(lab.index(x), lab.index(y)) for x, y in zip(ed[:-1], ed[1:])]
        E = np.array([[G.errors(i, j, (q,), averaged=True)[:, 0] for G in cols] for i, j in iv])
        print(nm)                                       # E (band, col, rule, state, iface)
        for r, rule in enumerate(CHEAP + AVERAGED):
            t = E[:, :, r].sum(0)
            fo = t[:, 1:, 0] - t[:, :1, 0]
            print(f"  {rule:28s} OLR " + " ".join(f"{x:+6.2f}" for x in t[:, 0, 0]) + "  sfc "
                  + " ".join(f"{-x:+6.2f}" for x in t[:, 0, -1])
                  + "".join(f"  {s} " + " ".join(f"{x:+5.2f}" for x in fo[:, k])
                            for k, s in enumerate(list(STATES4)[1:])))
        for b, (i, j) in enumerate(iv):
            x = E[b, :, :4, 0, 0].T
            if np.ptp(x, axis=0).max() > 0.2:
                print(f"    {lab[i]}-{lab[j]}, OLR: " + "; ".join(
                    f"{CHEAP[r]} " + "/".join(f"{v:+.2f}" for v in x[r]) for r in range(4)))


GROUPS = ("TOA", "surface", "forcing", "heating")


def metric_vectors(rule):
    """v (n, n+1, quad, col, component): errors divided by their tolerances, so 1 = at the
    tolerance. Flux 1 W m^-2; forcing max(0.1 W m^-2, 3 % of line-by-line), each perturbed
    state minus base, TOA and surface; heating 0.1 K/day in 8 groups of layers."""
    vs = []
    for c in CASES4:
        d = np.load(OUT / f"intervals4_{c}.npz")
        e, lbl = d["e"][:, :, CHEAP.index(rule)], d["lbl"]
        f = e[..., [0, -1]]
        flb = lbl[1:, [0, -1]] - lbl[:1, [0, -1]]
        forc = (f[..., 1:, :] - f[..., :1, :]) / np.maximum(0.1, 0.03 * np.abs(flb))
        dq = np.diff(e[..., 0, :], axis=-1) * (float(d["g"]) / float(d["cp"]) * 86400 / np.diff(d["p_int"]))
        heat = np.stack([dq[..., k].mean(-1) for k in np.array_split(np.arange(1, dq.shape[-1]), 8)], -1) / 0.1
        vs.append(np.concatenate([f[..., 0, :], forc.reshape(forc.shape[:-2] + (-1,)), heat], -1))
    return np.stack(vs, 3)


SPLITS = {"TOA": slice(0, 1), "surface": slice(1, 2), "forcing": slice(2, 8), "heating": slice(8, 16)}


def ratio(V):
    """{group: RMS over columns and components of error / tolerance}, V (..., col, comp)."""
    return {k: np.sqrt((V[..., s] ** 2).mean((-2, -1))) for k, s in SPLITS.items()}


def objective(V):
    return sum(ratio(V).values()) / 4


def beam4(v, cost, max_cost, width, lam, ntrain):
    """Beam search on J = mean of the group ratios + lam * Σ_b (the same of band b alone)."""
    n = v.shape[0]
    pen = lam * objective(v)
    st = {(0, 0): (np.zeros((1,) + v.shape[3:]), np.zeros(1), [()])}
    for j in range(1, n + 1):
        acc = {}
        for i in range(j):
            for q, cq in enumerate(cost):
                for c in range(max_cost + 1 - cq):
                    if (i, c) in st:
                        acc.setdefault(c + cq, []).append((i, q, c))
        for c, src in acc.items():
            V = np.concatenate([st[i, c0][0] + v[i, j, q] for i, q, c0 in src])
            P = np.concatenate([st[i, c0][1] + pen[i, j, q] for i, q, c0 in src])
            J = objective(V) + P
            own = [(m, r) for m, (i, q, c0) in enumerate(src) for r in range(len(st[i, c0][1]))]
            keep = np.argsort(J)[:width]
            st[j, c] = (V[keep], P[keep], [st[src[own[o][0]][0], src[own[o][0]][2]][2][own[o][1]]
                                           + ((src[own[o][0]][0], j, src[own[o][0]][1]),) for o in keep])
    return {c: st[n, c][2][0] for c in range(max_cost + 1) if (n, c) in st}


def cmd_converge(a):
    """The searched objective (penalty included) against beam width, two search columns,
    and what a final swap search on the interval table adds."""
    v = metric_vectors("same g")[:, :, :, [0, 1]]
    ng = [len(S.quad(q)[0]) for q in QUADS4]
    pen = a.lam * objective(v)

    def J(p):
        return objective(sum(v[x] for x in p)) + sum(pen[x] for x in p)

    def polish(p):
        """Move one edge, or trade g-points between two bands, at fixed total cost."""
        best = J(p)
        while True:
            cand = []
            for b in range(len(p) - 1):
                (i, m, q), (_, j, r) = p[b], p[b + 1]
                cand += [p[:b] + ((i, x, q), (x, j, r)) + p[b + 2:] for x in range(i + 1, j) if x != m]
            for b, c in itertools.combinations(range(len(p)), 2):
                t = ng[p[b][2]] + ng[p[c][2]]
                for q, r in itertools.product(range(len(ng)), repeat=2):
                    if ng[q] + ng[r] == t:
                        x = list(p)
                        x[b], x[c] = p[b][:2] + (q,), p[c][:2] + (r,)
                        cand.append(tuple(x))
            js = [J(x) for x in cand]
            k = int(np.argmin(js))
            if js[k] >= best - 1e-9:
                return best
            best, p = js[k], cand[k]
    t0 = time.time()
    one = beam4(v[:, :, [1]], [3], a.max_cost, a.width, a.lam, 0)
    print(f"width {a.width:4d}  gl3 everywhere: " + "  ".join(
        f"{c}: {J(tuple((i, j, 1) for i, j, _ in one[c])):.3f}" for c in (24, 30, 39, 48, 54))
        + f"  ({time.time() - t0:.0f} s)")
    t0 = time.time()
    m = beam4(v, ng, a.max_cost, a.width, a.lam, 0)
    print(f"width {a.width:4d}  g per band    : " + "  ".join(
        f"{c}: {J(m[c]):.3f} -> {polish(m[c]):.3f}" for c in (24, 32, 40, 48, 56))
        + f"  after swaps ({time.time() - t0:.0f} s)")


def cmd_front(a):
    """Search on two columns, judge on the two that were held out."""
    train, held = ((0, 1), (2, 3)) if a.split == 0 else ((2, 3), (0, 1))
    ng = [len(S.quad(q)[0]) for q in QUADS4]
    v = metric_vectors(CHEAP[a.rule])
    vt = v[:, :, :, list(train)]
    t0 = time.time()
    fronts = {"g per band": beam4(vt, ng, a.max_cost, a.width, a.lam, 0)}
    uni = {}
    for q in range(len(ng)):
        for c, p in beam4(vt[:, :, [q]], [ng[q]], a.max_cost, a.width, a.lam, 0).items():
            p = tuple((i, j, q) for i, j, _ in p)
            J = objective(sum(vt[x] for x in p))
            if c not in uni or J < uni[c][0]:
                uni[c] = (J, p)
    fronts["one g"] = {c: p for c, (_, p) in uni.items()}
    nm = [CASES4[k] for k in train], [CASES4[k] for k in held]
    print(f"[{CHEAP[a.rule]}] searched on {nm[0]}, held out {nm[1]}, width {a.width}, lam {a.lam}, "
          f"{time.time() - t0:.0f} s. Error / tolerance:")
    for c in (24, 32, 40, 48, 56):
        for kind in ("one g", "g per band"):
            p = fronts[kind].get(c)
            if p is None:
                continue
            V = sum(v[x] for x in p)
            h = V[list(held)]
            print(f"  {c:3d} {kind:10s} {len(p):2d} bands  searched {objective(V[list(train)]):4.2f}  "
                  f"held out {objective(h):4.2f}  (" + " ".join(f"{k} {x:.2f}" for k, x in ratio(h).items())
                  + ")  TOA " + "/".join(f"{x:+.2f}" for x in h[:, 0]) + " sfc "
                  + "/".join(f"{-x:+.2f}" for x in h[:, 1]) + "  "
                  + " ".join(f"{S.BASE[i]}|{QUADS4[q].replace('split', 's').replace('gl', '')}"
                             for i, j, q in p))


def cmd_scaling(a):
    nu = L.builder_nu()
    print("doubling a gas with line shapes held fixed, minus recomputed (W m^-2: OLR, surface down)")
    for c in CASES4:
        d = dict(np.load(OUT / f"kappa_{c}.npz"))
        dm = np.diff(d["p_int"]) / float(d["g"])
        B = np.pi * lc.planck(nu, d["T_mid"]) * lc.DNU
        Bs = np.pi * lc.planck(nu, float(d["Ts"]))[0] * lc.DNU
        rest = d["O3"] + d["CH4"]

        def f(k):
            up, dn = L.rt(B, Bs, k * dm[:, None])
            return np.array([up[0].sum(), dn[-1].sum()])
        b = f(d["H2O"] + d["H2O_cont"] + d["CO2"] + rest)
        w0 = f(2 * d["H2O"] + d["H2O_2x_cont"] + d["CO2"] + rest)
        w1 = f(d["H2O_2x_exact"] + d["H2O_2x_cont"] + d["CO2"] + rest)
        c0 = f(d["H2O"] + d["H2O_cont"] + 2 * d["CO2"] + rest)
        c1 = f(d["H2O"] + d["H2O_cont"] + d["CO2_2x_exact"] + rest)
        print(f"  {c:10s} H2O {np.round(w0 - w1, 3)} of {np.round(w1 - b, 2)};  "
              f"CO2 {np.round(c0 - c1, 4)} of {np.round(c1 - b, 2)}")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("intervals")
    p.add_argument("--fine", action="store_true")
    p = sub.add_parser("search")
    p.add_argument("--width", type=int, default=30)
    sub.add_parser("june")
    sub.add_parser("fine")
    p = sub.add_parser("gases")
    p.add_argument("--case", required=True)
    sub.add_parser("overlap")
    for x in ("front", "converge"):
        p = sub.add_parser(x)
        p.add_argument("--width", type=int, default=20)
        p.add_argument("--max-cost", type=int, default=56)
        p.add_argument("--lam", type=float, default=0.25)
        p.add_argument("--split", type=int, default=0, help="1 swaps the searched and held-out pairs")
        p.add_argument("--rule", type=int, default=1, help="index into CHEAP")
    sub.add_parser("scaling")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    globals()["cmd_" + a.cmd](a)


if __name__ == "__main__":
    main()
