"""Screen small Earth LW band / g-point layouts in the exact state (climt-dev).

The R3 rung of earth_kfit_ladder.py (exact κ at each layer's own state, the
band-grey decoupled continuum, the exact band Planck), for any band edges and
g quadrature, on both columns, at 1x and 2x CO2. No table, no interpolation:
this isolates what a layout costs in accuracy before any build.

2x CO2: κ_lines(2x) = κ_lines + κ_CO2 (CO2's own line κ, cached per case),
i.e. CO2's mass fraction doubled at fixed line shapes (self-broadening and
the 0.06 % change of the other mass fractions are neglected, here and in the
line-by-line 2x reference, which is the same monochromatic two-stream).

Quadratures (nodes g_j, weights w_j on [0, 1]; k_j is the sorted band κ read
at g_j, the builder's rule):
    gl<n>        Gauss-Legendre, n nodes                           (the builder's)
    split<a>+<b> GL a nodes on [0, 0.9] and b nodes on [0.9, 1]   (resolves the
                 strong-line tail, where few-g GL puts one node)
A suffix sets how k_j is taken from the sorted κ over g-point j's interval
[Σ_{i<j} w_i, Σ_{i<=j} w_i) instead of read at g_j:
    m   arithmetic mean of κ over the interval
    l   exp(mean ln κ)
    t   transmission-matched at the layer's own path u = D p / g (air mass above
        the layer, slant): k_j = -ln(mean exp(-κ u)) / u; κ for κu << 1 is the mean,
        for strong lines it saturates (what that layer actually sees through)

    PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_screen.py greedy --quad gl4
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import earth_kfit_ladder as L  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402
from scripts.spectral.data.kappa import mass_fractions  # noqa: E402

lc = L.lc
CASES = ("earth_rce", "earth_mls")
# fine base layout: the 17 fixed-table edges plus a few more to merge from
BASE = [10, 250, 350, 420, 500, 560, 600, 630, 667, 700, 750, 800, 900, 980, 1080,
        1180, 1250, 1320, 1400, 1500, 1600, 1700, 1800, 2000, 2250, 2600, 3250]


def quad(name):
    if name[-1] in "mlt":
        g, w = quad(name[:-1])
        return g, w, name[-1]
    if name.startswith("gl"):
        return L.gl(int(name[2:]))
    if name.startswith("split"):
        a, b = (int(v) for v in name[5:].split("+"))
        ga, wa = L.gl(a)
        gb, wb = L.gl(b)
        return np.concatenate([0.9 * ga, 0.9 + 0.1 * gb]), np.concatenate([0.9 * wa, 0.1 * wb])
    raise ValueError(name)


def kappa_co2(case, cache=L.CACHE):
    """CO2's own line κ per layer (nlay, nnu), m^2/kg-air, TOA first; cached."""
    path = Path(cache) / f"kappa_{case}_co2.npz"
    if path.exists():
        return np.load(path)["kl"]
    recipe = lc.apply_overrides(load(str(L.RECIPE_PATH)))
    c = L.column(case)
    n = int(round((lc.NU_MAX - lc.NU_MIN) / lc.DNU)) + 1
    lk = lc.LayerKappa(recipe, lc.NU_MIN, lc.DNU, n, cia=False)
    kl = np.zeros((c["p_mid"].size, n))
    t0 = time.time()
    for i, (T, p, v) in enumerate(L.layer_states(recipe, c)):
        q = mass_fractions(v, recipe.background_gas)
        kl[i] = q["CO2"] * lk.line_k("CO2", T, p, float(v["CO2"]))
        print(f"  CO2 layer {i + 1} ({time.time() - t0:.0f} s)", flush=True)
    np.savez(path, kl=kl)
    return kl


PLANCK = "uniform"     # "uniform" | "own" | "ref"; set by --planck


class Case:
    """Everything layout-independent for one column.

    Planck source per g-point (``PLANCK``):
      uniform  every g-point emits the band Planck B_b (the builder's rule);
      own      g-point j emits the Planck of the wavenumbers whose κ rank in
               that layer falls in j's interval, divided by w_j (best case);
      ref      the same, with the rank order of one reference layer (the one
               nearest 500 hPa) for every layer: what a table could store as a
               per-g planck_fraction(T).
    """

    def __init__(self, case):
        self.c = L.column(case)
        self.nu, kl, self.kc = L.exact_kappa(case)
        kco2 = kappa_co2(case)
        self.kl = {1: kl, 2: kl + kco2, 4: kl + 3 * kco2}
        self.dmass = np.diff(self.c["p_lay_int"]) / float(self.c["g"])
        T = self.c["T_mid"]
        self.piB = np.pi * lc.planck(self.nu, T) * lc.DNU                       # (nlay, nnu)
        self.piBs = np.pi * lc.planck(self.nu, float(self.c["Ts"]))[0] * lc.DNU
        self.lbl = {}
        for x in (1, 2, 4):
            up, dn = L.rt(self.piB, self.piBs, (self.kl[x] + self.kc) * self.dmass[:, None])
            self.lbl[x] = (up, dn)                                     # monochromatic profiles
        self.g, self.cp = float(self.c["g"]), float(self.c["cp"])

    def lbl_profiles(self, x, tau_extra=None):
        """Monochromatic up/down profiles; ``tau_extra`` (nlay, nnu) is an
        absorption optical depth added to every layer (clouds)."""
        if tau_extra is None:
            return self.lbl[x]
        return L.rt(self.piB, self.piBs, (self.kl[x] + self.kc) * self.dmass[:, None] + tau_extra)

    def lbl_bands(self, x, edges, profiles=None):
        up, dn = self.lbl[x] if profiles is None else profiles
        toa = np.array([up[0, self.m(edges, b)].sum() for b in range(len(edges) - 1)])
        sfc = np.array([dn[-1, self.m(edges, b)].sum() for b in range(len(edges) - 1)])
        net = up.sum(1) - dn.sum(1)
        return toa, sfc, net

    def m(self, edges, b):
        return (self.nu >= edges[b]) & (self.nu < edges[b + 1])

    def kg(self, x, edges, gq):
        g_nodes, w = gq[0], gq[1]
        rule = gq[2] if len(gq) > 2 else None
        if rule is None:
            return L.exact_kg(self.kl[x], self.nu, edges, g_nodes)
        kap = self.kl[x]
        cw = np.concatenate(([0.0], np.cumsum(w)))
        u = L.lc.D_CORK * self.c["p_mid"] / self.g                        # (nlay,)
        out = np.zeros((kap.shape[0], len(edges) - 1, len(w)))
        for b in range(len(edges) - 1):
            s = np.sort(kap[:, self.m(edges, b)], axis=1)
            n = s.shape[1]
            lo = np.rint(cw[:-1] * n).astype(int)
            hi = np.maximum(np.rint(cw[1:] * n).astype(int), lo + 1)
            for j in range(len(w)):
                seg = s[:, lo[j]:hi[j]]
                if rule == "m":
                    out[:, b, j] = seg.mean(1)
                elif rule == "l":
                    out[:, b, j] = np.exp(np.log(np.maximum(seg, 1e-30)).mean(1))
                else:
                    tr = np.exp(-seg * u[:, None]).mean(1)
                    out[:, b, j] = -np.log(np.maximum(tr, 1e-300)) / u
        return out

    def ck(self, x, edges, gq, tau_extra=None):
        """``tau_extra`` (nlay, nband): a band-grey absorption optical depth
        added to every g-point (clouds, as CORK adds them)."""
        g_nodes, w = gq[0], gq[1]
        nb, ng = len(edges) - 1, len(g_nodes)
        kg = self.kg(x, edges, gq) + L.band_mean(self.kc, self.nu, edges)[:, :, None]
        nlay = kg.shape[0]
        if PLANCK == "uniform":
            Bl = np.stack([self.piB[:, self.m(edges, b)].sum(1) for b in range(nb)], axis=1)
            Bs = np.array([self.piBs[self.m(edges, b)].sum() for b in range(nb)])
            sl, ss = np.repeat(Bl, ng, axis=1), np.repeat(Bs, ng)
        else:
            cw = np.concatenate(([0.0], np.cumsum(w)))
            iref = int(np.argmin(np.abs(self.c["p_mid"] - 5e4)))
            sl = np.zeros((nlay, nb, ng))
            ss = np.zeros((nb, ng))
            for b in range(nb):
                mb = self.m(edges, b)
                kb = self.kl[x][:, mb]
                n = int(mb.sum())
                lo = np.rint(cw[:-1] * n).astype(int)
                hi = np.maximum(np.rint(cw[1:] * n).astype(int), lo + 1)
                o_ref = np.argsort(kb[iref])
                for i in range(nlay):
                    o = np.argsort(kb[i]) if PLANCK == "own" else o_ref
                    cs = np.concatenate(([0.0], np.cumsum(self.piB[i, mb][o])))
                    sl[i, b] = (cs[hi] - cs[lo]) / w
                o = np.argsort(kb[-1]) if PLANCK == "own" else o_ref
                cs = np.concatenate(([0.0], np.cumsum(self.piBs[mb][o])))
                ss[b] = (cs[hi] - cs[lo]) / w
            sl, ss = sl.reshape(nlay, nb * ng), ss.reshape(nb * ng)
        dtau = kg * self.dmass[:, None, None]
        if tau_extra is not None:
            dtau = dtau + tau_extra[:, :, None]
        up, dn = L.rt(sl, ss, dtau.reshape(nlay, nb * ng))
        ww = np.tile(w, nb)
        toa = (up[0] * ww).reshape(nb, ng).sum(1)
        sfc = (dn[-1] * ww).reshape(nb, ng).sum(1)
        net = up @ ww - dn @ ww
        return toa, sfc, net

    def heating(self, net):
        return self.g / self.cp * np.diff(net) / np.diff(self.c["p_lay_int"]) * 86400.0


def evaluate(cases, edges, gq):
    """Metrics for one layout, W m^-2 (heating K/day). Per column: broadband
    TOA-up and surface-down errors, Σ|per-band error| of each, 2xCO2 TOA and
    surface forcing errors, max |heating error| above 550 hPa and at 90-160 hPa."""
    out = {}
    for name, C in cases.items():
        r = {}
        res = {}
        for x in (1, 2, 4):
            lt, ls, ln = C.lbl_bands(x, edges)
            ct, cs, cn = C.ck(x, edges, gq)
            res[x] = (lt, ls, ln, ct, cs, cn)
        lt, ls, ln, ct, cs, cn = res[1]
        r["d_olr"] = ct.sum() - lt.sum()
        r["d_sfc"] = cs.sum() - ls.sum()
        r["abs_band_olr"] = np.abs(ct - lt).sum()
        r["abs_band_sfc"] = np.abs(cs - ls).sum()
        lt2, ls2, _, ct2, cs2, _ = res[2]
        r["F2x_toa_lbl"] = lt.sum() - lt2.sum()
        r["d_F2x_toa"] = (ct.sum() - ct2.sum()) - r["F2x_toa_lbl"]
        r["d_F2x_sfc"] = (cs2.sum() - cs.sum()) - (ls2.sum() - ls.sum())
        lt4, ls4, _, ct4, cs4, _ = res[4]
        r["F4x_toa_lbl"] = lt.sum() - lt4.sum()
        r["d_F4x_toa"] = (ct.sum() - ct4.sum()) - r["F4x_toa_lbl"]
        dq = C.heating(cn) - C.heating(ln)
        p = C.c["p_mid"]
        r["dq_max_upper"] = float(np.abs(dq[p < 55000]).max())
        r["dq_max_90_160"] = float(np.abs(dq[(p > 8000) & (p < 17000)]).max())
        r["band_olr"] = (ct - lt).round(3).tolist()
        r["band_sfc"] = (cs - ls).round(3).tolist()
        out[name] = r
    return out


def table_fluxes(C, path, x=1, tau_extra=None, recipe=None):
    """A built table's per-band TOA-up and surface-down fluxes and net-flux
    profile on case ``C``'s layers, at ``x`` times its CO2; ``tau_extra``
    (nlay, nband) is a band-grey optical depth added to every g-point."""
    recipe = recipe or lc.apply_overrides(load(str(L.RECIPE_PATH)))
    c = dict(C.c, co2_vmr=np.asarray(C.c["co2_vmr"]) * x)
    k, w, f_lay, f_sfc, edges = L.table_kg(path, c, recipe)
    nlay, nb, ng = k.shape
    sig_l = L.SIGMA * c["T_mid"] ** 4
    sig_s = L.SIGMA * float(c["Ts"]) ** 4
    dtau = k * C.dmass[:, None, None]
    if tau_extra is not None:
        dtau = dtau + tau_extra[:, :, None]
    up, dn = L.rt(np.repeat(f_lay * sig_l[:, None], ng, axis=1), np.repeat(f_sfc * sig_s, ng),
                  dtau.reshape(nlay, nb * ng))
    ww = np.asarray(w, float).reshape(-1)
    return ((up[0] * ww).reshape(nb, ng).sum(1), (dn[-1] * ww).reshape(nb, ng).sum(1),
            up @ ww - dn @ ww, list(edges))


def evaluate_table(cases, path):
    """``evaluate``'s metrics for a built table, read through climt's own
    interpolators (``earth_kfit_ladder.table_kg``: k, continuum, the table's
    Planck fraction) at 1x, 2x and 4x the column's CO2, on the same layers and
    two-stream as the line-by-line reference. Also returns per-band errors and
    the heating-error profile."""
    recipe = lc.apply_overrides(load(str(L.RECIPE_PATH)))
    out = {}
    for name, C in cases.items():
        res = {}
        for x in (1, 2, 4):
            ct, cs, cn, edges = table_fluxes(C, path, x, recipe=recipe)
            lt, ls, ln = C.lbl_bands(x, edges)
            res[x] = (lt, ls, ln, ct, cs, cn)
        lt, ls, ln, ct, cs, cn = res[1]
        r = dict(d_olr=ct.sum() - lt.sum(), d_sfc=cs.sum() - ls.sum(),
                 abs_band_olr=np.abs(ct - lt).sum(), abs_band_sfc=np.abs(cs - ls).sum())
        for x in (2, 4):
            ltx, lsx, _, ctx, csx, _ = res[x]
            r[f"F{x}x_toa_lbl"] = lt.sum() - ltx.sum()
            r[f"d_F{x}x_toa"] = (ct.sum() - ctx.sum()) - r[f"F{x}x_toa_lbl"]
            r[f"F{x}x_sfc_lbl"] = lsx.sum() - ls.sum()
            r[f"d_F{x}x_sfc"] = (csx.sum() - cs.sum()) - r[f"F{x}x_sfc_lbl"]
        dq = C.heating(cn) - C.heating(ln)
        p = C.c["p_mid"]
        r["dq_max_upper"] = float(np.abs(dq[p < 55000]).max())
        r["dq_max_90_160"] = float(np.abs(dq[(p > 8000) & (p < 17000)]).max())
        r["dq_max_below_550"] = float(np.abs(dq[p >= 55000]).max())
        r["band_edges"] = [float(e) for e in edges]
        r["band_olr"] = (ct - lt).round(3).tolist()
        r["band_sfc"] = (cs - ls).round(3).tolist()
        r["dq_profile"] = [[float(a), float(b)] for a, b in zip(p / 100.0, dq)]
        out[name] = {k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in r.items()}
    return out


def score(ev):
    """One number to rank layouts: broadband errors, per-band cancellation and
    2xCO2 forcing on both columns, all in W m^-2."""
    s = 0.0
    for r in ev.values():
        s += abs(r["d_olr"]) + abs(r["d_sfc"]) + 0.5 * (r["abs_band_olr"] + r["abs_band_sfc"]) \
            + 2.0 * (abs(r["d_F2x_toa"]) + abs(r["d_F2x_sfc"]))
    return s


def greedy(cases, quads, base=BASE, stop=5, log=None):
    """For each quadrature, merge from ``base`` the adjacent pair whose merge
    raises the score least, down to ``stop`` bands; return every layout visited."""
    rows = []
    for qn in quads:
        gq = quad(qn)
        edges = list(base)
        while True:
            ev = evaluate(cases, edges, gq)
            rows.append(dict(quad=qn, ngpt=len(gq[0]), nband=len(edges) - 1, edges=list(edges),
                             score=score(ev), ev=ev))
            r, m = ev["earth_rce"], ev["earth_mls"]
            print(f"{qn:9s} {len(edges) - 1:2d} bands x {len(gq[0])} = {(len(edges) - 1) * len(gq[0]):3d}  "
                  f"score {score(ev):6.2f}  RCE {r['d_olr']:+.2f}/{r['d_sfc']:+.2f} F2x {r['d_F2x_toa']:+.2f}  "
                  f"MLS {m['d_olr']:+.2f}/{m['d_sfc']:+.2f} F2x {m['d_F2x_toa']:+.2f}  "
                  f"|band| {r['abs_band_olr']:.2f} {m['abs_band_olr']:.2f}", flush=True)
            if len(edges) - 1 <= stop:
                break
            best = None
            for i in range(1, len(edges) - 1):
                e2 = edges[:i] + edges[i + 1:]
                s = score(evaluate(cases, e2, gq))
                if best is None or s < best[0]:
                    best = (s, e2)
            edges = best[1]
    if log:
        with open(log, "w") as f:
            json.dump(rows, f)
    return rows


def refine(cases, qn, edges, base=BASE, max_iter=8, log=None):
    """Swap search at fixed band count: replace one interior edge by one unused
    ``base`` edge while the score falls; return the final layout and its metrics."""
    gq = quad(qn)
    edges = list(edges)
    best = score(evaluate(cases, edges, gq))
    print(f"{qn} {len(edges) - 1} bands start score {best:.2f} {edges}", flush=True)
    for it in range(max_iter):
        improved = None
        for i in range(1, len(edges) - 1):
            for e in base:
                if e in edges:
                    continue
                e2 = sorted(edges[:i] + edges[i + 1:] + [e])
                sc = score(evaluate(cases, e2, gq))
                if sc < best - 1e-3 and (improved is None or sc < improved[0]):
                    improved = (sc, e2)
        if improved is None:
            break
        best, edges = improved
        print(f"  iter {it + 1}: score {best:.2f} {edges}", flush=True)
    ev = evaluate(cases, edges, gq)
    row = dict(quad=qn, ngpt=len(gq[0]), nband=len(edges) - 1, edges=edges, score=best, ev=ev)
    r, m = ev["earth_rce"], ev["earth_mls"]
    print(f"FINAL {qn:9s} {len(edges) - 1:2d} x {len(gq[0])} = {(len(edges) - 1) * len(gq[0]):3d} "
          f"score {best:.2f} RCE {r['d_olr']:+.2f}/{r['d_sfc']:+.2f} F2x {r['d_F2x_toa']:+.2f}/{r['d_F2x_sfc']:+.2f} "
          f"MLS {m['d_olr']:+.2f}/{m['d_sfc']:+.2f} F2x {m['d_F2x_toa']:+.2f}/{m['d_F2x_sfc']:+.2f} "
          f"|band| {r['abs_band_olr']:.2f} {r['abs_band_sfc']:.2f} {m['abs_band_olr']:.2f} {m['abs_band_sfc']:.2f} "
          f"dq90-160 {r['dq_max_90_160']:.3f} {m['dq_max_90_160']:.3f}", flush=True)
    if log:
        with open(log, "w") as f:
            json.dump(row, f)
    return row


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("greedy")
    g.add_argument("--quad", nargs="+", default=["gl4"])
    g.add_argument("--stop", type=int, default=5)
    g.add_argument("--tag", default="")
    e = sub.add_parser("eval")
    e.add_argument("--edges", required=True, help="comma-separated cm^-1")
    e.add_argument("--quad", nargs="+", default=["gl8"])
    r = sub.add_parser("refine")
    r.add_argument("--quad", required=True)
    r.add_argument("--nband", type=int, required=True)
    r.add_argument("--from-log", required=True, help="greedy json to start from")
    ap.add_argument("--planck", choices=("uniform", "own", "ref"), default="uniform")
    t = sub.add_parser("table")
    t.add_argument("--table", action="append", required=True, metavar="LABEL=PATH")
    a = ap.parse_args()
    global PLANCK
    PLANCK = a.planck
    cases = {c: Case(c) for c in CASES}
    if a.cmd == "greedy":
        L.OUT.mkdir(parents=True, exist_ok=True)
        greedy(cases, a.quad, stop=a.stop,
               log=L.OUT / f"screen_greedy{'_' + a.tag if a.tag else ''}.json")
    elif a.cmd == "table":
        allr = {}
        for spec in a.table:
            lab, path = spec.split("=", 1)
            ev = evaluate_table(cases, path)
            allr[lab] = ev
            for cn, r in ev.items():
                print(f"{lab:10s} {cn:9s} OLR {r['d_olr']:+.2f} sfc {r['d_sfc']:+.2f}  "
                      f"|band| {r['abs_band_olr']:.2f}/{r['abs_band_sfc']:.2f}  "
                      f"F2x {r['F2x_toa_lbl']:.2f}{r['d_F2x_toa']:+.2f} sfc {r['d_F2x_sfc']:+.2f}  "
                      f"F4x {r['F4x_toa_lbl']:.2f}{r['d_F4x_toa']:+.2f}  "
                      f"dq up {r['dq_max_upper']:.3f} 90-160 {r['dq_max_90_160']:.3f} "
                      f"low {r['dq_max_below_550']:.3f}", flush=True)
                print("            bands  " + " ".join(f"{e:g}" for e in r["band_edges"]))
                print("            d OLR  " + " ".join(f"{v:+.2f}" for v in r["band_olr"]))
                print("            d sfc  " + " ".join(f"{v:+.2f}" for v in r["band_sfc"]))
        with open(L.OUT / "small_tables_eval.json", "w") as f:
            json.dump(allr, f)
    elif a.cmd == "refine":
        rows = json.load(open(a.from_log))
        start = [x for x in rows if x["quad"] == a.quad and x["nband"] == a.nband][0]["edges"]
        refine(cases, a.quad, start, log=L.OUT / f"screen_refine_{a.quad}_{a.nband}.json")
    else:
        edges = [float(v) for v in a.edges.split(",")]
        for qn in a.quad:
            ev = evaluate(cases, edges, quad(qn))
            print(qn, f"score {score(ev):.2f}")
            for cn, r in ev.items():
                print(" ", cn, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main()
