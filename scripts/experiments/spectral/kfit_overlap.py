"""How to add O3, CH4 and N2O to the H2O + CO2 g-points: rules against line-by-line (climt-dev).

Exact layer state (no table, no interpolation), as kfit_screen.py: in each band,
the H2O + CO2 line κ of every layer is sorted and read at the quadrature's
nodes g_j (the builder's rule), the H2O continuum is added band-grey, every
g-point emits the band Planck. The minor gases' κ (kfit_gases.py) are added by
one of these rules, per gas, in every band:

    s    sorted together: the nodes of sort(κ_main + Σ a κ_gas). Not a runtime
         rule (it bakes the amounts in); the floor any runtime rule is held to.
    a    same g: + Σ a k_gas(g_j), each gas's own k-distribution read at the
         same node, i.e. its strong lines assumed where H2O + CO2 are strong.
    b    + Σ a mean of κ_gas over the wavenumbers whose κ_main rank falls in
         g-point j's interval [Σ_{i<j} w_i, Σ_{i<=j} w_i). Here in each layer's
         own state (no reference H2O): rule (b)'s best case.
    bt   (b) with a transmission-matched mean at the layer's air path
         u = D p / g:  k = -ln(mean_interval exp(-a κ_gas u)) / u.
    n<m> nested: inside interval j, the gas's κ is sorted again and read at m
         Gauss-Legendre nodes; g-point (j, s) has k_main(g_j) + Σ a k_gas(j, s)
         and weight w_j v_s. m x more g-points in a band with a minor gas.
    c    the band ordered by the minor gases instead: nodes of sort(Σ a κ_gas)
         + the mean of κ_main over each of those intervals. Rule (c) of the plan.
    r    random overlap: the minor gases' k-distribution (Σ a k_gas at the same
         nodes, i.e. same g among the minors) independent of the main one:
         g-point (j, s) has k_main(g_j) + Σ a k_gas(g_s), weight w_j w_s.
    rorr r, then in each layer the n² values are sorted with their weights and
         read at the main nodes g_j (resort and rebin, SOCRATES's default
         overlap; Amundsen et al. 2017): back to n g-points per band.
    ri   r with every minor gas independent of the others too (outer product
         over all gases present: n^(1 + ngas) g-points).
    rorri  rorr gas by gas, as SOCRATES does: main with the first gas, resort
         and rebin to n, then with the next gas, and so on.
    rorrim, rorril  rorri rebinning by the weighted arithmetic (m) or geometric
         (l) mean of k over each main g-interval instead of reading at g_j.
    ri<q>  ri with the minor gases on their own quadrature q (e.g. ri_split1+1:
         2 nodes, one on g < 0.9 and one on the tail).

Optical depth is Δτ = k Δm with Δm the layer's air mass. Errors are against the
monochromatic line-by-line column with the same gases at the same amounts.

    PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_overlap.py \
        --layout small42=split2+1:10,250,420,500,630,700,750,800,980,1080,1250,1320,1400,2000,3250
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import earth_kfit_ladder as L  # noqa: E402
import kfit_gases as KG  # noqa: E402
import kfit_screen as S  # noqa: E402

lc = L.lc
ALL = {"O3": 1, "CH4": 1, "N2O": 1}
# forcing experiments: label -> (base amounts, perturbed amounts)
FORCINGS = {
    "O3": ({"CH4": 1, "N2O": 1}, ALL),
    "CH4": ({"O3": 1, "N2O": 1}, ALL),
    "N2O": ({"O3": 1, "CH4": 1}, ALL),
    "2xCH4": (ALL, {"O3": 1, "CH4": 2, "N2O": 1}),
    "2xN2O": (ALL, {"O3": 1, "CH4": 1, "N2O": 2}),
}
RULES = ("s", "a", "b", "bt", "n2", "c", "r", "rorr", "ri", "rorri", "rorrim", "rorril")


def _nodes_of_sorted(s, g_nodes):
    """s (nlay, n) sorted rows -> (nlay, len(g_nodes)), builder's node read."""
    ga = (np.arange(s.shape[1]) + 0.5) / s.shape[1]
    return np.stack([np.interp(g_nodes, ga, row) for row in s])


def _intervals(n, w):
    cw = np.concatenate(([0.0], np.cumsum(w)))
    lo = np.rint(cw[:-1] * n).astype(int)
    hi = np.maximum(np.rint(cw[1:] * n).astype(int), lo + 1)
    return lo, hi


def _rebin(ks, wo, w, how):
    """Sorted values ks with weights wo (nlay, N) -> (nlay, len(w)): the mean of k
    over each target interval of cumulative weight, arithmetic (m) or geometric (l)."""
    tgt = np.concatenate(([0.0], np.cumsum(w)))
    hi = np.cumsum(wo, axis=1)
    lo = hi - wo
    out = np.zeros((ks.shape[0], len(w)))
    v = ks if how == "m" else np.log(np.maximum(ks, 1e-30))
    for j in range(len(w)):
        ov = np.clip(np.minimum(hi, tgt[j + 1]) - np.maximum(lo, tgt[j]), 0.0, None)
        out[:, j] = (ov * v).sum(1) / ov.sum(1)
    return out if how == "m" else np.exp(out)


def band_k(G, edges, gq, rule, amounts, band_rule=None):
    """Per band (k (nlay, n), w (n,)); ``band_rule`` {band: rule} overrides ``rule``."""
    C = G.C
    g_nodes, w = gq[0], gq[1]
    cont = L.band_mean(C.kc, C.nu, edges)
    u = lc.D_CORK * C.c["p_mid"] / C.g
    out = []
    for b in range(len(edges) - 1):
        r = (band_rule or {}).get(b, rule)
        m = C.m(edges, b)
        main = C.kl[1][:, m]
        gases = {g: a * G.kg[g][:, m] for g, a in amounts.items() if a}
        gases = {g: k for g, k in gases.items() if k.max() > 0}
        n = main.shape[1]
        lo, hi = _intervals(n, w)
        km = _nodes_of_sorted(np.sort(main, axis=1), g_nodes)
        ww = np.asarray(w, float)
        if not gases:
            k = km
        elif r == "s":
            k = _nodes_of_sorted(np.sort(main + sum(gases.values()), axis=1), g_nodes)
        elif r == "a":
            k = km + sum(_nodes_of_sorted(np.sort(kg, axis=1), g_nodes) for kg in gases.values())
        elif r in ("b", "bt") or r.startswith("n"):
            o = np.argsort(main, axis=1)
            srt = {g: np.take_along_axis(kg, o, axis=1) for g, kg in gases.items()}
            if r.startswith("n"):
                h, v = L.gl(int(r[1:]))
                k = np.zeros((main.shape[0], len(ww), len(h)))
                for j in range(len(ww)):
                    for kg in srt.values():
                        k[:, j, :] += _nodes_of_sorted(np.sort(kg[:, lo[j]:hi[j]], axis=1), h)
                    k[:, j, :] += km[:, j:j + 1]
                k = k.reshape(main.shape[0], -1)
                ww = (ww[:, None] * v[None, :]).reshape(-1)
            else:
                k = km.copy()
                for kg in srt.values():
                    for j in range(len(ww)):
                        seg = kg[:, lo[j]:hi[j]]
                        if r == "b":
                            k[:, j] += seg.mean(1)
                        else:
                            tr = np.exp(-seg * u[:, None]).mean(1)
                            k[:, j] += -np.log(np.maximum(tr, 1e-300)) / u
        elif r in ("r", "rorr"):
            kmin = sum(_nodes_of_sorted(np.sort(kg, axis=1), g_nodes) for kg in gases.values())
            kk = km[:, :, None] + kmin[:, None, :]                      # (nlay, j, s)
            wk = (ww[:, None] * ww[None, :]).reshape(-1)
            kk = kk.reshape(main.shape[0], -1)
            if r == "r":
                k, ww = kk, wk
            else:
                o = np.argsort(kk, axis=1)
                ks = np.take_along_axis(kk, o, axis=1)
                cw = np.cumsum(wk[o], axis=1) - 0.5 * wk[o]            # mid-point of each step
                k = np.stack([np.interp(g_nodes, cw[i], ks[i]) for i in range(kk.shape[0])])
        elif r.startswith("ri") or r.startswith("rorri"):
            if r.startswith("ri_"):
                gm, wm = S.quad(r[3:])[:2]
            else:
                gm, wm = g_nodes, ww
            k = km
            wk = ww
            for kg in gases.values():
                kn = _nodes_of_sorted(np.sort(kg, axis=1), gm)
                kk = (k[:, :, None] + kn[:, None, :]).reshape(main.shape[0], -1)
                wk = (wk[:, None] * np.asarray(wm)[None, :]).reshape(-1)
                if r.startswith("rorri"):
                    o = np.argsort(kk, axis=1)
                    ks = np.take_along_axis(kk, o, axis=1)
                    wo = wk[o]
                    if r == "rorri":
                        cw = np.cumsum(wo, axis=1) - 0.5 * wo
                        kk = np.stack([np.interp(g_nodes, cw[i], ks[i])
                                       for i in range(kk.shape[0])])
                    else:
                        kk = _rebin(ks, wo, ww, r[-1])
                    wk = ww
                k = kk
            ww = wk
        elif r == "c":
            key = sum(gases.values())
            o = np.argsort(key, axis=1)
            ms = np.take_along_axis(main, o, axis=1)
            k = _nodes_of_sorted(np.sort(key, axis=1), g_nodes)
            for j in range(len(ww)):
                k[:, j] += ms[:, lo[j]:hi[j]].mean(1)
        else:
            raise ValueError(r)
        out.append((k + cont[:, b:b + 1], ww))
    return out


def ck_fluxes(G, edges, terms, tau_extra=None):
    """Per-band TOA up, surface down, net profile for band_k's terms;
    ``tau_extra`` (nlay, nband): a band-grey optical depth on every g-point."""
    C = G.C
    Bl = np.stack([C.piB[:, C.m(edges, b)].sum(1) for b in range(len(edges) - 1)], axis=1)
    Bs = np.array([C.piBs[C.m(edges, b)].sum() for b in range(len(edges) - 1)])
    k = np.concatenate([t[0] for t in terms], axis=1)
    w = np.concatenate([t[1] for t in terms])
    band = np.concatenate([np.full(t[0].shape[1], b) for b, t in enumerate(terms)])
    dtau = k * C.dmass[:, None]
    if tau_extra is not None:
        dtau = dtau + tau_extra[:, band]
    up, dn = L.rt(Bl[:, band], Bs[band], dtau)
    nb = len(terms)
    toa = np.bincount(band, up[0] * w, nb)
    sfc = np.bincount(band, dn[-1] * w, nb)
    return toa, sfc, up @ w - dn @ w


def lbl_fluxes(G, edges, amounts):
    up, dn = G.lbl(amounts)
    return G.C.lbl_bands(1, edges, (up, dn))


def evaluate(G, edges, gq, rule, band_rule=None):
    cache = {}

    def both(amounts):
        key = json.dumps(amounts, sort_keys=True)
        if key not in cache:
            cache[key] = (ck_fluxes(G, edges, band_k(G, edges, gq, rule, amounts, band_rule)),
                          lbl_fluxes(G, edges, amounts))
        return cache[key]

    (ct, cs, cn), (lt, ls, ln) = both(ALL)
    r = dict(d_olr=ct.sum() - lt.sum(), d_sfc=cs.sum() - ls.sum(),
             band_olr=(ct - lt).round(3).tolist(), band_sfc=(cs - ls).round(3).tolist())
    dq = G.C.heating(cn) - G.C.heating(ln)
    p = G.C.c["p_mid"]
    r["dq_max_upper"] = float(np.abs(dq[p < 55000]).max())
    r["dq_max_lower"] = float(np.abs(dq[p >= 55000]).max())
    for lab, (a0, a1) in FORCINGS.items():
        (c0, s0, _), (l0, m0, _) = both(a0)
        (c1, s1, _), (l1, m1, _) = both(a1)
        r[f"F_{lab}_lbl"] = float(l0.sum() - l1.sum())
        r[f"dF_{lab}"] = float((c0.sum() - c1.sum()) - (l0.sum() - l1.sum()))
        r[f"dFs_{lab}"] = float((s1.sum() - s0.sum()) - (m1.sum() - m0.sum()))
        r[f"band_dF_{lab}"] = ((c0 - c1) - (l0 - l1)).round(3).tolist()
    return {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}


OVERCAST = ("low_liquid", "thin_cirrus", "deep_overcast")


def cloudy(G, edges, gq, rule, spectra, names=OVERCAST):
    """Overcast clouds (kfit_clouds.CLOUDS) with all three gases: cloudy flux
    errors and the cloud radiative effect error, against line-by-line with the
    clouds' monochromatic absorption."""
    import kfit_clouds as KC
    C = G.C
    terms = band_k(G, edges, gq, rule, ALL)
    clear = ck_fluxes(G, edges, terms)
    up, dn = G.lbl(ALL)
    lbl_clear = C.lbl_bands(1, edges, (up, dn))
    out = {}
    for name in names:
        layers, f = KC.CLOUDS[name]
        assert f == 1.0
        paths = KC.cloud_paths(C, layers)
        tau_nu = sum(np.outer(paths[ph], spectra.spectrum(ph, C.nu)) for ph in paths)
        lbl_cloudy = C.lbl_bands(1, edges, L.rt(C.piB, C.piBs, (C.kl[1] + C.kc) * C.dmass[:, None]
                                                  + G.extra(ALL) + tau_nu))
        tau_b = sum(np.outer(paths[ph], spectra.band(ph, np.asarray(edges, float))) for ph in paths)
        ck_cloudy = ck_fluxes(G, edges, terms, KC.scaled_band_tau(tau_b, 1.0))
        out[name] = KC.metrics(C, lbl_clear, lbl_cloudy, clear, ck_cloudy)
    return out


def parse_layout(spec):
    lab, rest = spec.split("=", 1)
    q, e = rest.split(":", 1)
    return lab, q, [float(x) for x in e.split(",")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--layout", action="append", required=True, help="LABEL=QUAD:EDGES")
    ap.add_argument("--rules", default=",".join(RULES))
    ap.add_argument("--out", default=str(L.OUT / "overlap_rules.json"))
    ap.add_argument("--clouds", action="store_true", help="also the three overcast clouds")
    a = ap.parse_args()
    cases = {c: KG.GasCase(c) for c in KG.CASES}
    spectra = None
    if a.clouds:
        import kfit_clouds as KC
        spectra = KC.CloudSpectra()
    res = {}
    for spec in a.layout:
        lab, qn, edges = parse_layout(spec)
        gq = S.quad(qn)
        for rule in a.rules.split(","):
            for cname, G in cases.items():
                r = evaluate(G, edges, gq, rule)
                res[f"{lab}|{rule}|{cname}"] = dict(r, edges=edges, quad=qn)
                print(f"{lab:8s} {rule:3s} {cname:10s} OLR {r['d_olr']:+6.2f} sfc {r['d_sfc']:+6.2f}"
                      f"  dF O3 {r['dF_O3']:+5.2f} CH4 {r['dF_CH4']:+5.2f} N2O {r['dF_N2O']:+5.2f}"
                      f" 2xCH4 {r['dF_2xCH4']:+5.2f} 2xN2O {r['dF_2xN2O']:+5.2f}"
                      f"  dq {r['dq_max_upper']:.2f}/{r['dq_max_lower']:.2f}", flush=True)
                if spectra is not None:
                    cl = cloudy(G, edges, gq, rule, spectra)
                    res[f"{lab}|{rule}|{cname}"]["clouds"] = cl
                    print("      clouds: " + "  ".join(
                        f"{n} CRE err {v['d_cre_toa']:+5.2f}/{v['d_cre_sfc']:+5.2f}"
                        for n, v in cl.items()), flush=True)
    Path(a.out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
