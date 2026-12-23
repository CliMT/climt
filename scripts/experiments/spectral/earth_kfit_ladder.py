"""Why is the Earth CORK LW table too opaque? A ladder of correlated-k nulls (climt-dev).

Every rung runs on the line-by-line reference's own layers (``lbl_column.py``:
interfaces [0, midpoints of p_mid, p_s], isothermal layers at T_mid, D = 1.66,
surface emissivity 1), so a difference between two rungs is due to the one
thing that changes between them, never to the layer geometry or the solver:

    LBL   F = Σ_ν π B_ν · (two-stream with τ_ν per layer)            the truth
    R1    exact-state k(g): per layer, κ(ν) = κ_lines + κ_cont sorted in each
          band, read at 64 Gauss-Legendre g; RT per g with the band's exact
          Planck (B_ν integrated over the band)          -> correlation error only
    R2    as R1 with 8 g                                  -> + 8-point quadrature
    R3    as R2 with the continuum band-grey: κ_lines sorted, plus the band
          mean of κ_cont at every g (the table's decoupling)   -> + decoupling
    R4    the table: k(g) and the continuum interpolated by climt's own
          ``interpolate_k`` / ``interpolate_continuum`` at each layer's
          (T, p, X_H2O, X_CO2), Planck fraction linear in T on the table's T
          grid (the runtime's ``planck_sources_kernel``)      -> + table grid
    R4p   R4 with the exact band Planck fraction at each layer T
                                                   -> R4 − R4p = Planck interpolation

κ_lines(ν) = Σ_g q_g k_g(ν; T, p, f_g) and κ_cont(ν) = q_H2O · max(k_self ρ_H2O +
k_for (1 − f_H2O), 0): ``lbl_column.LayerKappa``'s two parts, cached per case in
``--cache`` (one npz per case; ~8 MB). The cache is checked against the saved
LBL fluxes (``--lbl-dir``/lbl_<case>.npz) before any rung is reported.

Output: ``<out>/ladder_<case>[_<tag>].csv`` per band and broadband, TOA up and
surface down, each rung minus LBL, W m^-2.

Usage:
    python scripts/experiments/spectral/earth_kfit_ladder.py --case earth_rce \
        --table PATH [--table-label NAME] [--cache DIR] [--lbl-dir DIR]
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO))
import lbl_column as lc  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402
from scripts.spectral.data import continua  # noqa: E402
from scripts.spectral.data.kappa import mass_fractions  # noqa: E402

RECIPE = "earth_high_res_lw"
RECIPE_PATH = HERE / "kfit_recipes" / f"{RECIPE}.toml"   # not shipped: not in recipes/cork
MAIN = Path("/Users/joymonteiro/github/climt")
LBL_DIR = MAIN / ".worktrees" / "unified-spectral" / "debug_data" / "spectral" / "task10"
CACHE = REPO / "spectral_build" / "kfit_ladder"
OUT = REPO / "debug_data" / "spectral" / "kfit"
SIGMA = 5.670374419e-8


def builder_nu():
    """The builder's wavenumber grid (``cork.build.nu_grid``: np.arange). Its
    values differ from lbl_column's nu0 + dnu·i by ~1e-12 cm^-1, which puts each
    band-edge sample in the lower band; masks must use it to bin as the table
    does (one sample moves the top g-point's k by up to 13% in 700-800 cm^-1)."""
    from scripts.spectral.cork.build import nu_grid
    return nu_grid(lc.NU_MIN, lc.NU_MAX, lc.DNU)


# ---------------------------------------------------------------------------
# column and exact kappa
# ---------------------------------------------------------------------------

def column(case, lbl_dir=LBL_DIR):
    c = dict(np.load(Path(lbl_dir) / f"columns_{case}.npz"))
    o = np.argsort(c["p_mid"])
    for k in ("p_mid", "T_mid", "q", "co2_vmr"):
        c[k] = np.asarray(c[k])[o]
    p_mid = c["p_mid"]
    c["p_lay_int"] = np.concatenate(([0.0], (p_mid[1:] + p_mid[:-1]) / 2, [float(c["ps"])]))
    return c


def layer_states(recipe, c):
    vm = lc.layer_vmrs(recipe, c, "cork")
    return [(float(T), float(p), v) for T, p, v in zip(c["T_mid"], c["p_mid"], vm)]


def exact_kappa(case, lbl_dir=LBL_DIR, cache=CACHE):
    """(nu, kl, kc): per-layer κ_lines and κ_cont, (nlay, nnu) m^2/kg-air, TOA first."""
    cache = Path(cache)
    path = cache / f"kappa_{case}.npz"
    if path.exists():
        d = np.load(path)
        assert np.allclose(d["nu"], builder_nu(), atol=1e-9)
        return builder_nu(), d["kl"], d["kc"]
    recipe = lc.apply_overrides(load(str(RECIPE_PATH)))
    c = column(case, lbl_dir)
    n = int(round((lc.NU_MAX - lc.NU_MIN) / lc.DNU)) + 1
    lk = lc.LayerKappa(recipe, lc.NU_MIN, lc.DNU, n, cia=False)
    assert lk.mtckd
    st = layer_states(recipe, c)
    kl = np.zeros((len(st), n))
    kc = np.zeros((len(st), n))
    t0 = time.time()
    for i, (T, p, v) in enumerate(st):
        q = mass_fractions(v, recipe.background_gas)
        for g in lk.settings:
            kl[i] += q[g] * lk.line_k(g, T, p, float(v[g]))
        f = float(v["H2O"])
        rho = f * p / (continua.K_BOLTZ * T) * continua.M_H2O * 1e-3 / continua.N_A
        k = continua.mtckd_self_k(lk.nu, T) * rho + continua.mtckd_foreign_k(lk.nu, p, T) * (1 - f)
        kc[i] = q["H2O"] * np.maximum(k, 0.0)
        print(f"  layer {i + 1}/{len(st)} ({time.time() - t0:.0f} s)", flush=True)
    cache.mkdir(parents=True, exist_ok=True)
    np.savez(path, nu=lk.nu, kl=kl, kc=kc)
    return builder_nu(), kl, kc


# ---------------------------------------------------------------------------
# radiative transfer (lbl_column.two_stream, per g instead of per nu)
# ---------------------------------------------------------------------------

def rt(src_lay, src_sfc, dtau):
    """Two-stream for columns of 'spectral points'. src_lay (nlay, m) πB-like
    layer source (W m^-2 per point), src_sfc (m,), dtau (nlay, m). Returns up, dn
    (nlay+1, m), TOA first."""
    tr = np.exp(-lc.D_CORK * dtau)
    nlay, m = dtau.shape
    up = np.zeros((nlay + 1, m))
    dn = np.zeros((nlay + 1, m))
    for k in range(nlay):
        dn[k + 1] = src_lay[k] + (dn[k] - src_lay[k]) * tr[k]
    up[nlay] = src_sfc
    for k in range(nlay - 1, -1, -1):
        up[k] = src_lay[k] + (up[k + 1] - src_lay[k]) * tr[k]
    return up, dn


def band_planck(nu, T, edges):
    """π ∫_band B_ν dν (W m^-2) per layer temperature: (nT, nband), the LBL's Planck."""
    piB = np.pi * lc.planck(nu, T) * lc.DNU
    out = np.zeros((piB.shape[0], len(edges) - 1))
    for b in range(len(edges) - 1):
        m = (nu >= edges[b]) & (nu < edges[b + 1])
        out[:, b] = piB[:, m].sum(axis=1)
    return out


def ck_fluxes(k_g, w, src_lay_b, src_sfc_b, dmass):
    """Band TOA up and surface down from k(g). k_g (nlay, nband, ngpt) m^2/kg,
    w (ngpt,), src (nlay, nband) / (nband,), dmass (nlay,) kg m^-2."""
    nlay, nb, ng = k_g.shape
    dtau = (k_g * dmass[:, None, None]).reshape(nlay, nb * ng)
    sl = np.repeat(src_lay_b, ng, axis=1)
    ss = np.repeat(src_sfc_b, ng)
    up, dn = rt(sl, ss, dtau)
    ww = np.tile(w, nb)
    toa = (up[0] * ww).reshape(nb, ng).sum(1)
    sfc = (dn[-1] * ww).reshape(nb, ng).sum(1)
    return toa, sfc


def gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1), 0.5 * w


def exact_kg(kap, nu, edges, g_nodes):
    """k at g_nodes of the sorted κ in each band, the builder's rule
    (``k_distribution.kappa_to_k_coeffs``). kap (nlay, nnu) -> (nlay, nband, ng)."""
    out = np.zeros((kap.shape[0], len(edges) - 1, len(g_nodes)))
    for b in range(len(edges) - 1):
        m = (nu >= edges[b]) & (nu < edges[b + 1])
        s = np.sort(kap[:, m], axis=1)
        ga = (np.arange(s.shape[1]) + 0.5) / s.shape[1]
        for i in range(kap.shape[0]):
            out[i, b] = np.interp(g_nodes, ga, s[i])
    return out


def cont_per_g(kl, kc, nu, edges, w):
    """Continuum correlated with the lines: in each band, κ_cont averaged over
    the wavenumbers whose κ_lines rank falls in g-point j's interval
    [Σ_{i<j} w_i, Σ_{i<=j} w_i). (nlay, nband, ng)."""
    cw = np.concatenate(([0.0], np.cumsum(w)))
    out = np.zeros((kl.shape[0], len(edges) - 1, len(w)))
    for b in range(len(edges) - 1):
        m = (nu >= edges[b]) & (nu < edges[b + 1])
        n = int(m.sum())
        lo = np.rint(cw[:-1] * n).astype(int)
        hi = np.maximum(np.rint(cw[1:] * n).astype(int), lo + 1)
        o = np.argsort(kl[:, m], axis=1)
        cs = np.take_along_axis(kc[:, m], o, axis=1)
        for j in range(len(w)):
            out[:, b, j] = cs[:, lo[j]:hi[j]].mean(axis=1)
    return out


def band_mean(kap, nu, edges):
    out = np.zeros((kap.shape[0], len(edges) - 1))
    for b in range(len(edges) - 1):
        m = (nu >= edges[b]) & (nu < edges[b + 1])
        out[:, b] = kap[:, m].mean(axis=1)
    return out


# ---------------------------------------------------------------------------
# the table at runtime (climt's interpolators)
# ---------------------------------------------------------------------------

def table_kg(table_path, c, recipe, rule=None):
    """(k (nlay, nband, ngpt) incl. band-grey continuum, w (nband, ngpt),
    Planck fraction (nlay, nband), surface Planck fraction (nband,), edges)."""
    from climt._components.cork.optics.correlated_k import (
        interpolate_continuum, interpolate_k, load_k_table)
    t = table_path if isinstance(table_path, dict) else load_k_table(str(table_path))
    vm = lc.layer_vmrs(recipe, c, "cork")
    x = np.array([v["H2O"] for v in vm])
    co2 = np.array([v.get("CO2", 0.0) for v in vm])
    T, p = c["T_mid"], c["p_mid"]
    if rule is None:     # climt's own functions
        k = interpolate_k(t, T, p, h2o_vmr=x,
                          co2_vmr=co2 if t["k_coefficients"].ndim == 7 else None)
        cont = interpolate_continuum(t, T, p, x)
    else:                # kfit_interp: the same lookup with a rule per axis
        import kfit_interp
        k, cont = kfit_interp.interp_k(t, T, p, x, co2, rule=rule)
    k = k[0].transpose(2, 0, 1)          # (nlay, nband, ngpt)
    if cont is not None:
        k = k + cont.T[:, :, None]
    lim = t["band_wavenumber_limits"]
    edges = np.concatenate([lim[:, 0], lim[-1:, 1]]).astype(float)
    from climt._components.cork.optics.correlated_k import planck_temperature_grid
    pf = np.asarray(t["planck_fraction"], float)[:, 0, :]     # (nband, nT) uniform in g
    Tg = planck_temperature_grid(t)
    f_lay = np.array([[np.interp(Ti, Tg, pf[b]) for b in range(pf.shape[0])] for Ti in T])
    f_sfc = np.array([np.interp(float(c["Ts"]), Tg, pf[b]) for b in range(pf.shape[0])])
    return k, np.asarray(t["gpoint_weights"], float), f_lay, f_sfc, edges


def planck_log(table_path, c):
    """Band Planck flux f(T) σT⁴ interpolated as ln(f σT⁴) linear in T on the
    table's T grid (layers (nlay, nband), surface (nband,))."""
    from climt._components.cork.optics.correlated_k import load_k_table
    t = load_k_table(str(table_path))
    pf = np.asarray(t["planck_fraction"], float)[:, 0, :]
    Tg = np.asarray(t["temperature_grid"], float)
    lf = np.log(np.maximum(pf * SIGMA * Tg ** 4, 1e-300))
    lay = np.exp(np.array([[np.interp(T, Tg, lf[b]) for b in range(lf.shape[0])]
                           for T in c["T_mid"]]))
    sfc = np.exp(np.array([np.interp(float(c["Ts"]), Tg, lf[b]) for b in range(lf.shape[0])]))
    return lay, sfc


# ---------------------------------------------------------------------------

def lbl_bands(case, edges, lbl_dir=LBL_DIR):
    d = np.load(Path(lbl_dir) / f"lbl_{case}.npz")
    up, dn = d["lw_up"], d["lw_dn"]
    assert np.allclose(d["nu"], builder_nu(), atol=1e-9)
    nu = builder_nu()
    toa, sfc = np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    for b in range(len(edges) - 1):
        m = (nu >= edges[b]) & (nu < edges[b + 1])
        toa[b] = up[0, m].sum() * d["dnu"]
        sfc[b] = dn[-1, m].sum() * d["dnu"]
    return toa, sfc


RULES = {  # rung label -> per-axis rule for kfit_interp (k-table axes only)
    "p log-k": dict(p="log"),
    "T log-k": dict(T="log"),
    "T, p log-k": dict(T="log", p="log"),
    "CO2 lin-k": dict(c="lin"),
}


def ladder(case, tables, lbl_dir=LBL_DIR, cache=CACHE, ngpt=8, rules=False, edges=None):
    """``edges``: the band layout of the exact-state rungs (default: the recipe's);
    every table must have it."""
    recipe = lc.apply_overrides(load(str(RECIPE_PATH)))
    c = column(case, lbl_dir)
    nu, kl, kc = exact_kappa(case, lbl_dir, cache)
    dmass = np.diff(c["p_lay_int"]) / float(c["g"])
    edges = np.asarray(recipe.band_edges if edges is None else edges, float)
    lt, ls = lbl_bands(case, edges, lbl_dir)

    # cache check: monochromatic RT on the cached κ reproduces the saved LBL
    up, dn = rt(np.pi * lc.planck(nu, c["T_mid"]) * lc.DNU,
                np.pi * lc.planck(nu, float(c["Ts"]))[0] * lc.DNU, (kl + kc) * dmass[:, None])
    assert abs(up[0].sum() - lt.sum()) < 0.01 and abs(dn[-1].sum() - ls.sum()) < 0.01, \
        (up[0].sum(), lt.sum(), dn[-1].sum(), ls.sum())

    Bl = band_planck(nu, c["T_mid"], edges)
    Bs = band_planck(nu, np.array([float(c["Ts"])]), edges)[0]
    rows = {"LBL": (lt, ls)}
    g64, w64 = gl(64)
    g8, w8 = gl(ngpt)
    rows["R1 exact k, coupled, 64 g"] = ck_fluxes(exact_kg(kl + kc, nu, edges, g64), w64, Bl, Bs, dmass)
    rows[f"R2 exact k, coupled, {ngpt} g"] = ck_fluxes(exact_kg(kl + kc, nu, edges, g8), w8, Bl, Bs, dmass)
    kcb = band_mean(kc, nu, edges)
    rows[f"R3 exact k, decoupled, {ngpt} g"] = ck_fluxes(
        exact_kg(kl, nu, edges, g8) + kcb[:, :, None], w8, Bl, Bs, dmass)
    rows[f"R3c exact k, continuum per g, {ngpt} g"] = ck_fluxes(
        exact_kg(kl, nu, edges, g8) + cont_per_g(kl, kc, nu, edges, w8), w8, Bl, Bs, dmass)
    rows["R3b exact k, decoupled, 64 g"] = ck_fluxes(
        exact_kg(kl, nu, edges, g64) + kcb[:, :, None], w64, Bl, Bs, dmass)
    sig_l = SIGMA * c["T_mid"] ** 4
    sig_s = SIGMA * float(c["Ts"]) ** 4
    for label, path in tables.items():
        k, w, f_lay, f_sfc, te = table_kg(path, c, recipe)
        assert np.allclose(te, edges), (te, edges)
        rows[f"R4 table {label}"] = ck_fluxes(k, w[0], f_lay * sig_l[:, None], f_sfc * sig_s, dmass)
        rows[f"R4p table {label}, exact Planck"] = ck_fluxes(k, w[0], Bl, Bs, dmass)
        if rules:
            for rl, r in RULES.items():
                k, w, *_ = table_kg(path, c, recipe, rule=r)
                rows[f"R4p table {label}, exact Planck, {rl}"] = ck_fluxes(k, w[0], Bl, Bs, dmass)
            k, w, *_ = table_kg(path, c, recipe, rule=RULES["T, p log-k"])
            rows[f"R5 table {label}, T, p log-k, table Planck"] = ck_fluxes(
                k, w[0], f_lay * sig_l[:, None], f_sfc * sig_s, dmass)
            pl, ps_ = planck_log(path, c)
            rows[f"R5 table {label}, T, p log-k, ln(band Planck) in T"] = ck_fluxes(
                k, w[0], pl, ps_, dmass)
    out = []
    for name, (toa, sfc) in rows.items():
        for b in range(len(edges) - 1):
            out.append(dict(case=case, rung=name, band=b + 1, nu_lo=edges[b], nu_hi=edges[b + 1],
                            toa_up=toa[b], sfc_dn=sfc[b],
                            d_toa=toa[b] - lt[b], d_sfc=sfc[b] - ls[b]))
        out.append(dict(case=case, rung=name, band=0, nu_lo=edges[0], nu_hi=edges[-1],
                        toa_up=toa.sum(), sfc_dn=sfc.sum(),
                        d_toa=toa.sum() - lt.sum(), d_sfc=sfc.sum() - ls.sum()))
    return pd.DataFrame(out)


def show(df):
    tot = df[df.band == 0].set_index("rung")[["toa_up", "d_toa", "sfc_dn", "d_sfc"]]
    print(tot.round(2).to_string())
    piv = df[df.band > 0].pivot_table(index=["nu_lo", "nu_hi"], columns="rung", values="d_toa",
                                      sort=False)
    print("TOA up, rung minus LBL, per band:")
    print(piv.drop(columns="LBL").round(2).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    ap.add_argument("--table", nargs="*", default=[], metavar="LABEL=PATH")
    ap.add_argument("--ngpt", type=int, default=8)
    ap.add_argument("--lbl-dir", default=str(LBL_DIR))
    ap.add_argument("--cache", default=str(CACHE))
    ap.add_argument("--out", default=str(OUT))
    ap.add_argument("--tag", default="")
    ap.add_argument("--rules", action="store_true", help="also the per-axis interpolation rules")
    ap.add_argument("--edges-from", default=None, metavar="LABEL",
                    help="band layout from this table (e.g. the 14-band old and rebuilt tables)")
    a = ap.parse_args()
    tables = dict(t.split("=", 1) for t in a.table)
    edges = None
    if a.edges_from:
        from climt._components.cork.optics.correlated_k import load_k_table
        lim = np.asarray(load_k_table(tables[a.edges_from])["band_wavenumber_limits"], float)
        edges = np.concatenate([lim[:, 0], lim[-1:, 1]])
    df = ladder(a.case, tables, a.lbl_dir, a.cache, a.ngpt, a.rules, edges)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    df.to_csv(Path(a.out) / f"ladder_{a.case}{'_' + a.tag if a.tag else ''}.csv", index=False)
    show(df)
