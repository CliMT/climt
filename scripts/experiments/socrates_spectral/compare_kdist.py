"""Task 9: k-distribution comparison and diagnostics of the open items.

Subcommands
- ``transmission <recipe> --band B --gas CO2 --p PA --t K [--gf F] [--lbl]``:
  band-mean transmission T(u) = sum_i w_i exp(-k_i(p, T) u) of one gas in one
  band, ours vs the reference file, with k_i(p, T) interpolated as SOCRATES
  does (inter_pt_lookup.F90: linear in ln p and in T on each pressure's T
  row, linear in gas fraction; analytic power-law and power-quad scaling for
  reference terms that are not lookup tables). With ``--lbl`` (linepyline
  env) also the line-by-line truth from our own line data and recipe
  settings, T(u) = sum_nu W(nu) exp(-k(nu) u) / sum_nu W(nu), W = Planck
  (or stellar) weight; this tests each file against the line data it was
  fitted from.
- ``lines <recipe> --gas CO2 --band B [--source PATH]``: lines in the band's
  window [lo - cutoff, hi + cutoff] per HITRAN isotopologue and their summed
  intensity, for linepyline and an optional .par file.
- ``knockout <recipe> --column C --gas G``: flux change from setting one gas
  to zero, ours vs reference (k_eqv_scl), per band. Measures how much a gas
  contributes in each file, e.g. CH4 in GA9 LW, O2 in GA9 SW band 1.
- ``nocontinuum <recipe> --column C [--bands 5,6,7]``: writes copies of both
  files without the H2O self continuum in the chosen bands (ours: the
  H2O-H2O block 19 terms; GA9: the block 8/9 self continuum) and compares
  the fluxes with and without it. If the ours-minus-reference difference
  disappears without the self continuum, the self continuum caused it.

usage (repository root, efficiency cores, one thread; climt-dev env, or the
linepyline env for --lbl and lines):
    NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 taskpolicy -c background env PYTHONPATH=$PWD \
      conda run -n climt-dev python scripts/experiments/socrates_spectral/compare_kdist.py ...
"""
from __future__ import annotations

import argparse
import copy
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from columns import BUILT, FIGURES, FILES, column, heating_rate, socrates_fluxes  # noqa: E402

from scripts.socrates_spectral.__main__ import SHORT  # noqa: E402
from scripts.socrates_spectral.recipe import Recipe  # noqa: E402
from scripts.socrates_spectral.specfile import read_spectral_file, write_spectral_file  # noqa: E402

RECIPES = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), "socrates_spectral", "recipes")
TYPE = {v: k for k, v in SHORT.items()}
OUT = os.path.join(BUILT, "task9")


# ---------------------------------------------------------------------------
# k-terms at (p, T) as SOCRATES evaluates them
# ---------------------------------------------------------------------------

def _gas_terms(spec, band, gas):
    t = TYPE[gas.upper()] if isinstance(gas, str) else gas
    for g in spec.gas_k:
        if g.band == band and spec.gases[g.gas_index - 1] == t:
            return g
    return None


def _interp_lookup(spec, lookup, p, T):
    """inter_pt_lookup.F90 factors applied to lookup[..., n_p, n_t]."""
    lp = np.log(np.asarray(spec.lookup_p, float))
    tt = np.asarray(spec.lookup_t, float)
    x = min(max(np.log(p), lp[0]), lp[-1])
    jp = min(int(np.searchsorted(lp, x, side="right")) - 1, lp.size - 2)
    fp = (x - lp[jp]) / (lp[jp + 1] - lp[jp])
    out = 0.0
    for j, wp in ((jp, 1.0 - fp), (jp + 1, fp)):
        row = tt[j]
        tc = min(max(T, row[0]), row[-1])
        jt = min(int(np.searchsorted(row, tc, side="right")) - 1, row.size - 2)
        ft = (tc - row[jt]) / (row[jt + 1] - row[jt])
        out = out + wp * ((1.0 - ft) * lookup[:, j, jt] + ft * lookup[:, j, jt + 1])
    return out


def k_terms(spec, band, gas, p, T, gf=0.0):
    """(k_i, w_i) of ``gas`` in ``band`` at (p, T), gas fraction gf."""
    g = _gas_terms(spec, band, gas)
    if g is None:
        return None
    if g.lookup is not None:
        lk = np.asarray(g.lookup, float)
        if lk.ndim == 4:                          # (nk, n_p, n_t, n_gf)
            gfs = np.asarray(spec.gas_fractions, float)
            x = min(max(gf, gfs[0]), gfs[-1])
            j = min(int(np.searchsorted(gfs, x, side="right")) - 1, gfs.size - 2)
            f = (x - gfs[j]) / (gfs[j + 1] - gfs[j])
            k = (1 - f) * _interp_lookup(spec, lk[..., j], p, T) + f * _interp_lookup(spec, lk[..., j + 1], p, T)
        else:
            k = _interp_lookup(spec, lk, p, T)
        return np.maximum(k, 0.0), np.asarray(g.w, float)
    sp = np.asarray(g.scale_params, float)
    if g.scale_fn == 1:                           # power law
        s = (p / g.p_ref) ** sp[:, 0] * (T / g.t_ref) ** sp[:, 1]
    elif g.scale_fn == 2:                         # power law in p, quadratic in T
        d = T / g.t_ref - 1.0
        s = (p / g.p_ref) ** sp[:, 0] * (1.0 + sp[:, 1] * d + sp[:, 2] * d * d)
    else:
        raise NotImplementedError(f"scaling function {g.scale_fn}")
    return np.asarray(g.k, float) * s, np.asarray(g.w, float)


def cont_terms(spec, band, name, T):
    """(k_i, w_i) of the continuum ``name`` ("CO2-CO2") in ``band`` at T,
    linear in T on the continuum grid (inter_t_lookup), k in m5 kg-2."""
    a, b = (TYPE[x] for x in name.upper().split("-"))
    for j, (g1, g2) in enumerate(spec.continua, 1):
        if {spec.gases[g1 - 1], spec.gases[g2 - 1]} == {a, b}:
            for c in spec.cont_k:
                if c.band == band and c.cont_index == j:
                    tt = np.asarray(spec.cont_lookup_t, float).ravel()
                    lk = np.asarray(c.lookup, float)
                    k = np.array([np.interp(T, tt, row) for row in lk])
                    return np.maximum(k, 0.0), np.asarray(c.w, float)
    return None


def transmission(kw, u):
    k, w = kw
    return np.exp(-np.outer(u, k)) @ w


def lbl_transmission(recipe, gas, band, p, T, gf, u, no_chi=False, cutoff=None):
    """Line-by-line band-mean transmission from our line data with the
    recipe's settings (lines, foreign continuum, cross-sections)."""
    from scripts.socrates_spectral import build, continua, lbl, lines, sources
    from scripts.socrates_spectral import bands as bands_mod
    lg = recipe.lines[gas]
    lo, hi = bands_mod.wavelength_to_cm1(recipe.bands_m)[band - 1]
    lo, hi = min(lo, hi), max(lo, hi)
    excl = build._excluded_ranges(recipe, band, bands_mod.wavelength_to_cm1(recipe.bands_m))
    nu, keep = bands_mod.band_grid(lo, hi, lg.resolution, excl)
    cut = lg.cutoff if cutoff is None else cutoff
    ll = lines.load_lines(gas, lo - cut, hi + cut, lg.source)
    sub, frn = build._line_options(recipe, gas, band)
    k = np.zeros(nu.size)
    if ll.nu.size:
        k += lbl.absorption(nu[0], lg.resolution, nu.size, lines.adjust_lines(ll, T, p, gf),
                            cut, chi_factor=None if no_chi else lg.chi_factor,
                            subtract_cutoff=sub, T=T,
                            mask=keep)
    if frn is not None:
        k += continua.mtckd_foreign_k(nu, p, T, closure=frn == "mt_ckd_closure") * keep
    if recipe.weighting == "planck":
        w = sources.planck_weight(nu, T)
    else:
        w = sources.stellar_weight(nu, sources.read_solar_spectrum(recipe.stellar_file))
    w = w * keep
    return np.array([np.sum(w * np.exp(-k * x)) for x in u]) / np.sum(w), k[keep]


def lbl_cont_transmission(recipe, name, band, T, u):
    """Spectrally resolved band-mean transmission of a continuum at T
    (MT_CKD self or HITRAN CIA), Planck- or stellar-weighted."""
    from scripts.socrates_spectral import build, continua, sources
    from scripts.socrates_spectral import bands as bands_mod
    c = recipe.continua[name]
    cm1 = bands_mod.wavelength_to_cm1(recipe.bands_m)
    lo, hi = sorted(cm1[band - 1])
    nu, keep = bands_mod.band_grid(lo, hi, c.resolution, build._excluded_ranges(recipe, band, cm1))
    if c.source == "hitran_cia":
        g1, g2 = c.gases
        k = continua.cia_k(continua.load_cia(c.file), nu, T, build.MOLAR_WEIGHT[g1],
                           build.MOLAR_WEIGHT[g2])
    else:
        k = continua.mtckd_self_k(nu, T)
    if recipe.weighting == "planck":
        w = sources.planck_weight(nu, T)
    else:
        w = sources.stellar_weight(nu, sources.read_solar_spectrum(recipe.stellar_file))
    w = w * keep
    return np.array([np.sum(w * np.exp(-k * x)) for x in u]) / np.sum(w), k[keep]


def cmd_transmission(a):
    _, ours, ref = FILES[a.recipe]
    recipe = Recipe.load(os.path.join(RECIPES, a.recipe + ".toml"))
    so, sr = read_spectral_file(ours), read_spectral_file(ref)
    gas = a.gas.upper()
    is_cont = "-" in gas
    if is_cont:
        max_path, unit = recipe.continua[gas].max_path, "kg2 m-5"
    else:
        max_path = recipe.lines[gas].max_path if gas in recipe.lines else recipe.xsc[gas].max_path
        unit = "kg m-2"
    u = np.geomspace(max_path * 1e-8, max_path, 41)
    curves = {}
    for lab, s in (("ours", so), ("ref", sr)):
        kw = (cont_terms(s, a.band, gas, a.t) if is_cont
              else k_terms(s, a.band, gas, a.p, a.t, a.gf))
        if kw is None:
            print(f"  {lab}: no {gas} k-terms in band {a.band}")
            continue
        curves[lab] = transmission(kw, u)
        k, w = kw
        kbar = float(k @ w)
        print(f"  {lab:4s} {gas} band {a.band} at p={a.p:g} Pa T={a.t:g} K gf={a.gf}: "
              f"{k.size} terms, k-weighted mean {kbar:.3e} m2/kg, k range {k.min():.2e}-{k.max():.2e}")
    if a.lbl:
        curves["lbl"], kn = (lbl_cont_transmission(recipe, gas, a.band, a.t, u) if is_cont
                             else lbl_transmission(recipe, gas, a.band, a.p, a.t, a.gf, u,
                                                   no_chi=a.no_chi, cutoff=a.cutoff))
        print(f"  lbl  {gas} band {a.band}: {kn.size} points, k mean {kn.mean():.3e}, "
              f"median {np.median(kn):.3e}, max {kn.max():.3e} m2/kg")
    for x in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0):
        i = int(np.argmin(np.abs(u - x * max_path)))
        print(f"   u = {u[i]:9.3e} {unit}: " + "  ".join(f"{k} T={c[i]:.5f}" for k, c in curves.items()))
    if "lbl" in curves:
        for lab in ("ours", "ref"):
            if lab in curves:
                d = curves[lab] - curves["lbl"]
                i = int(np.argmax(np.abs(d)))
                print(f"   {lab} - lbl: max |dT| {abs(d[i]):.4f} at u = {u[i]:.3e} {unit}, "
                      f"RMS {np.sqrt(np.mean(d ** 2)):.4f}")
    np.savez(os.path.join(_out_dir(), f"kdist_{a.recipe}_b{a.band}_{gas}_p{a.p:g}_T{a.t:g}_gf{a.gf:g}{'_nochi' if a.no_chi else ''}{f'_cut{a.cutoff:g}' if a.cutoff else ''}.npz"),
             u=u, **curves)
    try:
        import matplotlib
    except ImportError:                       # linepyline env: curves saved, no figure
        return
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 4))
    for (lab, c), ls in zip(curves.items(), ("C0-", "C1--", "k:")):
        ax.semilogx(u, c, ls, label=lab)
    ax.set_xlabel(f"{gas} path ({unit})"); ax.set_ylabel("band-mean transmission")
    ax.set_title(f"{a.recipe} band {a.band} {gas}, p={a.p:g} Pa, T={a.t:g} K, gf={a.gf}")
    ax.grid(alpha=0.3); ax.legend()
    os.makedirs(FIGURES, exist_ok=True)
    fn = os.path.join(FIGURES, f"kdist_{a.recipe}_b{a.band}_{gas}_p{a.p:g}_T{a.t:g}_gf{a.gf:g}{'_nochi' if a.no_chi else ''}{f'_cut{a.cutoff:g}' if a.cutoff else ''}.png")
    fig.tight_layout(); fig.savefig(fn, dpi=110); plt.close(fig)
    print(f"  figure {fn}")


def _out_dir():
    d = os.path.join(OUT, "kdist")
    os.makedirs(d, exist_ok=True)
    return d


def cmd_lines(a):
    from scripts.socrates_spectral import lines
    from scripts.socrates_spectral import bands as bands_mod
    recipe = Recipe.load(os.path.join(RECIPES, a.recipe + ".toml"))
    gas = a.gas.upper()
    lg = recipe.lines[gas]
    for band in a.band:
        lo, hi = sorted(bands_mod.wavelength_to_cm1(recipe.bands_m)[band - 1])
        for src in ["linepyline"] + ([a.source] if a.source else []):
            ll = lines.load_lines(gas, lo - lg.cutoff, hi + lg.cutoff, src)
            iso = {int(i): (int(np.sum(ll.iso_id == i)), float(ll.S296[ll.iso_id == i].sum()))
                   for i in np.unique(ll.iso_id)}
            inband = (ll.nu >= lo) & (ll.nu <= hi)
            print(f"  band {band} [{lo:g}, {hi:g}] window +-{lg.cutoff:g} cm-1, "
                  f"{os.path.basename(src)}: {ll.nu.size} lines ({inband.sum()} in band); "
                  "per isotopologue (n, sum S296): "
                  + ", ".join(f"{i}: ({n}, {s:.3e})" for i, (n, s) in iso.items()))


# ---------------------------------------------------------------------------
# Flux counterfactuals
# ---------------------------------------------------------------------------

def _src_fluxes(src, col, path, gases):
    f = socrates_fluxes(col, col["t_layer"], col["t_surface"], gases=gases, **{src: path})
    return f[f"{src}_up"], f[f"{src}_down"], f[f"{src}_up_band"], f[f"{src}_down_band"]


def cmd_knockout(a):
    src, ours, ref = FILES[a.recipe]
    col = column(a.column)
    gas = a.gas.lower()
    without = {k: v for k, v in col["gases"].items() if k != gas}
    print(f"== knockout {gas} in {a.recipe} on {a.column} (k_eqv_scl): "
          "flux with the gas minus flux without it")
    for lab, path in (("ours", ours), ("ref", ref)):
        u1, d1, ub1, db1 = _src_fluxes(src, col, path, col["gases"])
        u0, d0, ub0, db0 = _src_fluxes(src, col, path, without)
        hr = heating_rate(col["p_level"], d1, u1, col["g"], col["cp"]) - \
            heating_rate(col["p_level"], d0, u0, col["g"], col["cp"])
        p_lay = 0.5 * (col["p_level"][1:] + col["p_level"][:-1])
        i = int(np.argmax(np.abs(hr)))
        print(f"  {lab:4s} TOA up {u1[0] - u0[0]:+8.3f}  TOA net {(d1[0] - u1[0]) - (d0[0] - u0[0]):+8.3f}  "
              f"sfc down {d1[-1] - d0[-1]:+8.3f} W m-2; heating max {hr[i]:+.3f} K/day at "
              f"{p_lay[i] / 100:.3g} hPa")
        print("       TOA up per band: " + " ".join(f"{x:+.3f}" for x in ub1[0] - ub0[0]))
        print("       sfc dn per band: " + " ".join(f"{x:+.3f}" for x in db1[-1] - db0[-1]))
        if a.top_hr:
            top = p_lay < a.top_hr * 100
            hb = (db1 - ub1)[:-1] - (db1 - ub1)[1:] - ((db0 - ub0)[:-1] - (db0 - ub0)[1:])
            hb = col["g"] / col["cp"] * hb / np.diff(col["p_level"])[:, None] * 86400
            print(f"       mean heating above {a.top_hr:g} hPa per band: "
                  + " ".join(f"{x:+.3f}" for x in hb[top].mean(axis=0)))
    if a.rrtmg:
        _knockout_rrtmg(a, src, col, gas)


def _knockout_rrtmg(a, src, col, gas):
    from columns import RRTMG
    res = []
    for g in (col["gases"], {k: v for k, v in col["gases"].items() if k != gas}):
        c = dict(col, gases=g)
        res.append(RRTMG(c)(c, c["t_layer"], c["t_surface"]))
    (f1, f0) = res
    u1, d1, u0, d0 = f1[f"{src}_up"], f1[f"{src}_down"], f0[f"{src}_up"], f0[f"{src}_down"]
    hr = heating_rate(col["p_level"], d1, u1, col["g"], col["cp"]) - \
        heating_rate(col["p_level"], d0, u0, col["g"], col["cp"])
    p_lay = 0.5 * (col["p_level"][1:] + col["p_level"][:-1])
    i = int(np.argmax(np.abs(hr)))
    print(f"  RRTMG TOA up {u1[0] - u0[0]:+8.3f}  TOA net {(d1[0] - u1[0]) - (d0[0] - u0[0]):+8.3f}  "
          f"sfc down {d1[-1] - d0[-1]:+8.3f} W m-2; heating max {hr[i]:+.3f} K/day at "
          f"{p_lay[i] / 100:.3g} hPa")


def _drop_self_continuum(spec, bands):
    """Copy of ``spec`` without the H2O self continuum in ``bands``."""
    s = copy.deepcopy(spec)
    h2o = s.gases.index(1) + 1
    if s.cont_k:
        idx = [j for j, (g1, g2) in enumerate(s.continua, 1) if g1 == h2o and g2 == h2o]
        for b in bands:
            s.band_continua[b - 1] = [c for c in s.band_continua[b - 1] if c not in idx]
        s.cont_k = [c for c in s.cont_k if not (c.band in bands and c.cont_index in idx)]
    if s.legacy_continuum is not None:
        lc = s.legacy_continuum
        for b in bands:
            lc.band_continua[b - 1] = [c for c in lc.band_continua[b - 1] if c != 1]
        if lc.terms is not None:
            lc.terms = [t for t in lc.terms if not (t.band in bands and t.cont_index == 1)]
    return s


def cmd_nocontinuum(a):
    src, ours, ref = FILES[a.recipe]
    col = column(a.column)
    bands = [int(x) for x in a.bands.split(",")]
    d = os.path.join(OUT, "nocontinuum")
    os.makedirs(d, exist_ok=True)
    res = {}
    for lab, path in (("ours", ours), ("ref", ref)):
        new = os.path.join(d, f"{lab}_{os.path.basename(path)}_noself_{'_'.join(map(str, bands))}")
        write_spectral_file(_drop_self_continuum(read_spectral_file(path), bands), new)
        res[lab, "with"] = _src_fluxes(src, col, path, col["gases"])
        res[lab, "without"] = _src_fluxes(src, col, new, col["gases"])
    print(f"== self continuum in bands {bands}, {a.recipe} on {a.column} (k_eqv_scl)")
    for case in ("with", "without"):
        uo, do, ubo, dbo = res["ours", case]
        ur, dr, ubr, dbr = res["ref", case]
        print(f"  {case:7s} ours-ref: TOA up {uo[0] - ur[0]:+7.3f}, sfc down {do[-1] - dr[-1]:+7.3f} W m-2; "
              "per band sfc down: " + " ".join(f"{x:+.2f}" for x in dbo[-1] - dbr[-1]))
    for lab in ("ours", "ref"):
        u1, d1, _, db1 = res[lab, "with"]
        u0, d0, _, db0 = res[lab, "without"]
        print(f"  {lab:4s} self-continuum effect: TOA up {u1[0] - u0[0]:+7.3f}, sfc down "
              f"{d1[-1] - d0[-1]:+7.3f} W m-2; per band sfc down: "
              + " ".join(f"{x:+.2f}" for x in db1[-1] - db0[-1]))


def cmd_selfcont(a):
    """Band-mean H2O self-continuum k (m5 kg-2) at T: our file (sum w k of
    the H2O-H2O terms), MT_CKD 4.3 itself (Planck-weighted mean over the
    band grid, excluded ranges dropped), and the reference file's legacy
    block 9 self term (SOCRATES rescale_continuum: k (p/p_ref)^a (1 + b d +
    c d^2) times the molar water density, so k / (eps M_air) per kg)."""
    from scripts.socrates_spectral import bands as bands_mod
    from scripts.socrates_spectral import build, continua, sources
    _, ours, ref = FILES[a.recipe]
    recipe = Recipe.load(os.path.join(RECIPES, a.recipe + ".toml"))
    so, sr = read_spectral_file(ours), read_spectral_file(ref)
    cm1 = bands_mod.wavelength_to_cm1(recipe.bands_m)
    print(f"== H2O self continuum, {a.recipe}, T = {a.t:g} K, p = {a.p:g} Pa (m5 kg-2)")
    for band in a.band:
        lo, hi = sorted(cm1[band - 1])
        nu, keep = bands_mod.band_grid(lo, hi, 0.01, build._excluded_ranges(recipe, band, cm1))
        w = sources.planck_weight(nu, a.t) * keep
        mt = float(np.sum(w * continua.mtckd_self_k(nu, a.t)) / np.sum(w))
        kw = cont_terms(so, band, "H2O-H2O", a.t)
        mine = float(kw[0] @ kw[1]) if kw else 0.0
        leg = 0.0
        lc = sr.legacy_continuum
        for t in (lc.terms or []) if lc is not None else []:
            if t.band == band and t.cont_index == 1:
                d = a.t / t.t_ref - 1.0
                sp = t.scale_params
                leg = t.k * (a.p / t.p_ref) ** sp[0] * (1 + sp[1] * d + sp[2] * d * d) / (0.62198 * 0.028966)
        print(f"  band {band} [{lo:g}-{hi:g}]: MT_CKD 4.3 {mt:.4e}  ours {mine:.4e} "
              f"(ours/MT_CKD {mine / mt if mt else float('nan'):.3f})  reference {leg:.4e} "
              f"(ref/MT_CKD {leg / mt if mt else float('nan'):.3f})")


def cmd_plot(a):
    """Overlay saved transmission curves (npz from ``transmission``) in one
    figure per call; for curves computed in the linepyline env, which has
    no matplotlib."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(a.npz)
    fig, axs = plt.subplots(1, n, figsize=(4.5 * n, 4), squeeze=False)
    for ax, f in zip(axs[0], a.npz):
        d = np.load(f)
        for lab, ls in (("lbl", "k-"), ("ours", "C0--"), ("ref", "C1-.")):
            if lab in d:
                ax.semilogx(d["u"], d[lab], ls, label={"ref": "reference"}.get(lab, lab))
        ax.set_title(os.path.basename(f)[6:-4].replace("_", " "), fontsize=8)
        ax.set_xlabel("path"); ax.grid(alpha=0.3); ax.legend(fontsize=8)
    axs[0][0].set_ylabel("band-mean transmission")
    fig.tight_layout()
    os.makedirs(FIGURES, exist_ok=True)
    out = os.path.join(FIGURES, a.out)
    fig.savefig(out, dpi=110); plt.close(fig)
    print(f"  figure {out}")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("transmission")
    t.add_argument("recipe"); t.add_argument("--band", type=int, required=True)
    t.add_argument("--gas", required=True); t.add_argument("--p", type=float, required=True)
    t.add_argument("--t", type=float, required=True); t.add_argument("--gf", type=float, default=0.0)
    t.add_argument("--lbl", action="store_true")
    t.add_argument("--no-chi", action="store_true", help="LBL without the CO2 chi factor")
    t.add_argument("--cutoff", type=float, help="LBL line cut-off (cm-1) instead of the recipe's")
    li = sub.add_parser("lines")
    li.add_argument("recipe"); li.add_argument("--gas", required=True)
    li.add_argument("--band", type=int, nargs="+", required=True); li.add_argument("--source")
    k = sub.add_parser("knockout")
    k.add_argument("recipe"); k.add_argument("--column", required=True)
    k.add_argument("--gas", required=True)
    k.add_argument("--top-hr", type=float, help="also per-band heating above this p (hPa)")
    k.add_argument("--rrtmg", action="store_true", help="also RRTMG (climt-dev, Earth)")
    n = sub.add_parser("nocontinuum")
    n.add_argument("recipe"); n.add_argument("--column", required=True)
    n.add_argument("--bands", required=True)
    s = sub.add_parser("selfcont")
    s.add_argument("recipe"); s.add_argument("--band", type=int, nargs="+", required=True)
    s.add_argument("--t", type=float, required=True); s.add_argument("--p", type=float, default=1e5)
    pl = sub.add_parser("plot")
    pl.add_argument("npz", nargs="+"); pl.add_argument("--out", required=True)
    a = ap.parse_args()
    {"transmission": cmd_transmission, "lines": cmd_lines, "knockout": cmd_knockout,
     "nocontinuum": cmd_nocontinuum, "selfcont": cmd_selfcont, "plot": cmd_plot}[a.cmd](a)


if __name__ == "__main__":
    main()
