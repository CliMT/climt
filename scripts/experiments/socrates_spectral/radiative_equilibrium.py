"""Task 9 step 2: single-column radiative equilibrium with any flux function
(harness on spectral files A, harness on files B, climt RRTMG).

Model (the same for every scheme):
- 50 layers (columns.pressure_levels), state = layer temperatures and a slab
  surface temperature;
- dT/dt = -(g/c_p) dF_net/dp in each layer, C_s dT_s/dt = net downward flux
  at the surface (SW + LW, surface emissivity 1), C_s = 4.2e6 J m-2 K-1;
- fixed q(p) (and O3, CO2, ...) from the column, not fixed relative humidity;
- per-planet c_p, r_gas and g; the same cos_zen, solar_irrad and albedo for
  every scheme; level temperatures by the climt/RRTMG rule
  (columns.level_temperature).
- converged when max |dT/dt| < 1e-3 K/day over layers and surface.

Numerics: the equilibrium does not depend on how it is reached, so the time
step is implicit and grows as the residual falls (pseudo-transient
continuation): (I/dt - J) dx = H(x), with H the tendency (K/day) and J its
Jacobian by finite differences of the LW fluxes (SW is held fixed in J),
refreshed every few steps; dt grows as ||H|| falls (switched evolution
relaxation) up to an effectively infinite step (Newton). The stopping test
uses the true tendency H, not the step.

usage (repository root, climt-dev env, efficiency cores, one thread):
    NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 taskpolicy -c background env PYTHONPATH=$PWD \
      conda run -n climt-dev python scripts/experiments/socrates_spectral/radiative_equilibrium.py \
      --column earth_mls --scheme ours ref rrtmg ours_lw+ref_sw
Schemes: "ours" (both our files), "ref" (both reference files), "rrtmg",
"ours_lw+ref_sw", "ref_lw+ours_sw"; "iso1" and "iso1_lw+ref_sw" use the LW
variant of columns.VARIANT_LW (Earth: every gas at isotopologue 1). The "iso"
variant (CO2 band 4 with all isotopologues) was retired on 21 Dec 2026: every
recipe now uses all isotopologues, so it equalled "ours". Files come from ./spectral_build/ (``--built DIR|baseline``).
Results go to <built>/task9/re_<column>.json and a figure.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import columns  # noqa: E402
from columns import (BUILT, FIGURES, FILES, PLANETS, RRTMG, VARIANT_LW, column,  # noqa: E402
                     heating_rate, ready, socrates_fluxes)

C_SURFACE = 4.2e6   # J m-2 K-1, 1 m of water
DAY = 86400.0


def flux_function(scheme, col):
    """f(col, t_layer, t_surface, lw_only=False) -> dict(lw_up, lw_down, sw_up, sw_down)."""
    planet = next(p for p, v in PLANETS.items() if col["name"] in v[2])
    lw_recipe, sw_recipe, _ = PLANETS[planet]
    if scheme == "rrtmg":
        r = RRTMG(col)
        return lambda c, t, ts, lw_only=False: r(c, t, ts)
    # "iso1" and "iso1_lw+ref_sw": the planet's LW variant file (VARIANT_LW) in
    # place of our LW file, with our or the reference SW file.
    variant = scheme.split("_lw+")[0] if scheme.split("_lw+")[0] in VARIANT_LW else (
        scheme if scheme in VARIANT_LW else None)
    if variant is not None:
        lw_recipe = VARIANT_LW[variant][planet]
        scheme = "ours" if scheme == variant else "ours" + scheme[len(variant):]
    pick = {"ours": (1, 1), "ref": (2, 2), "ours_lw+ref_sw": (1, 2), "ref_lw+ours_sw": (2, 1)}
    i_lw, i_sw = pick[scheme]
    lw, sw = FILES[lw_recipe][i_lw], FILES[sw_recipe][i_sw]
    missing = [f for f in (lw, sw) if not ready(f)]
    if missing:
        raise FileNotFoundError(f"pending build: {missing}")

    def f(c, t, ts, lw_only=False):
        return socrates_fluxes(c, t, ts, lw=lw, sw=None if lw_only else sw)
    return f


def tendency(col, fl, sw=None):
    """K/day for each layer and the surface; ``sw`` = (sw_up, sw_down) to
    reuse fixed SW fluxes."""
    sw_up, sw_down = (fl["sw_up"], fl["sw_down"]) if sw is None else sw
    up, dn = fl["lw_up"] + sw_up, fl["lw_down"] + sw_down
    h = heating_rate(col["p_level"], dn, up, col["g"], col["cp"])
    hs = (dn[-1] - up[-1]) / C_SURFACE * DAY
    return np.append(h, hs)


def solve(col, f, tol=1e-3, max_iter=200, refresh=4, dt0=1.0, verbose=True):
    """Radiative equilibrium from the column's temperatures. Returns the
    state, the final tendencies, the fluxes, a log and ``converged``
    (max |tendency| < tol; False when max_iter ran out)."""
    x = np.append(col["t_layer"], col["t_surface"]).astype(float)
    n = x.size
    fl = f(col, x[:-1], x[-1])
    h = tendency(col, fl)
    dt, jac, log = dt0, None, []
    t0 = time.time()
    for it in range(max_iter):
        r = float(np.max(np.abs(h)))
        log.append((it, r, dt))
        if verbose:
            print(f"    it {it:3d}  max|dT/dt| {r:.3e} K/day  dt {dt:.3g} d  "
                  f"Ts {x[-1]:.3f} K  ({time.time() - t0:.0f} s)", flush=True)
        if r < tol:
            break
        if jac is None or it % refresh == 0:
            sw = (fl["sw_up"], fl["sw_down"])
            base = tendency(col, f(col, x[:-1], x[-1], lw_only=True), sw)
            jac = np.empty((n, n))
            for k in range(n):
                xp = x.copy()
                xp[k] += 0.05
                jac[:, k] = (tendency(col, f(col, xp[:-1], xp[-1], lw_only=True), sw) - base) / 0.05
        dx = np.linalg.solve(np.eye(n) / dt - jac, h)
        s = np.max(np.abs(dx))
        if s > 10.0:
            dx *= 10.0 / s
        x_new = x + dx
        fl_new = f(col, x_new[:-1], x_new[-1])
        h_new = tendency(col, fl_new)
        r_new = float(np.max(np.abs(h_new)))
        if r_new < 2.0 * r or dt <= dt0:
            x, fl, h = x_new, fl_new, h_new
            dt = min(dt * max(r / max(r_new, 1e-30), 0.5) * 2.0, 1e8)
        else:
            dt = max(dt / 4.0, dt0)
            jac = None
    converged = float(np.max(np.abs(h))) < tol
    if not converged and verbose:
        print(f"    NOT CONVERGED after {max_iter} iterations: max|dT/dt| "
              f"{float(np.max(np.abs(h))):.3e} K/day >= tol {tol:g}", flush=True)
    return x, h, fl, log, converged


def is_converged(r, tol=1e-3):
    """The stored flag, or for json written before it existed, max_tendency < tol."""
    return bool(r["converged"]) if "converged" in r else r["max_tendency"] < r.get("tol", tol)


def jacobian(col, f, x, dx=0.05):
    """d(tendency)/dx (K/day per K) by one-sided differences of the full
    (LW + SW) tendency at state x = (t_layer, t_surface)."""
    base = tendency(col, f(col, x[:-1], x[-1]))
    jac = np.empty((x.size, x.size))
    for k in range(x.size):
        xp = x.copy()
        xp[k] += dx
        jac[:, k] = (tendency(col, f(col, xp[:-1], xp[-1])) - base) / dx
    return base, jac


def linear_response(column_name, scheme, base="ref"):
    """Does a small heating difference explain the equilibrium difference?

    At the base scheme's equilibrium x_b (where its tendency H_b(x_b) = 0),
    the other scheme's tendency is dH = H_s(x_b). To first order its
    equilibrium is x_b + dx with J dx = -dH, J = dH_b/dx the base scheme's
    radiative damping matrix. Prints dH, the predicted dx = -J^-1 dH and the
    dx found by the full run, and the radiative damping time -1/J_kk."""
    col = column(column_name)
    res = json.load(open(os.path.join(BUILT, "task9", f"re_{column_name}.json")))
    xb = np.append(res[base]["t_layer"], res[base]["t_surface"])
    xs = np.append(res[scheme]["t_layer"], res[scheme]["t_surface"])
    _, jac = jacobian(col, flux_function(base, col), xb)
    dh = tendency(col, flux_function(scheme, col)(col, xb[:-1], xb[-1]))
    pred = -np.linalg.solve(jac, dh)
    p = np.append(np.asarray(res[base]["p_layer"]), col["p_level"][-1]) / 100.0
    print(f"== linear response, {column_name}: {scheme} vs {base} equilibrium")
    print("   p (hPa)   dH (K/day)  damping time (days)  dT predicted  dT actual (K)")
    for k in range(xb.size):
        print(f"   {p[k]:8.3g}  {dh[k]:+10.4f}  {-1 / jac[k, k]:12.1f}  {pred[k]:+12.2f}  {xs[k] - xb[k]:+10.2f}")
    trop = np.append(p[:-1] > 0.2 * col["p_level"][-1] / 100.0, True)
    err = np.abs(pred - (xs - xb))[trop]
    print(f"   troposphere + surface: max |dT actual| {np.abs(xs - xb)[trop].max():.2f} K, "
          f"max |predicted - actual| {err.max():.2f} K; max |dH| {np.abs(dh[trop]).max():.4f} K/day")


def run(column_name, schemes):
    col = column(column_name)
    out_dir = os.path.join(BUILT, "task9")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"re_{column_name}.json")
    res = json.load(open(path)) if os.path.exists(path) else {}
    p_lay = 0.5 * (col["p_level"][1:] + col["p_level"][:-1])
    for s in schemes:
        try:
            f = flux_function(s, col)
        except FileNotFoundError as e:
            print(f"== {column_name} {s}: {e}")
            continue
        print(f"== {column_name} {s}", flush=True)
        t0 = time.time()
        x, h, fl, log, converged = solve(col, f)
        res[s] = dict(converged=converged, tol=1e-3, t_layer=x[:-1].tolist(), t_surface=float(x[-1]),
                      max_tendency=float(np.max(np.abs(h))), iterations=len(log) - 1,
                      seconds=time.time() - t0, olr=float(fl["lw_up"][0]),
                      asr=float(fl["sw_down"][0] - fl["sw_up"][0]),
                      p_layer=p_lay.tolist())
        if not converged:
            print("   not converged", flush=True)
        print(f"   Ts {x[-1]:.3f} K  OLR {fl['lw_up'][0]:.2f}  absorbed SW "
              f"{res[s]['asr']:.2f} W m-2  max|dT/dt| {res[s]['max_tendency']:.1e} K/day  "
              f"{res[s]['iterations']} its, {res[s]['seconds']:.0f} s", flush=True)
        with open(path, "w") as fh:
            json.dump(res, fh, indent=1)
    summary(column_name, res, col)


def summary(column_name, res, col):
    """Differences from the reference equilibrium: surface temperature and
    the largest tropospheric temperature difference (p > 0.2 ps, the
    linear-in-p lower half of the grid)."""
    if "ref" not in res:
        return
    p = np.asarray(res["ref"]["p_layer"])
    trop = p > 0.2 * col["p_level"][-1]
    tr = np.asarray(res["ref"]["t_layer"])
    for s, r in res.items():
        if s == "ref":
            continue
        d = np.asarray(r["t_layer"]) - tr
        i = int(np.argmax(np.abs(d) * trop))
        j = int(np.argmax(np.abs(d) * ~trop))
        print(f"  {s:16s} - ref: Ts {r['t_surface'] - res['ref']['t_surface']:+.2f} K; "
              f"troposphere max|dT| {abs(d[i]):.2f} K at {p[i] / 100:.3g} hPa; "
              f"above max|dT| {abs(d[j]):.2f} K at {p[j] / 100:.3g} hPa")
    _figure(column_name, res, col)


def _figure(column_name, res, col):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 5), sharey=True)
    tr = np.asarray(res["ref"]["t_layer"])
    for k, (s, r) in enumerate(res.items()):
        p = np.asarray(r["p_layer"]) / 100.0
        ax[0].plot(r["t_layer"], p, f"C{k}-", label=f"{s} (Ts {r['t_surface']:.1f} K)")
        ax[0].plot([r["t_surface"]], [col["p_level"][-1] / 100.0], f"C{k}o")
        if s != "ref":
            ax[1].plot(np.asarray(r["t_layer"]) - tr, p, f"C{k}-", label=f"{s} - ref")
            ax[1].plot([r["t_surface"] - res["ref"]["t_surface"]], [col["p_level"][-1] / 100.0], f"C{k}o")
    ax[0].set_xlabel("T (K)"); ax[1].set_xlabel("T - T_ref (K)")
    ax[0].set_yscale("log"); ax[0].invert_yaxis(); ax[0].set_ylabel("p (hPa)")
    for a in ax:
        a.grid(alpha=0.3); a.legend(fontsize=8)
    fig.suptitle(f"radiative equilibrium, {column_name} (fixed q)")
    fig.tight_layout()
    os.makedirs(FIGURES, exist_ok=True)
    fig.savefig(os.path.join(FIGURES, f"re_{column_name}.png"), dpi=110)
    plt.close(fig)


def markdown(columns):
    """REPORT.md table: every scheme's equilibrium against the reference
    files' (and against RRTMG where it ran)."""
    rows = ["| column | scheme | Ts (K) | OLR / absorbed SW (W m-2) | Ts − Ts(base) (K) | "
            "troposphere max abs ΔT (K) | above max abs ΔT (K) | base | target met |",
            "|---|---|---|---|---|---|---|---|---|"]
    for cname in columns:
        path = os.path.join(BUILT, "task9", f"re_{cname}.json")
        if not os.path.exists(path):
            rows.append(f"| {cname} | – | pending | | | | | | |")
            continue
        res = json.load(open(path))
        col = column(cname)
        expected = ["ref", "ours", "ours_lw+ref_sw", "ref_lw+ours_sw"] + (
            ["rrtmg"] if cname == "earth_mls" else [])
        for s_ in expected:
            if s_ not in res:
                rows.append(f"| {cname} | {s_} | pending (file not built yet) | | | | | | |")
        for base in ("ref", "rrtmg"):
            if base not in res:
                continue
            p = np.asarray(res[base]["p_layer"])
            trop = p > 0.2 * col["p_level"][-1]
            tb = np.asarray(res[base]["t_layer"])
            for s, r in res.items():
                if s == base:
                    continue
                d = np.asarray(r["t_layer"]) - tb
                dts = r["t_surface"] - res[base]["t_surface"]
                ok = abs(dts) <= 2.0 and np.abs(d[trop]).max() <= 3.0
                unconv = [n for n, q in ((s, r), (base, res[base])) if not is_converged(q)]
                verdict = (f"**not converged** ({', '.join(unconv)})" if unconv
                           else ("yes" if ok else "**no**"))
                rows.append(f"| {cname} | {s} | {r['t_surface']:.2f} | {r['olr']:.1f} / {r['asr']:.1f} | "
                            f"{dts:+.2f} | {np.abs(d[trop]).max():.2f} | {np.abs(d[~trop]).max():.2f} | "
                            f"{base} ({res[base]['t_surface']:.2f} K) | {verdict} |")
    return "\n".join(rows)


def _use_built(path) -> None:
    """--built: rebind this module's BUILT/FIGURES to the chosen builds."""
    global BUILT, FIGURES
    BUILT = columns.set_built(path)
    FIGURES = columns.FIGURES


def main():
    ap = argparse.ArgumentParser()
    columns.add_built_arg(ap)
    ap.add_argument("--column")
    ap.add_argument("--scheme", nargs="+", default=["ref", "ours"])
    ap.add_argument("--explain", metavar="SCHEME",
                    help="linear response of SCHEME about the ref equilibrium (needs both runs)")
    ap.add_argument("--tables", nargs="*", metavar="COLUMN",
                    help="only print the REPORT.md table for these columns")
    args = ap.parse_args()
    _use_built(args.built)
    if args.tables is not None:
        print(markdown(args.tables or [c for v in PLANETS.values() for c in v[2]]))
        return
    if args.explain:
        linear_response(args.column, args.explain)
        return
    run(args.column, args.scheme)


if __name__ == "__main__":
    main()
