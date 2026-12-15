"""Task 9 step 1: clear-sky fluxes and heating rates of our built spectral
files against the reference files, on the standard columns of each planet.

For every (recipe, column) whose built file is ready (its _k file exists):
- ours vs reference with the same gas overlap on both sides, under the
  default k_eqv_scl and under exact random overlap;
- the overlap check of each file: k_eqv_scl (default) and "random_resort"
  (random + resort only; the harness cannot set n_esft_red, so no rebinning)
  against exact random overlap of the same file, per band;
- Earth also against climt's RRTMG (climt-dev env).

Targets (spec and plan; the pressure thresholds scale with surface pressure,
so 10 hPa and 100 hPa of a 1000 hPa column are 0.01 ps and 0.1 ps):
- ours vs reference: TOA and surface net flux within 2 W m-2 (LW) or 2 %
  (SW, of the reference); heating rate within 0.3 K/day below 0.01 ps;
- overlap: worst band heating-rate error <= 0.1 K/day below 0.1 ps and
  <= 10 % of the exact value above it, where "10 %" is taken of
  max(|exact|, 0.1 K/day) so that bands with near-zero heating do not count.

usage (repository root, climt-dev env, efficiency cores, one thread):
    NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 taskpolicy -c background env PYTHONPATH=$PWD \
      conda run -n climt-dev python scripts/experiments/socrates_spectral/compare_fluxes.py \
      [--built DIR|baseline] [--recipes earth_ga9_lw trappist1e_lw17 ...] [--no-rrtmg]
Reads the builds in ./spectral_build/<stem>/ (``--built baseline``: the stage-1
baselines in debug_data/spectral_baseline/). Writes <built>/task9/compare_fluxes.json
and figures to <built>/figures/.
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
from columns import (BUILT, FIGURES, FILES, PLANETS, RRTMG, VARIANT_PLANET,  # noqa: E402
                     band_heating_rate, column, heating_rate, pruned_file, ready,
                     socrates_fluxes)

OVERLAPS = ("k_eqv_scl", "random", "random_resort_rebin")
LABEL = {"k_eqv_scl": "k_eqv_scl", "random": "random (exact)",
         "random_resort_rebin": "random_resort"}
OUT = os.path.join(BUILT, "task9")


def _planet_of(recipe):
    if recipe in VARIANT_PLANET:
        return VARIANT_PLANET[recipe]
    return next(p for p, (lw, sw, _) in PLANETS.items() if recipe in (lw, sw))


def _summary(col, src, f):
    """TOA/surface fluxes and heating rates of one harness result."""
    up, dn = f[f"{src}_up"], f[f"{src}_down"]
    return dict(toa_up=float(up[0]), toa_net=float(dn[0] - up[0]),
                sfc_down=float(dn[-1]), sfc_net=float(dn[-1] - up[-1]),
                hr=heating_rate(col["p_level"], dn, up, col["g"], col["cp"]),
                hr_band=band_heating_rate(col["p_level"], f[f"{src}_down_band"],
                                          f[f"{src}_up_band"], col["g"], col["cp"]),
                toa_up_band=f[f"{src}_up_band"][0], sfc_down_band=f[f"{src}_down_band"][-1])


def _hr_diff(col, a, b):
    """Heating-rate difference a - b: max |d| below and above 0.01 ps, RMS."""
    p_lay = 0.5 * (col["p_level"][1:] + col["p_level"][:-1])
    d = a - b
    lo = p_lay > 0.01 * col["p_level"][-1]
    i = int(np.argmax(np.abs(d) * lo))
    j = int(np.argmax(np.abs(d) * ~lo))
    return dict(max_below=float(abs(d[i])), p_max_below=float(p_lay[i]),
                max_above=float(abs(d[j])), p_max_above=float(p_lay[j]),
                rms=float(np.sqrt(np.mean(d ** 2))))


def _overlap_error(col, test, exact):
    """Worst band heating-rate error of ``test`` against ``exact`` (per band,
    shape layers x bands): absolute below 0.1 ps, relative above it."""
    p_lay = 0.5 * (col["p_level"][1:] + col["p_level"][:-1])
    d = np.abs(test - exact)
    lo = p_lay > 0.1 * col["p_level"][-1]
    out = {}
    if lo.any():
        k, b = np.unravel_index(np.argmax(d[lo]), d[lo].shape)
        out.update(abs_below=float(d[lo][k, b]), band_below=int(b) + 1,
                   p_below=float(p_lay[lo][k]))
    rel = d[~lo] / np.maximum(np.abs(exact[~lo]), 0.1)
    k, b = np.unravel_index(np.argmax(rel), rel.shape)
    out.update(rel_above=float(rel[k, b]), band_above=int(b) + 1, p_above=float(p_lay[~lo][k]),
               abs_at_rel_above=float(d[~lo][k, b]), exact_at_rel_above=float(exact[~lo][k, b]))
    return out


def run_recipe(recipe, rrtmg=True):
    src, ours, ref = FILES[recipe]
    planet = _planet_of(recipe)
    results = []
    for cname in PLANETS[planet][2]:
        col = column(cname)
        kw = {src: None}
        runs = {}
        for which, path in (("ours", ours), ("ref", ref)):
            for ov in OVERLAPS:
                # exact random on a copy without the column's absent absorbers
                # (same fluxes to round-off, far fewer term combinations)
                kw[src] = pruned_file(path, col["gases"]) if ov == "random" else path
                t0 = time.time()
                runs[which, ov] = _summary(col, src, socrates_fluxes(
                    col, col["t_layer"], col["t_surface"], overlap=ov, **kw))
                print(f"   {which} {ov}: {time.time() - t0:.1f} s", flush=True)
        res = dict(recipe=recipe, column=cname, source=src, compare={}, overlap={})
        for ov in ("k_eqv_scl", "random"):
            a, b = runs["ours", ov], runs["ref", ov]
            res["compare"][ov] = dict(
                ours={k: a[k] for k in ("toa_up", "toa_net", "sfc_down", "sfc_net")},
                ref={k: b[k] for k in ("toa_up", "toa_net", "sfc_down", "sfc_net")},
                hr=_hr_diff(col, a["hr"], b["hr"]),
                hr_band=[_hr_diff(col, a["hr_band"][:, i], b["hr_band"][:, i])
                         for i in range(a["hr_band"].shape[1])],
                toa_up_band_diff=(a["toa_up_band"] - b["toa_up_band"]).tolist(),
                sfc_down_band_diff=(a["sfc_down_band"] - b["sfc_down_band"]).tolist())
        for which in ("ours", "ref"):
            ex = runs[which, "random"]
            res["overlap"][which] = {
                LABEL[ov]: dict(band=_overlap_error(col, runs[which, ov]["hr_band"], ex["hr_band"]),
                                total=_hr_diff(col, runs[which, ov]["hr"], ex["hr"]),
                                toa_up=runs[which, ov]["toa_up"] - ex["toa_up"],
                                sfc_net=runs[which, ov]["sfc_net"] - ex["sfc_net"])
                for ov in ("k_eqv_scl", "random_resort_rebin")}
        rr = None
        if rrtmg and planet == "earth":
            r = RRTMG(col)(col, col["t_layer"], col["t_surface"])
            rr = _summary(col, src, {**r, f"{src}_up_band": np.zeros((col["p_level"].size, 1)),
                                     f"{src}_down_band": np.zeros((col["p_level"].size, 1))})
            res["rrtmg"] = {which: dict(
                d_toa_net=runs[which, "k_eqv_scl"]["toa_net"] - rr["toa_net"],
                d_sfc_net=runs[which, "k_eqv_scl"]["sfc_net"] - rr["sfc_net"],
                d_sfc_down=runs[which, "k_eqv_scl"]["sfc_down"] - rr["sfc_down"],
                hr=_hr_diff(col, runs[which, "k_eqv_scl"]["hr"], rr["hr"]))
                for which in ("ours", "ref")}
            res["rrtmg"]["fluxes"] = {k: rr[k] for k in ("toa_up", "toa_net", "sfc_down", "sfc_net")}
        _figure(recipe, col, runs, rr)
        results.append(res)
        print(_text(res), flush=True)
    return results


def _figure(recipe, col, runs, rr):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    p_lay = 0.5 * (col["p_level"][1:] + col["p_level"][:-1]) / 100.0
    fig, ax = plt.subplots(1, 4, figsize=(17, 5))
    ax[0].plot(runs["ours", "k_eqv_scl"]["hr"], p_lay, "C0-", label="ours")
    ax[0].plot(runs["ref", "k_eqv_scl"]["hr"], p_lay, "C1--", label="reference")
    if rr is not None:
        ax[0].plot(rr["hr"], p_lay, "k:", label="RRTMG")
    ax[0].set_xlabel("heating rate, k_eqv_scl (K/day)")
    for ov, ls in (("k_eqv_scl", "-"), ("random", "--")):
        ax[1].plot(runs["ours", ov]["hr"] - runs["ref", ov]["hr"], p_lay, "C3" + ls,
                   label=f"ours - ref, {LABEL[ov]}")
    ax[1].set_xlabel("heating-rate difference (K/day)")
    for which, c in (("ours", "C0"), ("ref", "C1")):
        ex = runs[which, "random"]["hr_band"]
        d = runs[which, "k_eqv_scl"]["hr_band"] - ex
        ib = int(np.argmax(np.abs(d).max(axis=0)))
        ax[2].plot(d[:, ib], p_lay, c + "-", label=f"{which}: band {ib + 1}")
    ax[2].set_xlabel("k_eqv_scl - exact random,\nworst band (K/day)")
    nb = runs["ours", "k_eqv_scl"]["toa_up_band"].size
    x = np.arange(1, nb + 1)
    a, b = runs["ours", "k_eqv_scl"], runs["ref", "k_eqv_scl"]
    ax[3].bar(x - 0.2, a["toa_up_band"] - b["toa_up_band"], 0.4, label="TOA up")
    ax[3].bar(x + 0.2, a["sfc_down_band"] - b["sfc_down_band"], 0.4, label="surface down")
    ax[3].set_xlabel("band"); ax[3].set_ylabel("ours - ref (W m-2), k_eqv_scl")
    for k in range(3):
        ax[k].set_yscale("log"); ax[k].invert_yaxis(); ax[k].set_ylabel("p (hPa)")
        ax[k].axvline(0, color="0.7", lw=0.8)
    for a_ in ax:
        a_.legend(fontsize=8); a_.grid(alpha=0.3)
    fig.suptitle(f"{recipe} on {col['name']}")
    fig.tight_layout()
    os.makedirs(FIGURES, exist_ok=True)
    fig.savefig(os.path.join(FIGURES, f"fluxes_{recipe}_{col['name']}.png"), dpi=110)
    plt.close(fig)


def _text(res):
    out = [f"== {res['recipe']} on {res['column']} ({res['source']})"]
    for ov, c in res["compare"].items():
        o, r, h = c["ours"], c["ref"], c["hr"]
        out.append(f"  {ov:10s} TOA up {o['toa_up']:8.2f} vs {r['toa_up']:8.2f} "
                   f"(d {o['toa_up'] - r['toa_up']:+6.2f}); TOA net d {o['toa_net'] - r['toa_net']:+6.2f}; "
                   f"sfc down {o['sfc_down']:8.2f} vs {r['sfc_down']:8.2f} "
                   f"(d {o['sfc_down'] - r['sfc_down']:+6.2f}); sfc net d {o['sfc_net'] - r['sfc_net']:+6.2f} W m-2")
        out.append(f"  {'':10s} HR max|d| below 0.01ps {h['max_below']:.3f} K/day at "
                   f"{h['p_max_below'] / 100:.3g} hPa, above {h['max_above']:.3f} at "
                   f"{h['p_max_above'] / 100:.3g} hPa, RMS {h['rms']:.3f}")
        out.append("  " + " " * 10 + " HR max|d| per band, below/above 0.01ps: " + " ".join(
            f"{x['max_below']:.2f}/{x['max_above']:.2f}" for x in c["hr_band"]))
        out.append("  " + " " * 10 + " TOA up per band d: "
                   + " ".join(f"{x:+.2f}" for x in c["toa_up_band_diff"]))
        out.append("  " + " " * 10 + " sfc dn per band d: "
                   + " ".join(f"{x:+.2f}" for x in c["sfc_down_band_diff"]))
    for which, d in res["overlap"].items():
        for lab, e in d.items():
            b = e["band"]
            below = (f"below 0.1ps {b['abs_below']:.4f} K/day (band {b['band_below']}, "
                     f"{b['p_below'] / 100:.3g} hPa)" if "abs_below" in b else "below: -")
            out.append(f"  overlap {which:4s} {lab:13s} vs exact: {below}; above {100 * b['rel_above']:.1f} % "
                       f"(band {b['band_above']}, {b['p_above'] / 100:.3g} hPa, |d| {b['abs_at_rel_above']:.3f} "
                       f"of {b['exact_at_rel_above']:.3f}); total HR RMS {e['total']['rms']:.3f}; "
                       f"TOA up d {e['toa_up']:+.3f}, sfc net d {e['sfc_net']:+.3f}")
    if "rrtmg" in res:
        f = res["rrtmg"]["fluxes"]
        out.append(f"  RRTMG TOA up {f['toa_up']:.2f} sfc down {f['sfc_down']:.2f}")
        for which in ("ours", "ref"):
            e = res["rrtmg"][which]
            out.append(f"  {which:4s} - RRTMG: TOA net {e['d_toa_net']:+.2f}, sfc net {e['d_sfc_net']:+.2f}, "
                       f"sfc down {e['d_sfc_down']:+.2f} W m-2; HR max|d| below 0.01ps "
                       f"{e['hr']['max_below']:.3f} at {e['hr']['p_max_below'] / 100:.3g} hPa, RMS {e['hr']['rms']:.3f}")
    return "\n".join(out)


def _ok(x):
    return "yes" if x else "**no**"


def markdown(allres):
    """REPORT.md tables from the saved results (all recipes, pending ones
    marked)."""
    out = ["| file | column | TOA up ours / ref | Δ TOA net | Δ sfc down | Δ sfc net | "
           "HR max abs Δ below 0.01 ps (K/day) | HR RMS Δ | flux target | HR target |",
           "|---|---|---|---|---|---|---|---|---|---|"]
    ov_rows = ["| file | column | which | k_eqv_scl below 0.1 ps (K/day, band) | "
               "k_eqv_scl above (%, band) | random_resort below | random_resort above | target met (k_eqv_scl) |",
               "|---|---|---|---|---|---|---|---|"]
    rr_rows = ["| file | column | file − RRTMG | Δ TOA net | Δ sfc net | Δ sfc down | HR max abs Δ below 0.01 ps | HR RMS Δ |",
               "|---|---|---|---|---|---|---|---|"]
    for recipe in FILES:
        if recipe not in allres:
            out.append(f"| {recipe} | all | pending build | | | | | | | |")
            ov_rows.append(f"| {recipe} | all | pending build | | | | | |")
            continue
        for r in allres[recipe]:
            c = r["compare"]["k_eqv_scl"]
            o, f, h = c["ours"], c["ref"], c["hr"]
            dtn, dsn = o["toa_net"] - f["toa_net"], o["sfc_net"] - f["sfc_net"]
            if r["source"] == "lw":
                flux_ok = abs(dtn) <= 2.0 and abs(dsn) <= 2.0
            else:
                flux_ok = abs(dtn) <= 0.02 * abs(f["toa_net"]) and abs(dsn) <= 0.02 * abs(f["sfc_net"])
            out.append(f"| {recipe} | {r['column']} | {o['toa_up']:.2f} / {f['toa_up']:.2f} | {dtn:+.2f} | "
                       f"{o['sfc_down'] - f['sfc_down']:+.2f} | {dsn:+.2f} | {h['max_below']:.2f} "
                       f"({h['p_max_below'] / 100:.3g} hPa) | {h['rms']:.2f} | {_ok(flux_ok)} | "
                       f"{_ok(h['max_below'] <= 0.3)} |")
            for which, d in r["overlap"].items():
                e, q = d["k_eqv_scl"]["band"], d["random_resort"]["band"]

                def cell_b(x):
                    return (f"{x['abs_below']:.3f} (b{x['band_below']})" if "abs_below" in x else "–")

                def cell_a(x):
                    return f"{100 * x['rel_above']:.0f} (b{x['band_above']}, {x['p_above'] / 100:.2g} hPa)"
                met = e.get("abs_below", 0.0) <= 0.1 and e["rel_above"] <= 0.1
                ov_rows.append(f"| {recipe} | {r['column']} | {which} | {cell_b(e)} | {cell_a(e)} | "
                               f"{cell_b(q)} | {cell_a(q)} | {_ok(met)} |")
            if "rrtmg" in r:
                for which in ("ours", "ref"):
                    e = r["rrtmg"][which]
                    rr_rows.append(f"| {recipe} | {r['column']} | {which} | {e['d_toa_net']:+.2f} | "
                                   f"{e['d_sfc_net']:+.2f} | {e['d_sfc_down']:+.2f} | "
                                   f"{e['hr']['max_below']:.2f} ({e['hr']['p_max_below'] / 100:.3g} hPa) | "
                                   f"{e['hr']['rms']:.2f} |")
    return "\n".join(out + [""] + ov_rows + [""] + rr_rows)


def _use_built(path) -> None:
    """--built: rebind this module's BUILT/FIGURES/OUT to the chosen builds."""
    global BUILT, FIGURES, OUT
    BUILT = columns.set_built(path)
    FIGURES = columns.FIGURES
    OUT = os.path.join(BUILT, "task9")


def main():
    ap = argparse.ArgumentParser()
    columns.add_built_arg(ap)
    ap.add_argument("--recipes", nargs="*")
    ap.add_argument("--no-rrtmg", action="store_true")
    ap.add_argument("--tables", action="store_true",
                    help="only print the REPORT.md tables from the saved results")
    args = ap.parse_args()
    _use_built(args.built)
    if args.recipes is None:
        args.recipes = list(FILES)
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "compare_fluxes.json")
    allres = json.load(open(path)) if os.path.exists(path) else {}
    if args.tables:
        print(markdown(allres))
        return
    for recipe in args.recipes:
        ours = FILES[recipe][1]
        if not ready(ours):
            print(f"== {recipe}: pending build ({ours}_k missing)")
            continue
        allres[recipe] = run_recipe(recipe, rrtmg=not args.no_rrtmg)
        with open(path, "w") as fh:
            json.dump(allres, fh, indent=1)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
