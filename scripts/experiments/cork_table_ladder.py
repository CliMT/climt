"""Outgoing longwave of successive CORK Earth tables on one fixed moist column, against line by line.

For docs/experiments/2026-06-05-cork-co2-bands. The column is the one of
``lw_forward_cork_vs_rrtmg.py``: 288 K at the surface falling to a 200 K stratosphere, 15 g/kg of
water vapour at the surface falling as pressure cubed, 376 ppm CO2, 40 levels. The line-by-line
answer (246.76 W m^-2 moist, 347.89 dry) is stored in the post's ``_artifacts`` and used the same
line list, continuum and diffusivity as the tables, so a perfect table would have no error.

``--compute`` needs a git checkout. It takes the 14-band table of 4 June 2026 and the one of
14 December 2026 (more humidity nodes) out of the history, and changes only the rule by which k is
interpolated between their nodes: a straight line in k, or a straight line in ln k, separately
along water vapour (X) and along temperature and pressure (TP). With both straight, the June table
must give back the errors written down in June, 11.5 (moist) and 11.0 (dry) W m^-2: that is
asserted. The tables of the earlier steps no longer exist, so their errors are copied from the
experiment log (``docs/superpowers/plans/2026-05-16-cork-co2-band-refinement.md``).

Writes ``table_ladder.csv`` (all steps), ``rule_swap.csv`` (the counterfactuals) and
``continuum_nodes.npz`` (one coefficient at the nodes of the two tables). ``--figure`` draws from
those files alone:

    PYTHONPATH=$PWD conda run -n climt-dev python scripts/experiments/cork_table_ladder.py --compute
    python scripts/experiments/cork_table_ladder.py --figure ladder --out ladder.png
    python scripts/experiments/cork_table_ladder.py --figure straight-line --out straight_line.png

Run on 30 December 2026 with climt 1.0.0; ``--compute`` takes about a minute.
"""
import argparse
import csv
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ARTIFACTS = os.path.join(REPO, "docs", "experiments", "2026-06-05-cork-co2-bands", "_artifacts")
TABLES = {
    "june": "b765dbb3e:climt/_data/picket_fence/correlated_k/earth_low_res_lw.nc",
    "december": "2a7c3c4a0:climt/_data/cork/correlated_k/earth_low_res_lw.nc",
}
# (step, what changed, moist error, dry error) in W m^-2, line by line minus CORK, from the log.
# The first step was only compared with RRTMG in the log (191.2 and 13.3 below RRTMG's 340.62).
LOGGED = [
    ("6 bands", "start", 246.76 - 191.2, 347.89 - (340.62 - 13.3)),
    ("7 bands: window split at 1250 cm⁻¹", "bands", 35.8, 17.1),
    ("12 bands", "bands", 30.6, 11.8),
    ("continuum on its own, straight line in k", "nodes", 35.8, 11.8),
    ("continuum on its own, ln k", "nodes", 15.0, 11.7),
    ("14 bands", "bands", 11.5, 11.0),
]


def column_errors(path, x_rule, tp_rule, q_dry=0.0):
    """(moist, dry) line-by-line minus CORK outgoing longwave (W m^-2) under one pair of rules."""
    from numba import njit
    import climt
    from climt._components.cork import CorkLongwaveRadiation
    from climt._components.cork.lw import component
    from climt._components.cork.optics import correlated_k as ck

    if x_rule == "straight":
        # The kernels look this name up when numba first compiles them, so each pair of rules
        # needs a fresh process (see ``compute``).
        @njit
        def blend(x0, x1, f):
            return x0 * (1.0 - f) + x1 * f
        ck._ck_x_blend = blend

    load = ck.load_k_table

    def load_with_rule(name):
        table = load(name)
        table["k_interpolation"] = np.array("log" if tp_rule == "ln" else "linear")
        return table
    ck.load_k_table = load_with_rule
    if hasattr(component, "load_k_table"):
        component.load_k_table = load_with_rule

    errors = []
    for kind in ("moist", "dry"):
        cork = CorkLongwaveRadiation(optics="correlated_k", table=path)
        state = climt.get_default_state([cork], grid_state=climt.get_grid(nx=1, ny=1, nz=40))
        sigma = state["air_pressure"].values[:, 0, 0]
        sigma = sigma / sigma.max()
        state["air_temperature"].values[:, 0, 0] = np.maximum(200.0, 288.0 * sigma ** 0.18)
        state["specific_humidity"].values[:, 0, 0] = 0.015 * sigma ** 3 if kind == "moist" else q_dry
        state["surface_temperature"].values[:] = 288.0
        state["surface_longwave_emissivity"].values[:] = 1.0
        state["mole_fraction_of_carbon_dioxide_in_air"].values[:] = 376e-6
        for gas in ("ozone", "methane", "nitrous_oxide"):
            name = f"mole_fraction_of_{gas}_in_air"
            if name in state:
                state[name].values[:] = 0.0
        olr = float(cork(state)[1]["upwelling_longwave_flux_in_air"].values[-1, 0, 0])
        lbl = float(np.load(os.path.join(ARTIFACTS, f"lbl_olr_spec_{kind}.npz"))["total"])
        errors.append(lbl - olr)
    return errors


def compute():
    with tempfile.TemporaryDirectory() as tmp:
        paths = {}
        for name, blob in TABLES.items():
            paths[name] = os.path.join(tmp, f"{name}.nc")
            with open(paths[name], "wb") as f:
                subprocess.run(["git", "show", blob], cwd=REPO, stdout=f, check=True)
        cases = [(t, x, tp, 0.0) for t in TABLES for x in ("straight", "ln")
                 for tp in ("straight", "ln")]
        # What a floor of one part per million of water costs a dry column: today's table goes
        # down to 1e-8, so give it 1e-6 (a specific humidity of 6.22e-7) and compare with none.
        cases += [("earth_low_res_lw", "ln", "ln", 0.0), ("earth_low_res_lw", "ln", "ln", 6.22e-7)]
        rows = []
        for table, x, tp, q in cases:
            out = subprocess.run(
                [sys.executable, os.path.abspath(__file__), "--one", paths.get(table, table), x, tp,
                 str(q)], cwd=REPO, capture_output=True, text=True, check=True).stdout
            moist, dry = map(float, out.split("RESULT")[1].split())
            rows.append((table, x, tp, q, round(moist, 2), round(dry, 2)))
            print(*rows[-1])
        save_nodes(paths)
    swap = {(r[0], r[1], r[2]): r[4:] for r in rows if r[0] in TABLES}
    june = swap["june", "straight", "straight"]
    assert abs(june[0] - 11.5) < 0.1 and abs(june[1] - 11.0) < 0.1, june
    write_csv("rule_swap.csv", ("table", "rule along X", "rule along T and p",
                                "dry-column specific humidity (kg/kg)", "moist error (W m-2)",
                                "dry error (W m-2)"), rows)
    ladder = [(*r, "experiment log, June 2026") for r in LOGGED]
    ladder.append(("water-vapour lines, ln k", "nodes", *swap["june", "ln", "straight"],
                   "recomputed 30 December 2026"))
    ladder.append(("temperature and pressure, ln k", "nodes", *swap["june", "ln", "ln"],
                   "recomputed 30 December 2026"))
    write_csv("table_ladder.csv", ("step", "kind", "moist error (W m-2)", "dry error (W m-2)",
                                   "source"),
              [(a, b, round(m, 1), round(d, 1), s) for a, b, m, d, s in ladder])


def save_nodes(paths):
    """The continuum's coefficient of 800-980 cm^-1 at 290 K and 1000 hPa, at each table's nodes."""
    from climt._components.cork.optics.correlated_k import load_k_table
    out = {}
    for name, path in paths.items():
        t = load_k_table(path)
        ib = int(np.argmin(abs(t["band_wavenumber_limits"][:, 0] - 800.0)))
        it = int(np.argmin(abs(t["temperature_grid"] - 290.0)))
        ip = int(np.argmin(abs(t["pressure_grid_log"] - np.log(1e5))))
        out[f"{name}_x"] = t["h2o_vmr_grid"]
        out[f"{name}_k"] = t["continuum_kappa"][ib, it, ip]
    np.savez(os.path.join(ARTIFACTS, "continuum_nodes.npz"), **out)


def write_csv(name, header, rows):
    with open(os.path.join(ARTIFACTS, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


BLUE, ORANGE, GRAY = "#257de0", "#f47230", "#9c9c9c"
INK, SOFT, GRID = "#191919", "#666666", "#e6e6e6"


def new_axes(size):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": SOFT,
                         "xtick.color": SOFT, "ytick.color": INK})
    fig, ax = plt.subplots(figsize=size, facecolor="white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#c8c8c8")
    ax.set_axisbelow(True)
    return fig, ax


def figure_ladder(out):
    from matplotlib.patches import Patch
    with open(os.path.join(ARTIFACTS, "table_ladder.csv"), encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    color = {"start": GRAY, "bands": BLUE, "nodes": ORANGE}
    fig, ax = new_axes((9, 4.6))
    y = np.arange(len(rows))
    err = [float(r["moist error (W m-2)"]) for r in rows]
    ax.barh(y, err, height=0.58, color=[color[r["kind"]] for r in rows])
    for i, e in enumerate(err):
        ax.text(e + 0.7, i, f"{e:.1f}", va="center", color=INK)
    ax.set_yticks(y, [r["step"] for r in rows])
    ax.tick_params(axis="y", length=0)
    ax.invert_yaxis()
    ax.set_xlim(0, 62)
    ax.xaxis.grid(True, color=GRID, lw=1)
    ax.set_xlabel("Outgoing longwave trapped in excess of line by line (W m$^{-2}$)")
    ax.legend(handles=[Patch(color=BLUE, label="changed the bands"),
                       Patch(color=ORANGE, label="changed how we go between entries")],
              loc="lower right", frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=160)


def figure_straight_line(out):
    d = np.load(os.path.join(ARTIFACTS, "continuum_nodes.npz"))
    x, k = d["june_x"], d["june_k"]
    i = int(np.argmin(abs(x - 0.01)))
    f = np.linspace(0.0, 1.0, 101)
    between = 10.0 ** (np.log10(x[i]) + f * np.log10(x[i + 1] / x[i]))
    straight = k[i] * (1 - f) + k[i + 1] * f
    ln_k = np.exp(np.log(k[i]) * (1 - f) + np.log(k[i + 1]) * f)
    m = int(np.argmin(abs(np.log(d["december_x"] / np.sqrt(x[i] * x[i + 1])))))
    xm, km = float(d["december_x"][m]), float(d["december_k"][m])
    fig, ax = new_axes((7.2, 4.4))
    ax.plot(between, 1e3 * straight, color=ORANGE, lw=2)
    ax.plot(between, 1e3 * ln_k, color=BLUE, lw=2)
    dots = dict(ms=9, mec="white", mew=2, ls="none", clip_on=False, zorder=3)
    ax.plot(x[i:i + 2], 1e3 * k[i:i + 2], "o", color=INK, **dots)
    ax.plot([xm], [1e3 * km], "D", color=INK, **dots)
    ax.set_xscale("log")
    ax.set_xticks([0.01, 0.0316, 0.1], ["0.01", "0.032", "0.1"])
    ax.xaxis.set_minor_formatter("")
    ax.yaxis.grid(True, color=GRID, lw=1)
    ax.set_ylim(0, 6.4)
    ax.set_xlabel("Water vapour (mole fraction)")
    ax.set_ylabel("Absorption coefficient (10$^{-3}$ m$^2$ kg$^{-1}$)")
    ax.text(0.0235, 2.75, "straight line in k", ha="right", color=INK)
    ax.text(0.0575, 1.35, "straight line in ln k", ha="left", color=INK)
    ax.text(0.0345, 0.28, "value calculated in December", ha="left", color=SOFT)
    ax.text(0.094, 6.05, "entries of the June table", ha="right", color=SOFT)
    fig.tight_layout()
    fig.savefig(out, dpi=160)
    print(f"at X = {xm:.4f}: calculated {km:.3e}, straight line in k "
          f"{np.interp(np.log(xm), np.log(between), straight) / km:.2f} times that, "
          f"in ln k {np.interp(np.log(xm), np.log(between), ln_k) / km:.2f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--compute", action="store_true")
    ap.add_argument("--figure", choices=("ladder", "straight-line"))
    ap.add_argument("--out")
    ap.add_argument("--one", nargs=4, metavar=("TABLE", "X_RULE", "TP_RULE", "Q_DRY"),
                    help="one pair of rules, in this process (used by --compute)")
    a = ap.parse_args()
    if a.one:
        print("RESULT", *column_errors(a.one[0], a.one[1], a.one[2], float(a.one[3])))
    if a.compute:
        compute()
    if a.figure:
        (figure_ladder if a.figure == "ladder" else figure_straight_line)(a.out)


if __name__ == "__main__":
    main()
