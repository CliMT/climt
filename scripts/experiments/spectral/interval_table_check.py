"""Check and time the optimizer's interval table (scripts/spectral/optimize/intervals.py)
on the real columns cached by optimizer_feasibility_kappa.py.

    scores    the prototype's score of the three layouts in
              debug_data/spectral/optimizer/search.log, from the interval table: two
              columns, 26 cells, H2O + CO2, base state and doubled CO2
    additive  every interval's error with O3 and CH4 additive, against
              optimizer_feasibility.py's own ("same g") on one column, four gases
    grey      how far the band sum of pi B(nu) dnu, which the interval table uses,
              is from the band integral the builder stores as the Planck fraction
    search    the optimizer's beam search under the prototype's score: 10 bands of
              4 g-points on the 26 cells, against its exhaustive optimum, 8.48
    timing    one column (or --jobs columns in as many processes) with 60 cells, 8
              quadratures, 7 gas states and 5 gases. N2O is not cached: CH4 moved
              by 200 cm-1 takes its place, so the times are real, the errors not
    edges     the prototype's score of the best layouts on automatic candidate edges
              (optimize/cells.py), 26 and 60 cells, against the prototype's 26 cells:
              two columns, H2O + CO2, one g for all bands and g per band
    edgetime  time and memory of the automatic edges for one column (or --jobs
              columns) with 5 gases and 7 gas states
    clouds    the error of the net flux under each cloud, and of the cloud's effect
              (cloudy minus clear), for some layouts, against kfit_clouds.py, on the
              same two columns with H2O + CO2 and the clouds of optimizer_cloud_spectra.py

timing and edgetime take --clouds: with the three clouds of optimizer_cloud_spectra.py.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=4 nice python \
        scripts/experiments/spectral/interval_table_check.py scores
"""
import argparse
import dataclasses
import os
import resource
import sys
import time
import tomllib
from pathlib import Path

os.environ["CLIMT_HITRAN_OFFLINE"] = "1"
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from scripts.spectral.cork.build import nu_grid  # noqa: E402
from scripts.spectral.cork.planck_fraction import _band_planck_fraction, planck_flux  # noqa: E402
from scripts.spectral.data.kappa import mass_fractions  # noqa: E402
from scripts.spectral.optimize import intervals as I  # noqa: E402,E741
from scripts.spectral.optimize.absorption import Absorption  # noqa: E402
from scripts.spectral.optimize.clouds import band_absorption  # noqa: E402
from scripts.spectral.optimize.profiles import Profile, gas_states  # noqa: E402
from scripts.spectral.optimize.settings import (DEFAULT_QUADRATURES, DEFAULT_TOLERANCES,  # noqa: E402
                                                OptimizeSettings, parse_clouds)

CACHE = HERE.parents[2] / "spectral_build" / "optimizer_feasibility"
CASES = ("earth_rce", "earth_mls", "tropical", "polar")
QUADRATURES = [(q[0], q[1:]) if isinstance(q, tuple) else (q, None) for q in DEFAULT_QUADRATURES]
# (quadrature, score in search.log, edges)
LAYOUTS = [
    ((4, None), 8.78, [10, 250, 350, 500, 667, 750, 1250, 1320, 1400, 2000, 3250]),
    ((3, (0.9, 2)), 7.77, [10, 250, 420, 500, 630, 700, 750, 800, 1250, 1320, 1400, 2000, 3250]),
    ((3, None), 8.28, [10, 250, 350, 420, 630, 700, 800, 980, 1180, 1250, 1320, 1400, 2000, 3250]),
]


def column(case, gases):
    """(Profile, Absorption) from the cached arrays."""
    d = np.load(CACHE / f"kappa_{case}.npz")
    p = Profile(name=case, p_mid=d["p_mid"], p_int=d["p_int"], T_mid=d["T_mid"],
                T_surface=float(d["Ts"]), vmr={}, gravity=float(d["g"]),
                heat_capacity=float(d["cp"]), zenith_angle=None, surface_albedo=None)
    x = d["x_h2o"]
    q = np.array([mass_fractions({"H2O": a, "CO2": b}, "air")["H2O"] for a, b in zip(x, d["x_co2"])])
    gas = {g: np.roll(d["CH4"], 2000, axis=1) if g == "N2O" else d[g] for g in gases}
    ab = Absorption(nu=nu_grid(10.0, 3250.0, 0.1), gas=gas, background=np.zeros_like(d["H2O"]),
                    air_mass=np.diff(p.p_int) / p.gravity, T=p.T_mid, p=p.p_mid,
                    h2o_vmr=x, h2o_mass_fraction=q)
    return p, ab, d["H2O_cont"]


def settings(gases, perturbations, quadratures, decouple, clouds=False):
    return OptimizeSettings(
        profiles_search=[], profiles_held_out=[], runtime_gases=gases, axis_sets=[],
        perturbations=perturbations, quadratures=quadratures, candidate_edges_cm1=None,
        fixed_edges_cm1=(), n_cells=60, max_gpoints=160, beam_width=500, cancellation_weight=0.25,
        tolerances=DEFAULT_TOLERANCES, drop_gas_below_W_m2=0.02, decouple_continuum=decouple,
        clouds=overcast() if clouds else ())


def overcast():
    """The clouds of optimizer_cloud_spectra.py, as a recipe gives them."""
    import optimizer_cloud_spectra
    path = optimizer_cloud_spectra.write(optimizer_cloud_spectra.OUT)
    return parse_clouds(tomllib.loads(path.read_text())["optimize"], str(path.parent))


def cmd_scores(a):
    import kfit_screen as S
    import optimizer_feasibility as F
    gases = ("H2O", "CO2")
    cols = [column(c, gases) for c in S.CASES]
    for p, ab, cont in cols:
        print(f"{p.name}: continuum differs from the cached one by at most "
              f"{np.abs(ab.h2o_continuum(1.0) / np.maximum(cont, 1e-30) - 1)[cont > 1e-20].max():.1e}")
    s = settings(gases, {"H2O": (), "CO2": (2.0,)}, [q for q, *_ in LAYOUTS], True)
    t = I.interval_errors([c[0] for c in cols], [c[1] for c in cols], s, gases, S.BASE, 1)
    v, pen = F.proto_vectors(t.error)
    for iq, (q, log, edges) in enumerate(LAYOUTS):
        ix = [S.BASE.index(e) for e in edges]
        path = [(i, j, iq) for i, j in zip(ix[:-1], ix[1:])]
        print(f"quadrature {q}, {len(path)} bands: score {F.score_layout(v, pen, path):.3f}, "
              f"log {log}")
    old = np.load(CACHE / "intervals_base.npz")["e"]
    for iq, name in enumerate(("gl4", "split2+1", "gl3")):
        d = t.error[:, :, iq] - old[:, :, F.QUADS.index(name)]
        print(f"{name}: largest change of any interval's error {np.nanmax(np.abs(d)):.4f} W m-2")


def cmd_additive(a):
    import kfit_screen as S
    import optimizer_feasibility as F
    gases = ("H2O", "CO2", "O3", "CH4")
    p, ab, _ = column("tropical", gases)
    s = settings(gases, {"H2O": (), "CO2": (2.0,), "O3": (0.0,), "CH4": (2.0,)},
                 [(q[0], q[1:]) if isinstance(q, tuple) else (q, None) for q in DEFAULT_QUADRATURES],
                 True)
    everywhere = np.ones((len(S.BASE) - 1, len(S.BASE), 2), bool)
    t = I.interval_errors([p], [ab], s, gases[:2], S.BASE, 1, stored=everywhere)
    old = np.load(CACHE / "intervals4_tropical.npz")["e"][:, :, F.CHEAP.index("same g")]
    old = old[:, :, :, [list(F.STATES4).index(k) for k in ("base", "2xCO2", "noO3", "2xCH4")]]
    assert t.states == ["base", "2 x CO2", "no O3", "2 x CH4"]
    d = np.abs(t.error[:, :, :, 0] - old)
    print("largest change of any interval's error, W m-2, by state: "
          + ", ".join(f"{k} {np.nanmax(d[:, :, :, i]):.4f}" for i, k in enumerate(t.states))
          + f" (largest error itself {np.nanmax(np.abs(t.error)):.1f})")


def cmd_grey(a):
    import kfit_screen as S
    nu = nu_grid(10.0, 3250.0, 0.1)
    st = I.cell_slices(nu, S.BASE)
    for T in (200.0, 250.0, 300.0):
        B = planck_flux(nu, T) * 0.1
        got = np.array([B[i:j].sum() for i, j in zip(st[:-1], st[1:])])
        want = np.array([_band_planck_fraction(lo, hi, T) for lo, hi in zip(S.BASE[:-1], S.BASE[1:])]
                        ) * 5.670374419e-8 * T ** 4
        print(f"{T:.0f} K: band sum minus band integral, W m-2: largest {np.abs(got - want).max():.4f}, "
              f"total {np.sum(got - want):+.4f}")


def cmd_search(a):
    import kfit_screen as S
    import optimizer_feasibility as F

    from scripts.spectral.optimize import search as R
    gases = ("H2O", "CO2")
    cols = [column(c, gases) for c in S.CASES]
    s = settings(gases, {"H2O": (), "CO2": (2.0,)}, [(4, None)], True)
    t = I.interval_errors([c[0] for c in cols], [c[1] for c in cols], s, gases, S.BASE, 1)
    v, pen = F.proto_vectors(t.error)
    # one group per component, so that mean_ratio times their number is sum |x|
    m = v.shape[-1]
    rows = R._rows(m * v[:, :, :, None, :], {k: slice(k, k + 1) for k in range(m)}, pen)
    for width in (10, 100, 500):
        layout = R._beam(rows, [4], 40, width, (), 1)[40][0]
        better = R._polish(rows, layout, [4], set(), True)
        print(f"width {width:3d}: {len(layout)} bands, score {F.score_layout(v, pen, layout):.3f}, "
              f"after polish {F.score_layout(v, pen, better):.3f}; edges "
              + " ".join(f"{S.BASE[i]:g}" for i, _, _ in layout) + f" {S.BASE[-1]:g}")


def cmd_clouds(a):
    import kfit_clouds as K
    import kfit_screen as S
    gases = ("H2O", "CO2")
    spectra = K.CloudSpectra()
    s = settings(gases, {"H2O": (), "CO2": (2.0,)}, [q for q, *_ in LAYOUTS], True, clouds=True)
    names = {(4, None): "gl4", (3, None): "gl3", (3, (0.9, 2)): "split2+1"}
    print("error of net flux (up minus down), W m-2, as optimizer / kfit_clouds.py; "
          "'effect' is cloudy minus clear")
    worst = {"cloudy": 0.0, "effect": 0.0}
    for case in S.CASES:
        p, ab, _ = column(case, gases)
        t = I.interval_errors([p], [ab], s, gases, S.BASE, 1)
        C = S.Case(case)
        for iq, (q, _, edges) in enumerate(LAYOUTS):
            ix = [S.BASE.index(e) for e in edges]
            e = I.layout_error(t, tuple((i, j, iq) for i, j in zip(ix[:-1], ix[1:])))[0]
            gq = S.quad(names[q])
            clear, lbl_clear = C.ck(1, edges, gq), C.lbl_bands(1, edges)
            for cloud in s.clouds:
                k = t.states.index(cloud.name)
                case_ = K.CloudCase(C, spectra, cloud.name)
                r = K.metrics(C, lbl_clear, C.lbl_bands(1, edges, case_.lbl), clear,
                              C.ck(1, edges, gq, case_.band_tau(edges)))
                # Net flux is the OLR at the top, and at the surface a black surface's
                # emission minus the flux down. kfit_clouds.py's effect at the top is
                # clear OLR minus cloudy, at the surface cloudy flux down minus clear.
                rows = {"cloudy": (e[k], (r["d_olr"], -r["d_sfc"])),
                        "effect": (e[k] - e[0], (-r["d_cre_toa"], -r["d_cre_sfc"]))}
                line = f"{case:10s} {names[q]:8s} {len(ix) - 1:2d} bands {cloud.name:14s}"
                for what, (mine, other) in rows.items():
                    mine = mine[[0, -1]]
                    worst[what] = max(worst[what], np.abs(mine - other).max())
                    line += (f"  {what}: top {mine[0]:+.4f} / {other[0]:+.4f}, "
                             f"surface {mine[1]:+.4f} / {other[1]:+.4f}")
                print(line)
    print("largest difference, W m-2: " + ", ".join(f"{k} {x:.1e}" for k, x in worst.items()))


def cmd_timing(a):
    gases = ("H2O", "CO2", "O3", "CH4", "N2O")
    s = settings(gases, {**{g: (2.0,) for g in gases}, "CO2": (2.0, 4.0)},
                 [(q[0], q[1:]) if isinstance(q, tuple) else (q, None) for q in DEFAULT_QUADRATURES],
                 not a.coupled, a.clouds)
    cols = [column(c, gases)[:2] for c in CASES[:a.jobs]]
    nu = cols[0][1].nu
    edges = np.append(nu[np.linspace(0, nu.size - 1, 61).astype(int)[:-1]], 3250.0)
    axis_set = () if a.axes == "none" else tuple(a.axes.split(","))
    print(f"{a.jobs} column(s), axes {axis_set}, {len(gas_states(s))} states, "
          f"{len(s.quadratures)} quadratures, {len(edges) - 1} cells, "
          f"{'coupled' if a.coupled else 'band-grey'} continuum, {len(s.clouds)} clouds")
    if a.jobs == 1:
        I.net_flux(np.ones((2, 2)), np.ones((2, 2)), np.ones(2))      # compile
        (p, ab), starts = cols[0], I.cell_slices(nu, edges)
        t0 = time.time()
        cloud_k = band_absorption(s, edges)
        r = I._reference(p, ab, s, axis_set, starts, cloud_k.spectra)
        t1 = time.time()
        c = I._column(r, ab, s, axis_set, starts, cloud_k)
        t2 = time.time()
        print(f"  line-by-line {t1 - t0:.1f} s, sorting the cells {t2 - t1:.1f} s "
              f"({sum(k.nbytes for k in c.cells) / 1e6:.0f} MB, {c.cells[0].shape[0]} parts)")
    t0 = time.time()
    t = I.interval_errors([c[0] for c in cols], [c[1] for c in cols], s, axis_set, edges, a.jobs)
    print(f"  interval_errors {time.time() - t0:.1f} s; error {t.error.nbytes / 1e6:.0f} MB; stored in "
          f"{t.stored.sum((0, 1))} of {60 * 61 // 2} intervals")
    for who in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN):
        print(f"  peak memory {'of a child' if who else 'of this process'} "
              f"{resource.getrusage(who).ru_maxrss / 1e9:.2f} GB")


def best_scores(t, totals, width):
    """{(per band g, total): (prototype score, bands)} of the best layout of at
    most ``total`` g-points on the interval table ``t``."""
    import optimizer_feasibility as F

    from scripts.spectral.optimize import search as R
    v, pen = F.proto_vectors(t.error)
    m = v.shape[-1]     # one group per component: mean_ratio times their number is sum |x|
    rows = R._rows(m * v[:, :, :, None, :], {k: slice(k, k + 1) for k in range(m)}, pen)
    gpoints = [n for n, _ in QUADRATURES]
    out = {}
    for per_band in (False, True):
        if per_band:
            found = R._beam(rows, gpoints, max(totals), width, (), 1)
            found = {total: x[0] for total, x in found.items()}
        else:
            found = {}
            for q, g in enumerate(gpoints):
                one = R._Rows(rows.v[q::rows.nq], rows.penalty[q::rows.nq], rows.bounds, rows.n, 1)
                for total, x in R._beam(one, [g], max(totals), width, (), 1).items():
                    layout = tuple((i, j, q) for i, j, _ in x[0])
                    if total not in found or rows.value(layout) < rows.value(found[total]):
                        found[total] = layout
        found = {total: R._polish(rows, x, gpoints, set(), not per_band)
                 for total, x in found.items()}
        for target in totals:
            score, layout = min((F.score_layout(v, pen, x), x)
                                for total, x in found.items() if total <= target)
            out[per_band, target] = score, len(layout)
    return out


def cmd_edges(a):
    import kfit_screen as S

    from scripts.spectral.optimize.cells import candidate_edges
    gases = ("H2O", "CO2")
    cols = [column(c, gases)[:2] for c in S.CASES]
    ps, abs_ = [c[0] for c in cols], [c[1] for c in cols]
    s = settings(gases, {"H2O": (), "CO2": (2.0,)}, QUADRATURES, True)
    sets = {"prototype 26": np.array(S.BASE, float)}
    for n in (26, 60):
        t0 = time.time()
        sets[f"automatic {n}"] = candidate_edges(ps, abs_, dataclasses.replace(s, n_cells=n), gases,
                                                 (10.0, 3250.0))
        print(f"automatic {n} edges in {time.time() - t0:.1f} s: "
              + " ".join(f"{e:.1f}" for e in sets[f"automatic {n}"]))
    if a.union:
        sets["automatic 26 + prototype"] = np.unique(
            np.concatenate([sets["automatic 26"], sets["prototype 26"]]))
    totals = (24, 36, 48, 60)
    print(f"prototype score (lower is better), beam width {a.width}, at most "
          + ", ".join(map(str, totals)) + " g-points")
    for name, edges in sets.items():
        t = I.interval_errors(ps, abs_, s, gases, edges, 1)
        got = best_scores(t, totals, a.width)
        for per_band, label in ((False, "one g     "), (True, "g per band")):
            print(f"  {name:24s} {label} " + "  ".join(
                f"{got[per_band, n][0]:6.3f} ({got[per_band, n][1]:2d} bands)" for n in totals))


def cmd_edgetime(a):
    from scripts.spectral.optimize.cells import candidate_edges
    gases = ("H2O", "CO2", "O3", "CH4", "N2O")
    s = settings(gases, {**{g: (2.0,) for g in gases}, "CO2": (2.0, 4.0)}, QUADRATURES, True, a.clouds)
    cols = [column(CASES[k % len(CASES)], gases)[:2] for k in range(a.jobs)]
    I.net_flux(np.ones((2, 2)), np.ones((2, 2)), np.ones(2))      # compile
    t0 = time.time()
    candidate_edges([c[0] for c in cols], [c[1] for c in cols], s, ("H2O", "CO2"),
                    (10.0, 3250.0))
    print(f"{a.jobs} column(s), {len(gas_states(s))} states, {len(gases)} gases, {len(s.clouds)} clouds, "
          f"{cols[0][0].p_mid.size} layers: {time.time() - t0:.1f} s, peak memory "
          f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9:.2f} GB")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("scores")
    sub.add_parser("additive")
    sub.add_parser("grey")
    sub.add_parser("search")
    p = sub.add_parser("timing")
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--axes", default="H2O,CO2", help="comma-separated axis gases, or none")
    p.add_argument("--coupled", action="store_true", help="continuum in the sorted sum")
    p.add_argument("--clouds", action="store_true", help="with three overcast clouds")
    sub.add_parser("clouds")
    p = sub.add_parser("edges")
    p.add_argument("--width", type=int, default=500)
    p.add_argument("--union", action="store_true", help="also score automatic + prototype edges")
    p = sub.add_parser("edgetime")
    p.add_argument("--jobs", type=int, default=1, help="number of columns")
    p.add_argument("--clouds", action="store_true", help="with three overcast clouds")
    a = ap.parse_args()
    globals()["cmd_" + a.cmd](a)


if __name__ == "__main__":
    main()
