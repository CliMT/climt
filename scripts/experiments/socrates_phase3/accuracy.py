"""Accuracy of 2 against 8 g-points (SOCRATES Phase 3, D7; climt-dev).

For each planet and for the _g2 and _g8 tables on shipped and SOCRATES edges:

- LW against line-by-line (lbl_{planet}.npz, binned onto the table's edges):
  OLR, surface downward LW, per-band TOA up and surface down, max and
  column-mean |dQ| (K/day). linepyline's interfaces are [0, midpoints of
  p_mid, ps], not climt's, so the LBL band-integrated net flux Fup - Fdn is
  interpolated linearly in ln p onto climt's interfaces (the LBL TOA value,
  at p = 0, is placed at climt's top interface) and the LBL heating rate
  g/cp dF/dp is computed on climt's layers, the same layers as CORK's.
  Layers whose top interface lies above (at lower pressure than) the first
  interior LBL interface p_int_lbl[1] are left out of the LW max and mean
  |dQ| (the LBL flux there is a placed value, not an interpolation); the
  same mask is used for every edge set and ngpt. SW is not masked.
- SW against the _g32 table (shipped edges only): absorbed SW in the
  atmosphere and at the surface, per band, max and column-mean |dQ|.
- Wall time per CORK call, median of 20 calls.

Outputs in debug_data/socrates_phase3/: accuracy_{planet}.csv, accuracy.png,
and the "g-point accuracy" section of REPORT.md.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import sympl

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
from columns import CASE_SETUP, planet_env, prepare_state  # noqa: E402
from climt._components.cork import CorkLongwaveRadiation, CorkShortwaveRadiation  # noqa: E402

OUT = REPO / "debug_data" / "socrates_phase3"
SHIPPED = REPO / "climt" / "_data" / "cork" / "correlated_k"
TABLES = HERE / "tables"
PLANETS = list(CASE_SETUP)
NGPTS = (2, 8)
LW_NGPTS = {"shipped": (2, 4, 8), "socrates": (2, 8)}   # g4: candidate LW default (tables/)
NCALLS = 20


def table_path(planet, kind, edges, n):
    if edges == "shipped":
        p = SHIPPED / f"{planet}_{kind}_g{n}.nc"
        return p if p.exists() else TABLES / f"{planet}_{kind}_g{n}.nc"
    return TABLES / f"{planet}_{kind}_soc_g{n}.nc"


def col(diag, key):
    v = np.asarray(diag[key].values)
    return v.reshape(v.shape[0], -1, *v.shape[3:])[:, 0]     # (nlev[, nband]), bottom-up


def run_cork(planet, kind, table, timed=False):
    with planet_env(planet):
        cls = CorkLongwaveRadiation if kind == "lw" else CorkShortwaveRadiation
        comp = cls(optics="correlated_k", table=str(table))
        state = prepare_state(planet, comp)
        _, diag = comp(state)
        t = np.nan
        if timed:
            ts = []
            for _ in range(NCALLS):
                t0 = time.perf_counter()
                comp(state)
                ts.append(time.perf_counter() - t0)
            t = float(np.median(ts)) * 1e3
        g = sympl.get_constant("gravitational_acceleration", "m/s^2")
        cp = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
        p_int = np.asarray(state["air_pressure_on_interface_levels"].values).reshape(-1)
    import xarray as xr
    with xr.open_dataset(table) as ds:
        lim = ds["band_wavenumber_limits"].values
        edges = np.concatenate([lim[:, 0], lim[-1:, 1]]).astype(float)
    return diag, t, g, cp, p_int, edges


def lbl_binned(lbl, edges):
    """Per-band TOA up and surface down (W/m^2) on ``edges`` from LBL spectra."""
    nu, dnu = lbl["nu"], float(lbl["dnu"])
    up, dn = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (nu >= lo - 1e-6) & (nu < hi - 1e-6)
        up.append(lbl["lw_up"][0, m].sum() * dnu)
        dn.append(lbl["lw_dn"][-1, m].sum() * dnu)
    return np.array(up), np.array(dn)


def lbl_heating(lbl, edges, g, cp, p_int):
    """LBL heating (K/day, bottom-up) on climt's interfaces ``p_int`` (bottom-up).

    The LBL net flux on linepyline's interfaces (TOA first, p = 0 at the top)
    is interpolated linearly in ln p onto climt's interfaces; the p = 0 value
    is placed at climt's top interface.
    """
    nu = lbl["nu"]
    m = (nu >= edges[0] - 1e-6) & (nu < edges[-1] - 1e-6)
    dnu = float(lbl["dnu"])
    fnet = (lbl["lw_up"][:, m] - lbl["lw_dn"][:, m]).sum(axis=1) * dnu   # TOA first
    p_lbl = np.asarray(lbl["p_int_lbl"], dtype=float)
    pc = np.asarray(p_int, dtype=float)[::-1]                             # TOA first
    assert p_lbl[0] == 0.0 and 0.0 < pc[0] < p_lbl[1]
    x = np.log(np.concatenate(([pc[0]], p_lbl[1:])))
    f = np.interp(np.log(pc), x, fnet)
    q = g / cp * np.diff(f) / np.diff(pc) * 86400.0                       # TOA first
    return q[::-1]                                                        # bottom-up


def stats(dq, p_int, keep=None):
    w = np.abs(np.diff(p_int))
    if keep is None:
        keep = np.ones(len(dq), dtype=bool)
    dq, w = dq[keep], w[keep]
    w = w / w.sum()
    return float(np.max(np.abs(dq))), float(np.sum(w * np.abs(dq)))


LW_MASKED = {}   # planet -> number of top layers left out of LW |dQ| stats


def lw_keep(lbl, p_int):
    """Bottom-up mask: keep layers whose top interface is at p >= p_int_lbl[1]."""
    p_top = np.asarray(p_int, dtype=float)[1:]               # layer tops, bottom-up
    return p_top >= float(lbl["p_int_lbl"][1])


def planck_below_10(Ts):
    h, c, k = 6.62607015e-34, 2.99792458e8, 1.380649e-23
    nu = np.linspace(1.0, 10.0, 2001) * 100.0                # m^-1
    B = 2 * h * c**2 * nu**3 / np.expm1(h * c * nu / (k * Ts))
    return float(np.pi * np.trapezoid(B, nu))


def lw_rows(planet, lbl, edges_kind, n, rows):
    diag, t, g, cp, p_int, edges = run_cork(planet, "lw", table_path(planet, "lw", edges_kind, n), timed=True)
    up_b = col(diag, "upwelling_longwave_flux_in_air_per_band")[-1]
    dn_b = col(diag, "downwelling_longwave_flux_in_air_per_band")[0]
    ref_up, ref_dn = lbl_binned(lbl, edges)
    q_c = col(diag, "air_temperature_tendency_from_longwave")
    dq = q_c - lbl_heating(lbl, edges, g, cp, p_int)
    keep = lw_keep(lbl, p_int)
    LW_MASKED[planet] = int((~keep).sum())
    mx, mean = stats(dq, p_int, keep)
    base = dict(planet=planet, kind="lw", edges=edges_kind, ngpt=n)
    rows.append({**base, "band": "total", "nu_lo": edges[0], "nu_hi": edges[-1], "quantity": "olr",
                 "cork": up_b.sum(), "ref": ref_up.sum()})
    rows.append({**base, "band": "total", "nu_lo": edges[0], "nu_hi": edges[-1], "quantity": "sfc_dn",
                 "cork": dn_b.sum(), "ref": ref_dn.sum()})
    for b in range(len(up_b)):
        bb = dict(band=b, nu_lo=edges[b], nu_hi=edges[b + 1])
        rows.append({**base, **bb, "quantity": "toa_up", "cork": up_b[b], "ref": ref_up[b]})
        rows.append({**base, **bb, "quantity": "sfc_dn", "cork": dn_b[b], "ref": ref_dn[b]})
    for qn, v in (("max_abs_dQ", mx), ("mean_abs_dQ", mean), ("time_ms", t)):
        rows.append({**base, "band": "total", "quantity": qn, "cork": v, "ref": np.nan})


def sw_absorption(diag):
    up = col(diag, "upwelling_shortwave_flux_in_air_per_band")
    dn = col(diag, "downwelling_shortwave_flux_in_air_per_band")
    net = dn - up                                    # (nint, nband), bottom-up
    return net[-1] - net[0], net[0]                  # atmosphere, surface


def sw_rows(planet, n, ref, rows):
    diag, t, g, cp, p_int, edges = run_cork(planet, "sw", table_path(planet, "sw", "shipped", n), timed=True)
    atm, sfc = sw_absorption(diag)
    atm_r, sfc_r = sw_absorption(ref)
    dq = col(diag, "air_temperature_tendency_from_shortwave") - col(ref, "air_temperature_tendency_from_shortwave")
    mx, mean = stats(dq, p_int)
    base = dict(planet=planet, kind="sw", edges="shipped", ngpt=n)
    rows.append({**base, "band": "total", "nu_lo": edges[0], "nu_hi": edges[-1], "quantity": "abs_atm",
                 "cork": atm.sum(), "ref": atm_r.sum()})
    rows.append({**base, "band": "total", "nu_lo": edges[0], "nu_hi": edges[-1], "quantity": "abs_sfc",
                 "cork": sfc.sum(), "ref": sfc_r.sum()})
    for b in range(len(atm)):
        bb = dict(band=b, nu_lo=edges[b], nu_hi=edges[b + 1])
        rows.append({**base, **bb, "quantity": "abs_atm", "cork": atm[b], "ref": atm_r[b]})
        rows.append({**base, **bb, "quantity": "abs_sfc", "cork": sfc[b], "ref": sfc_r[b]})
    for qn, v in (("max_abs_dQ", mx), ("mean_abs_dQ", mean), ("time_ms", t)):
        rows.append({**base, "band": "total", "quantity": qn, "cork": v, "ref": np.nan})


def planet_frame(planet):
    lbl = dict(np.load(OUT / f"lbl_{planet}.npz"))
    rows = []
    for edges_kind in ("shipped", "socrates"):
        for n in LW_NGPTS[edges_kind]:
            lw_rows(planet, lbl, edges_kind, n, rows)
    ref, *_ = run_cork(planet, "sw", TABLES / f"{planet}_sw_g32.nc")
    for n in NGPTS:
        sw_rows(planet, n, ref, rows)
    df = pd.DataFrame(rows)
    df["diff"] = df["cork"] - df["ref"]
    return df


def figure(frames):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(len(frames), 2, figsize=(11, 3.2 * len(frames)), squeeze=False)
    for i, (planet, df) in enumerate(frames.items()):
        for j, (kind, q, lab) in enumerate((("lw", "toa_up", "ΔOLR per band vs LBL"),
                                            ("sw", "abs_atm", "Δ atmospheric SW absorption vs g32"))):
            ax = axes[i, j]
            sel = df[(df.kind == kind) & (df.edges == "shipped") & (df.quantity == q) & (df.band != "total")]
            ns = LW_NGPTS["shipped"] if kind == "lw" else NGPTS
            wd = 0.8 / len(ns)
            for k, n in enumerate(ns):
                s = sel[sel.ngpt == n]
                x = np.arange(len(s)) + (k - (len(ns) - 1) / 2) * wd
                ax.bar(x, s["diff"], width=wd, label=f"g{n}")
                ax.set_xticks(np.arange(len(s)))
                ax.set_xticklabels([f"{a:.0f}–{b:.0f}" for a, b in zip(s.nu_lo, s.nu_hi)], fontsize=8)
            ax.axhline(0, color="k", lw=0.6)
            ax.set_title(f"{planet}: {lab}", fontsize=9)
            ax.set_ylabel("W m⁻²")
            ax.set_xlabel("band (cm⁻¹)")
            ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "accuracy.png", dpi=130)


def pick(df, kind, edges, n, q):
    s = df[(df.kind == kind) & (df.edges == edges) & (df.ngpt == n) & (df.band == "total") & (df.quantity == q)]
    return float(s["diff"].iloc[0]) if q not in ("max_abs_dQ", "mean_abs_dQ", "time_ms") else float(s["cork"].iloc[0])


def report(frames):
    lines = ["## g-point accuracy", "",
             "LW: CORK minus line-by-line (linepyline, dnu 0.1, D 1.66, pseudo-Voigt, unbinned) on the "
             "table's own band range. LW ΔQ: CORK heating minus LBL heating on climt's layers; the LBL "
             "net flux (on linepyline's interfaces [0, midpoints, ps]) is interpolated linearly in ln p "
             "onto climt's interfaces, its p = 0 value placed at climt's top interface. LW max and mean |ΔQ| leave out climt layers whose "
             "top interface lies above the first interior LBL interface (the LBL flux there is placed, not "
             "interpolated); same mask for every edge set and ngpt; SW is not masked. "
             "SW: CORK minus the g32 table on shipped edges. ΔQ in K/day; "
             "column mean is pressure-weighted. Time: median of 20 CORK calls, 30 layers, one column.", ""]
    checks = []
    for planet, df in frames.items():
        c = np.load(OUT / f"columns_{planet}.npz")
        lines += [f"### {planet}", "",
                  "| kind | edges | ngpt | Δ TOA (OLR / SW atm abs) | Δ surface (LW down / SW abs) | max abs ΔQ | mean abs ΔQ | ms/call |",
                  "|---|---|---|---|---|---|---|---|"]
        for kind, edges_list, q1, q2 in (("lw", ("shipped", "socrates"), "olr", "sfc_dn"),
                                         ("sw", ("shipped",), "abs_atm", "abs_sfc")):
            for edges in edges_list:
                for n in (LW_NGPTS[edges] if kind == "lw" else NGPTS):
                    lines.append(f"| {kind} | {edges} | {n} | {pick(df, kind, edges, n, q1):+.2f} | "
                                 f"{pick(df, kind, edges, n, q2):+.2f} | {pick(df, kind, edges, n, 'max_abs_dQ'):.3f} | "
                                 f"{pick(df, kind, edges, n, 'mean_abs_dQ'):.3f} | {pick(df, kind, edges, n, 'time_ms'):.2f} |")
                if kind == "lw":
                    e2, e8 = abs(pick(df, kind, edges, 2, "olr")), abs(pick(df, kind, edges, 8, "olr"))
                    checks.append((planet, edges, e2, e8))
        lines += ["", f"LW |ΔQ| stats leave out the top {LW_MASKED.get(planet, 0)} layer(s) of 30."]
        lines += ["", f"LW flux below 10 cm⁻¹ dropped by the raised SOCRATES edge "
                      f"(π∫B dν over 1–10 cm⁻¹ at Ts = {float(c['Ts']):.0f} K): "
                      f"{planck_below_10(float(c['Ts'])):.3f} W/m².", ""]
    lines += ["Check (plan Task 7 step 2): |ΔOLR| at g8 ≤ at g2:", ""]
    for planet, edges, e2, e8 in checks:
        lines.append(f"- {planet}, {edges} edges: g2 {e2:.2f}, g8 {e8:.2f} W/m² — {'ok' if e8 <= e2 else 'FAILS'}")
    text = "\n".join(lines) + "\n"
    rep = OUT / "REPORT.md"
    old = rep.read_text() if rep.exists() else "# SOCRATES Phase 3 — report\n"
    if "## g-point accuracy" in old:
        head, _, tail = old.partition("## g-point accuracy")
        nxt = tail.find("\n## ")
        old = head + (tail[nxt + 1:] if nxt >= 0 else "")
    rep.write_text(old.rstrip("\n") + "\n\n" + text)
    return checks


if __name__ == "__main__":
    frames = {}
    for planet in (sys.argv[1:] or PLANETS):
        frames[planet] = planet_frame(planet)
        frames[planet].to_csv(OUT / f"accuracy_{planet}.csv", index=False)
        print(f"wrote accuracy_{planet}.csv", flush=True)
    figure(frames)
    for planet, edges, e2, e8 in report(frames):
        print(f"{planet:16s} {edges:9s} |dOLR| g2 {e2:7.2f}  g8 {e8:7.2f}  {'ok' if e8 <= e2 else 'FAILS'}")
