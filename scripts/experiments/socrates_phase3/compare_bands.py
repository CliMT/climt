"""Band-by-band CORK vs SOCRATES with counterfactual causes (SOCRATES Phase 3, D4; climt-dev).

For each planet and kind, CORK runs with the SOCRATES-edged table at the
shipped g-point count (``_soc_g8``; Joy chose g8 for every shipped table) and
SOCRATES with its own spectral file, on the shared planet column
(``columns.py``). Per SOCRATES band b:

    ΔF_b = F_CORK,b − F_SOC,b

at the top of the atmosphere (upward: OLR in LW, reflected sunlight in SW)
and at the surface (downward), and the largest |ΔQ_b| over the column, where
the band heating rate is Q_b = (g/cp)·(Fnet_b(bottom) − Fnet_b(top))/(p_bottom − p_top)
with Fnet_b = F↑_b − F↓_b, computed the same way from both models' band fluxes.

Causes are decided by counterfactual runs. Each switches one thing off (or
replaces one side by a converged reference) and re-measures ΔF_b:

- ``kdist`` (LW): CORK replaced by line-by-line (lbl_{planet}.npz, binned on
  SOCRATES's edges; same line list, line shape and continuum as the tables).
  What it removes is CORK's whole k-distribution error: quadrature, the
  correlated-k assumption and table interpolation. TOA and surface only.
- ``quadrature`` (SW): CORK at 32 g-points (``_soc_g32``) instead of 8.
  The ``_soc_g32`` SW tables are committed; ``build_tables.py --variant soc_g32``
  (linepyline env) rebuilds them.
- ``continuum``: SOCRATES without blocks 18 and 19 (``no_continuum`` copy),
  CORK from kappa sampled with MT_CKD off (``_soc_g8_nocont``; Hab2's tables
  carry no continuum, so its own table is used). With MT_CKD off linepyline
  keeps each H2O line's 25 cm^-1 base, so CORK loses the continuum less that
  base.
- ``rayleigh`` (SW): both sides without Rayleigh scattering (SOCRATES
  ``no_rayleigh`` copy; CORK table copy with ``rayleigh_coefficient`` = 0).
- ``absorber``: SOCRATES with N2 and Ar mole fractions set to zero (CORK's
  tables have no N2 or Ar absorption: N2 is only a broadener and no CIA is
  added). This also removes SOCRATES's N2–N2 continuum, which ``continuum``
  removes too, and, in SW, N2's and Ar's Rayleigh scattering: the SOCRATES SW
  files use per-gas Rayleigh coefficients weighted by gas mass fraction
  (block 3 subtype 1; grey_opt_prop.F90, ip_rayleigh_custom), so ``absorber``
  is confounded with ``rayleigh`` in SW. Where the spectral file has no N2 or
  Ar (Hab2 and Mars LW, Ar in Hab1) nothing is zeroed and the run says so.
- ``cutoff``, ``isotopologues``, ``cutoff+iso`` (where the tables exist:
  Hab2 and Mars, from line_variants.py): CORK rebuilt with CO2 lines cut at
  100 cm^-1 instead of linepyline's 25, with all CO2 isotopologues instead of
  the main one (only inside the ranges of the HITRAN .par files on disk:
  565–775, 1718–2665, 3348–3874, 4445–5255 cm^-1), or both.

The fraction a counterfactual removes is f = 1 − |ΔF_cf| / |ΔF|, with
|ΔF| = sqrt(ΔF_toa² + ΔF_sfc²). Tag per band and kind:
``ok`` if |ΔF_toa| and |ΔF_sfc| are both below T_ok; else the cause with the
largest f if f ≥ F_CAUSE; else ``unexplained``. An ``unexplained`` LW band gets the note
"CORK ≈ LBL" when CORK − LBL is below SOC_SIDE·|ΔF| (CORK − LBL = ΔF − ΔF_kdist),
i.e. the difference lies between SOCRATES and line-by-line. Untested candidates
are noted as conjectures (CONJECTURES: range, planets, note), e.g. a
sub-Lorentzian CO2 far wing (χ-factor; REPORT.md: undetermined from the files).

Outputs in debug_data/socrates_phase3/: bands_{planet}.csv, bands_{planet}.png,
and the "Band by band" section of REPORT.md.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import sympl

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import spectral_text as st  # noqa: E402
from columns import CASE_SETUP, planet_env, prepare_state  # noqa: E402
from counterfactual_files import make_counterfactuals, socrates_path  # noqa: E402
from climt import SocratesLongwave, SocratesShortwave  # noqa: E402
from climt._components.cork import CorkLongwaveRadiation, CorkShortwaveRadiation  # noqa: E402

OUT = REPO / "debug_data" / "socrates_phase3"
TABLES = HERE / "tables"
CF_TABLES = OUT / "tables_cf"
PLANETS = list(CASE_SETUP)
NGPT = 8
MISSING_GASES = ("mole_fraction_of_nitrogen_in_air", "mole_fraction_of_argon_in_air")
LINE_VARIANTS = {"cutoff": "_cut100", "isotopologues": "_alliso",
                 "cutoff+iso": "_cut100_alliso"}
BASE_CAUSES = {"lw": ("kdist", "continuum", "absorber"),
               "sw": ("quadrature", "continuum", "rayleigh", "absorber")}


def causes(planet, kind):
    """Counterfactuals available for (planet, kind)."""
    extra = tuple(c for c, sfx in LINE_VARIANTS.items()
                  if table(planet, kind, suffix=sfx).exists())
    return BASE_CAUSES[kind] + extra

# Thresholds, set from the first run (see REPORT.md "Band by band").
# T_OK: the 90th percentile of CORK g8's own per-band error against line-by-line
# (|CORK − LBL| at TOA and surface, every LW band of the three planets: 0.67 W/m^2).
# A band whose CORK–SOCRATES gap is no larger than that is not distinguishable
# from CORK's k-distribution error. SW has no line-by-line reference; g8 against
# g32 (at most 0.35 W/m^2) shares the correlated-k assumption, so the LW value is used.
T_OK = 0.7        # W/m^2
F_CAUSE = 0.5     # fraction of |ΔF| a counterfactual must remove to be named the cause
SOC_SIDE = 0.25   # |CORK − LBL| below this fraction of |ΔF|: the gap is SOCRATES's
# (nu_lo, nu_hi, files containing, note): untested candidate causes for unexplained bands.
CONJECTURES = (
    (500.0, 570.0, "dsa_mars", "sub-Lorentzian CO₂ far wings (χ-factor)?"),
    (750.0, 860.0, "dsa_mars", "sub-Lorentzian CO₂ far wings (χ-factor)?"),
    (1200.0, 1420.0, "dsa_mars", "minor-isotopologue CO₂ ν1 bands (no all-isotopologue lines on disk)?"),
)


def table(planet, kind, n=NGPT, suffix=""):
    return TABLES / f"{planet}_{kind}_soc_g{n}{suffix}.nc"


def _col(diag, key):
    v = np.asarray(diag[key].values)
    return v.reshape(v.shape[0], -1, *v.shape[3:])[:, 0]     # (nlev, nband), bottom-up


def _constants():
    g = sympl.get_constant("gravitational_acceleration", "m/s^2")
    cp = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
    return g, cp


def _band_out(diag, state, kind):
    up = _col(diag, f"upwelling_{'longwave' if kind == 'lw' else 'shortwave'}_flux_in_air_per_band")
    dn = _col(diag, f"downwelling_{'longwave' if kind == 'lw' else 'shortwave'}_flux_in_air_per_band")
    p_int = np.asarray(state["air_pressure_on_interface_levels"].values).reshape(-1)
    g, cp = _constants()
    return {"up": up, "dn": dn, "p_int": p_int, "g": g, "cp": cp}


def run_cork_bands(planet, kind, cork_table):
    """CORK band fluxes, (nlev, nband) in CORK (ascending wavenumber) order."""
    with planet_env(planet):
        cls = CorkLongwaveRadiation if kind == "lw" else CorkShortwaveRadiation
        comp = cls(optics="correlated_k", table=str(cork_table))
        state = prepare_state(planet, comp)
        _, diag = comp(state)
        return _band_out(diag, state, kind)


def run_soc_bands(planet, kind, soc_file, zero_gases=()):
    """SOCRATES band fluxes, (nlev, nband) in SOCRATES band order."""
    with planet_env(planet):
        cls = SocratesLongwave if kind == "lw" else SocratesShortwave
        comp = cls(spectral_file=str(soc_file), cloud_overlap_method="clear_only",
                   band_fluxes=True)
        state = prepare_state(planet, comp)
        for key in zero_gases:
            if key not in comp.input_properties:
                # By design: the spectral file has no such absorber, so the
                # component neither takes nor uses it.
                print(f"  {planet} {kind}: {key} is not an input of {Path(soc_file).name}; "
                      "nothing to zero", flush=True)
                continue
            assert key in state, f"{key} is an input of {soc_file} but missing from the state"
            state[key].values[:] = 0.0
        _, diag = comp(state)
        return _band_out(diag, state, kind)


def band_heating(r):
    """(nlay, nband) heating rate in K/day from band net fluxes, bottom-up."""
    fnet = r["up"] - r["dn"]
    dp = r["p_int"][:-1] - r["p_int"][1:]
    return r["g"] / r["cp"] * (fnet[:-1] - fnet[1:]) / dp[:, None] * 86400.0


def band_differences(planet, kind, cork_table, soc_file, *, soc_zero_gases=(),
                     cork=None, soc=None) -> pd.DataFrame:
    """One row per SOCRATES band: CORK and SOCRATES TOA up / surface down, ΔF, max |ΔQ|.

    ``cork`` / ``soc`` may pass precomputed runs (``run_cork_bands`` /
    ``run_soc_bands`` results) to skip the calls.
    """
    nu_lo, nu_hi = st.read_band_edges(soc_file)
    _, perm = st.cork_edges(soc_file)
    cork = cork or run_cork_bands(planet, kind, cork_table)
    soc = soc or run_soc_bands(planet, kind, soc_file, soc_zero_gases)
    c_up, c_dn = cork["up"][:, perm], cork["dn"][:, perm]          # SOCRATES order
    dq = band_heating(cork)[:, perm] - band_heating(soc)
    df = pd.DataFrame({
        "band": np.arange(1, len(nu_lo) + 1),
        "nu_lo": nu_lo, "nu_hi": nu_hi,
        "toa_up_cork": c_up[-1], "toa_up_soc": soc["up"][-1],
        "sfc_dn_cork": c_dn[0], "sfc_dn_soc": soc["dn"][0],
    })
    df["dF_toa"] = df.toa_up_cork - df.toa_up_soc
    df["dF_sfc"] = df.sfc_dn_cork - df.sfc_dn_soc
    df["max_dQ"] = np.abs(dq).max(axis=0)
    df.attrs["dQ"] = dq
    df.attrs["p_mid"] = np.sqrt(soc["p_int"][:-1] * soc["p_int"][1:])
    return df


def lbl_on_soc_edges(planet, soc_file):
    """Line-by-line TOA up and surface down per SOCRATES band (SOCRATES order)."""
    from accuracy import lbl_binned
    lbl = dict(np.load(OUT / f"lbl_{planet}.npz"))
    edges, perm = st.cork_edges(soc_file)
    up, dn = lbl_binned(lbl, edges)
    return up[perm], dn[perm]


def zero_rayleigh_copy(src) -> Path:
    import xarray as xr
    CF_TABLES.mkdir(parents=True, exist_ok=True)
    dst = CF_TABLES / (Path(src).stem + "_no_rayleigh.nc")
    with xr.open_dataset(src) as ds:
        ds = ds.load()
    ds["rayleigh_coefficient"][:] = 0.0
    ds.to_netcdf(dst, format="NETCDF3_64BIT")  # CORK reads NetCDF 3 (scipy)
    return dst


def _check_runs(path, kind, planet):
    """Review Focus 4: run an edited spectral file in a child process first."""
    r = subprocess.run([sys.executable, str(HERE / "check_file_runs.py"), str(path), kind,
                        "--planet", planet], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{path} does not run in SOCRATES:\n{r.stderr[-2000:]}")


def _norm(df):
    return np.hypot(df.dF_toa.to_numpy(), df.dF_sfc.to_numpy())


def planet_kind(planet, kind):
    """Baseline frame with the counterfactual ΔF columns, fractions and tags."""
    soc_file = socrates_path(st.PLANET_FILES[planet][kind])
    print(f"{planet} {kind}: causes {', '.join(causes(planet, kind))}", flush=True)
    cf = make_counterfactuals(planet)
    base = band_differences(planet, kind, table(planet, kind), soc_file)
    cork_base = run_cork_bands(planet, kind, table(planet, kind))

    cfs = {}
    if kind == "lw":
        up, dn = lbl_on_soc_edges(planet, soc_file)
        k = base[["band"]].copy()
        k["dF_toa"] = up - base.toa_up_soc
        k["dF_sfc"] = dn - base.sfc_dn_soc
        cfs["kdist"] = k
    else:
        cfs["quadrature"] = band_differences(planet, kind, table(planet, kind, 32), soc_file)
    nocont = table(planet, kind, suffix="_nocont")
    _check_runs(cf["no_continuum"][kind], kind, planet)
    cfs["continuum"] = band_differences(
        planet, kind, nocont if nocont.exists() else table(planet, kind),
        cf["no_continuum"][kind])
    if kind == "sw":
        _check_runs(cf["no_rayleigh"]["sw"], "sw", planet)
        cfs["rayleigh"] = band_differences(
            planet, kind, zero_rayleigh_copy(table(planet, kind)), cf["no_rayleigh"]["sw"])
    cfs["absorber"] = band_differences(planet, kind, None, soc_file,
                                       soc_zero_gases=MISSING_GASES, cork=cork_base)
    soc_base = run_soc_bands(planet, kind, soc_file)
    for name, sfx in LINE_VARIANTS.items():
        if name in causes(planet, kind):
            cfs[name] = band_differences(planet, kind, table(planet, kind, suffix=sfx),
                                         soc_file, soc=soc_base)

    df = base.copy()
    df.insert(0, "kind", kind)
    n0 = _norm(base)
    for name in causes(planet, kind):
        c = cfs[name]
        df[f"dF_toa_{name}"] = c.dF_toa.to_numpy()
        df[f"dF_sfc_{name}"] = c.dF_sfc.to_numpy()
        with np.errstate(divide="ignore", invalid="ignore"):
            df[f"f_{name}"] = np.where(n0 > 0, 1.0 - _norm(c) / n0, 0.0)
    df["tag"] = [tag_row(r, kind, planet) for _, r in df.iterrows()]
    df.attrs.update(base.attrs)
    return df


def tag_row(r, kind, planet):
    if abs(r.dF_toa) < T_OK and abs(r.dF_sfc) < T_OK:
        return "ok"
    fs = {c: r[f"f_{c}"] for c in causes(planet, kind)}
    best = max(fs, key=fs.get)
    if fs[best] >= F_CAUSE:
        return best
    notes = []
    if kind == "lw" and np.hypot(r.dF_toa - r.dF_toa_kdist,
                                 r.dF_sfc - r.dF_sfc_kdist) < SOC_SIDE * np.hypot(r.dF_toa, r.dF_sfc):
        notes.append("CORK ≈ LBL")
    for lo, hi, files, note in CONJECTURES:
        if (files in st.PLANET_FILES[planet][kind]
                and r.nu_lo < hi - 1.0 and r.nu_hi > lo + 1.0):
            notes.append(note)
    return "unexplained" + (f" ({'; '.join(notes)})" if notes else "")


TAG_COLOURS = {"ok": "#9e9e9e", "kdist": "#1f77b4", "quadrature": "#1f77b4",
               "continuum": "#d62728", "rayleigh": "#2ca02c", "absorber": "#9467bd",
               "cutoff": "#8c564b", "isotopologues": "#e377c2", "cutoff+iso": "#bcbd22",
               "unexplained": "#ff7f0e"}


def figure(planet, frames):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    fig, axes = plt.subplots(2, 3, figsize=(16, 8),
                             gridspec_kw={"width_ratios": [2.2, 1, 1]})
    for i, kind in enumerate(("lw", "sw")):
        df = frames[kind]
        x = np.arange(len(df))
        cols = [TAG_COLOURS[t.split(" ")[0]] for t in df.tag]
        for j, (key, title) in enumerate((("dF_toa", "TOA up"), ("dF_sfc", "surface down"))):
            ax = axes[i, 0]
            w = 0.4
            ax.bar(x + (j - 0.5) * w, df[key], w, color=cols,
                   hatch=None if j == 0 else "//", edgecolor="k", linewidth=0.3)
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{b}" for b in df.band], fontsize=7)
        ax.set_xlabel("SOCRATES band (plain: TOA up, hatched: surface down)")
        ax.set_ylabel("ΔF = CORK − SOCRATES (W/m²)")
        ax.set_title(f"{planet} {kind.upper()}")
        handles = [Patch(color=c, label=t) for t, c in TAG_COLOURS.items()
                   if any(s.split(" ")[0] == t for s in df.tag)]
        ax.legend(handles=handles, fontsize=7)
        top = df.sort_values("max_dQ", ascending=False).head(3)
        dq, p_mid = df.attrs["dQ"], df.attrs["p_mid"]
        ax = axes[i, 1]
        for _, r in top.iterrows():
            ax.plot(dq[:, int(r.band) - 1], p_mid / 100.0,
                    label=f"band {int(r.band)} ({r.nu_lo:.0f}–{r.nu_hi:.0f} cm⁻¹)")
        ax.axvline(0, color="k", lw=0.5)
        ax.set_yscale("log")
        ax.invert_yaxis()
        ax.set_xlabel("ΔQ = CORK − SOCRATES (K/day)")
        ax.set_ylabel("pressure (hPa)")
        ax.legend(fontsize=7)
        ax.set_title("largest band heating-rate differences")
        ax = axes[i, 2]
        fr = np.array([[df[f"f_{c}"].iloc[int(b) - 1] for c in causes(planet, kind)]
                       for b in top.band])
        im = ax.imshow(np.clip(fr, -1, 1), cmap="RdBu", vmin=-1, vmax=1, aspect="auto")
        ax.set_xticks(range(len(causes(planet, kind))))
        ax.set_xticklabels(causes(planet, kind), rotation=30, fontsize=8)
        ax.set_yticks(range(len(top)))
        ax.set_yticklabels([f"band {int(b)}" for b in top.band], fontsize=8)
        ax.set_title("fraction of |ΔF| removed")
        fig.colorbar(im, ax=ax)
    fig.tight_layout()
    fig.savefig(OUT / f"bands_{planet}.png", dpi=120)
    plt.close(fig)


def run(planets=PLANETS):
    out = {}
    for planet in planets:
        frames = {kind: planet_kind(planet, kind) for kind in ("lw", "sw")}
        plain = [pd.DataFrame(df.to_dict("list")) for df in frames.values()]  # drop attrs
        pd.concat(plain, ignore_index=True).to_csv(
            OUT / f"bands_{planet}.csv", index=False, float_format="%.4f")
        figure(planet, frames)
        out[planet] = frames
        for kind, df in frames.items():
            print(f"\n=== {planet} {kind}: ΣΔF_toa {df.dF_toa.sum():+.2f}  "
                  f"ΣΔF_sfc {df.dF_sfc.sum():+.2f} W/m^2")
            cols = ["band", "nu_lo", "nu_hi", "toa_up_soc", "dF_toa", "sfc_dn_soc", "dF_sfc",
                    "max_dQ"] + [f"f_{c}" for c in causes(planet, kind)] + ["tag"]
            print(df[cols].to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    return out


if __name__ == "__main__":
    run(sys.argv[1:] or PLANETS)
