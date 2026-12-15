#!/usr/bin/env python
"""Generate a cork correlated-k table for a named planetary scenario.

Usage:
    conda run -n linepyline python scripts/generate_cork_tables_linepyline.py \\
        --scenario trappist1e_hab2 --kind lw --output climt/_data/cork/correlated_k/trappist1e_hab2_lw.nc

Scenarios:
    trappist1e_hab1  THAI Hab1: N2 bath + 400 ppm CO2 + variable H2O (axis)
    trappist1e_hab2  THAI Hab2: pure 1-bar CO2
    titan            Titan: 95% N2 + 5% CH4, N2-N2 and N2-CH4 CIA included

`--kind lw|sw` selects band edges and whether Planck or solar source is written.

Reproducibility. linepyline's numba line kernels lose updates when run on more
than one thread (rodrigo-caballero/linepyline#1), and its binned kernel gives
lines near the ends of the grid a wrong weight. Unless the installed linepyline
has the race fix, this script runs numba on one thread (`--numba-threads` to
override). Each table records the exact command, the linepyline version, which
of the two fixes it has, and the thread count, in its global attributes. See
scripts/experiments/linepyline_race/REPORT.md.
"""
from __future__ import annotations

import argparse
import os
import shlex
import sys

import numpy as np

# FROZEN COPY (tests only): scripts/generate_cork_tables_linepyline.py at
# be840503, the CORK driver before the unified builder (plan Task 3). The
# identity test (test_cork_front_end.py) compares the new back end against it.
# Changed from the original: this comment, the repo root (this file lives three
# levels deeper) and the import block (package imports in place of the
# scripts/ sys.path entry). Everything below the imports is verbatim.
# Plan Task 8 deleted scripts/spectral/cork/kappa_sampling.py (linepyline's
# sampler), so ``sample_kappa_grid`` is now the stub below; the tests always
# replace it with a fake.
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(_SCRIPT_DIR)))


def sample_kappa_grid(**kwargs):
    raise AssertionError("frozen copy: the linepyline sampler is gone (plan Task 8); "
                         "tests must replace sample_kappa_grid with a fake")


from scripts.spectral.cork.k_distribution import kappa_to_k_coeffs
from scripts.spectral.cork.planck_fraction import build_uniform_planck_fraction
from scripts.spectral.cork.solar_source import (
    build_solar_source_per_gpoint, build_rayleigh_per_band,
)
from scripts.spectral.cork.netcdf_writer import write_lw_table, write_sw_table
from scripts.spectral.cork.cia import cia_kappa_on_grid


# Scenario configuration registry
SCENARIOS = {
    "trappist1e_hab1": dict(
        background_gas="N2",
        absorbers={"CO2": 4e-4},  # H2O handled via h2o_vmr_grid
        h2o_vmr_grid=np.logspace(-7, -1, 13),  # two nodes per decade
        T_grid=np.linspace(150.0, 350.0, 10),
        p_grid=np.logspace(0.0, 5.05, 15),     # 1 Pa to ~1.1e5 Pa
        stellar_spectrum="trappist1",
        toa_irradiance_W_m2=878.0,             # 0.000553 L_sun at 0.02928 AU
        mean_molar_mass_g=28.05,
        rayleigh_refractivity=2.97e-4,         # N2-dominated
        cia_files=[],
    ),
    "trappist1e_hab2": dict(
        background_gas=None,
        absorbers={"CO2": 1.0},
        h2o_vmr_grid=None,
        T_grid=np.linspace(150.0, 350.0, 10),
        p_grid=np.logspace(0.0, 5.05, 15),
        stellar_spectrum="trappist1",
        toa_irradiance_W_m2=878.0,             # 0.000553 L_sun at 0.02928 AU
        mean_molar_mass_g=44.01,
        rayleigh_refractivity=4.50e-4,         # CO2
        cia_files=[],
    ),
    "titan": dict(
        background_gas="N2",
        absorbers={"CH4": 0.05},
        h2o_vmr_grid=None,
        T_grid=np.linspace(70.0, 200.0, 10),
        p_grid=np.logspace(-1.0, 5.2, 15),
        stellar_spectrum="sun",
        toa_irradiance_W_m2=15.0,             # 1 L_sun at 9.54 AU (Saturn distance)
        mean_molar_mass_g=28.6,
        rayleigh_refractivity=2.97e-4,
        cia_files=[
            dict(path="climt/_data/cork/cia/N2-N2_2021.cia",
                 pair=("N2", "N2"), vmr_a=0.95, vmr_b=0.95),
            dict(path="climt/_data/cork/cia/N2-CH4_2024.cia",
                 pair=("N2", "CH4"), vmr_a=0.95, vmr_b=0.05),
        ],
    ),
    # Earth: drop-in replacement for the Chaverot-sourced earth_low_res_lw,
    # which is ~50x too opaque in the 500-630 cm^-1 CO2 far-wing at strat T
    # (see docs/superpowers/plans/2026-05-16-cork-co2-band-refinement.md, exp #6).
    # Grids match the shipped table exactly so it is a true drop-in; the only
    # change is the line-by-line source (linepyline pseudovoigt + MT_CKD vs
    # Chaverot). 6-band LW structure isolates the 500-630 wing (co2refined).
    "earth": dict(
        background_gas="air",
        absorbers={"CO2": 376e-6},
        h2o_vmr_grid=np.array([1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]),
        T_grid=np.array([50.0, 110.0, 170.0, 230.0, 290.0, 350.0,
                         410.0, 470.0, 530.0, 590.0, 650.0, 1000.0]),
        p_grid=np.array([1.0, 10.0, 100.0, 1e3, 1e4, 1e5, 1e6, 1e7]),
        stellar_spectrum="sun",
        toa_irradiance_W_m2=1361.0,
        mean_molar_mass_g=28.964,
        rayleigh_refractivity=2.77e-4,         # dry air
        cia_files=[],
        lw_band_edges=np.array([10.0, 500.0, 630.0, 700.0, 800.0,
                                1250.0, 1800.0, 3250.0]),
        sw_band_edges=np.array([3250.0, 8000.0, 14000.0, 30000.0]),
    ),
    # Production CO2-adjustable, RRTMG-fidelity Earth LW (sub-project A).
    # 14-band partition isolating the window + far-IR/nu2; decoupled+log-X
    # H2O continuum; CO2 swept on a 10-node 1/3-decade log grid (10-10000 ppm).
    "earth_hifi": dict(
        background_gas="air",
        absorbers={},  # CO2 supplied via co2_vmr_grid sweep
        # Decades, plus half-decades over 10^-3.5..10^-1.5 where tropospheric
        # H2O lives (Joy, 2026-12-14, SOCRATES Phase 3). k is interpolated
        # geometrically in log X, exact only for k ∝ X^α; decade nodes there
        # overestimated absorption (Ts 300 K: OLR -0.8, sfc down LW +2.0 W/m^2).
        # Matches a 13-node half-decade grid to 0.03 W/m^2 at 1.4x, not 1.9x, size.
        h2o_vmr_grid=10.0 ** np.array([-6.0, -5.0, -4.0, -3.5, -3.0, -2.5,
                                       -2.0, -1.5, -1.0, 0.0]),
        co2_vmr_grid=np.logspace(-5, -2, 10),  # 10,21.5,...,10000 ppm
        T_grid=np.array([50.0, 110.0, 170.0, 230.0, 290.0, 350.0,
                         410.0, 470.0, 530.0, 590.0, 650.0, 1000.0]),
        p_grid=np.array([1.0, 10.0, 100.0, 1e3, 1e4, 1e5, 1e6, 1e7]),
        stellar_spectrum="sun",
        toa_irradiance_W_m2=1361.0,
        mean_molar_mass_g=28.964,
        rayleigh_refractivity=2.77e-4,
        cia_files=[],
        lw_band_edges=np.array([10.0, 250.0, 350.0, 500.0, 630.0, 700.0,
                                800.0, 980.0, 1080.0, 1180.0, 1250.0, 1400.0,
                                1600.0, 1800.0, 3250.0]),
        sw_band_edges=np.array([3250.0, 8000.0, 14000.0, 30000.0]),
    ),
    # Mars (SOCRATES Phase 3 spec D2): replaces the Chaverot-sourced pair.
    # N2 background: p_self = 0.9532 p, so CO2 lines are 95 % self-broadened;
    # the background sets only the remaining 4.7 % of the width and M.
    "mars": dict(
        background_gas="N2",
        absorbers={"CO2": 0.9532},
        h2o_vmr_grid=np.logspace(-7, -3, 9),  # two nodes per decade
        T_grid=np.linspace(100.0, 320.0, 10),
        p_grid=np.logspace(-2.0, 3.5, 15),
        stellar_spectrum="sun",
        toa_irradiance_W_m2=1361.0,   # distance via flux_adjustment at runtime
        mean_molar_mass_g=43.34,
        rayleigh_refractivity=4.50e-4,
        cia_files=[],
        lw_band_edges=np.array([10.0, 500.0, 800.0, 1800.0, 3250.0]),
        sw_band_edges=np.array([3250.0, 8000.0, 14000.0, 30000.0]),
    ),
}

_STELLAR_SPECTRA_DIR = os.path.join(
    _REPO_ROOT, "climt", "_data", "cork", "stellar_spectra"
)


def _load_stellar_spectrum(name_or_path):
    """Load stellar spectrum from a built-in name or .npz path."""
    if os.path.isfile(name_or_path):
        path = name_or_path
    else:
        path = os.path.join(_STELLAR_SPECTRA_DIR, f"{name_or_path}.npz")
    data = np.load(path)
    return {"wavenumber": np.array(data["wavenumber"]),
            "irradiance": np.array(data["irradiance"])}


def linepyline_fixes():
    """Which known kernel defects the installed linepyline has fixed.

    race_fixed: the numba line kernels split the grid, not the lines, between
        threads (rodrigo-caballero/linepyline#1), so results do not depend on
        the thread count.
    edge_weight_fixed: the binned kernel weights lines beyond the ends of the
        grid correctly.
    """
    from linepyline import heavy_lifting_numba as hln
    return {"race_fixed": hasattr(hln, "lines_by_window"),
            "edge_weight_fixed": hasattr(hln, "edge_weight")}


def set_numba_threads(requested=None):
    """Set numba's thread count: `requested`, or else 1 unless the race is fixed.

    Returns the thread count in use.
    """
    import numba
    if requested is None:
        requested = (numba.config.NUMBA_NUM_THREADS
                     if linepyline_fixes()["race_fixed"] else 1)
        if requested == 1:
            print("linepyline's numba kernels have the thread race: running "
                  "numba on one thread (pass --numba-threads to override)")
    numba.set_num_threads(int(requested))
    return numba.get_num_threads()


def build_provenance(argv, numba_threads):
    """Global attributes that let a table be rebuilt exactly."""
    from importlib.metadata import version
    fixes = linepyline_fixes()
    return {
        "build_command": shlex.join(
            ["python", "scripts/generate_cork_tables_linepyline.py", *argv]),
        "linepyline_version": version("linepyline"),
        "linepyline_race_fixed": str(fixes["race_fixed"]).lower(),
        "linepyline_edge_weight_fixed": str(fixes["edge_weight_fixed"]).lower(),
        "numba_threads": int(numba_threads),
    }


LW_BAND_EDGES = np.array([10.0, 500.0, 1250.0, 2500.0, 3250.0])
SW_BAND_EDGES = np.array([3250.0, 8000.0, 14000.0, 30000.0])


def _default_edges(cfg, kind):
    if kind == "lw":
        return np.asarray(cfg.get("lw_band_edges", LW_BAND_EDGES), dtype=float)
    return np.asarray(cfg.get("sw_band_edges", SW_BAND_EDGES), dtype=float)


def _nu_grid(nu_min, nu_max, dnu):
    return np.arange(nu_min, nu_max + dnu / 2, dnu)


def _sample_raw(cfg, nu_grid, line_shape, binning, continuum, with_co2):
    return sample_kappa_grid(
        background_gas=cfg["background_gas"],
        absorbers=cfg["absorbers"],
        h2o_vmr_grid=cfg["h2o_vmr_grid"],
        co2_vmr_grid=(cfg.get("co2_vmr_grid") if with_co2 else None),
        T_grid=cfg["T_grid"],
        p_grid=cfg["p_grid"],
        nu_grid=nu_grid,
        line_shape=line_shape,
        binning=binning,
        include_mtckd_continuum=continuum,
    )


def _add_cia(scenario_name, cfg, kappa, nu_grid):
    """Add CIA (independent of X_H2O) to kappa, broadcasting over extra axes."""
    if not cfg["cia_files"]:
        return kappa
    print(f"[{scenario_name}] adding {len(cfg['cia_files'])} CIA pair(s)")
    for entry in cfg["cia_files"]:
        kappa_cia = cia_kappa_on_grid(
            entry["path"], pair=entry["pair"],
            vmr_a=entry["vmr_a"], vmr_b=entry["vmr_b"],
            background_gas=cfg["background_gas"],
            absorbers={**cfg["absorbers"],
                       cfg["background_gas"]: 1.0 - sum(cfg["absorbers"].values())},
            T_grid=cfg["T_grid"],
            p_grid=cfg["p_grid"],
            nu_grid=nu_grid,
        )
        # kappa_cia is (nT, nP, nNu)
        extra = kappa.ndim - 3
        kappa = kappa + kappa_cia[(slice(None), slice(None)) + (None,) * extra]
    return kappa


def sample_kappa(scenario_name, nu_min, nu_max, dnu=0.1,
                 line_shape="pseudovoigt", binning=False,
                 include_mtckd_continuum=True):
    """Sample kappa once for a scenario over [nu_min, nu_max] (CIA added).

    Returns (kappa, nu_grid); kappa is (nT, nP[, nX[, nC]], nNu) as
    ``sample_kappa_grid`` gives. Turn it into tables with
    ``write_table_from_kappa`` for any band edges inside the range.
    """
    cfg = SCENARIOS[scenario_name]
    nu_grid = _nu_grid(nu_min, nu_max, dnu)
    print(f"[{scenario_name}] sampling kappa on (nT={len(cfg['T_grid'])}, "
          f"nP={len(cfg['p_grid'])}, nNu={len(nu_grid)}) "
          f"{nu_min}-{nu_max} cm^-1")
    kappa = _sample_raw(cfg, nu_grid, line_shape, binning,
                        continuum=include_mtckd_continuum,
                        with_co2=cfg.get("co2_vmr_grid") is not None)
    kappa = _add_cia(scenario_name, cfg, kappa, nu_grid)
    return kappa, nu_grid


def write_table_from_kappa(scenario_name, kind, kappa, nu_grid, band_edges,
                           ngpt, output_path, solar_band_flux=None, attrs=None,
                           continuum_band=None):
    """Write an LW or SW table from a kappa sample.

    ``band_edges`` must lie within [nu_grid[0], nu_grid[-1] + dnu].
    ``solar_band_flux`` (nband,) W/m^2, if given (SW only), replaces the
    stellar-spectrum partition: S[b, g] = solar_band_flux[b].
    """
    cfg = SCENARIOS[scenario_name]
    band_edges = np.asarray(band_edges, dtype=float)
    nu_grid = np.asarray(nu_grid, dtype=float)
    dnu = nu_grid[1] - nu_grid[0] if len(nu_grid) > 1 else 0.0
    tol = 1e-6 * max(dnu, 1e-12)
    if (band_edges[0] < nu_grid[0] - tol
            or band_edges[-1] > nu_grid[-1] + dnu + tol):
        raise ValueError(
            f"band edges {band_edges[0]}-{band_edges[-1]} cm^-1 outside the "
            f"sampled range {nu_grid[0]}-{nu_grid[-1] + dnu} cm^-1")
    if np.any(np.diff(band_edges) <= 0):
        raise ValueError("band edges must be strictly increasing")

    print(f"[{scenario_name}/{kind}] building k-distribution (ngpt={ngpt})")
    k_coeffs, gpt_weights = kappa_to_k_coeffs(kappa, nu_grid, band_edges, ngpt)
    # Add the leading "ngas=1" axis and move (nband, ngpt) after it:
    # (1, nT, nP[, nX[, nC]], nband, ngpt) -> (1, nband, ngpt, nT, nP[, ...])
    k_coeffs = k_coeffs[np.newaxis]
    k_coeffs = np.moveaxis(k_coeffs, (-2, -1), (1, 2))

    log_p_grid = np.log(cfg["p_grid"])
    source = f"linepyline:{scenario_name}"

    if kind == "lw":
        planck_fraction = build_uniform_planck_fraction(
            band_edges, ngpt, cfg["T_grid"],
        )
        write_lw_table(
            output_path,
            k_coefficients=k_coeffs,
            gpoint_weights=gpt_weights,
            T_grid=cfg["T_grid"],
            log_p_grid=log_p_grid,
            band_edges=band_edges,
            planck_fraction=planck_fraction,
            h2o_vmr_grid=cfg["h2o_vmr_grid"],
            co2_vmr_grid=cfg.get("co2_vmr_grid"),
            source=source,
            continuum_kappa=continuum_band,
            attrs=attrs,
        )
    else:
        nband = len(band_edges) - 1
        if solar_band_flux is not None:
            flux = np.asarray(solar_band_flux, dtype=float)
            if flux.shape != (nband,):
                raise ValueError(f"solar_band_flux must have shape ({nband},)")
            solar = np.repeat(flux[:, np.newaxis], ngpt, axis=1)
        else:
            spectrum = _load_stellar_spectrum(cfg["stellar_spectrum"])
            solar = build_solar_source_per_gpoint(
                spectrum, band_edges, ngpt,
                toa_irradiance=cfg["toa_irradiance_W_m2"])
        rayleigh = build_rayleigh_per_band(
            band_edges,
            mean_molar_mass_g=cfg["mean_molar_mass_g"],
            refractivity_298K=cfg["rayleigh_refractivity"],
        )
        write_sw_table(
            output_path,
            k_coefficients=k_coeffs,
            gpoint_weights=gpt_weights,
            T_grid=cfg["T_grid"],
            log_p_grid=log_p_grid,
            band_edges=band_edges,
            solar_source_per_gpoint=solar,
            rayleigh_coefficient=rayleigh,
            h2o_vmr_grid=cfg["h2o_vmr_grid"],
            source=source,
            attrs=attrs,
        )
    print(f"[{scenario_name}/{kind}] wrote {output_path}  "
          f"k_coefficients.shape={k_coeffs.shape}")


def build_table(scenario_name, kind, output_path, ngpt=2, dnu=0.1,
                line_shape="pseudovoigt", binning=False, band_edges=None,
                include_mtckd_continuum=True, decouple_continuum=False,
                attrs=None):
    cfg = SCENARIOS[scenario_name]
    if band_edges is not None:
        band_edges = np.asarray(band_edges, dtype=float)
    else:
        band_edges = _default_edges(cfg, kind)

    if not decouple_continuum:
        kappa, nu_grid = sample_kappa(
            scenario_name, band_edges[0], band_edges[-1], dnu=dnu,
            line_shape=line_shape, binning=binning,
            include_mtckd_continuum=include_mtckd_continuum)
        write_table_from_kappa(scenario_name, kind, kappa, nu_grid,
                               band_edges, ngpt, output_path, attrs=attrs)
        return

    nu_grid = _nu_grid(band_edges[0], band_edges[-1], dnu)
    co2_vmr_grid = cfg.get("co2_vmr_grid")
    print(f"[{scenario_name}/{kind}] sampling kappa on "
          f"(nT={len(cfg['T_grid'])}, nP={len(cfg['p_grid'])}, nNu={len(nu_grid)})"
          "  [decoupled continuum]")
    # Line-only k-distribution, CO2-swept if requested.
    kappa = _sample_raw(cfg, nu_grid, line_shape, binning, continuum=False,
                        with_co2=(co2_vmr_grid is not None))
    # MT_CKD H2O continuum is CO2-INDEPENDENT: sample once with NO CO2 axis.
    cont_lines = _sample_raw(cfg, nu_grid, line_shape, binning,
                             continuum=False, with_co2=False)
    cont_total = _sample_raw(cfg, nu_grid, line_shape, binning,
                             continuum=True, with_co2=False)
    kappa_cont = cont_total - cont_lines
    np.clip(kappa_cont, 0.0, None, out=kappa_cont)
    nband = len(band_edges) - 1
    nT, nP, nX = (len(cfg["T_grid"]), len(cfg["p_grid"]),
                  len(cfg["h2o_vmr_grid"]))
    continuum_band = np.zeros((nband, nT, nP, nX))
    for b in range(nband):
        m = (nu_grid >= band_edges[b]) & (nu_grid < band_edges[b + 1])
        continuum_band[b] = kappa_cont[:, :, :, m].mean(axis=-1)
    kappa = _add_cia(scenario_name, cfg, kappa, nu_grid)
    write_table_from_kappa(scenario_name, kind, kappa, nu_grid, band_edges,
                           ngpt, output_path, attrs=attrs,
                           continuum_band=continuum_band)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenario", choices=sorted(SCENARIOS), required=True)
    ap.add_argument("--kind", choices=("lw", "sw"), required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--ngpt", default="2",
                    help="g-points per band, or a comma list (e.g. 2,8); with "
                         "several, --output must contain {ngpt} and kappa is "
                         "sampled once")
    ap.add_argument("--dnu", type=float, default=0.1,
                    help="wavenumber resolution in cm^-1 (default 0.1)")
    ap.add_argument("--line-shape", default="pseudovoigt",
                    choices=("lorentz", "voigt", "pseudovoigt"))
    # linepyline's binning approximation overestimates strat (cold/low-p) kappa
    # by 2-19x (see scripts/experiments/probe_lpl_kappa_apis.py). Off by default;
    # only enable for a quick-and-dirty low-accuracy preview.
    ap.add_argument("--binning", action="store_true", default=False,
                    help="use linepyline line-width binning (FAST but "
                         "inaccurate at low pressure/cold T — do not use for "
                         "production tables)")
    ap.add_argument("--bands", default=None,
                    help="comma-separated band edges (cm^-1) overriding the "
                         "scenario default, e.g. 10,350,500,630,700,800,1050,"
                         "1250,1500,1800,3250 (for band-structure experiments)")
    ap.add_argument("--no-continuum", action="store_true", default=False,
                    help="disable the H2O MT_CKD continuum (diagnostic only)")
    ap.add_argument("--decouple-continuum", action="store_true", default=False,
                    help="store the H2O MT_CKD continuum separately (band-grey) "
                         "from the line k-distribution, added at runtime with "
                         "independent H2O scaling (approximation to RRTMG)")
    ap.add_argument("--numba-threads", type=int, default=None,
                    help="numba thread count (default: all threads if the "
                         "installed linepyline has the race fix, else 1)")
    argv = sys.argv[1:]
    args = ap.parse_args(argv)
    numba_threads = set_numba_threads(args.numba_threads)
    band_edges = None
    if args.bands is not None:
        band_edges = [float(x) for x in args.bands.split(",")]
    ngpts = [int(x) for x in str(args.ngpt).split(",")]
    if len(ngpts) > 1 and "{ngpt}" not in args.output:
        ap.error("with several --ngpt values, --output must contain {ngpt}")
    attrs = build_provenance(argv, numba_threads)
    if len(ngpts) == 1 or args.decouple_continuum:
        for n in ngpts:
            build_table(args.scenario, args.kind,
                        args.output.replace("{ngpt}", str(n)),
                        ngpt=n, dnu=args.dnu, line_shape=args.line_shape,
                        binning=args.binning, band_edges=band_edges,
                        include_mtckd_continuum=not args.no_continuum,
                        decouple_continuum=args.decouple_continuum,
                        attrs=attrs)
        return
    edges = (np.asarray(band_edges, dtype=float) if band_edges is not None
             else _default_edges(SCENARIOS[args.scenario], args.kind))
    kappa, nu_grid = sample_kappa(
        args.scenario, edges[0], edges[-1], dnu=args.dnu,
        line_shape=args.line_shape, binning=args.binning,
        include_mtckd_continuum=not args.no_continuum)
    for n in ngpts:
        write_table_from_kappa(args.scenario, args.kind, kappa, nu_grid,
                               edges, n, args.output.replace("{ngpt}", str(n)),
                               attrs=attrs)


if __name__ == "__main__":
    main()
