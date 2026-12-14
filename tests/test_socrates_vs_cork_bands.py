"""Band-by-band CORK vs SOCRATES on SOCRATES's own band edges (SOCRATES Phase 3, Task 9).

CORK runs with the SOCRATES-edged g8 table
(``scripts/experiments/socrates_phase3/tables/<planet>_<kind>_soc_g8.nc``) and
SOCRATES with the planet's original spectral file, on the shared planet column.
Per SOCRATES band b, ΔF_b = F_CORK,b − F_SOC,b at the top of the atmosphere
(upward) and at the surface (downward); ``band_differences`` in
``compare_bands.py`` computes them.

Each pinned band is tagged ``ok`` by compare_bands.py: |ΔF_toa| and |ΔF_sfc|
are both below T_OK = 0.7 W/m^2, CORK g8's own 90th-percentile per-band error
against line-by-line. Each tolerance is the measured |ΔF| (2026-12-14 run,
debug_data/socrates_phase3/bands_<planet>.csv) plus a margin of 0.25 W/m^2,
rounded up to 0.05; every tolerance stays below T_OK, so a pinned band that
passes is still ``ok``. Bands that are not ``ok`` and their causes are in
debug_data/socrates_phase3/REPORT.md ("Band by band").

Tests skip cleanly when the downloadable SOCRATES spectral files are
unavailable, as tests/test_socrates_vs_cork.py does.
"""
from __future__ import annotations

import os
import sys

import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts", "experiments", "socrates_phase3"))
import spectral_text as st  # noqa: E402
from compare_bands import T_OK, band_differences, table  # noqa: E402
from counterfactual_files import socrates_path  # noqa: E402

# (planet, kind) -> {band: (tol_toa, tol_sfc, reason)}; tolerances in W/m^2.
PINS = {
    ("trappist1e_hab1", "lw"): {
        # measured ΔF_toa −0.048, ΔF_sfc −0.003
        8: (0.30, 0.30, "750–860 cm^-1, CO2 15 µm band wing, 34 W/m^2 to space"),
        # measured −0.141, +0.081
        4: (0.40, 0.35, "400–480 cm^-1, H2O rotation band, 32 W/m^2 at the "
                        "surface"),
        # measured +0.227, +0.154
        1: (0.50, 0.45, "1–250 cm^-1, far H2O rotation band, opaque near the surface"),
    },
    ("trappist1e_hab1", "sw"): {
        # measured +0.140, +0.257
        25: (0.40, 0.55, "5952–6579 cm^-1, H2O/CO2 1.6 µm region, 56 W/m^2 at the "
                         "surface: the largest near-IR band that agrees"),
        # measured +0.029, +0.042
        15: (0.30, 0.30, "9259–9709 cm^-1, H2O 1.1 µm band wing"),
        # measured +0.048, +0.079
        19: (0.30, 0.35, "7812–8065 cm^-1, between H2O bands, 21 W/m^2 at the surface"),
    },
    ("trappist1e_hab2", "lw"): {
        # measured +0.067, −0.014
        2: (0.35, 0.30, "250–340 cm^-1, CO2 window: surface emission passes in both; "
                        "the CO2–CO2 CIA there is small"),
        # measured +0.079, −0.251
        3: (0.35, 0.55, "340–400 cm^-1, CO2 window edge, next to bands 4–9 where "
                        "CORK and SOCRATES part (cause not settled; REPORT.md)"),
        # measured +0.006, +0.039
        15: (0.30, 0.30, "1550–1830 cm^-1, CO2 window between ν2 and ν3: no CIA, "
                         "no lines"),
    },
    ("trappist1e_hab2", "sw"): {
        # measured −0.037, −0.049
        14: (0.30, 0.30, "9709–11364 cm^-1, near-IR, 61 W/m^2 at the surface: "
                         "the largest SW band of the pure-CO2 column"),
        # measured +0.122, +0.107
        21: (0.40, 0.40, "7042–7463 cm^-1, weak CO2 bands, 26 W/m^2 at the surface"),
        # measured −0.013, −0.016
        16: (0.30, 0.30, "8772–9259 cm^-1, near-IR, 32 W/m^2 at the surface"),
    },
    ("mars", "lw"): {
        # measured +0.081, −0.085
        1: (0.35, 0.35, "1–250 cm^-1, 15 W/m^2 to space through the thin CO2 "
                        "column"),
        # measured +0.049, −0.122
        8: (0.30, 0.40, "750–860 cm^-1, CO2 15 µm band wing, where CORK's "
                        "25 cm^-1 line cut-off could have shown"),
        # measured +0.020, −0.060
        9: (0.30, 0.35, "860–1110 cm^-1, CO2 window, 15 W/m^2 to space"),
    },
    ("mars", "sw"): {
        # measured +0.002, +0.004
        14: (0.30, 0.30, "9709–11364 cm^-1, near-IR, 37 W/m^2 at the surface"),
        # measured −0.0004, +0.0006
        9: (0.30, 0.30, "14493–16393 cm^-1, visible, 38 W/m^2 at the surface: "
                        "checks the solar flux split on SOCRATES's edges"),
        # measured −0.0025, +0.0034
        6: (0.30, 0.30, "20000–22222 cm^-1, blue, where Rayleigh is largest "
                        "for this column"),
    },
}

CASES = [(planet, kind, band) for (planet, kind), bands in PINS.items() for band in bands]


def test_tolerances_below_t_ok():
    """A pinned band that passes must still be tagged ``ok`` by compare_bands.py."""
    for bands in PINS.values():
        for tol_toa, tol_sfc, _ in bands.values():
            assert tol_toa < T_OK and tol_sfc < T_OK


_FRAMES: dict = {}   # (planet, kind) -> band_differences frame
_SKIPS: dict = {}    # (planet, kind) -> skip reason, so an unavailable file is resolved once


def _frame(planet, kind):
    key = (planet, kind)
    if key in _SKIPS:
        pytest.skip(_SKIPS[key])
    if key not in _FRAMES:
        try:
            soc_file = socrates_path(st.PLANET_FILES[planet][kind])
        except FileNotFoundError as exc:
            _SKIPS[key] = f"SOCRATES spectral set unavailable for {planet} {kind}: {exc}"
            pytest.skip(_SKIPS[key])
        if not soc_file.is_file():
            _SKIPS[key] = f"SOCRATES spectral file unavailable: {soc_file}"
            pytest.skip(_SKIPS[key])
        _FRAMES[key] = band_differences(planet, kind, table(planet, kind), soc_file)
    return _FRAMES[key]


@pytest.mark.parametrize("planet,kind,band", CASES,
                         ids=[f"{p}-{k}-band{b}" for p, k, b in CASES])
def test_band_agrees(planet, kind, band):
    tol_toa, tol_sfc, reason = PINS[(planet, kind)][band]
    row = _frame(planet, kind).set_index("band").loc[band]
    assert abs(row.dF_toa) < tol_toa, (
        f"{planet} {kind} band {band}: |ΔF_toa| = {abs(row.dF_toa):.3f} ≥ {tol_toa} W/m^2 "
        f"({reason})")
    assert abs(row.dF_sfc) < tol_sfc, (
        f"{planet} {kind} band {band}: |ΔF_sfc| = {abs(row.dF_sfc):.3f} ≥ {tol_sfc} W/m^2 "
        f"({reason})")
