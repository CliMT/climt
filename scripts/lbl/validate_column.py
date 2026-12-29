"""Check climt.LineByLineLongwaveRadiation on the mid-latitude summer column, and
write the numbers to debug_data/lbl/validation.md:

    PYTHONPATH=$PWD python scripts/lbl/validate_column.py

- the time of a first call, and of a second with only CO2 changed;
- the OLR and the downward flux at the ground at finer spacings of the
  wavenumbers, and with all isotopologues;
- the same two fluxes, and what doubling CO2 does to them, beside CORK and RRTMG;
- absorption coefficients beside linepyline's, an independent code.

The first run fetches lines from HITRAN; later ones read the cache. A spacing of
0.001 cm-1 is computed in pieces of the spectrum, to keep it in memory.
"""
import gc
import sys
import time
from pathlib import Path

import numpy as np

import climt
from climt.lbl import absorption_coefficient, mls_state

OUT = Path(__file__).resolve().parents[2] / "debug_data" / "lbl" / "validation.md"
CO2 = 4e-4
FULL = (10.0, 3000.0)
LBL_UP, LBL_DOWN = "upwelling_longwave_flux_in_air_lbl", "downwelling_longwave_flux_in_air_lbl"
UP, DOWN = "upwelling_longwave_flux_in_air", "downwelling_longwave_flux_in_air"


def fluxes(diagnostics, up, down):
    """OLR and downward flux at the ground, W m-2."""
    return np.array([diagnostics[up].values[-1].item(), diagnostics[down].values[0].item()])


def line_by_line(co2=(CO2,), piece=2990.0, **kwargs):
    """Fluxes for each CO2 amount, and the seconds each call took, summed over
    pieces of the spectrum."""
    total, seconds = np.zeros((len(co2), 2)), np.zeros(len(co2))
    for lo in np.arange(FULL[0], FULL[1], piece):
        comp = climt.LineByLineLongwaveRadiation(nu_min=lo, nu_max=min(lo + piece, FULL[1]), **kwargs)
        for i, x in enumerate(co2):
            state = mls_state(comp, co2=x)
            start = time.perf_counter()
            total[i] += fluxes(comp(state), LBL_UP, LBL_DOWN)
            seconds[i] += time.perf_counter() - start
        del comp
        gc.collect()
    print(kwargs, total.tolist(), seconds.round(1).tolist(), flush=True)
    return total, seconds


def other_scheme(comp):
    return np.array([fluxes(comp(mls_state(comp, co2=x))[1], UP, DOWN) for x in (CO2, 2 * CO2)])


def beside_linepyline(gas, lo, hi, p, T, vmr, **kwargs):
    import linepyline
    r = linepyline.rtm(use_numba=False)         # its numba path is not deterministic
    nu = np.asarray(r.get_nu_grid(lo, hi, 0.01), dtype=float)
    plinth = gas == "H2O"
    theirs = np.asarray(r.get_kappa_hitran(gas, lo, hi, 0.01, p=p, T=T, p_self=vmr * p,
                                           line_shape="voigt", cutoff=25.0, remove_plinth=plinth))
    ours = absorption_coefficient(gas, nu, p, T, vmr, cutoff=25.0, continuum=False, **kwargs)
    d = np.abs(ours / theirs - 1.0)
    return np.median(d), np.percentile(d, 99), ours.sum() / theirs.sum() - 1.0


def main():
    climt.LineByLineLongwaveRadiation(nu_min=10.0, nu_max=20.0)(          # compile
        mls_state(climt.LineByLineLongwaveRadiation(nu_min=10.0, nu_max=20.0)))
    base, seconds = line_by_line(co2=(CO2, 2 * CO2))
    rows = [("0.01 cm-1 (default)", base[0])]
    for resolution in (0.005, 0.002, 0.001):
        rows.append((f"{resolution} cm-1", line_by_line(resolution=resolution, piece=230.0)[0][0]))
    all_iso = line_by_line(isotopologues="all")[0][0]

    schemes = [("line by line", base), ("CORK, earth_lw", other_scheme(
        climt.CorkLongwaveRadiation(optics="correlated_k")))]
    try:
        schemes.append(("RRTMG", other_scheme(climt.RRTMGLongwave())))
    except climt.FortranUnavailableError:
        print("RRTMG unavailable")

    out = ["# climt.LineByLineLongwaveRadiation: validation", "",
           "Written by `scripts/lbl/validate_column.py`. Mid-latitude summer column, 50 layers, "
           "10-3000 cm-1, 400 ppm CO2, 1.8 ppm CH4, 0.32 ppm N2O, clear sky.", "",
           f"First call {seconds[0]:.0f} s; second, with only CO2 changed, {seconds[1]:.1f} s "
           "(on a machine that was also running two simulations).", "",
           "| spacing | OLR, W m-2 | change | down at the ground | change |", "|---|---|---|---|---|"]
    finest = rows[-1][1]
    for name, f in rows:
        out.append(f"| {name} | {f[0]:.3f} | {f[0] - finest[0]:+.3f} | {f[1]:.3f} | {f[1] - finest[1]:+.3f} |")
    out += ["", f"All isotopologues instead of the main one: OLR {all_iso[0] - base[0, 0]:+.2f} W m-2, "
            f"down at the ground {all_iso[1] - base[0, 1]:+.2f}.", "",
            "| scheme | OLR | down at the ground | 2 x CO2: OLR | 2 x CO2: down |", "|---|---|---|---|---|"]
    for name, f in schemes:
        out.append(f"| {name} | {f[0, 0]:.2f} | {f[0, 1]:.2f} | {f[1, 0] - f[0, 0]:+.2f} | {f[1, 1] - f[0, 1]:+.2f} |")
    out += ["", "Absorption coefficients against linepyline (Voigt lines cut at 25 cm-1, no continuum, "
            "no chi factor):", "",
            "| gas | isotopologues | median difference | 99th percentile | band sum |", "|---|---|---|---|---|"]
    for gas, *where in (("H2O", 1000.0, 1100.0, 1e5, 296.0, 0.01), ("CO2", 650.0, 700.0, 1e4, 230.0, 4e-4)):
        for iso in ((1,), "all"):
            m, q, s = beside_linepyline(gas, *where, isotopologues=iso, chi_factor=None)
            out.append(f"| {gas} | {iso if iso == 'all' else 'main'} | {m:.2%} | {q:.2%} | {s:+.2%} |")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(out) + "\n")
    print(OUT.read_text())


if __name__ == "__main__":
    sys.exit(main())
