"""Per-gas absorption of four Earth columns, for the table optimizer's feasibility tests.

For each column and layer, writes the line absorption of each gas apart (m^2 per
kg of air, at the column's own amounts) and the MT_CKD continuum, on
lbl_column's 10-3250 cm^-1 grid at 0.1 cm^-1. Any gas amount x times the
column's is then x times that gas's array (line shapes held fixed: the
self-broadening check at the end measures what that costs).

Columns: earth_rce and earth_mls (the prototype's search columns) and two that no
layout was fitted to: ``tropical``, the RCEMIP analytic sounding at 300 K (Wing
et al. 2018), and ``polar``, a made-up cold dry column (surface 257 K). Ozone is
the RCEMIP formula in all four, CH4 is 1.8 ppm.

Line lists must already be cached (CLIMT_HITRAN_OFFLINE=1 is set here). The O3
files on disk cover 525-4227 cm^-1 in two pieces, so O3 is cut at 25 cm^-1 and is
zero below 550 cm^-1. N2O is not cached and is left out.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=2 nice python \
        scripts/experiments/spectral/optimizer_feasibility_kappa.py --case polar
"""
import argparse
import os
import sys
import time
from pathlib import Path

os.environ["CLIMT_HITRAN_OFFLINE"] = "1"
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import earth_kfit_ladder as L  # noqa: E402
from scripts.spectral.data import continua, lbl  # noqa: E402
from scripts.spectral.data import lines as lines_mod  # noqa: E402
from scripts.spectral.data.kappa import mass_fractions  # noqa: E402

lc = L.lc
OUT = HERE.parents[2] / "spectral_build" / "optimizer_feasibility"
GASES = ("H2O", "CO2", "O3", "CH4")
CUT = {"H2O": 25.0, "CO2": 100.0, "O3": 25.0, "CH4": 100.0}
NNU = int(round((lc.NU_MAX - lc.NU_MIN) / lc.DNU)) + 1


def ozone(p):
    h = p / 100.0
    return 3.6478e-6 * h ** 0.83209 * np.exp(-h / 11.3515)


def tropical(p):
    """RCEMIP sounding (Wing et al. 2018, eqs 1-8), 300 K surface."""
    zt, q0, qt, zq1, zq2, gam, T0, p0 = 15e3, 18.65e-3, 1e-14, 4e3, 7.5e3, 0.0067, 300.0, 101480.0
    g, Rd = 9.79764, 287.04
    Tv0 = T0 * (1 + 0.608 * q0)
    Tvt = Tv0 - gam * zt
    pt = p0 * (Tvt / Tv0) ** (g / Rd / gam)
    z = np.where(p > pt, (Tv0 - Tv0 * (p / p0) ** (Rd * gam / g)) / gam,
                 zt + Rd * Tvt / g * np.log(pt / p))
    q = np.where(z <= zt, q0 * np.exp(-z / zq1) * np.exp(-(z / zq2) ** 2), qt)
    Tv = np.where(z <= zt, Tv0 - gam * z, Tvt)
    return Tv / (1 + 0.608 * q), q, T0, p0


def polar(p):
    ps, Ts = 101300.0, 257.0
    z = 7000.0 * np.log(ps / p)
    T = np.maximum(Ts - 0.005 * z, 212.0) + 12.0 * np.clip((z - 22e3) / 20e3, 0, 1)
    es = 610.94 * np.exp(17.625 * (T - 273.15) / (T - 30.11))
    q = np.where(z < 9e3, 0.7 * 0.622 * es / p, 2.5e-6)
    return T, q, Ts, ps


def column(case):
    if case in ("earth_rce", "earth_mls"):
        c = L.column(case)
    else:
        p = np.sort(L.column("earth_mls")["p_mid"])
        T, q, Ts, ps = dict(tropical=tropical, polar=polar)[case](p)
        c = dict(p_mid=p, T_mid=T, q=q, Ts=Ts, ps=ps, g=9.80665, cp=1004.64,
                 co2_vmr=np.full(p.size, 376e-6))
        c["p_lay_int"] = np.concatenate(([0.0], (p[1:] + p[:-1]) / 2, [ps]))
    q = np.asarray(c["q"], float)
    c["vmr"] = {"H2O": q / (q + (1 - q) * 18.015 / 28.97), "CO2": np.asarray(c["co2_vmr"], float),
                "O3": ozone(np.asarray(c["p_mid"])), "CH4": np.full(q.size, 1.8e-6)}
    return c


def line_lists(gas):
    """[(first index, count, lines)] pieces that the cached files cover."""
    c = CUT[gas]
    if gas != "O3":
        return [(0, NNU, lines_mod.load_lines(gas, max(0.0, lc.NU_MIN - c), lc.NU_MAX + c, "hitran",
                                              isotopologues="all"))]
    i = [int(round((v - lc.NU_MIN) / lc.DNU)) for v in (550.0, 1050.0)]
    return [(i[0], i[1] - i[0], lines_mod.load_lines("O3", 525.0, 1075.0, "hitran", isotopologues="all")),
            (i[1], NNU - i[1], lines_mod.load_lines("O3", 1025.0, lc.NU_MAX + c, "hitran",
                                                    isotopologues="all"))]


def line_k(gas, pieces, T, p, f):
    out = np.zeros(NNU)
    for i0, n, ll in pieces:
        k = lbl.absorption(lc.NU_MIN + i0 * lc.DNU, lc.DNU, n, lines_mod.adjust_lines(ll, T, p, f),
                           CUT[gas], subtract_cutoff=(gas == "H2O"), T=T)
        out[i0:i0 + n] = np.maximum(k, 0.0)
    return out


def continuum(nu, T, p, f):
    rho = f * p / (continua.K_BOLTZ * T) * continua.M_H2O * 1e-3 / continua.N_A
    return np.maximum(continua.mtckd_self_k(nu, T) * rho
                      + continua.mtckd_foreign_k(nu, p, T) * (1 - f), 0.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    a = ap.parse_args()
    c = column(a.case)
    nu = lc.NU_MIN + lc.DNU * np.arange(NNU)
    pieces = {g: line_lists(g) for g in GASES}
    n = c["p_mid"].size
    out = {g: np.zeros((n, NNU), np.float32) for g in GASES + ("H2O_cont", "H2O_2x_exact",
                                                              "H2O_2x_cont", "CO2_2x_exact")}
    secs = dict.fromkeys(GASES, 0.0)
    for i in range(n):
        T, p = float(c["T_mid"][i]), float(c["p_mid"][i])
        v = {g: float(c["vmr"][g][i]) for g in GASES}
        q = mass_fractions(v, "air")
        for g in GASES:
            t0 = time.time()
            out[g][i] = q[g] * line_k(g, pieces[g], T, p, v[g])
            secs[g] += time.time() - t0
        out["H2O_cont"][i] = q["H2O"] * continuum(nu, T, p, v["H2O"])
        # doubled amounts with the line shapes recomputed: the check on scaling
        f2 = min(2 * v["H2O"], 1.0)
        out["H2O_2x_exact"][i] = 2 * q["H2O"] * line_k("H2O", pieces["H2O"], T, p, f2)
        out["H2O_2x_cont"][i] = 2 * q["H2O"] * continuum(nu, T, p, f2)
        out["CO2_2x_exact"][i] = 2 * q["CO2"] * line_k("CO2", pieces["CO2"], T, p, 2 * v["CO2"])
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez(OUT / f"kappa_{a.case}.npz", **out, p_mid=c["p_mid"], T_mid=c["T_mid"],
             p_int=c["p_lay_int"], Ts=float(c["Ts"]), g=float(c["g"]), cp=float(c["cp"]),
             x_h2o=c["vmr"]["H2O"], x_co2=c["vmr"]["CO2"])
    print(a.case, "seconds per column:", {g: round(s, 1) for g, s in secs.items()}, flush=True)


if __name__ == "__main__":
    main()
