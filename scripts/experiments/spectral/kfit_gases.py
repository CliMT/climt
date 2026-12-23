"""O3, CH4 and N2O in the Earth line-by-line reference, against RRTMG (climt-dev).

Each gas's line absorption is computed apart, per layer of the frozen columns
the k-fit study uses (``earth_kfit_ladder.column``), with the shared engine's
calls (``lbl_column.LayerKappa.line_k``: HITRAN, all isotopologues, Voigt, cut at
100 cm^-1 as every non-H2O gas in the Earth recipes):

    κ_gas(ν) = q_gas · k_gas(ν; T, p, x_gas),   q_gas = x_gas M_gas / M_air,

in m^2 per kg of air, cached in ``spectral_build/kfit_ladder/kappa_<case>_<gas>.npz``.
Amounts: O3 from ``climt.init_ozone`` on the column's pressures, CH4 1.7897 ppm and
N2O 0.3199 ppm (the values of the saved AMIP states). The line-by-line column with
gases is then the H2O + CO2 reference (``kfit_screen.Case``) with these added:

    Δτ = (κ_H2O,CO2 + κ_cont + Σ_gas a_gas κ_gas) Δp / g,

``a_gas`` the factor on the gas's amount (0, 1, 2) with line shapes held fixed.
The gases' self-broadening (x < 1e-5) and their 1e-5 share of the air's mass are
neglected.

``lbl``: broadband TOA-up and surface-down changes of each gas alone, all three,
2x CH4 and no O3, against RRTMG on the same column (``RRTMGLongwave``, 1x1 grid,
the column's layers, emissivity 1, every other gas as in climt's default state).

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=6 nice python \
        scripts/experiments/spectral/kfit_gases.py kappa --case earth_rce
    PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_gases.py lbl
"""
import argparse
import dataclasses
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import earth_kfit_ladder as L  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402
from scripts.spectral.data.kappa import mass_fractions  # noqa: E402

lc = L.lc
CASES = ("earth_rce", "earth_mls")
GASES = ("O3", "CH4", "N2O")
AMIP_VMR = {"CH4": 1.7897e-6, "N2O": 3.199e-7}   # saved AMIP states (2005)
CUTOFF = 100.0
CLIMT_NAME = {"O3": "ozone", "CH4": "methane", "N2O": "nitrous_oxide"}


def vmr(c, gas):
    """The gas's mole fraction per layer (TOA first)."""
    if gas == "O3":
        from climt._core.initialization import init_ozone
        return np.asarray(init_ozone(np.asarray(c["p_mid"], float), float(c["ps"])), float)
    return np.full(c["p_mid"].size, AMIP_VMR[gas])


def kappa_gas(case, gas, cache=L.CACHE):
    """κ_gas per layer (nlay, nnu), m^2 per kg of air, at the amounts of ``vmr``."""
    path = Path(cache) / f"kappa_{case}_{gas.lower()}.npz"
    if path.exists():
        return np.load(path)["kl"]
    base = lc.apply_overrides(load(str(L.RECIPE_PATH)))
    s = base.lines["CO2"]._replace(cutoff_cm1=CUTOFF, subtract_cutoff=False)
    recipe = dataclasses.replace(base, lines={gas: s})
    c = L.column(case)
    n = int(round((lc.NU_MAX - lc.NU_MIN) / lc.DNU)) + 1
    lk = lc.LayerKappa(recipe, lc.NU_MIN, lc.DNU, n, cia=False)
    assert not lk.mtckd
    x = vmr(c, gas)
    kl = np.zeros((c["p_mid"].size, n))
    t0 = time.time()
    for i, (T, p) in enumerate(zip(c["T_mid"], c["p_mid"])):
        q = mass_fractions({gas: float(x[i])}, base.background_gas)
        kl[i] = q[gas] * lk.line_k(gas, float(T), float(p), float(x[i]))
        print(f"  {case} {gas} layer {i + 1} ({time.time() - t0:.0f} s)", flush=True)
    Path(cache).mkdir(parents=True, exist_ok=True)
    np.savez(path, kl=kl, vmr=x)
    return kl


class GasCase:
    """kfit_screen.Case plus the three gases' κ."""

    def __init__(self, case):
        import kfit_screen as S
        self.C = S.Case(case)
        self.kg = {g: kappa_gas(case, g) for g in GASES}

    def extra(self, amounts):
        """Σ a_gas κ_gas Δm, (nlay, nnu): the gases' optical depth per layer."""
        C = self.C
        k = sum(a * self.kg[g] for g, a in amounts.items() if a)
        return np.zeros_like(C.kc) if np.isscalar(k) else k * C.dmass[:, None]

    def lbl(self, amounts, x=1):
        """Monochromatic (up, dn) with the gases at ``amounts`` times their amount."""
        return self.C.lbl_profiles(x, self.extra(amounts))


def rrtmg(case, amounts, co2_factor=1.0):
    """RRTMG LW OLR and surface down on the column, gases at ``amounts`` x AMIP."""
    from climt import RRTMGLongwave, get_default_state, get_grid
    c = np.load(Path(L.LBL_DIR) / f"columns_{case}.npz")        # bottom-up
    comp = RRTMGLongwave()
    grid = get_grid(nx=1, ny=1, nz=c["p_mid"].size, p_surf_in_Pa=float(c["ps"]))
    s = get_default_state([comp], grid_state=grid)
    s["air_pressure"].values[:, 0, 0] = c["p_mid"]
    s["air_pressure_on_interface_levels"].values[:, 0, 0] = c["p_int"]
    s["air_temperature"].values[:, 0, 0] = c["T_mid"]
    s["surface_temperature"].values[:] = float(c["Ts"])
    s["specific_humidity"].values[:, 0, 0] = c["q"]
    s["mole_fraction_of_carbon_dioxide_in_air"].values[:, 0, 0] = c["co2_vmr"] * co2_factor
    s["surface_longwave_emissivity"].values[:] = 1.0
    cb = L.column(case)                                          # TOA first
    for g in GASES:
        x = vmr(cb, g)[::-1] * amounts.get(g, 0.0)
        s[f"mole_fraction_of_{CLIMT_NAME[g]}_in_air"].values[:, 0, 0] = x
    _, d = comp(s)
    up = np.asarray(d["upwelling_longwave_flux_in_air"].values).reshape(-1)
    dn = np.asarray(d["downwelling_longwave_flux_in_air"].values).reshape(-1)
    return float(up[-1]), float(dn[0])


EXPERIMENTS = {   # label -> (base amounts, perturbed amounts): Δ = perturbed - base
    "O3 alone": ({}, {"O3": 1}),
    "CH4 alone": ({}, {"CH4": 1}),
    "N2O alone": ({}, {"N2O": 1}),
    "all three": ({}, {"O3": 1, "CH4": 1, "N2O": 1}),
    "2x CH4 (with all)": ({"O3": 1, "CH4": 1, "N2O": 1}, {"O3": 1, "CH4": 2, "N2O": 1}),
    "2x N2O (with all)": ({"O3": 1, "CH4": 1, "N2O": 1}, {"O3": 1, "CH4": 1, "N2O": 2}),
    "no O3 (with all)": ({"O3": 1, "CH4": 1, "N2O": 1}, {"CH4": 1, "N2O": 1}),
}


def lbl_table(out):
    rows = {}
    for case in CASES:
        G = GasCase(case)
        flux = {}

        def f(amounts, tag):
            key = json.dumps(amounts, sort_keys=True)
            if key not in flux:
                up, dn = G.lbl(amounts)
                flux[key] = (float(up[0].sum()), float(dn[-1].sum()))
                rr = rrtmg(case, amounts)
                flux[key] += rr
            return flux[key]

        for lab, (a0, a1) in EXPERIMENTS.items():
            o0, s0, r0, rs0 = f(a0, lab)
            o1, s1, r1, rs1 = f(a1, lab)
            r = dict(d_olr_lbl=o1 - o0, d_sfc_lbl=s1 - s0, d_olr_rrtmg=r1 - r0, d_sfc_rrtmg=rs1 - rs0)
            rows[(case, lab)] = r
            print(f"{case:10s} {lab:20s} ΔOLR lbl {r['d_olr_lbl']:+7.2f} rrtmg {r['d_olr_rrtmg']:+7.2f}"
                  f"   Δsfc down lbl {r['d_sfc_lbl']:+7.2f} rrtmg {r['d_sfc_rrtmg']:+7.2f}", flush=True)
        o, s, ro, rs = f({"O3": 1, "CH4": 1, "N2O": 1}, "all")
        print(f"{case:10s} all gases: OLR lbl {o:.2f} rrtmg {ro:.2f}; sfc down lbl {s:.2f} rrtmg {rs:.2f}")
    with open(out, "w") as fh:
        json.dump({f"{c}|{lab}": r for (c, lab), r in rows.items()}, fh, indent=1)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    k = sub.add_parser("kappa")
    k.add_argument("--case", choices=CASES, action="append")
    k.add_argument("--gas", choices=GASES, action="append")
    b = sub.add_parser("lbl")
    b.add_argument("--out", default=str(L.OUT / "gases_lbl_vs_rrtmg.json"))
    a = ap.parse_args()
    if a.cmd == "kappa":
        for case in a.case or CASES:
            for gas in a.gas or GASES:
                kappa_gas(case, gas)
    else:
        lbl_table(a.out)


if __name__ == "__main__":
    main()
