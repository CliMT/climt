"""Is the shortwave line-by-line reference (``sw_lbl.py``) fit to test a table with?

``rrtmg``: RRTMG shortwave on the same columns, sun, albedo and gas amounts, and
each gas's effect (all gases minus all but that gas) in both.

``spacing``: one column on a grid of half the spacing, DNU / 2, against DNU.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=3 python scripts/experiments/spectral/sw_lbl_check.py rrtmg --case earth_rce
    PYTHONPATH=$PWD NUMBA_NUM_THREADS=6 python scripts/experiments/spectral/sw_lbl_check.py spacing --case earth_mls --cache DIR

Differences to expect in ``rrtmg``: its first band starts at 820 cm^-1, the
reference at 2000 cm^-1, so the sunlight below 2000 cm^-1 is printed apart; its
solar spectrum is Kurucz's or NRLSSI2's and not Lean's; it has no N2O here.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sw_lbl as S  # noqa: E402

ALBEDO = 0.15
MU0 = (0.25, 0.5, 1.0)
EDGES = [S.NU0, S.NU2]
CLIMT_NAME = {"CO2": "carbon_dioxide", "O3": "ozone", "O2": "oxygen", "CH4": "methane"}


class RRTMG:
    """RRTMG shortwave on a frozen column (bottom-up), clear sky."""

    def __init__(self, case):
        import climt
        import sympl

        sympl.set_constant("stellar_irradiance", S.TSI, "W/m^2")
        self.cb = S.L.column(case)                                       # TOA first
        c = np.load(Path(S.L.LBL_DIR) / f"columns_{case}.npz")           # bottom-up
        self.comp = climt.RRTMGShortwave(ignore_day_of_year=True)
        grid = climt.get_grid(nx=1, ny=1, nz=c["p_mid"].size, p_surf_in_Pa=float(c["ps"]))
        s = self.s = climt.get_default_state([self.comp], grid_state=grid)
        # The reference's layers, whose edges lie midway between the levels.
        s["air_pressure"].values[:, 0, 0] = self.cb["p_mid"][::-1]
        p_int = self.cb["p_lay_int"][::-1].copy()
        p_int[-1] = max(p_int[-1], 1e-3)
        s["air_pressure_on_interface_levels"].values[:, 0, 0] = p_int
        s["air_temperature"].values[:, 0, 0] = self.cb["T_mid"][::-1]
        s["surface_temperature"].values[:] = float(c["Ts"])
        for a in ("direct_shortwave", "diffuse_shortwave", "direct_near_infrared", "diffuse_near_infrared"):
            s[f"surface_albedo_for_{a}"].values[:] = ALBEDO
        s["flux_adjustment_for_earth_sun_distance"].values[...] = 1.0
        s["mole_fraction_of_nitrous_oxide_in_air"].values[:] = 0.0

    def flux(self, mu0, without=None):
        s = self.s
        s["solar_zenith_angle"].values[:] = np.arccos(mu0)
        q = np.asarray(self.cb["q"], float)[::-1]
        s["specific_humidity"].values[:, 0, 0] = q * (without != "H2O")
        for g, name in CLIMT_NAME.items():
            x = np.asarray(S.layer_vmr(self.cb, g), float)[::-1]
            s[f"mole_fraction_of_{name}_in_air"].values[:, 0, 0] = x * (without != g)
        _, d = self.comp(s)
        return [np.asarray(d[f"{w}welling_shortwave_flux_in_air"].values).reshape(-1) for w in ("up", "down")]


def summary(R, up, dn):
    net = dn - up
    q = R.heating(up, dn)
    return np.array([up[-1], dn[0], net[-1] - net[0]]), q


def rrtmg(case):
    R, rr = S.Reference(case), RRTMG(case)
    p = np.asarray(rr.cb["p_mid"])[::-1] / 100.0
    print(f"{case}: sunlight below {S.NU0:g} cm^-1 (not in the reference) {R.below:.2f} W m^-2, "
          f"in it {R.S.sum():.2f}")
    print("  W m^-2: TOA up, surface down, absorbed by the air")
    for mu0 in MU0:
        ref, rrt = {}, {}
        for w in (None,) + S.GASES:
            am = {g: 1.0 for g in S.GASES if g != w}
            up, dn = R.flux(EDGES, mu0, ALBEDO, am)
            ref[w] = summary(R, up.sum(0), dn.sum(0))
            rrt[w] = summary(R, *rr.flux(mu0, w))
        a, b = ref[None][0], rrt[None][0]
        print(f"  mu0 {mu0:4.2f} all    lbl {np.round(a, 2)}  rrtmg {np.round(b, 2)}  "
              f"lbl - rrtmg {np.round(a - b, 2)}")
        for g in S.GASES:
            da, db = a - ref[g][0], b - rrt[g][0]
            print(f"            {g:4s}   lbl {np.round(da, 2)}  rrtmg {np.round(db, 2)}")
        if mu0 == 0.5:
            print("    p (hPa), heating (K/day) lbl, rrtmg")
            for k in range(p.size - 1, -1, -3):
                print(f"    {p[k]:8.2f} {ref[None][1][k]:7.2f} {rrt[None][1][k]:7.2f}", flush=True)


def spacing(case, cache):
    out = {}
    for dnu in (S.DNU, S.DNU / 2):
        if dnu != S.DNU:
            for g in S.GASES:
                S.kappa(case, g, dnu, cache)
            S.kappa.__defaults__ = (S.DNU, Path(cache))
        R = S.Reference(case, dnu)
        for mu0 in MU0:
            up, dn = R.flux(EDGES, mu0, ALBEDO)
            out[dnu, mu0] = summary(R, up.sum(0), dn.sum(0))
        del R
    for mu0 in MU0:
        (a, qa), (b, qb) = out[S.DNU, mu0], out[S.DNU / 2, mu0]
        print(f"{case} mu0 {mu0:4.2f}: {S.DNU:g} minus {S.DNU / 2:g} cm^-1: TOA up, surface down, absorbed "
              f"{np.round(a - b, 3)} W m^-2; largest heating difference {np.abs(qa - qb).max():.3f} K/day")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("rrtmg", "spacing"))
    ap.add_argument("--case", choices=S.CASES, required=True)
    ap.add_argument("--cache")
    a = ap.parse_args()
    rrtmg(a.case) if a.what == "rrtmg" else spacing(a.case, a.cache)
