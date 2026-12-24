"""Why CO2 seems to absorb twice as much sunlight line by line as in RRTMG.

"CO2 absorbs" is a difference: the air's absorption with every gas, minus the
same without CO2. It depends on how CO2's spectrum lies on water's, because
sunlight that CO2 leaves can still be taken by water below. Four parts:

``bands``    the difference in each RRTMG band, line by line and in RRTMG (whose
             sunlight is switched on one band at a time), with every gas and
             with CO2 alone. The line-by-line grid is extended to 820 cm^-1.
``overlap``  water and CO2 only, each gas's k(g) from the line-by-line data in
             every layer, and only their overlap changed:
             ``spectrum``  tau(nu) = tau_H2O(nu) + tau_CO2(nu), the truth;
             ``random``    tau(g) = tau_H2O(g) + tau_CO2(P(g)), P one random
                           permutation: k(g) kept, no relation between the gases;
             ``aligned``   tau(g) = tau_H2O(g) + tau_CO2(g), both sorted by
                           strength: the strongest CO2 on the strongest water, as
                           in RRTMG's band 29 (taumol29 adds the two at one g);
             ``one sun``   ``aligned``, with g counting wavenumbers and each g
                           given the sunlight of the wavenumbers where CO2 has
                           that rank in the top layer, in every layer. RRTMG too
                           has one sunlight per g (sfluxref), so water's strongest
                           absorption gets the sunlight of CO2's.
``codes``    the difference from SOCRATES (GA9) and from CORK's ``earth_sw``.
``double``   the change in absorption when CO2 is doubled, in all four, and in
             each ``earth_sw`` band.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=4 python scripts/experiments/spectral/sw_co2_overlap.py --case earth_rce
"""
import argparse
import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sw_table_check as T  # noqa: E402  (also adds the earth_tropics column)
import sw_lbl as S  # noqa: E402
import sw_lbl_check as C  # noqa: E402
from scripts.spectral.data import continua, lbl  # noqa: E402
from scripts.spectral.data import lines as lines_mod  # noqa: E402

ALBEDO, MU0 = 0.15, 0.5
BANDS = [(820, 2600), (2600, 3250), (3250, 4000), (4000, 4650), (4650, 5150), (5150, 6150), (6150, 7700),
         (7700, 8050), (8050, 12850), (12850, 16000), (16000, 22650), (22650, 29000), (29000, 38000), (38000, 50000)]
E0 = np.zeros((1, 1))
NG = 4096


def absorbed(up, dn):
    net = dn - up
    return net[..., -1] - net[..., 0]


def extension(R, lo=820.0, dnu=S.DNU):
    """kappa per kg of air of H2O and CO2 below the reference's grid, bottom-up."""
    c = R.c
    nu = lo + dnu * np.arange(int(round((S.NU0 - lo) / dnu)))
    out = {}
    for gas in ("H2O", "CO2"):
        x = S.layer_vmr(c, gas)
        q = np.asarray(c["q"], float) if gas == "H2O" else (
            x * S.MOLAR_MASS_G[gas] / S.MOLAR_MASS_G["air"] * (1 - np.asarray(c["q"], float)))
        ll = lines_mod.load_lines(gas, lo - S.CUT[gas], S.NU0 + S.CUT[gas], "hitran", isotopologues="all")
        k = np.zeros((x.size, nu.size))
        for i, (t, p) in enumerate(zip(c["T_mid"], c["p_mid"])):
            t, p = float(t), float(p)
            adj = lines_mod.adjust_lines(ll, t, p, float(x[i]))
            k[i] = np.maximum(lbl.absorption(nu[0], dnu, nu.size, adj, S.CUT[gas], chi_factor=None,
                                             subtract_cutoff=(gas == "H2O"), T=t), 0.0)
            if gas == "H2O":
                rho = x[i] * p / (continua.K_BOLTZ * t) * continua.M_H2O * 1e-3 / continua.N_A
                k[i] += np.maximum(continua.mtckd_self_k(nu, t) * rho
                                   + continua.mtckd_foreign_k(nu, p, t) * (1 - x[i]), 0.0)
            k[i] *= q[i]
        out[gas] = k[::-1]
    sun = S.stellar_weight(nu, S.read_solar_spectrum(S.SOC / "solar" / "lean_12")) * 100.0 * dnu
    return nu, sun * S.TSI / R.solar_total_file, out


class Column:
    """The reference on 820-57000 cm^-1; only H2O and CO2 absorb below 2000."""

    def __init__(self, case):
        self.R = R = S.Reference(case)
        nu, sun, k = extension(R)
        self.nu, self.S = np.concatenate([nu, R.nu]), np.concatenate([sun, R.S])
        self.ray = S.rayleigh_scatter_air(1.0 / (self.nu * 100.0))
        self.tau = {g: np.concatenate([k.get(g, np.zeros((R.dm.size, nu.size))), R.k[g]], axis=1)
                    * R.dm[:, None] for g in S.GASES}

    def absorbed(self, amounts):
        """Absorbed sunlight in every RRTMG band, W m^-2."""
        band = np.full(self.nu.size, -1)
        for i, (a, b) in enumerate(BANDS):
            band[(self.nu >= a) & (self.nu < b)] = i
        t = sum(x * self.tau[g] for g, x in amounts.items())
        up, dn = S._solve(t, self.ray, self.R.dm, self.S, E0, E0, E0, band.astype(np.int64), len(BANDS), MU0, ALBEDO)
        return absorbed(up.sum(0), dn.sum(0))

    def overlap(self, band, how):
        """CO2's effect in one band with water the only other gas."""
        m = (self.nu >= band[0]) & (self.nu < band[1])
        w, c, sun = self.tau["H2O"][:, m], self.tau["CO2"][:, m], self.S[m]
        ray = self.ray[m]
        if how != "spectrum":
            g = (np.arange(NG) + 0.5) / NG
            weight = np.ones(sun.size) if how == "one sun" else sun     # what g counts

            def k_of_g(tau):
                out = np.empty((tau.shape[0], NG))
                for i, t in enumerate(tau):
                    o = np.argsort(t)
                    f = np.cumsum(weight[o]) / weight.sum()
                    out[i] = t[o][np.searchsorted(f, g).clip(0, o.size - 1)]
                return out
            top = np.argsort(c[-1])
            w, c = k_of_g(w), k_of_g(c)
            if how == "random":
                c = c[:, np.random.default_rng(0).permutation(NG)]
            ray = np.full(NG, (ray * sun).sum() / sun.sum())
            if how == "one sun":
                f = np.concatenate([[0.0], np.cumsum(sun[top])])
                sun = np.diff(np.interp(np.linspace(0.0, top.size, NG + 1), np.arange(top.size + 1), f))
            else:
                sun = np.full(NG, sun.sum() / NG)
        z = np.zeros(sun.size, np.int64)
        with_, without = (absorbed(*(x.sum(0)[0] for x in S._solve(
            t, ray, self.R.dm, sun, E0, E0, E0, z, 1, MU0, ALBEDO))) for t in (w + c, w.copy()))
        return with_, without


class RRTMG(C.RRTMG):
    def run(self, co2=1.0, others=True, band=None):
        import climt
        by = np.ones(16)
        if band is not None:                                    # RRTMG's bands 16-28, then 29
            by = np.full(16, 1e-12)
            by[(band - 1) % 14] = 1.0
        self.comp = climt.RRTMGShortwave(ignore_day_of_year=True, solar_variability_method=-1,
                                         solar_variability_by_band=by)
        return state_run(self.comp, self.s, self.cb, co2, others)


def state_run(comp, s, c, co2=1.0, others=True):
    s["solar_zenith_angle"].values[:] = np.arccos(MU0)
    s["specific_humidity"].values[:, 0, 0] = np.asarray(c["q"], float)[::-1] * others
    for g, name in C.CLIMT_NAME.items():
        x = np.asarray(S.layer_vmr(c, g), float)[::-1]
        s[f"mole_fraction_of_{name}_in_air"].values[:, 0, 0] = x * (co2 if g == "CO2" else others)
    d = comp(s)[1]
    return float(absorbed(*(np.asarray(d[f"{w}welling_shortwave_flux_in_air"].values).reshape(-1)
                            for w in ("up", "down"))))


def socrates(c):
    import climt
    comp = climt.SocratesShortwave()
    s = climt.get_default_state([comp], grid_state=climt.get_grid(nx=1, ny=1, nz=c["p_mid"].size,
                                                                  p_surf_in_Pa=float(c["ps"])))
    p_int = c["p_lay_int"][::-1].copy()
    p_int[-1] = max(p_int[-1], 1e-3)
    s["air_pressure"].values[:, 0, 0] = c["p_mid"][::-1]
    s["air_pressure_on_interface_levels"].values[:, 0, 0] = p_int
    s["air_temperature"].values[:, 0, 0] = c["T_mid"][::-1]
    s["surface_temperature"].values[:] = float(c["Ts"])
    for a in ("direct_shortwave", "diffuse_shortwave", "direct_near_infrared", "diffuse_near_infrared"):
        s[f"surface_albedo_for_{a}"].values[:] = ALBEDO
    s["flux_adjustment_for_earth_sun_distance"].values[...] = 1.0
    for name in ("mole_fraction_of_nitrous_oxide_in_air",):
        if name in s:
            s[name].values[:] = 0.0
    for g, name in C.CLIMT_NAME.items():
        if f"mole_fraction_of_{name}_in_air" not in s:
            raise SystemExit(f"SOCRATES does not read {name}")
    return lambda **k: state_run(comp, s, c, **k)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="earth_rce", choices=S.CASES + ("earth_tropics",))
    a = ap.parse_args()
    warnings.simplefilter("ignore")
    col, rr = Column(a.case), RRTMG(a.case)
    c = col.R.c
    every = {g: 1.0 for g in S.GASES}
    L = {k: col.absorbed(v) for k, v in {
        "all": every, "no": {**every, "CO2": 0.0}, "double": {**every, "CO2": 2.0},
        "alone": {"CO2": 1.0}, "none": {"CO2": 0.0}}.items()}
    print(f"{a.case}: mu0 {MU0}, albedo {ALBEDO}; W m^-2 absorbed by the air")
    print(f"{'band, cm^-1':14s}{'with every gas':>22s}{'without CO2':>22s}{'CO2 (difference)':>22s}{'CO2 alone':>22s}")
    print(f"{'':14s}" + f"{'lbl':>11s}{'rrtmg':>11s}" * 4)
    total = np.zeros(8)
    for i, b in enumerate(BANDS):
        r = [rr.run(x, o, i) for x, o in ((1, True), (0, True), (1, False), (0, False))]
        row = np.array([L["all"][i], r[0], L["no"][i], r[1], L["all"][i] - L["no"][i], r[0] - r[1],
                        L["alone"][i] - L["none"][i], r[2] - r[3]])
        total += row
        if b[1] <= 7700:
            print(f"{b[0]:6d}-{b[1]:<7d}" + "".join(f"{x:11.2f}" for x in row))
    print(f"{'all bands':14s}" + "".join(f"{x:11.2f}" for x in total))

    print("\nwater and CO2 only: CO2's effect as their overlap changes (absorbed with, without)")
    for b in ((820, 2600), (3250, 4000), (4650, 5150), (6150, 7700)):
        out = {h: col.overlap(b, h) for h in ("spectrum", "random", "aligned", "one sun")}
        print(f"{b[0]:6d}-{b[1]:<7d}" + "".join(f"  {h} {x - y:5.2f} ({x:5.2f}, {y:5.2f})" for h, (x, y) in out.items()))

    table = T.Table(col.R, "earth_sw", "earth_default_cloud_optics")

    def cork(co2=1.0):
        x = table.x["CO2"]
        table.x["CO2"] = x * co2
        try:
            return absorbed(*table.flux(MU0)).sum()
        finally:
            table.x["CO2"] = x
    print(f"\n{'':14s}{'every gas':>12s}{'CO2 absorbs':>13s}{'2 x CO2 adds':>14s}")
    runs = {"rrtmg": rr.run, "socrates ga9": socrates(c), "cork earth_sw": cork}
    print(f"{'line by line':14s}{L['all'].sum():12.2f}{(L['all'] - L['no']).sum():13.2f}{(L['double'] - L['all']).sum():14.2f}")
    for name, f in runs.items():
        one = f(co2=1.0)
        print(f"{name:14s}{one:12.2f}{one - f(co2=0.0):13.2f}{f(co2=2.0) - one:14.2f}")

    e, x = table.edges, table.x["CO2"]
    ref, tab = {}, {}
    for f in (0.0, 1.0, 2.0):
        table.x["CO2"] = x * f
        tab[f] = absorbed(*table.flux(MU0))
        ref[f] = absorbed(*col.R.flux(e, MU0, ALBEDO, {**every, "CO2": f}))
    print("\nearth_sw, per band (line by line, table):  CO2 absorbs;  2 x CO2 adds")
    for i in range(3):
        print(f"{e[i]:6.0f}-{e[i + 1]:<7.0f}" + ";  ".join(
            f"{ref[b][i] - ref[a][i]:6.2f} {tab[b][i] - tab[a][i]:6.2f}" for a, b in ((0.0, 1.0), (1.0, 2.0))))


if __name__ == "__main__":
    main()
