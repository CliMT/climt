"""The Earth shortwave table, run through the component, against line-by-line.

``CorkShortwaveRadiation`` with the built table and ``CorkCloudOptics`` with the
cloud table of its bands, on the layers of ``sw_lbl.Reference``'s columns; both
use the same two-stream solver, so the differences are the table's: bands,
g-points, overlap, interpolation in T, p and X_H2O, band-mean Rayleigh
scattering and band-mean cloud optics.

The table puts the sunlight outside 2000-57000 cm^-1 into its first and last
bands; the reference's fluxes there are scaled by the same factors.

Clouds are overcast: ``liquid`` 60 g m^-2 of 12 um droplets at 850 hPa, ``ice``
20 g m^-2 at 250 hPa, ``both``. The reference takes the monochromatic
extinction, single-scattering albedo and asymmetry of the same size bin that the
table averages. ``earth_tropics`` is a moist column (``tropical_column``) that
played no part in choosing the bands.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=3 python scripts/experiments/spectral/sw_table_check.py \
        --case earth_rce --table T.nc --clouds C.npz [--sky clear|cloudy]
"""
import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sw_lbl as S  # noqa: E402

ALBEDO, MU0 = 0.15, (0.25, 0.5, 1.0)
NAMES = {"CO2": "carbon_dioxide", "O3": "ozone", "O2": "oxygen", "CH4": "methane"}
R_LIQUID = 12e-6
CLOUDS = {"liquid": (0.060, 0.0), "ice": (0.0, 0.020), "both": (0.060, 0.020)}
_COLUMN = S.L.column


def tropical_column():
    """A moist tropical column on the levels of the MLS one: 299 K at the ground,
    6.5 K/km (scale height 8 km) to a 195 K tropopause, then warming with ln p to
    260 K at 2 hPa; relative humidity 80 % at the ground, falling with p to 30 % at
    200 hPa (Huang's saturation), 3 ppmv in the stratosphere."""
    from climt._core.saturation import huang_q_sat, saturation_params
    c = dict(_COLUMN("earth_mls"))
    p = c["p_mid"]
    trop = 299.0 - 6.5e-3 * 8000.0 * np.log(101300.0 / p)
    p_tp = 101300.0 * np.exp(-(299.0 - 195.0) / (6.5e-3 * 8000.0))
    strat = 195.0 + 65.0 * np.log(p_tp / p) / np.log(p_tp / 200.0)
    c["T_mid"] = np.where(p > p_tp, trop, strat)
    rh = np.interp(p, [20000.0, 101300.0], [0.3, 0.8])
    q = rh * np.asarray(huang_q_sat(c["T_mid"], p, saturation_params()))
    c["q"] = np.where(p > p_tp, np.maximum(q, 3e-6 * 0.622), 3e-6 * 0.622)
    c["Ts"] = 300.0
    return c


def column(case, *args):
    return tropical_column() if case == "earth_tropics" else _COLUMN(case, *args)


S.L.column = column


def monochromatic(nu, cloud_table):
    """{phase: (extinction m^2 kg^-1, ssa, g) at nu}, and the ice size (DE, m)."""
    spec = importlib.util.spec_from_file_location(
        "build_cloud_table", S.L.REPO / "scripts/cork_cloud_optics/build_table.py")
    B = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(B)
    ice_sizes = np.load(cloud_table)["ice_dimension_shortwave"]
    i_ice = int(np.argmin(np.abs(ice_sizes - 45e-6)))
    out = {}
    for phase in ("liquid", "ice"):
        blocks = B.read_scattering_file(S.SOC / "cloud" / B.SOURCE_FILES[phase, "shortwave"])
        size = np.array([b["size"] for b in blocks])
        if phase == "liquid":
            pick = np.flatnonzero(np.isclose(size, R_LIQUID, rtol=1e-3))
        else:
            groups = [np.flatnonzero((size >= a) & (size < b))
                      for a, b in zip(B.ICE_BIN_EDGES[:-1], B.ICE_BIN_EDGES[1:])]
            pick = [g for g in groups if g.size][i_ice]
        ext = np.zeros(nu.size)
        sca, gsc = ext.copy(), ext.copy()
        for i in pick:
            lam, a, s, g = blocks[i]["data"].T
            x = 0.01 / lam
            o = np.argsort(x)
            m = blocks[i]["volume_fraction"] * B.DENSITY[phase] * pick.size
            ai, si, gi = (np.interp(nu, x[o], v[o]) for v in (a, s, g))
            ext += (ai + si) / m
            sca += si / m
            gsc += si * gi / m
        out[phase] = (ext, sca / ext, gsc / sca)
    return out, ice_sizes[i_ice]


class Table:
    def __init__(self, R, table, clouds):
        import climt
        from climt._components.cloud_optics.component import _ICE_SIZE_TO_DE
        self.ice_to_de = _ICE_SIZE_TO_DE
        self.R = R
        self.sw = climt.CorkShortwaveRadiation(optics="correlated_k", table=table)
        self.optics = climt.CorkCloudOptics(table=clouds)
        # Not run: it sizes the state for the cloud table's longwave bands.
        lw = climt.CorkLongwaveRadiation(optics="correlated_k", table="earth_lw")
        self.edges = np.append(self.sw._table["band_wavenumber_limits"][:, 0],
                               self.sw._table["band_wavenumber_limits"][-1, 1]).astype(float)
        c, n = R.c, R.dm.size
        grid = climt.get_grid(nx=1, ny=1, nz=n, p_surf_in_Pa=float(c["ps"]))
        s = self.s = climt.get_default_state([self.optics, lw, self.sw], grid_state=grid)
        s["air_pressure"].values[:, 0, 0] = c["p_mid"][::-1]
        s["air_pressure_on_interface_levels"].values[:, 0, 0] = c["p_lay_int"][::-1]
        s["air_temperature"].values[:, 0, 0] = c["T_mid"][::-1]
        s["specific_humidity"].values[:, 0, 0] = np.asarray(c["q"], float)[::-1]
        s["surface_albedo_for_direct_shortwave"].values[:] = ALBEDO
        s["flux_adjustment_for_earth_sun_distance"].values[...] = 1.0
        self.x = {g: np.asarray(S.layer_vmr(c, g), float)[::-1] for g in NAMES}

    def flux(self, mu0, amounts=None, cloud=None, de=None, layers=None):
        """Per-band (up, down); ``amounts``: {gas: factor on the column's amount}."""
        amounts = amounts or {}
        s = self.s
        s["solar_zenith_angle"].values[:] = np.arccos(mu0)
        for g, name in NAMES.items():
            s[f"mole_fraction_of_{name}_in_air"].values[:, 0, 0] = self.x[g] * amounts.get(g, 1.0)
        q = np.asarray(self.R.c["q"], float)[::-1]
        s["specific_humidity"].values[:, 0, 0] = q * amounts.get("H2O", 1.0)
        names = ("mass_content_of_cloud_liquid_water_in_atmosphere_layer",
                 "mass_content_of_cloud_ice_in_atmosphere_layer")
        s["cloud_area_fraction_in_atmosphere_layer"].values[:] = 0.0
        for name in names:
            s[name].values[:] = 0.0
        if cloud is not None:
            s["cloud_area_fraction_in_atmosphere_layer"].values[:] = 1.0
            s["cloud_water_droplet_radius"].values[:] = R_LIQUID * 1e6
            s["cloud_ice_particle_size"].values[:] = de * 1e6 / self.ice_to_de
            for name, path, k in zip(names, CLOUDS[cloud], layers):
                s[name].values[k, 0, 0] = path
        s.update(self.optics(s))
        _, d = self.sw(s)
        return [d[f"{w}welling_shortwave_flux_in_air_per_band"].values[:, 0, 0].T for w in ("up", "down")]


def report(R, lab, ref, tab, p):
    """Errors, table - reference: TOA up, surface down, absorbed; largest heating errors."""
    def three(u, d):
        return np.array([u[:, -1], d[:, 0], (d - u)[:, -1] - (d - u)[:, 0]])
    a, b = three(*ref), three(*tab)
    dq = R.heating(*tab) - R.heating(*ref)
    trop, strat = p > 1e4, (p > 100.0) & (p <= 1e4)
    print(f"  {lab:18s} lbl {np.round(a.sum(1), 1)}  err {np.round((b - a).sum(1), 2)}  heating err "
          f">100 hPa {np.abs(dq[trop]).max():.2f}, 1-100 hPa {np.abs(dq[strat]).max():.2f} K/day", flush=True)
    return b - a


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="earth_rce", choices=S.CASES + ("earth_tropics",))
    ap.add_argument("--table", default="earth_sw")
    ap.add_argument("--clouds", default="earth_default_cloud_optics")
    ap.add_argument("--sky", choices=("clear", "cloudy"), default="clear")
    a = ap.parse_args()
    R = S.Reference(a.case)
    T = Table(R, a.table, a.clouds)
    p = np.asarray(R.c["p_mid"])[::-1]
    edges = T.edges
    band = np.searchsorted(edges, R.nu + 1e-9, side="right") - 1
    ok = (band >= 0) & (band < edges.size - 1)
    scale = np.asarray(T.sw._solar_source)[:, 0] / np.bincount(band[ok], R.S[ok], edges.size - 1)
    print(f"{a.case}: table / reference sunlight per band {np.round(scale, 4)}")

    def lbl(mu0, amounts=None, cloud=None):
        return [x * scale[:, None] for x in R.flux(edges, mu0, ALBEDO, amounts, cloud)]
    if a.sky == "clear":
        for mu0 in MU0:
            ref, tab = lbl(mu0), T.flux(mu0)
            e = report(R, f"mu0 {mu0:4.2f} clear", ref, tab, p)
            print("      absorbed error per band", np.round(e[2], 2), " surface", np.round(e[1], 2))
            if mu0 != 0.5:
                continue

            def absorbed(y):
                return ((y[1] - y[0])[:, -1] - (y[1] - y[0])[:, 0]).sum()
            for g in S.GASES:
                x = [[absorbed(f(mu0, {**dict.fromkeys(S.GASES, 1.0), g: k})) - absorbed(one) for k in (0.0, 2.0)]
                     for f, one in ((lbl, ref), (T.flux, tab))]
                print(f"      {g:4s} absorbs lbl {-x[0][0]:6.2f}  table {-x[1][0]:6.2f}; doubled, adds lbl "
                      f"{x[0][1]:5.2f}  table {x[1][1]:5.2f} W m^-2", flush=True)
        return
    mono, de = monochromatic(R.nu, S.L.REPO / "climt/_data/cork/cloud_optics" / f"{a.clouds}.npz"
                             if not str(a.clouds).endswith(".npz") else a.clouds)
    layers = [int(np.argmin(np.abs(p - x))) for x in (85000.0, 25000.0)]
    n = R.dm.size
    for lab, paths in CLOUDS.items():
        c = [np.zeros((n, R.nu.size)) for _ in range(3)]
        for phase, w, k in zip(("liquid", "ice"), paths, layers):
            if w:
                for x, v in zip(c, (w * mono[phase][0], mono[phase][1], mono[phase][2])):
                    x[k] = v
        for mu0 in (0.25, 1.0):
            e = report(R, f"mu0 {mu0:4.2f} {lab}", lbl(mu0, cloud=c), T.flux(mu0, None, lab, de, layers), p)
            print("      TOA up error per band  ", np.round(e[0], 2), " absorbed", np.round(e[2], 2), flush=True)


if __name__ == "__main__":
    main()
