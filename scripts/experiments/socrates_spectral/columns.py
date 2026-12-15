"""Shared pieces of the Task 9 validation scripts: which files to compare,
the standard columns, and flux functions (SOCRATES harness, RRTMG) that all
take the same arguments.

Conventions
- Levels are ordered top (index 0) to bottom, as in the harness; pressures in
  Pa, temperatures in K, gas amounts are mass mixing ratios per layer.
- A column carries its own gas constant ``r_gas``, ``c_p`` and gravity ``g``
  (air 287.05 / 1004; pure CO2 188.9 / 840; N2 296.8 / 1039).
- Layer temperatures are the state. Level temperatures follow climt's
  ``get_interface_values`` rule (the one RRTMG uses internally): interior
  levels interpolated linearly in ln p between layer mid-points, the top
  level equal to the top layer, the bottom level equal to the surface.
"""
from __future__ import annotations

import os
import re

import numpy as np

from scripts.spectral.socrates.harness import harness

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
SOCRATES_SRC = os.environ.get("SOCRATES_SRC", "/Users/joymonteiro/github/other_libs/socrates_2511")
# Builds: ``python -m scripts.spectral build`` writes ./spectral_build/<stem>/;
# SPECTRAL_BUILD_DIR overrides. Results and figures go beside the builds.
BUILT = os.environ.get("SPECTRAL_BUILD_DIR", os.path.join(REPO, "spectral_build"))
# Stage-1 baselines (Task 1 of the unified builder: the pre-refit builds); select
# them with ``--built baseline`` to compare the refit against stage 1.
BASELINE = os.path.join(REPO, "debug_data", "spectral_baseline")
THAI = os.environ.get("SPECTRAL_REF_DIR",
                      os.path.join(REPO, "debug_data", "socrates_spectral", "reference",
                                   "spectral_files_THAI"))
FIGURES = os.path.join(BUILT, "figures")


def files(built: str) -> dict:
    """recipe stem -> (source, our built file under ``built``, reference file)."""
    return {
        "earth_ga9_lw": ("lw", os.path.join(built, "earth_ga9_lw", "sp_lw_ga9"),
                         os.path.join(SOCRATES_SRC, "data", "spectra", "ga9", "sp_lw_ga9")),
        "earth_ga9_sw": ("sw", os.path.join(built, "earth_ga9_sw", "sp_sw_ga9"),
                         os.path.join(SOCRATES_SRC, "data", "spectra", "ga9", "sp_sw_ga9")),
        # Task 9 follow-up: earth_ga9_lw with CO2 band 4 from all isotopologues.
        "earth_ga9_lw_iso": ("lw", os.path.join(built, "earth_ga9_lw_iso", "sp_lw_ga9_iso"),
                             os.path.join(SOCRATES_SRC, "data", "spectra", "ga9", "sp_lw_ga9")),
        # Task 9 Step 1 (refit): earth_ga9_lw with every gas at isotopologue 1 only.
        "earth_ga9_lw_iso1": ("lw", os.path.join(built, "earth_ga9_lw_iso1", "sp_lw_ga9_iso1"),
                              os.path.join(SOCRATES_SRC, "data", "spectra", "ga9", "sp_lw_ga9")),
        "trappist1e_lw17": ("lw", os.path.join(built, "trappist1e_lw17", "sp_lw_17_trappist1e"),
                            os.path.join(THAI, "trappist_1e", "sp_lw_17_trappist1e")),
        "trappist1e_sw42": ("sw", os.path.join(built, "trappist1e_sw42", "sp_sw_42_trappist1e"),
                            os.path.join(THAI, "trappist_1e", "sp_sw_42_trappist1e")),
        "mars_lw17": ("lw", os.path.join(built, "mars_lw17", "sp_lw_17_dsa_mars"),
                      os.path.join(THAI, "dsa_mars", "sp_lw_17_dsa_mars")),
        "mars_sw42": ("sw", os.path.join(built, "mars_sw42", "sp_sw_42_dsa_mars_sun"),
                      os.path.join(SOCRATES_SRC, "data", "spectra", "mars_dsa",
                                   "sp_sw_42_dsa_mars_sun_so2")),
    }


# recipe stem -> (source, our built file, reference file); global-constraints.md.
FILES = files(BUILT)


def add_built_arg(ap) -> None:
    ap.add_argument("--built", metavar="DIR",
                    help="directory of built recipes (default ./spectral_build or "
                         "SPECTRAL_BUILD_DIR); 'baseline' = the stage-1 baselines in "
                         "debug_data/spectral_baseline. Results and figures go under it.")


def set_built(path) -> str:
    """Point FILES, BUILT and FIGURES at another build directory (in place)."""
    global BUILT, FIGURES
    if path is None:
        return BUILT
    BUILT = BASELINE if path == "baseline" else os.path.abspath(path)
    FIGURES = os.path.join(BUILT, "figures")
    FILES.clear()
    FILES.update(files(BUILT))
    return BUILT


# planet -> (LW recipe, SW recipe, columns compared)
PLANETS = {
    "earth": ("earth_ga9_lw", "earth_ga9_sw", ["earth_mls"]),
    "mars": ("mars_lw17", "mars_sw42", ["mars_dry", "mars_wet"]),
    "trappist": ("trappist1e_lw17", "trappist1e_sw42",
                 ["trappist_ben1", "trappist_ben2", "trappist_hab1", "trappist_hab2"]),
}

# variant recipe -> planet (variants are not in PLANETS; see VARIANT_LW)
VARIANT_PLANET = {"earth_ga9_lw_iso": "earth", "earth_ga9_lw_iso1": "earth"}
# RE scheme prefix -> LW variant recipe per planet ("iso" -> earth_ga9_lw_iso)
VARIANT_LW = {"iso": {"earth": "earth_ga9_lw_iso"}, "iso1": {"earth": "earth_ga9_lw_iso1"}}


def ready(path: str) -> bool:
    """A built file is complete once its _k file exists beside it."""
    return os.path.exists(path) and os.path.exists(path + "_k")


# ---------------------------------------------------------------------------
# Columns
# ---------------------------------------------------------------------------

M_AIR = 28.966  # g/mol, SOCRATES mol_weight_air
M = {"h2o": 18.0153, "co2": 44.0095, "o3": 47.9982, "ch4": 16.0425, "n2o": 44.0128,
     "o2": 31.9988, "n2": 28.0134}


def _read_cdl(path: str, var: str) -> tuple[np.ndarray, np.ndarray]:
    """plev and one variable from a SOCRATES mcc_profiles CDL text file."""
    text = open(path).read()
    data = text.split("data:")[1]

    def grab(name):
        m = re.search(rf"\b{name}\s*=\s*([^;]*);", data)
        return np.array([float(x) for x in m.group(1).replace(",", " ").split()])
    return grab("plev"), grab(var)


def level_temperature(t_layer, t_surface, p_level):
    """climt get_interface_values: ln-p interpolation inside, top = top layer,
    bottom = surface (levels top to bottom)."""
    p_level = np.asarray(p_level, float)
    p_lay = 0.5 * (p_level[1:] + p_level[:-1])
    lp = np.log(p_lay)
    w = (np.log(p_level[1:-1]) - lp[:-1]) / (lp[1:] - lp[:-1])
    t_lev = np.empty(p_level.size)
    t_lev[1:-1] = t_layer[:-1] + w * (t_layer[1:] - t_layer[:-1])
    t_lev[0] = t_layer[0]
    t_lev[-1] = t_surface
    return t_lev


def pressure_levels(p_surface: float, p_top: float, n_layer: int = 50) -> np.ndarray:
    """Half the layers log-spaced from p_top to 0.2 p_surface, half linear
    below (levels top to bottom)."""
    n_log = n_layer // 2
    upper = np.geomspace(p_top, 0.2 * p_surface, n_log + 1)
    lower = np.linspace(0.2 * p_surface, p_surface, n_layer - n_log + 1)[1:]
    return np.concatenate([upper, lower])


def q_saturation(t, p, m_dry):
    """Saturation mass mixing ratio (Bolton 1980 over liquid; illustrative)."""
    es = 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65))
    eps = M["h2o"] / m_dry
    return eps * es / np.maximum(p - (1 - eps) * es, 0.5 * p)


def _cold_trapped_q(t_lay, p_lay, rh, m_dry, q_floor):
    q = rh * q_saturation(t_lay, p_lay, m_dry)
    i_min = int(np.argmin(t_lay))          # cold point: q constant above it
    q[:i_min] = q[i_min]
    return np.maximum(q, q_floor)


def column(name: str, n_layer: int = 50) -> dict:
    """One standard column. Returns p_level, t_level, t_layer, t_surface,
    gases (mmr per layer), r_gas, cp, g, and the solar settings (used by the
    SW and by RE): solar_irrad, cos_zen, albedo."""
    if name == "earth_mls":
        d = os.path.join(SOCRATES_SRC, "data", "mcc_profiles", "one_km")
        pm, tm = _read_cdl(os.path.join(d, "mls.t"), "t")
        _, qm = _read_cdl(os.path.join(d, "mls.q"), "q")
        _, o3m = _read_cdl(os.path.join(d, "mls.o3"), "o3")
        ps, ts = 101300.0, 294.0
        p = pressure_levels(ps, 100.0, n_layer)
        pl = 0.5 * (p[1:] + p[:-1])
        t_lay = np.interp(np.log(pl), np.log(pm), tm)
        gases = {"h2o": np.interp(np.log(pl), np.log(pm), qm),
                 "o3": np.interp(np.log(pl), np.log(pm), o3m),
                 "co2": 400e-6 * M["co2"] / M_AIR, "ch4": 1.8e-6 * M["ch4"] / M_AIR,
                 "o2": 0.2095 * M["o2"] / M_AIR}
        out = dict(r_gas=287.05, cp=1004.0, g=9.80665, solar_irrad=1361.0 / 2,
                   cos_zen=0.5, albedo=0.3)
    elif name.startswith("mars"):
        ps, ts = 610.0, 215.0
        p = pressure_levels(ps, 0.01, n_layer)
        pl = 0.5 * (p[1:] + p[:-1])
        t_lay = np.clip(ts * (pl / ps) ** (188.9 / 840 * 0.5), 140.0, None)
        gases = {"co2": 1.0}
        if name == "mars_wet":
            gases["h2o"] = np.clip(2e-4 * (pl / ps) ** 2, 1e-7, None)
        out = dict(r_gas=188.9, cp=840.0, g=3.711, solar_irrad=589.0 / 2,
                   cos_zen=0.5, albedo=0.25)
    elif name.startswith("trappist"):
        co2_atm = name in ("trappist_ben2", "trappist_hab2")
        r, cp, m_dry = (188.9, 840.0, M["co2"]) if co2_atm else (296.8, 1039.0, M["n2"])
        ps, ts = 1e5, 260.0
        p = pressure_levels(ps, 10.0, n_layer)
        pl = 0.5 * (p[1:] + p[:-1])
        t_lay = np.clip(ts * (pl / ps) ** (r / cp * 0.7), 160.0, None)
        if co2_atm:
            gases = {"co2": 1.0}
        else:
            co2 = 400e-6 * M["co2"] / M["n2"]
            gases = {"co2": co2, "n2": 1.0 - co2}
        if name in ("trappist_hab1", "trappist_hab2"):
            gases["h2o"] = _cold_trapped_q(t_lay, pl, 0.6, m_dry, 1e-7)
        out = dict(r_gas=r, cp=cp, g=9.12, solar_irrad=900.0 / 2, cos_zen=0.5, albedo=0.25)
    else:
        raise KeyError(name)
    out.update(name=name, p_level=p, t_layer=t_lay, t_surface=ts, gases=gases,
               t_level=level_temperature(t_lay, ts, p))
    return out


def heating_rate(p_level, flux_down, flux_up, g, cp):
    """dT/dt (K/day) of each layer from net downward flux at the levels
    (top to bottom): g/cp * (F_net[k] - F_net[k+1]) / (p[k+1] - p[k])."""
    fn = np.asarray(flux_down) - np.asarray(flux_up)
    return g / cp * (fn[:-1] - fn[1:]) / np.diff(p_level) * 86400.0


def band_heating_rate(p_level, flux_down_band, flux_up_band, g, cp):
    """Per-band heating rate, shape (layers, bands)."""
    fn = flux_down_band - flux_up_band
    return g / cp * (fn[:-1] - fn[1:]) / np.diff(p_level)[:, None] * 86400.0


HARNESS_TYPE = {"h2o": 1, "co2": 2, "o3": 3, "n2o": 4, "ch4": 6, "o2": 7, "n2": 13}


def pruned_file(path: str, gases: dict) -> str:
    """Copy of a spectral file without the absorbers whose amount is zero in
    ``gases`` (gas k-terms and the continua that involve them).

    Exact random overlap sums over every combination of every absorber's
    k-terms, absent or not, so a 1 bar CO2 column on a file with H2O, H2O-H2O
    and N2-N2 terms costs their product. An absent absorber's terms all have
    zero optical depth and weights summing to one, so dropping it changes the
    exact-random fluxes only by round-off (REPORT.md: 1.7e-12 relative on GA9
    LW without CH4). Used for exact random overlap only: k_eqv_scl and the
    resort method depend on which gas is listed first. The _k file's sub-band
    mapping (spectral variability only, keyed by gas) is dropped, since it
    would name gases that no longer have k-terms.
    """
    from scripts.spectral.socrates.specfile import read_spectral_file, write_spectral_file
    present = {HARNESS_TYPE[k] for k, v in gases.items() if np.any(np.asarray(v) > 0)}
    spec = read_spectral_file(path)
    absent = {i for i, t in enumerate(spec.gases, 1) if t not in present}
    if not absent:
        return path
    tag = "_".join(sorted(k for k, v in gases.items() if np.any(np.asarray(v) > 0)))
    out = os.path.join(BUILT, "task9", "pruned",
                       os.path.basename(os.path.dirname(path)) + "_" + os.path.basename(path) + "_" + tag)
    if ready(out) and os.path.getmtime(out + "_k") > os.path.getmtime(path + "_k"):
        return out
    spec.band_gases = [[g for g in bg if g not in absent] for bg in spec.band_gases]
    spec.gas_k = [g for g in spec.gas_k if g.gas_index not in absent]
    gone = {j for j, (a, b) in enumerate(spec.continua, 1) if a in absent or b in absent}
    if spec.band_continua:
        spec.band_continua = [[c for c in bc if c not in gone] for bc in spec.band_continua]
    spec.cont_k = [c for c in spec.cont_k if c.cont_index not in gone]
    if spec.legacy_continuum is not None and 1 in [spec.gases[i - 1] for i in absent]:
        spec.legacy_continuum.band_continua = [[] for _ in spec.legacy_continuum.band_continua]
        spec.legacy_continuum.terms = [] if spec.legacy_continuum.terms is not None else None
    spec.sub_band_k_text, spec.nd_sub_band_gas = None, None
    os.makedirs(os.path.dirname(out), exist_ok=True)
    write_spectral_file(spec, out)
    return out


# ---------------------------------------------------------------------------
# Flux functions: f(col, t_layer, t_surface) -> dict of level fluxes
# ---------------------------------------------------------------------------

def socrates_fluxes(col, t_layer, t_surface, *, lw=None, sw=None, overlap="k_eqv_scl",
                    gases=None):
    """Harness fluxes for the given LW and/or SW file (either may be None).
    Returns lw_up, lw_down, sw_up, sw_down (levels) and the band arrays."""
    p = col["p_level"]
    t_lev = level_temperature(t_layer, t_surface, p)
    gases = col["gases"] if gases is None else gases
    out = {}
    common = dict(r_gas=col["r_gas"], g=col["g"], gas_overlap=overlap, t_layer=t_layer)
    if lw is not None:
        r = harness.column_fluxes("lw", lw, p, t_lev, gases, t_ground=t_surface, **common)
        out.update(lw_up=r["flux_up"], lw_down=r["flux_down"],
                   lw_up_band=r["flux_up_band"], lw_down_band=r["flux_down_band"])
    if sw is not None:
        r = harness.column_fluxes("sw", sw, p, t_lev, gases, cos_zen=col["cos_zen"],
                                  solar_irrad=col["solar_irrad"], albedo=col["albedo"],
                                  **common)
        out.update(sw_up=r["flux_up"], sw_down=r["flux_down"],
                   sw_up_band=r["flux_up_band"], sw_down_band=r["flux_down_band"])
    return out


class RRTMG:
    """climt RRTMGLongwave + RRTMGShortwave on one column (climt-dev env).

    Same gases (converted to volume mixing ratios), surface emissivity 1, the
    column's albedo for all four RRTMG albedos, cos_zen and solar_irrad, no
    Earth-Sun distance factor (ignore_day_of_year). N2O and CFCs are zero, as
    in the SOCRATES runs. RRTMG computes level temperatures itself with the
    same rule as ``level_temperature``.
    """

    def __init__(self, col):
        import climt
        from climt import RRTMGLongwave, RRTMGShortwave, get_default_state, get_grid
        climt.set_constants_from_dict(
            {"stellar_irradiance": {"value": col["solar_irrad"], "units": "W m^-2"}})
        self.lw = RRTMGLongwave()
        self.sw = RRTMGShortwave(ignore_day_of_year=True)
        nl = col["p_level"].size - 1
        grid = get_grid(nx=1, ny=1, nz=nl)
        st = get_default_state([self.lw, self.sw], grid_state=grid)
        p = col["p_level"][::-1]                       # climt: bottom first
        st["air_pressure_on_interface_levels"].values[:, 0, 0] = p / 100.0 \
            if st["air_pressure_on_interface_levels"].attrs["units"] in ("mbar", "hPa") else p
        pi = st["air_pressure_on_interface_levels"].values[:, 0, 0]
        st["air_pressure"].values[:, 0, 0] = 0.5 * (pi[1:] + pi[:-1])
        g = col["gases"]

        def lay(x):
            return np.broadcast_to(np.asarray(x, float), (nl,))[::-1]
        st["specific_humidity"].values[:, 0, 0] = lay(g.get("h2o", 0.0))
        for name, key in (("ozone", "o3"), ("carbon_dioxide", "co2"), ("methane", "ch4"),
                          ("oxygen", "o2"), ("nitrous_oxide", "n2o")):
            st[f"mole_fraction_of_{name}_in_air"].values[:, 0, 0] = \
                lay(g.get(key, 0.0)) * M_AIR / M[key]
        for k in st:
            if k.startswith("mole_fraction_of_") and ("cfc" in k or "tetrachloride" in k):
                st[k].values[:] = 0.0
        st["surface_longwave_emissivity"].values[:] = 1.0
        for k in ("surface_albedo_for_direct_shortwave", "surface_albedo_for_direct_near_infrared",
                  "surface_albedo_for_diffuse_shortwave", "surface_albedo_for_diffuse_near_infrared"):
            st[k].values[:] = col["albedo"]
        st["zenith_angle"].values[:] = np.arccos(col["cos_zen"])
        self.state = st

    def __call__(self, col, t_layer, t_surface):
        st = self.state
        st["air_temperature"].values[:, 0, 0] = np.asarray(t_layer)[::-1]
        st["surface_temperature"].values[:] = t_surface
        _, dl = self.lw(st)
        _, ds = self.sw(st)

        def lev(d, k):
            return d[k].values[:, 0, 0][::-1].copy()
        return dict(lw_up=lev(dl, "upwelling_longwave_flux_in_air"),
                    lw_down=lev(dl, "downwelling_longwave_flux_in_air"),
                    sw_up=lev(ds, "upwelling_shortwave_flux_in_air"),
                    sw_down=lev(ds, "downwelling_shortwave_flux_in_air"))
