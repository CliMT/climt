"""A low-resolution Titan GCM: GFS dynamics, SOCRATES radiation, methane moist physics.

    dynamics    GFSDynamicalCore at T24 (80 x 40 Gaussian grid; truncation is
                nlon/3 - 2), Titan radius, rotation and gravity, sigma levels
                from 1467 hPa
    radiation   SocratesShortwave + SocratesLongwave with the Titan spectral
                files shipped with SOCRATES 25.11 (examples/titan:
                sp_sw_14_dsa_titan_sun, sp_lw_10_dsa_titan): CH4 lines and
                N2-CH4, N2-N2, N2-H2 collision-induced absorption, gas only, no
                haze or cloud; updated once an Earth day
    convection  EmanuelConvectionPython (v3), which follows the methane condensible
    surface     SimplePhysics: bulk fluxes, boundary-layer diffusion and
                large-scale condensation, all on methane; the surface temperature
                is prescribed and the surface is a methane sea everywhere
                (``--surface-rh`` < 1 makes it drier)

The radiation sees the model's methane: before each step the methane tracer
(specific_humidity, kg CH4 per kg air) is turned into the dry-air mole fraction
SOCRATES reads, x = q / ((1 - q) M_CH4 / M_dry). N2 is 0.999 and H2 0.001 of the
dry air (Niemann et al. 2010). The Titan profile's dry air
has 5% CH4 mixed in (27.4 g/mol); with methane carried as the tracer, this
script makes dry air N2 + H2 (27.99 g/mol, R_d = 297.1 J/kg/K).

The insolation is the diurnal mean at perpetual equinox. SOCRATES's shortwave takes
one Sun-distance factor for every column, so latitude enters through the zenith
angle alone: zenith = |latitude| with the factor 1/pi gives S cos(lat)/pi,
which is the exact diurnal-mean equinox insolation, with global mean S/4. The
path length is the noon one, so slant-path absorption is underestimated.

What this model leaves out, and what that implies:

* No haze. The radiation has the N2-CH4 collision-induced greenhouse but not the
  haze's anti-greenhouse or its stratospheric heating, so the stratosphere
  should cool away from the observed ~170 K at 1 hPa.
* Fixed surface temperature, as in AMIP: the surface is an energy source and
  sink, so the troposphere is tied to it through the boundary layer and
  convection rather than through the centuries-long radiative time scale.
* The lower troposphere's radiative time scale is centuries and Titan GCMs take
  tens of Titan years to spin up superrotation. A run of an Earth year or two
  (~25-50 Titan days) shows the start of the circulation, not its equilibrium.

The temperature starts from a Huygens-like profile (94 K at the surface,
70.4 K at the 115 hPa tropopause, warming linearly in log p above), methane at
half of saturation below the tropopause and the tropopause value above.

    PYTHONPATH=$PWD conda run -n climt-dev python scripts/experiments/titan_gcm_lowres.py --days 30

It writes debug_data/titan_gcm_lowres.nc (daily zonal means) and
debug_data/titan_gcm_lowres.png.
"""
import argparse
import os
import time
from datetime import timedelta

import numpy as np
import xarray as xr
from sympl import TimeDifferencingWrapper, UpdateFrequencyWrapper, get_constant, set_constant

import climt
from climt._core.condensibles import compute_qs, get_condensible_params

SOLAR_CONSTANT_AT_TITAN = 14.9   # W m^-2: 1361 W m^-2 at 9.55 AU
SURFACE_PRESSURE = 1.467e5       # Pa, Huygens (Fulchignoni et al. 2005)
SURFACE_ALBEDO = 0.15
T_SURF_EQUATOR = 93.7            # K, Cassini CIRS (Jennings et al. 2009)
T_SURF_POLE = 91.0
T_TROPOPAUSE, P_TROPOPAUSE = 70.4, 115e2
T_STRAT_1HPA = 170.0

# SOCRATES 25.11's Titan files; each needs its _k companion beside it.
SPECTRAL_DIR = os.environ.get(
    "TITAN_SOCRATES_DIR",
    os.path.expanduser("~/github/other_libs/socrates_2511/examples/titan"))
H2_MOLE_FRACTION = 1.0e-3
N2_MOLE_FRACTION = 1.0 - H2_MOLE_FRACTION

TITAN_DAY = timedelta(seconds=2 * np.pi / 4.56e-6)   # 15.95 Earth days

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def set_titan_constants():
    climt.load_atmospheric_properties("titan")
    # GFS's virtual temperature and moist cp read the vapour-phase constants,
    # which the Titan profile leaves at water's values; the tracer is methane.
    set_constant("gas_constant_of_vapor_phase", 518.3, "J/kg/K")
    set_constant("heat_capacity_of_vapor_phase", 2232.0, "J/kg/K")
    # The profile's dry air is N2 with 5% CH4 mixed in (27.4 g/mol), right for a
    # dry column with premixed methane. Here methane is the tracer, so dry air is
    # what is left: N2 with 0.1% H2.
    m_dry = N2_MOLE_FRACTION * 28.0134 + H2_MOLE_FRACTION * 2.01588
    set_constant("molar_mass_of_dry_air", m_dry, "g/mol")
    set_constant("gas_constant_of_dry_air", 8314.462618 / m_dry, "J/kg/K")
    set_constant("reference_air_pressure", SURFACE_PRESSURE, "Pa")
    set_constant("stellar_irradiance", SOLAR_CONSTANT_AT_TITAN, "W m^-2")


def build(nx, ny, nz, dt, surface_rh):
    from gfs_dynamical_core import GFSDynamicalCore

    set_titan_constants()

    shortwave = climt.SocratesShortwave(
        spectral_file=os.path.join(SPECTRAL_DIR, "sp_sw_14_dsa_titan_sun"), trace_gases=("h2",),
        cloud_overlap_method="clear_only")
    longwave = climt.SocratesLongwave(
        spectral_file=os.path.join(SPECTRAL_DIR, "sp_lw_10_dsa_titan"), trace_gases=("h2",),
        cloud_overlap_method="clear_only")
    radiation_step = timedelta(days=1)
    # A Titan boundary layer ~1.5 km deep is ~10 kPa (rho ~ 5 kg m^-3, g = 1.35).
    physics = climt.SimplePhysics(
        use_external_surface_temperature=True,
        use_external_surface_specific_humidity=surface_rh < 1.0,
        top_of_boundary_layer=SURFACE_PRESSURE - 1.0e4,
        boundary_layer_influence_height=1.4e4,
    )
    convection = climt.EmanuelConvectionPython()
    dycore = GFSDynamicalCore(
        [TimeDifferencingWrapper(physics),
         UpdateFrequencyWrapper(shortwave, radiation_step),
         UpdateFrequencyWrapper(longwave, radiation_step),
         convection],
        number_of_damped_levels=3,
    )

    grid = climt.get_grid(nx=nx, ny=ny, nz=nz, p_surf_in_Pa=SURFACE_PRESSURE)
    state = climt.get_default_state([dycore], grid_state=grid)
    initialise(state, surface_rh)
    return dycore, state


def initialise(state, surface_rh):
    lat = state["latitude"].values
    sin2 = np.sin(np.radians(lat)) ** 2
    state["surface_temperature"].values[...] = (
        T_SURF_EQUATOR - (T_SURF_EQUATOR - T_SURF_POLE) * sin2)
    state["zenith_angle"].values[...] = np.radians(np.abs(lat))
    state["flux_adjustment_for_earth_sun_distance"].values[...] = 1.0 / np.pi
    for name in ("surface_albedo_for_direct_shortwave", "surface_albedo_for_diffuse_shortwave",
                 "surface_albedo_for_direct_near_infrared",
                 "surface_albedo_for_diffuse_near_infrared"):
        state[name].values[...] = SURFACE_ALBEDO
    state["mole_fraction_of_nitrogen_in_air"].values[...] = N2_MOLE_FRACTION
    state["mole_fraction_of_hydrogen_in_air"].values[...] = H2_MOLE_FRACTION
    state["surface_longwave_emissivity"].values[...] = 1.0

    p = state["air_pressure"].values
    T = huygens_like_temperature(p, state["surface_temperature"].values[None])
    state["air_temperature"].values[...] = T

    cond = get_condensible_params()
    rd = get_constant("gas_constant_of_dry_air", "J/kg/K")
    shape = T.shape
    # compute_qs takes pressure in hPa.
    qs = compute_qs(T.reshape(shape[0], -1), p.reshape(shape[0], -1) / 100.0, cond,
                    rd).reshape(shape)
    # Half of saturation, never more than any level below it: the cold trap at
    # the tropopause sets the stratosphere's methane (levels run upward).
    q = np.minimum.accumulate(0.5 * qs, axis=0)
    # That makes q exactly constant above the tropopause, and GFS alone (no
    # physics, at rest) then returns NaN on its first step; a relative decrease
    # of 1e-6 per level does not. The suspect is the van Leer limiter in GFS's
    # tracer vertical advection (getvadv_tracers, built with -ffast-math), which
    # divides by level differences floored at tiny(). Not confirmed: q/tiny does
    # not overflow in double precision, and a two-valued step profile, which
    # also has exactly equal levels, runs.
    q *= (1.0 - 1.0e-6 * np.arange(shape[0]))[:, None, None]
    state["specific_humidity"].values[...] = q

    if surface_rh < 1.0:
        ts = state["surface_temperature"].values
        ps = state["surface_air_pressure"].values
        qs_surf = compute_qs(ts.reshape(1, -1), ps.reshape(1, -1) / 100.0, cond, rd).reshape(ts.shape)
        state["surface_specific_humidity"].values[...] = surface_rh * qs_surf

    radiative_methane(state)

    rng = np.random.default_rng(0)
    state["eastward_wind"].values[...] = 0.5 * rng.standard_normal(state["eastward_wind"].shape)
    state["northward_wind"].values[...] = 0.0


def radiative_methane(state):
    """Set the methane SOCRATES sees from the tracer: x = q / ((1 - q) M_CH4 / M_dry)."""
    ratio = (get_constant("molar_mass_of_condensible", "g/mol")
             / get_constant("molar_mass_of_dry_air", "g/mol"))
    q = state["specific_humidity"].values
    state["mole_fraction_of_methane_in_air"].values[...] = q / ((1.0 - q) * ratio)


def huygens_like_temperature(p, t_surf):
    """94 K surface, 70.4 K at 115 hPa, then linear in log p to 170 K at 1 hPa."""
    kappa = np.log(T_TROPOPAUSE / T_SURF_EQUATOR) / np.log(P_TROPOPAUSE / SURFACE_PRESSURE)
    trop = t_surf * (p / SURFACE_PRESSURE) ** kappa
    strat = T_TROPOPAUSE + (T_STRAT_1HPA - T_TROPOPAUSE) * (
        np.log(P_TROPOPAUSE / p) / np.log(P_TROPOPAUSE / 100.0))
    return np.where(p > P_TROPOPAUSE, np.maximum(trop, T_TROPOPAUSE),
                    np.minimum(strat, 180.0))


ZONAL = ("air_temperature", "eastward_wind", "northward_wind", "specific_humidity",
         "air_temperature_tendency_from_convection")
SURFACE_ZONAL = ("convective_precipitation_rate", "stratiform_precipitation_rate",
                 "surface_upward_latent_heat_flux", "surface_upward_sensible_heat_flux")


TO_MM_PER_DAY = {"mm day^-1": 1.0, "m s^-1": 8.64e7}   # liquid-methane depth either way


def zonal_mean(state, name):
    """Zonal mean as (level, lat) or (lat,); precipitation in mm/day of liquid."""
    da = state[name].mean(dim="lon")
    if "mid_levels" in da.dims:
        da = da.transpose("mid_levels", "lat")
    scale = TO_MM_PER_DAY[da.attrs["units"]] if name.endswith("precipitation_rate") else 1.0
    return np.asarray(da.values) * scale


def report(day, sums, lat, p_mean, area, elapsed):
    """One line of daily-mean diagnostics: winds, temperatures, the methane cycle."""
    eq = np.argsort(np.abs(lat))[:2]                      # the two rows nearest the equator
    k_strat = int(np.argmin(np.abs(p_mean - 1000.0)))     # ~10 hPa, mid-stratosphere
    k_trop = int(np.argmin(np.abs(p_mean - 0.5 * SURFACE_PRESSURE)))
    u = sums["eastward_wind"]
    print("day {:4d} ({:5.2f} Td)  u_max {:+6.2f}  u_eq({:.0f}hPa) {:+6.2f} m/s  "
          "T({:.0f}hPa) {:6.2f}  T({:.0f}hPa) {:6.2f} K  q_sfc {:.4f}  LH {:6.3f} W/m2  "
          "P conv {:.2e} strat {:.2e} mm/d  [{:.0f} s]".format(
              day + 1, (day + 1) * 86400 / TITAN_DAY.total_seconds(),
              float(u.flat[np.argmax(np.abs(u))]),
              p_mean[k_strat] / 100, float(u[k_strat, eq].mean()),
              p_mean[k_strat] / 100, float(area @ sums["air_temperature"][k_strat]),
              p_mean[k_trop] / 100, float(area @ sums["air_temperature"][k_trop]),
              float(area @ sums["specific_humidity"][0]),
              float(area @ sums["surface_upward_latent_heat_flux"]),
              float(area @ sums["convective_precipitation_rate"]),
              float(area @ sums["stratiform_precipitation_rate"]), elapsed), flush=True)


def run(days, nx, ny, nz, dt_minutes, surface_rh, out, report_every=1):
    dt = timedelta(minutes=dt_minutes)
    dycore, state = build(nx, ny, nz, dt, surface_rh)
    steps_per_day = int(timedelta(days=1) / dt)
    lat = state["latitude"].values[:, 0]
    p_mean = state["air_pressure"].values.mean(axis=(1, 2))
    area = np.cos(np.radians(lat))
    area = area / area.sum()

    records = {name: [] for name in ZONAL + SURFACE_ZONAL}
    t0 = time.time()
    for day in range(days):
        sums = {}
        for _ in range(steps_per_day):
            radiative_methane(state)
            diag, state = dycore(state, dt)
            state.update(diag)
            state["time"] = state["time"] + dt
            for name in records:
                if name in state:
                    sums[name] = sums.get(name, 0.0) + zonal_mean(state, name) / steps_per_day
        for name in records:
            records[name].append(sums.get(name, np.full_like(lat, np.nan)))
        u = state["eastward_wind"].values
        if not np.all(np.isfinite(u)):
            raise FloatingPointError("non-finite wind on day {}".format(day + 1))
        if (day + 1) % report_every == 0 or day == days - 1:
            report(day, sums, lat, p_mean, area, time.time() - t0)

    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, "titan_gcm_lowres")
    ds = save(records, lat, p_mean, path + ".nc", dt_minutes)
    plot(ds, path + ".png")


def save(records, lat, p_mean, path, dt_minutes):
    data = {}
    for name, series in records.items():
        arr = np.array(series)
        if arr.ndim == 3:
            data[name] = (("day", "pressure", "lat"), arr)
        else:
            data[name] = (("day", "lat"), arr)
    ds = xr.Dataset(data, coords={"day": np.arange(1, len(next(iter(records.values()))) + 1),
                                  "lat": lat, "pressure": p_mean / 100.0})
    ds["pressure"].attrs["units"] = "hPa"
    ds.attrs.update(solar_constant_W_m2=SOLAR_CONSTANT_AT_TITAN, timestep_min=dt_minutes,
                    surface_albedo=SURFACE_ALBEDO)
    ds.to_netcdf(path)
    print("wrote", path)
    return ds


def plot(ds, path):
    import matplotlib.pyplot as plt

    last = ds.isel(day=slice(-min(10, ds.sizes["day"]), None)).mean("day")
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    panels = [
        ("air_temperature", "temperature (K)", "viridis"),
        ("eastward_wind", "zonal wind (m s$^{-1}$)", "RdBu_r"),
        ("specific_humidity", "methane (kg kg$^{-1}$)", "Blues"),
        ("air_temperature_tendency_from_convection", "convective heating (K day$^{-1}$)", "RdBu_r"),
    ]
    for ax, (name, label, cmap) in zip(axes.flat, panels):
        field = last[name]
        kw = {}
        if cmap == "RdBu_r":
            vmax = float(np.nanmax(np.abs(field))) or 1.0
            kw = dict(vmin=-vmax, vmax=vmax)
        cs = ax.contourf(ds["lat"], ds["pressure"], field, levels=16, cmap=cmap, **kw)
        fig.colorbar(cs, ax=ax, label=label)
        ax.set_yscale("log")
        ax.invert_yaxis()
        ax.set_xlabel("latitude")
        ax.set_ylabel("pressure (hPa)")
    fig.suptitle("Titan, T24 GCM, SOCRATES gas-only radiation, methane sea: zonal mean of the "
                 "last {} Earth days (of {})".format(min(10, ds.sizes["day"]), ds.sizes["day"]))
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    print("wrote", path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--days", type=int, default=30, help="Earth days")
    parser.add_argument("--nx", type=int, default=80)
    parser.add_argument("--ny", type=int, default=40)
    parser.add_argument("--nz", type=int, default=25)
    parser.add_argument("--dt", type=float, default=30.0,
                        help="minutes; needs gfs_dynamical_core >= 0.3.2 (v0.3.1 stepped explicitly)")
    parser.add_argument("--surface-rh", type=float, default=1.0,
                        help="surface methane humidity as a fraction of saturation")
    parser.add_argument("--report-every", type=int, default=1, help="Earth days")
    parser.add_argument("--out", default=os.path.join(REPO, "debug_data"))
    args = parser.parse_args()
    run(args.days, args.nx, args.ny, args.nz, args.dt, args.surface_rh, args.out,
        args.report_every)
