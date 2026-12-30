"""Table and figure for the night-side columns of night_side_column.py.

For each run: equilibrium (last 30 days) surface temperature, sensible heat
flux, the inversion between the lowest level and the surface, the Louis (1979)
flux ceiling rho cp (a^2/R) U^3 theta / (4 g z b'), and a check for
step-to-step oscillation of the lowest-level temperature over the last day.

    conda run -n climt-dev python scripts/experiments/stable_boundary_layer/analyse_night_side.py
"""
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import xarray as xr  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join("debug_data", "stable_boundary_layer")
RD, CP, K, Z0, R, P0 = 287.05, 1004.0, 0.4, 3.21e-5, 0.74, 1.0e5


def summary(ds):
    last = ds.isel(day=slice(-30, None)).mean("day")
    T = last["air_temperature"].values
    p = ds["level"].values
    ps = ds["interface"].values[0]
    Ts = float(last["surface_temperature"])
    g = float(ds.attrs["g"])
    z1 = RD * T[0] / g * np.log(ps / p[0])
    theta0 = T[0] * (P0 / p[0]) ** (RD / CP)
    theta_s = Ts * (P0 / ps) ** (RD / CP)
    u1 = float(last["eastward_wind"][0]) if "eastward_wind" in last else float(ds.attrs["wind_m_s"])
    U = np.hypot(u1, 1.0)   # lowest-level wind with the default 1 m/s gustiness
    rho = p[0] / (RD * T[0])
    a2 = K * K / np.log(z1 / Z0) ** 2
    ceiling = rho * CP * a2 / R * U ** 3 * theta_s / (4 * g * z1 * 4.7)
    series = ds["last_day_lowest_level_temperature"].values
    d1 = np.diff(series)
    alternation = np.mean(d1[1:] * d1[:-1] < 0) if len(d1) > 2 else np.nan
    return dict(Ts=Ts, T0=T[0], u1=u1, inversion=theta0 - theta_s,
                sensible=float(last["surface_upward_sensible_heat_flux"]),
                olr=float(last["upwelling_longwave_flux_in_air"][-1]),
                lw_down_sfc=float(last["downwelling_longwave_flux_in_air"][0]),
                ceiling_louis=ceiling, alternation=alternation,
                drift=float(ds["surface_temperature"][-1] - ds["surface_temperature"][-min(31, ds.sizes["day"])]))


def main():
    paths = sorted(glob.glob(os.path.join(OUT, "*_u*.nc")))
    runs = {os.path.basename(p)[:-3]: xr.open_dataset(p) for p in paths}
    print("| run | Ts (K) | T lowest (K) | u lowest (m/s) | θ inversion (K) | sensible (W m⁻²) | "
          "Louis ceiling (W m⁻²) | LW↓ sfc | drift 30 d (K) | step alternation |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for name, ds in runs.items():
        s = summary(ds)
        print("| {} | {:.1f} | {:.1f} | {:.1f} | {:.1f} | {:.1f} | {:.1f} | {:.1f} | {:+.2f} | {:.2f} |".format(
            name, s["Ts"], s["T0"], s["u1"], s["inversion"], s["sensible"], s["ceiling_louis"],
            s["lw_down_sfc"], s["drift"], s["alternation"]))

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for name, ds in runs.items():
        style = "-" if name.endswith("u5") else "--"
        axes[0].plot(ds["day"], ds["surface_temperature"], style, label=name)
        last = ds.isel(day=slice(-30, None)).mean("day")
        axes[1].plot(last["air_temperature"], ds["level"] / 100.0, style, label=name)
        axes[1].plot(float(last["surface_temperature"]), ds["interface"][0] / 100.0, "o",
                     color=axes[1].lines[-1].get_color())
    axes[0].set(xlabel="day", ylabel="surface temperature (K)",
                title="TRAPPIST-1e night-side column")
    axes[1].set(xlabel="temperature (K), dot = surface", ylabel="pressure (hPa)", yscale="log")
    axes[1].invert_yaxis()
    axes[0].legend(fontsize=7)
    for ax in axes:
        ax.grid(True, alpha=0.3)
    fig.tight_layout()
    figure = os.path.join(OUT, "night_side_columns.png")
    fig.savefig(figure, dpi=120)
    print(figure)


if __name__ == "__main__":
    main()


def docs_figure(out_png):
    """Lower-column temperature and wind for the manual page."""
    cases = [("simple_u2", "SimpleBoundaryLayer, 2 m/s", "C3", "--"),
             ("louis1979_u2", "Louis (1979) stable function, 2 m/s", "C1", "--"),
             ("long_tail_u2", "long tail (default), 2 m/s", "C0", "--"),
             ("long_tail_u5", "long tail (default), 5 m/s", "C0", "-"),
             ("b1_louis1979_u5", "Louis form with b = 1, 5 m/s", "C2", "-"),
             ("long_tail_minimum_shear0.003_u5", "long tail, minimum shear 3e-3 s⁻¹, 5 m/s", "C4", "-")]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8), sharey=True)
    for name, label, color, style in cases:
        ds = xr.open_dataset(os.path.join(OUT, name + ".nc"))
        last = ds.isel(day=slice(-30, None)).mean("day")
        p = ds["level"] / 100.0
        axes[0].plot(last["air_temperature"], p, style, color=color, label=label)
        axes[0].plot(float(last["surface_temperature"]), ds["interface"][0] / 100.0, "o",
                     color=color, markersize=5)
        axes[1].plot(last["eastward_wind"], p, style, color=color)
    axes[0].set(xlabel="temperature (K); dot = surface", ylabel="pressure (hPa)",
                yscale="log", ylim=(1010, 600), xlim=(170, 250))
    axes[1].set(xlabel="eastward wind (m/s)")
    axes[0].legend(fontsize=7.5, loc="upper left")
    for ax in axes:
        ax.grid(True, alpha=0.3)
    fig.suptitle("TRAPPIST-1e night-side column, mean of days 371–400")
    fig.tight_layout()
    fig.savefig(out_png, dpi=130)
    return out_png


if __name__ == "__main__" and len(sys.argv) > 2:
    print(docs_figure(sys.argv[2]))
