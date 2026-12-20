"""Three-planet aquaplanet comparison figure: column vs T24 GCM.

Draws a 3 x 3 panel figure (rows: Earth, Titan, TRAPPIST-1e; columns:
temperature profile, condensible specific humidity profile, GCM zonal-mean
zonal wind) averaged over the last 10 % of simulated days, with a log-pressure
vertical axis throughout.

Usage::

    PYTHONPATH=$PWD conda run -n climt-dev python examples/aquaplanet/figure.py \\
        --dir debug_data/aquaplanet \\
        --out debug_data/aquaplanet/aquaplanet_suite.png
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys

import numpy as np
import xarray as xr

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
MAIN_REPO_ROOT = (
    REPO_ROOT.parent.parent if REPO_ROOT.parent.name == ".worktrees" else REPO_ROOT
)
DEFAULT_DIR = str(MAIN_REPO_ROOT / "debug_data" / "aquaplanet")

ROWS = (
    ("earth", "Earth", "H$_2$O specific humidity (kg kg$^{-1}$)"),
    ("titan", "Titan", "CH$_4$ specific humidity (kg kg$^{-1}$)"),
    ("trappist1e", "TRAPPIST-1e", "H$_2$O specific humidity (kg kg$^{-1}$)"),
)


def _tail_mean(ds: xr.Dataset) -> xr.Dataset:
    n_days = ds.sizes["day"]
    n_tail = max(1, int(np.ceil(0.1 * n_days)))
    return ds.isel(day=slice(-n_tail, None)).mean("day")


def _pressure_hpa(ds: xr.Dataset) -> np.ndarray:
    p = np.asarray(ds["pressure"].values, dtype=float)
    units = str(ds["pressure"].attrs.get("units", "hPa")).strip().lower()
    if units == "pa":
        return p / 100.0
    return p


def figure(directory: str, path: str, suffix: str = "") -> str:
    """Read the six aquaplanet netCDF files from ``directory`` and save the PNG to ``path``."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 3, figsize=(13.5, 10.5), constrained_layout=True)

    for row_idx, (slug, label, q_xlabel) in enumerate(ROWS):
        col_path = os.path.join(directory, f"{slug}_column{suffix}.nc")
        gcm_path = os.path.join(directory, f"{slug}_gcm{suffix}.nc")
        with xr.open_dataset(col_path) as ds_col, xr.open_dataset(gcm_path) as ds_gcm:
            col = _tail_mean(ds_col)
            gcm = _tail_mean(ds_gcm)
            p_col = _pressure_hpa(ds_col)
            p_gcm = _pressure_hpa(ds_gcm)
            lat = np.asarray(ds_gcm["lat"].values, dtype=float)
            n_days = int(ds_gcm.sizes["day"])

            t_col = np.asarray(col["air_temperature"].values, dtype=float)
            t_gcm = np.asarray(gcm["air_temperature"].values, dtype=float)
            q_col = np.asarray(col["specific_humidity"].values, dtype=float)
            q_gcm = np.asarray(gcm["specific_humidity"].values, dtype=float)
            u_zonal = np.asarray(gcm["eastward_wind_zonal_mean"].values, dtype=float)

            floor_gcm = float(gcm["ocean_freezing_floor_heat_flux"].values)
            floor_col = float(col["ocean_freezing_floor_heat_flux"].values)

        ax_t, ax_q, ax_u = axes[row_idx]

        # Column 1: temperature vs log pressure
        ax_t.plot(t_gcm, p_gcm, color="#1f77b4", lw=2.0, label="GCM global mean")
        ax_t.plot(t_col, p_col, color="#d62728", lw=1.8, ls="--", label="Column")
        ax_t.set_yscale("log")
        ax_t.invert_yaxis()
        ax_t.set_xlabel("Temperature (K)")
        ax_t.set_ylabel("Pressure (hPa)")
        ax_t.grid(True, which="both", alpha=0.3)
        if row_idx == 0:
            ax_t.legend(loc="best", frameon=True, fontsize=9)
        ax_t.set_title(
            f"{label} ({n_days} d; floor heat: GCM {floor_gcm:.1f}, col {floor_col:.1f} W m$^{{-2}}$)",
            fontsize=10,
            loc="left",
        )

        # Column 2: condensible specific humidity vs log pressure
        ax_q.plot(q_gcm, p_gcm, color="#1f77b4", lw=2.0, label="GCM global mean")
        ax_q.plot(q_col, p_col, color="#d62728", lw=1.8, ls="--", label="Column")
        if np.all(q_gcm > 0.0) and np.all(q_col > 0.0):
            ax_q.set_xscale("log")
        ax_q.set_yscale("log")
        ax_q.invert_yaxis()
        ax_q.set_xlabel(q_xlabel)
        ax_q.set_ylabel("Pressure (hPa)")
        ax_q.grid(True, which="both", alpha=0.3)

        # Column 3: GCM zonal-mean zonal wind (lat, log p)
        vmax = float(np.nanmax(np.abs(u_zonal)))
        if not np.isfinite(vmax) or vmax == 0.0:
            vmax = 1.0
        levels = np.linspace(-vmax, vmax, 17)
        cf = ax_u.contourf(
            lat, p_gcm, u_zonal, levels=levels, cmap="RdBu_r", extend="both"
        )
        ax_u.contour(lat, p_gcm, u_zonal, levels=[0.0], colors="k", linewidths=0.7, alpha=0.6)
        cbar = fig.colorbar(cf, ax=ax_u, pad=0.02)
        cbar.set_label("Zonal wind (m s$^{-1}$)")
        ax_u.set_yscale("log")
        ax_u.invert_yaxis()
        ax_u.set_xlabel("Latitude (deg)")
        ax_u.set_ylabel("Pressure (hPa)")
        ax_u.set_title("GCM zonal-mean zonal wind", fontsize=10)

    out_dir = os.path.dirname(os.path.abspath(path))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"wrote {path}", flush=True)
    return path


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Draw the 3-planet aquaplanet column-vs-GCM comparison figure."
    )
    parser.add_argument("--dir", default=DEFAULT_DIR, dest="directory")
    parser.add_argument(
        "--out", default=os.path.join(DEFAULT_DIR, "aquaplanet_suite.png")
    )
    parser.add_argument("--suffix", default="", help="Optional filename suffix (e.g. _cork)")
    args = parser.parse_args(argv)
    figure(args.directory, args.out, suffix=args.suffix)


if __name__ == "__main__":
    main()
