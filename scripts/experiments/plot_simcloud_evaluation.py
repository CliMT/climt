"""Plot SimCloud Earth GCM evaluation figures and write the discrepancy summary table.

Reads outputs produced by ``scripts/experiments/tune_simcloud_earth.py`` in
``debug_data/`` and compares them against the CERES EBAF Ed4.2.1 2-deg climatology
(2010-2024).

Outputs written to ``debug_data/``:
  - ``simcloud_cre_zonal.png``       : zonal-mean SW, LW, and net CRE vs CERES EBAF
  - ``simcloud_cre_cover_maps.png``  : global maps of net CRE and total cloud cover
                                       (raw and tau > 0.3) vs CERES / CERES-MODIS
  - ``simcloud_summary_table.md``    : global-mean comparison table, discrepancies next
                                       to CERES ~2-4 W m^-2 uncertainty, tuning & spin-up
                                       record, and COSP / ozone caveats.
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts/experiments"))

from tune_simcloud_earth import (  # noqa: E402
    DEFAULT_CERES_DIR,
    DEBUG_DIR,
    area_mean_2d,
    load_ceres_climatology,
)


def _sort_lat_lon(lat_2d, lon_2d, fields_dict):
    """Return 1-D ascending lat, lon in [0, 360), and reordered 2-D arrays."""
    lat_1d = np.asarray(lat_2d[:, 0], dtype=np.float64)
    lon_1d = np.mod(np.asarray(lon_2d[0, :], dtype=np.float64), 360.0)
    lat_ord = np.argsort(lat_1d)
    lon_ord = np.argsort(lon_1d)
    out = {k: np.asarray(v)[lat_ord][:, lon_ord] for k, v in fields_dict.items()}
    return lat_1d[lat_ord], lon_1d[lon_ord], out


def _bilinear_to_target(src_lat, src_lon, src_field, dst_lat, dst_lon):
    """Periodic-longitude bilinear interpolation from (src_lat, src_lon) to (dst_lat, dst_lon)."""
    # Extend longitude periodically on both ends
    lon_ext = np.concatenate(([src_lon[-1] - 360.0], src_lon, [src_lon[0] + 360.0]))
    fld_ext = np.concatenate((src_field[:, -1:], src_field, src_field[:, :1]), axis=1)

    # Interpolate in longitude for each source latitude
    tmp = np.empty((len(src_lat), len(dst_lon)), dtype=np.float64)
    for j in range(len(src_lat)):
        tmp[j] = np.interp(dst_lon, lon_ext, fld_ext[j])

    # Interpolate in latitude for each target longitude
    out = np.empty((len(dst_lat), len(dst_lon)), dtype=np.float64)
    for i in range(len(dst_lon)):
        out[:, i] = np.interp(dst_lat, src_lat, tmp[:, i])
    return out


def plot_zonal_cre(model_lat, model_fields, ceres_lat, ceres_ann, out_path, qcl_val):
    """Plot zonal-mean SW, LW, and Net CRE: model vs CERES EBAF."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4), sharex=True)
    specs = [
        ("sw_cre", "cre_sw", "SW CRE (W m$^{-2}$)", (-110, 5), 2.5),
        ("lw_cre", "cre_lw", "LW CRE (W m$^{-2}$)", (-5, 75), 2.5),
        ("net_cre", "cre_net", "Net CRE (W m$^{-2}$)", (-80, 30), 4.0),
    ]
    for ax, (mk, ck, ylabel, ylim, unc) in zip(axes, specs):
        m_zm = np.nanmean(model_fields[mk], axis=1)
        c_zm = np.nanmean(ceres_ann[ck], axis=1)
        ax.fill_between(
            ceres_lat,
            c_zm - unc,
            c_zm + unc,
            color="#cccccc",
            alpha=0.65,
            label=f"CERES ±{unc:g} W m$^{{-2}}$",
        )
        ax.plot(ceres_lat, c_zm, color="#1f1f1f", lw=2.0, label="CERES EBAF (2010–2024)")
        ax.plot(model_lat, m_zm, color="#1f77b4", lw=2.2, label=f"climt SimCloud (qcl={qcl_val:.3f})")
        ax.axhline(0.0, color="0.5", lw=0.8, ls="--")
        ax.set_xlim(-90, 90)
        ax.set_xticks([-90, -60, -30, 0, 30, 60, 90])
        ax.set_ylim(*ylim)
        ax.set_xlabel("Latitude (°)")
        ax.set_ylabel(ylabel)
        ax.set_title(ylabel.split(" (")[0])
        ax.grid(True, alpha=0.3)

    axes[0].legend(loc="lower center", fontsize=8.5, frameon=True)
    fig.suptitle(
        f"Zonal-mean TOA Cloud Radiative Effect — climt SimCloud (qcl_val={qcl_val:.3f} g/kg) vs CERES EBAF",
        fontsize=12,
        y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def plot_maps(model_lat, model_lon, model_fields, ceres_lat, ceres_lon, ceres_ann, out_path, qcl_val):
    """Plot 2x3 maps: Net CRE (Model, CERES, Bias) and Total Cover (Model raw, tau>0.3, CERES-MODIS)."""
    # Regrid CERES onto model grid for exact difference map
    ceres_net_on_m = _bilinear_to_target(
        ceres_lat, ceres_lon, ceres_ann["cre_net"], model_lat, model_lon
    )
    bias_net = model_fields["net_cre"] - ceres_net_on_m

    fig, axes = plt.subplots(2, 3, figsize=(16.0, 8.2), sharex=True, sharey=True)
    extent_m = [model_lon[0], model_lon[-1], model_lat[0], model_lat[-1]]
    extent_c = [ceres_lon[0], ceres_lon[-1], ceres_lat[0], ceres_lat[-1]]

    # Row 1: Net CRE
    im0 = axes[0, 0].imshow(
        model_fields["net_cre"], origin="lower", extent=extent_m,
        cmap="RdBu_r", vmin=-90, vmax=30, aspect="auto",
    )
    axes[0, 0].set_title(f"Model Net CRE (qcl={qcl_val:.3f})")
    fig.colorbar(im0, ax=axes[0, 0], fraction=0.046, pad=0.04, label="W m$^{-2}$")

    im1 = axes[0, 1].imshow(
        ceres_ann["cre_net"], origin="lower", extent=extent_c,
        cmap="RdBu_r", vmin=-90, vmax=30, aspect="auto",
    )
    axes[0, 1].set_title("CERES EBAF Net CRE (2010–2024)")
    fig.colorbar(im1, ax=axes[0, 1], fraction=0.046, pad=0.04, label="W m$^{-2}$")

    im2 = axes[0, 2].imshow(
        bias_net, origin="lower", extent=extent_m,
        cmap="RdBu_r", vmin=-50, vmax=50, aspect="auto",
    )
    axes[0, 2].set_title("Net CRE Bias (Model − CERES)")
    fig.colorbar(im2, ax=axes[0, 2], fraction=0.046, pad=0.04, label="W m$^{-2}$")

    # Row 2: Total Cloud Cover (%)
    im3 = axes[1, 0].imshow(
        model_fields["cf_raw"], origin="lower", extent=extent_m,
        cmap="Blues_r", vmin=0, vmax=100, aspect="auto",
    )
    axes[1, 0].set_title("Model Total Cloud Cover (raw, max-random)")
    fig.colorbar(im3, ax=axes[1, 0], fraction=0.046, pad=0.04, label="%")

    im4 = axes[1, 1].imshow(
        model_fields["cf_tau03"], origin="lower", extent=extent_m,
        cmap="Blues_r", vmin=0, vmax=100, aspect="auto",
    )
    axes[1, 1].set_title("Model Total Cloud Cover ($\\tau > 0.3$)")
    fig.colorbar(im4, ax=axes[1, 1], fraction=0.046, pad=0.04, label="%")

    im5 = axes[1, 2].imshow(
        ceres_ann["cld_frac"], origin="lower", extent=extent_c,
        cmap="Blues_r", vmin=0, vmax=100, aspect="auto",
    )
    axes[1, 2].set_title("CERES-MODIS Total Cloud Cover (2010–2024)")
    fig.colorbar(im5, ax=axes[1, 2], fraction=0.046, pad=0.04, label="%")

    for r in range(2):
        axes[r, 0].set_ylabel("Latitude (°)")
        for c in range(3):
            axes[r, c].set_yticks([-60, -30, 0, 30, 60])
            axes[r, c].set_xticks([0, 60, 120, 180, 240, 300, 360])
            axes[r, c].grid(True, alpha=0.25, color="0.4", ls=":")
            if r == 1:
                axes[r, c].set_xlabel("Longitude (°E)")

    fig.suptitle(
        "SimCloud Earth GCM vs CERES EBAF Ed4.2.1 — Annual-Mean Net CRE and Total Cloud Cover",
        fontsize=13,
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        "Caveat: Model total cover uses RRTMG maximum-random overlap without a satellite simulator (COSP); "
        "raw vs τ > 0.3 cover illustrates optical-depth detection sensitivity (~5–15% typical difference vs MODIS).",
        ha="center",
        fontsize=9,
        style="italic",
    )
    fig.tight_layout(rect=[0, 0.03, 1, 0.95])
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def write_summary_table(
    eval_meta, sweep_meta, model_lat, model_lon, model_fields, ceres_lat, ceres_lon, ceres_ann, out_path
):
    """Write markdown evaluation summary table and regional/caveat notes."""
    mg = eval_meta["model_global_means"]
    cg = eval_meta["ceres_global_means"]

    # Regional diagnostics (stratocumulus decks, storm tracks, tropics)
    ceres_net_m = _bilinear_to_target(ceres_lat, ceres_lon, ceres_ann["cre_net"], model_lat, model_lon)
    ceres_sw_m = _bilinear_to_target(ceres_lat, ceres_lon, ceres_ann["cre_sw"], model_lat, model_lon)
    ceres_lw_m = _bilinear_to_target(ceres_lat, ceres_lon, ceres_ann["cre_lw"], model_lat, model_lon)
    ceres_cf_m = _bilinear_to_target(ceres_lat, ceres_lon, ceres_ann["cld_frac"], model_lat, model_lon)

    lat2d = model_lat[:, None] * np.ones((1, len(model_lon)))
    lon2d = np.ones((len(model_lat), 1)) * model_lon[None, :]

    def reg_mean(field, mask):
        w = np.where(mask, np.cos(np.deg2rad(lat2d)), 0.0)
        return float(np.sum(field * w) / np.sum(w))

    regions = [
        ("Tropics (20°S–20°N)", np.abs(lat2d) <= 20.0),
        ("SH storm track (40°S–65°S)", (lat2d >= -65.0) & (lat2d <= -40.0)),
        ("NH storm track (40°N–65°N)", (lat2d >= 40.0) & (lat2d <= 65.0)),
        ("SE Pacific Sc (30°S–10°S, 260°E–290°E)", (lat2d >= -30.0) & (lat2d <= -10.0) & (lon2d >= 260.0) & (lon2d <= 290.0)),
        ("NE Pacific Sc (15°N–35°N, 220°E–245°E)", (lat2d >= 15.0) & (lat2d <= 35.0) & (lon2d >= 220.0) & (lon2d <= 245.0)),
    ]

    rmse_net = float(
        np.sqrt(area_mean_2d((model_fields["net_cre"] - ceres_net_m) ** 2, lat2d))
    )
    rmse_sw = float(
        np.sqrt(area_mean_2d((model_fields["sw_cre"] - ceres_sw_m) ** 2, lat2d))
    )
    rmse_lw = float(
        np.sqrt(area_mean_2d((model_fields["lw_cre"] - ceres_lw_m) ** 2, lat2d))
    )

    lines = [
        "# SimCloud Earth GCM Evaluation vs CERES EBAF Ed4.2.1",
        "",
        "## Configuration & Tuning Record",
        "",
        f"- **Model:** `examples/full_gcm_land_ocean_ice.py` (`SimCloud` + RRTMG LW/SW with `mcica=True`, `cloud_overlap_method='maximum_random'`, CO₂ = {eval_meta['co2_ppm']:.0f} ppm).",
        f"- **Grid & stepping:** {eval_meta['grid']['nx']}×{eval_meta['grid']['ny']} (Gaussian grid), Δt = {eval_meta['timestep']:.0f} s, radiation every {eval_meta['radiation_every']} steps.",
        f"- **Evaluation sampling:** `{eval_meta['eval_mode']}`, spin-up = {eval_meta['spinup_days']} days per segment, total averaging window = {eval_meta['total_eval_days']} days (full annual cycle Jan–Dec).",
        f"- **Observations:** {eval_meta['ceres_source']} (2° area-weighted climatology, {eval_meta['ceres_clim_period']}).",
        f"- **Single-knob tuning:** `RH_c` profile held fixed at Liu et al. (2021) / Isca values; **only `qcl_val` tuned** to match CERES global-mean net CRE.",
        f"- **Tuned `qcl_val`:** **`{eval_meta['qcl_val']:.4f}` g/kg** (Liu et al. 2021 default: `0.18` g/kg).",
    ]

    if sweep_meta is not None:
        lines += [
            f"- **Measured spin-up adjustment:** ~{sweep_meta['estimated_spinup_days']} days to stabilize global-mean Net CRE within 2 W m⁻² and total cover within 3% (from dry initial atmosphere with prescribed `DataOcean` SST).",
            "",
            "### `qcl_val` Sweep Results",
            "",
            "| `qcl_val` (g/kg) | SW CRE (W m⁻²) | LW CRE (W m⁻²) | Net CRE (W m⁻²) | Total Cover raw (%) | Total Cover τ > 0.3 (%) |",
            "|---:|---:|---:|---:|---:|---:|",
        ]
        for r in sweep_meta["runs"]:
            lines.append(
                f"| {r['qcl_val']:.3f} | {r['sw_cre']:.2f} | {r['lw_cre']:.2f} | "
                f"{r['net_cre']:.2f} | {r['cf_raw']:.1f} | {r['cf_tau03']:.1f} |"
            )

    lines += [
        "",
        "## Global-Mean Comparison (Annual Mean)",
        "",
        "| Field | Model | CERES EBAF | Model − CERES | Notes / Obs Uncertainty |",
        "|---|---:|---:|---:|---|",
        f"| TOA SW CRE (W m⁻²) | {mg['sw_cre']:.2f} | {cg['sw_cre']:.2f} | {mg['sw_cre'] - cg['sw_cre']:+.2f} | CERES EBAF ~2–4 W m⁻²; spatial RMSE {rmse_sw:.1f} W m⁻² |",
        f"| TOA LW CRE (W m⁻²) | {mg['lw_cre']:.2f} | {cg['lw_cre']:.2f} | {mg['lw_cre'] - cg['lw_cre']:+.2f} | CERES EBAF ~2–4 W m⁻²; spatial RMSE {rmse_lw:.1f} W m⁻² |",
        f"| TOA Net CRE (W m⁻²) | {mg['net_cre']:.2f} | {cg['net_cre']:.2f} | {mg['net_cre'] - cg['net_cre']:+.2f} | **Tuning target** (`qcl_val`); spatial RMSE {rmse_net:.1f} W m⁻² |",
        f"| Total Cloud Cover, raw (%) | {mg['cf_raw']:.1f} | {cg['cf']:.1f} | {mg['cf_raw'] - cg['cf']:+.1f} | Max-random overlap; no COSP simulator (~5–15% threshold offset) |",
        f"| Total Cloud Cover, τ > 0.3 (%) | {mg['cf_tau03']:.1f} | {cg['cf']:.1f} | {mg['cf_tau03'] - cg['cf']:+.1f} | Approximate satellite optical-depth detection filter |",
        f"| OLR (W m⁻²) | {mg['olr']:.2f} | {cg['olr']:.2f} | {mg['olr'] - cg['olr']:+.2f} | Single bundled ozone profile (no lat/season variation) |",
        f"| ASR (W m⁻²) | {mg['asr']:.2f} | {cg['asr']:.2f} | {mg['asr'] - cg['asr']:+.2f} | Static per-surface-type albedo |",
        f"| TOA Net Radiation (W m⁻²) | {mg['toa_net']:.2f} | {cg['toa_net']:.2f} | {mg['toa_net'] - cg['toa_net']:+.2f} | Prescribed climatological SST (`DataOcean`) |",
        "",
        "## Regional Net CRE & Cloud Cover Breakdown",
        "",
        "| Region | Model Net CRE | CERES Net CRE | Bias (W m⁻²) | Model Cover raw / τ>0.3 (%) | CERES-MODIS (%) |",
        "|---|---:|---:|---:|---:|---:|",
    ]

    for name, mask in regions:
        m_net = reg_mean(model_fields["net_cre"], mask)
        c_net = reg_mean(ceres_net_m, mask)
        m_cfr = reg_mean(model_fields["cf_raw"], mask)
        m_cft = reg_mean(model_fields["cf_tau03"], mask)
        c_cf = reg_mean(ceres_cf_m, mask)
        lines.append(
            f"| {name} | {m_net:.1f} | {c_net:.1f} | {m_net - c_net:+.1f} | "
            f"{m_cfr:.1f} / {m_cft:.1f} | {c_cf:.1f} |"
        )

    lines += [
        "",
        "## Caveats & Known Limitations",
        "",
        "1. **Tuning target:** Global-mean net CRE matches CERES by construction (single knob `qcl_val`); the SW/LW split and all regional discrepancies are reported un-tuned.",
        "2. **No COSP satellite simulator:** Direct model maximum-random cloud cover is not strictly apples-to-apples with CERES-MODIS retrievals due to optical-depth detection limits (~5–15% typical offset); both raw cover and `τ > 0.3`-filtered cover are reported.",
        "3. **Ozone & surface albedo:** Ozone uses climt's single bundled vertical profile (no latitude or seasonal variation), and surface albedo is a static constant per `area_type` (`sea=0.07`, `land=0.20`, `land_ice=0.60`), affecting clear-sky TOA fluxes and polar SW CRE.",
        "4. **Figures:** `debug_data/simcloud_cre_zonal.png`, `debug_data/simcloud_cre_cover_maps.png`.",
    ]

    out_path.write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ceres-dir", default=str(DEFAULT_CERES_DIR))
    ap.add_argument("--eval-npz", default=str(DEBUG_DIR / "simcloud_eval.npz"))
    ap.add_argument("--eval-json", default=str(DEBUG_DIR / "simcloud_eval.json"))
    ap.add_argument("--sweep-json", default=str(DEBUG_DIR / "simcloud_sweep.json"))
    ap.add_argument("--out-dir", default=str(DEBUG_DIR))
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    eval_meta = json.loads(Path(args.eval_json).read_text())
    sweep_path = Path(args.sweep_json)
    sweep_meta = json.loads(sweep_path.read_text()) if sweep_path.exists() else None

    data = np.load(args.eval_npz)
    raw_fields = {
        k: data[k] for k in ("sw_cre", "lw_cre", "net_cre", "cf_raw", "cf_tau03", "olr", "asr", "t_surf")
    }
    model_lat, model_lon, model_fields = _sort_lat_lon(data["lat"], data["lon"], raw_fields)

    ceres = load_ceres_climatology(args.ceres_dir)
    ceres_ann = {
        "cre_sw": np.nanmean(ceres["cre_sw_mon"], axis=0),
        "cre_lw": np.nanmean(ceres["cre_lw_mon"], axis=0),
        "cre_net": np.nanmean(ceres["cre_net_mon"], axis=0),
        "cld_frac": np.nanmean(ceres["cld_frac_mon"], axis=0),
    }

    zonal_path = out_dir / "simcloud_cre_zonal.png"
    maps_path = out_dir / "simcloud_cre_cover_maps.png"
    table_path = out_dir / "simcloud_summary_table.md"

    plot_zonal_cre(model_lat, model_fields, ceres["lat"], ceres_ann, zonal_path, eval_meta["qcl_val"])
    plot_maps(
        model_lat, model_lon, model_fields, ceres["lat"], ceres["lon"], ceres_ann, maps_path, eval_meta["qcl_val"]
    )
    write_summary_table(
        eval_meta, sweep_meta, model_lat, model_lon, model_fields,
        ceres["lat"], ceres["lon"], ceres_ann, table_path,
    )
    print(f"Wrote:\n  {zonal_path}\n  {maps_path}\n  {table_path}")


if __name__ == "__main__":
    main()
