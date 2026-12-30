"""Single-knob qcl_val tuning and CERES EBAF evaluation for SimCloud in the Earth GCM.

Superseded for the ocean-ladder runs by ``scripts/experiments/tune_simcloud_offline.py``
(offline Newton tuning on states saved by ``examples/simcloud_test/amip_runs.py``).

Uses ``examples/full_gcm_land_ocean_ice.py`` unmodified (fixed SimCloud RH_c profile;
only ``qcl_val`` is varied) and compares TOA SW/LW/net CRE and maximum-random total
cloud cover (raw and optical-depth-filtered tau > 0.3) against the 2 deg CERES EBAF
Ed4.2.1 climatology (2010-2024).

Stages:
  sweep : run parallel spin-up + averaging integrations across candidate ``qcl_val``
          values, measure the spin-up timescale, and linearly interpolate the
          ``qcl_val`` that matches CERES global-mean net CRE.
  eval  : run the spun-up annual-cycle evaluation at the tuned ``qcl_val``
          (either ``seasonal-parallel``, running 6 bi-monthly segments covering all
          12 calendar months in parallel, or ``continuous`` for an uninterrupted
          integration) and write 2-D/zonal/daily diagnostics to ``debug_data/``.
  all   : run ``sweep`` followed by ``eval`` using the interpolated ``qcl_val``.

Example (fast T30 local turnaround, ~12-15 min per stage on 6 cores):
    PYTHONPATH=$PWD:$PWD/examples conda run -n climt-dev python \\
        scripts/experiments/tune_simcloud_earth.py \\
        --stage all --nx 96 --ny 48 --timestep 900 --radiation-every 8 \\
        --workers 6

Example (default T42 continuous paper run):
    PYTHONPATH=$PWD:$PWD/examples conda run -n climt-dev python \\
        scripts/experiments/tune_simcloud_earth.py \\
        --stage all --eval-mode continuous --spinup-days 45 --eval-days 365
"""
import argparse
import concurrent.futures
import json
import os
import sys
import time
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import zarr

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "examples"))

import climt  # noqa: E402
from climt._components.simcloud.component import (  # noqa: E402
    compute_max_random_total_cover,
    estimate_cloud_optical_depth,
)
from full_gcm_land_ocean_ice import (  # noqa: E402
    build_model,
    set_boundary_conditions,
    step,
)

DEFAULT_CERES_DIR = (
    Path.home()
    / "Dropbox/iiser_stuff/Teaching/Intro_Climate_science/Ocean_module/ceres/app/assets/data"
)
DEBUG_DIR = ROOT / "debug_data"


def load_ceres_climatology(ceres_dir):
    """Load 12-month CERES EBAF Ed4.2.1 2-deg climatology (2010-2024)."""
    ceres_dir = Path(ceres_dir)
    meta = json.loads((ceres_dir / "meta.json").read_text())
    g = zarr.open_group(ceres_dir / "ceres.zarr", mode="r")
    scale = float(meta["scale"])

    def decode(name):
        arr = np.asarray(g[f"clim/{name}"][:])
        return np.where(arr == -32768, np.nan, arr * scale)

    toa_sw_all = decode("toa_sw_all")
    toa_sw_clr = decode("toa_sw_clr")
    toa_lw_all = decode("toa_lw_all")
    toa_lw_clr = decode("toa_lw_clr")
    toa_net_all = decode("toa_net_all")
    cld_frac = decode("cld_frac")  # percent (0-100)

    cre_sw = toa_sw_clr - toa_sw_all
    cre_lw = toa_lw_clr - toa_lw_all
    cre_net = cre_sw + cre_lw
    solar = toa_net_all + toa_sw_all + toa_lw_all
    asr = solar - toa_sw_all

    lat = np.asarray(meta["lat"], dtype=np.float64)
    lon = np.asarray(meta["lon"], dtype=np.float64)
    return {
        "lat": lat,
        "lon": lon,
        "source": meta["source"],
        "clim_period": meta["clim_period"],
        "cre_sw_mon": cre_sw,
        "cre_lw_mon": cre_lw,
        "cre_net_mon": cre_net,
        "cld_frac_mon": cld_frac,
        "olr_mon": toa_lw_all,
        "asr_mon": asr,
    }


def area_mean_2d(field_2d, lat_2d):
    """Cos-lat area-weighted global mean of a (ny, nx) array."""
    w = np.cos(np.deg2rad(lat_2d))
    ok = np.isfinite(field_2d)
    return float(np.sum(np.where(ok, field_2d * w, 0.0)) / np.sum(np.where(ok, w, 0.0)))


def ceres_window_mean(ceres, start_dt, ndays):
    """Average CERES monthly climatology weighted by calendar days in [start_dt, start_dt+ndays)."""
    counts = np.zeros(12, dtype=np.float64)
    for d in range(ndays):
        m = (start_dt + timedelta(days=d)).month - 1
        counts[m] += 1.0
    weights = counts / counts.sum()
    lat2d = ceres["lat"][:, None] * np.ones((1, len(ceres["lon"])))
    out = {}
    for key in ("cre_sw", "cre_lw", "cre_net", "cld_frac", "olr", "asr"):
        arr = np.tensordot(weights, ceres[f"{key}_mon"], axes=(0, 0))
        out[key] = arr
        out[f"{key}_gmean"] = area_mean_2d(arr, lat2d)
    return out


def _run_segment(cfg):
    """Run one GCM segment and return daily global means + averaged 2-D fields."""
    qcl_val = float(cfg["qcl_val"])
    nx = int(cfg["nx"])
    ny = int(cfg["ny"])
    dt_sec = float(cfg["timestep"])
    rad_every = int(cfg["radiation_every"])
    co2_ppm = float(cfg["co2_ppm"])
    spinup_days = int(cfg["spinup_days"])
    avg_days = int(cfg["avg_days"])
    start_iso = cfg["start_iso"]
    seed = int(cfg["seed"])
    label = cfg["label"]

    np.random.seed(seed)
    dt = timedelta(seconds=dt_sec)
    steps_per_day = int(round(86400.0 / dt_sec))
    total_days = spinup_days + avg_days

    state, dycore, mask, pre_step_diagnostics = build_model(
        nx, ny, dt, rad_every * dt, clouds="simcloud", co2_ppm=co2_ppm, qcl_val=qcl_val
    )
    set_boundary_conditions(state, mask, co2_ppm=co2_ppm)
    state["time"] = datetime.fromisoformat(start_iso)

    lat_2d = state["latitude"].values.copy()
    lon_2d = state["longitude"].values.copy()
    area = state["area_type"].values.astype(str)
    is_land = area == "land"
    w_all = np.cos(np.deg2rad(lat_2d))
    w_land = np.where(is_land, w_all, 0.0)
    w_all_sum = float(np.sum(w_all))
    w_land_sum = float(np.sum(w_land))

    def gm(x):
        return float(np.sum(x * w_all) / w_all_sum)

    def gm_land(x):
        return float(np.sum(x * w_land) / w_land_sum) if w_land_sum > 0 else float("nan")

    daily = {
        "day": np.arange(1, total_days + 1, dtype=np.int32),
        "sw_cre": np.zeros(total_days),
        "lw_cre": np.zeros(total_days),
        "net_cre": np.zeros(total_days),
        "cf_raw": np.zeros(total_days),
        "cf_tau03": np.zeros(total_days),
        "olr": np.zeros(total_days),
        "asr": np.zeros(total_days),
        "toa_net": np.zeros(total_days),
        "t_surf": np.zeros(total_days),
        "t_surf_land": np.zeros(total_days),
    }

    acc_keys = ("sw_cre", "lw_cre", "net_cre", "cf_raw", "cf_tau03", "olr", "asr", "t_surf")
    acc_2d = {k: np.zeros_like(lat_2d, dtype=np.float64) for k in acc_keys}
    n_acc = 0

    t0 = time.perf_counter()
    for d in range(total_days):
        d_sw = 0.0
        d_lw = 0.0
        d_olr = 0.0
        d_asr = 0.0
        d_cfr = 0.0
        d_cft = 0.0
        d_ts = 0.0
        d_tsl = 0.0
        n_rad = 0
        in_avg = d >= spinup_days

        for s in range(steps_per_day):
            state = step(state, dycore, pre_step_diagnostics, dt)
            if s % rad_every == 0:
                sw_up_all = state["upwelling_shortwave_flux_in_air"].values[-1]
                sw_up_clr = state["upwelling_shortwave_flux_in_air_assuming_clear_sky"].values[-1]
                sw_dn_top = state["downwelling_shortwave_flux_in_air"].values[-1]
                lw_up_all = state["upwelling_longwave_flux_in_air"].values[-1]
                lw_up_clr = state["upwelling_longwave_flux_in_air_assuming_clear_sky"].values[-1]

                sw_cre_2d = sw_up_clr - sw_up_all
                lw_cre_2d = lw_up_clr - lw_up_all
                net_cre_2d = sw_cre_2d + lw_cre_2d
                asr_2d = sw_dn_top - sw_up_all
                ts_2d = state["surface_temperature"].values

                cf_3d = state["cloud_area_fraction_in_atmosphere_layer"].values
                lwp_3d = state["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values
                iwp_3d = state["mass_content_of_cloud_ice_in_atmosphere_layer"].values
                tau_3d = estimate_cloud_optical_depth(lwp_3d, iwp_3d)
                cf_raw_2d = 100.0 * compute_max_random_total_cover(cf_3d)
                cf_tau_2d = 100.0 * compute_max_random_total_cover(cf_3d, tau_3d, 0.3)

                d_sw += gm(sw_cre_2d)
                d_lw += gm(lw_cre_2d)
                d_olr += gm(lw_up_all)
                d_asr += gm(asr_2d)
                d_cfr += gm(cf_raw_2d)
                d_cft += gm(cf_tau_2d)
                d_ts += gm(ts_2d)
                d_tsl += gm_land(ts_2d)
                n_rad += 1

                if in_avg:
                    acc_2d["sw_cre"] += sw_cre_2d
                    acc_2d["lw_cre"] += lw_cre_2d
                    acc_2d["net_cre"] += net_cre_2d
                    acc_2d["cf_raw"] += cf_raw_2d
                    acc_2d["cf_tau03"] += cf_tau_2d
                    acc_2d["olr"] += lw_up_all
                    acc_2d["asr"] += asr_2d
                    acc_2d["t_surf"] += ts_2d
                    n_acc += 1

        daily["sw_cre"][d] = d_sw / n_rad
        daily["lw_cre"][d] = d_lw / n_rad
        daily["net_cre"][d] = (d_sw + d_lw) / n_rad
        daily["olr"][d] = d_olr / n_rad
        daily["asr"][d] = d_asr / n_rad
        daily["toa_net"][d] = (d_asr - d_olr) / n_rad
        daily["cf_raw"][d] = d_cfr / n_rad
        daily["cf_tau03"][d] = d_cft / n_rad
        daily["t_surf"][d] = d_ts / n_rad
        daily["t_surf_land"][d] = d_tsl / n_rad

        if not np.isfinite(daily["net_cre"][d]):
            raise RuntimeError(f"[{label}] non-finite Net CRE on day {d + 1}")
        if (d + 1) % 10 == 0 or d == total_days - 1:
            elapsed = time.perf_counter() - t0
            print(
                f"[{label}] day {d + 1:3d}/{total_days} ({elapsed:5.1f}s) "
                f"SW={daily['sw_cre'][d]:6.2f} LW={daily['lw_cre'][d]:5.2f} "
                f"Net={daily['net_cre'][d]:6.2f} W/m2 "
                f"CF={daily['cf_raw'][d]:4.1f}% (tau>0.3: {daily['cf_tau03'][d]:4.1f}%) "
                f"Ts_land={daily['t_surf_land'][d]:5.1f} K",
                flush=True,
            )

    mean_2d = {k: acc_2d[k] / max(n_acc, 1) for k in acc_keys}
    summary = {k: gm(mean_2d[k]) for k in acc_keys}
    summary["toa_net"] = summary["asr"] - summary["olr"]
    summary["qcl_val"] = qcl_val
    summary["label"] = label
    summary["spinup_days"] = spinup_days
    summary["avg_days"] = avg_days
    summary["avg_start_iso"] = (
        datetime.fromisoformat(start_iso) + timedelta(days=spinup_days)
    ).isoformat()
    summary["wall_seconds"] = time.perf_counter() - t0
    return {
        "summary": summary,
        "daily": daily,
        "mean_2d": mean_2d,
        "lat": lat_2d,
        "lon": lon_2d,
        "area_type": area,
    }


def estimate_spinup_day(daily_net_cre, daily_cf_raw, tail_days=20):
    """Find first day where 5-day rolling mean stays within 2 W/m2 of tail Net CRE
    and 3% of tail cloud cover."""
    n = len(daily_net_cre)
    tail_net = float(np.mean(daily_net_cre[-tail_days:]))
    tail_cf = float(np.mean(daily_cf_raw[-tail_days:]))
    win = 5
    for d in range(win, n - tail_days + 1):
        net_roll = float(np.mean(daily_net_cre[d - win : d]))
        cf_roll = float(np.mean(daily_cf_raw[d - win : d]))
        if abs(net_roll - tail_net) <= 2.0 and abs(cf_roll - tail_cf) <= 3.0:
            # confirm it stays within tolerance for the next 5 days too
            ok = True
            for d2 in range(d, min(d + 5, n)):
                if abs(float(np.mean(daily_net_cre[d2 - win : d2])) - tail_net) > 3.0:
                    ok = False
                    break
            if ok:
                return d
    return max(n - tail_days, 1)


def interpolate_qcl_val(qcl_values, net_cre_values, target_net_cre):
    """Monotone linear interpolation of qcl_val to match target_net_cre (clamped to sweep range)."""
    order = np.argsort(qcl_values)
    q = np.asarray(qcl_values, dtype=np.float64)[order]
    c = np.asarray(net_cre_values, dtype=np.float64)[order]
    # Net CRE generally becomes more negative as qcl_val increases
    for i in range(len(q) - 1):
        c0, c1 = c[i], c[i + 1]
        if (c0 >= target_net_cre >= c1) or (c0 <= target_net_cre <= c1):
            if abs(c1 - c0) < 1e-12:
                return float(0.5 * (q[i] + q[i + 1]))
            frac = (target_net_cre - c0) / (c1 - c0)
            return float(q[i] + frac * (q[i + 1] - q[i]))
    # If target lies outside sweep bracket, return closest endpoint
    idx = int(np.argmin(np.abs(c - target_net_cre)))
    return float(q[idx])


def run_sweep(args, ceres):
    """Run parallel qcl_val sweep and determine spin-up timescale & tuned qcl_val."""
    start_dt = datetime(2000, 1, 1)
    avg_start_dt = start_dt + timedelta(days=args.sweep_spinup_days)
    ceres_win = ceres_window_mean(ceres, avg_start_dt, args.sweep_avg_days)
    ceres_ann = ceres_window_mean(ceres, datetime(2000, 1, 1), 365)

    cfgs = [
        {
            "qcl_val": q,
            "nx": args.nx,
            "ny": args.ny,
            "timestep": args.timestep,
            "radiation_every": args.radiation_every,
            "co2_ppm": args.co2_ppm,
            "spinup_days": args.sweep_spinup_days,
            "avg_days": args.sweep_avg_days,
            "start_iso": start_dt.isoformat(),
            "seed": 42 + idx,
            "label": f"qcl={q:.3f}",
        }
        for idx, q in enumerate(args.qcl_values)
    ]

    print(
        f"=== Sweep stage: {len(cfgs)} qcl_val runs ({args.qcl_values}) on "
        f"{args.nx}x{args.ny}, dt={args.timestep}s, rad_every={args.radiation_every}, "
        f"spinup={args.sweep_spinup_days}d + avg={args.sweep_avg_days}d ===",
        flush=True,
    )
    print(
        f"CERES target (matching window {avg_start_dt.strftime('%b %d')} +{args.sweep_avg_days}d): "
        f"Net CRE = {ceres_win['cre_net_gmean']:.2f} W/m2 "
        f"(annual mean: {ceres_ann['cre_net_gmean']:.2f} W/m2)",
        flush=True,
    )

    results = []
    max_workers = min(args.workers, len(cfgs))
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as pool:
        for res in pool.map(_run_segment, cfgs):
            results.append(res)

    q_arr = [r["summary"]["qcl_val"] for r in results]
    net_arr = [r["summary"]["net_cre"] for r in results]
    # Tune against matching-window CERES Net CRE
    target = ceres_win["cre_net_gmean"]
    tuned_qcl = interpolate_qcl_val(q_arr, net_arr, target)

    # Measure spin-up day from default/mid run (closest to 0.18)
    ref_idx = int(np.argmin(np.abs(np.asarray(q_arr) - 0.18)))
    spinup_est = estimate_spinup_day(
        results[ref_idx]["daily"]["net_cre"],
        results[ref_idx]["daily"]["cf_raw"],
        tail_days=min(20, args.sweep_avg_days),
    )

    DEBUG_DIR.mkdir(parents=True, exist_ok=True)
    sweep_meta = {
        "grid": {"nx": args.nx, "ny": args.ny},
        "timestep": args.timestep,
        "radiation_every": args.radiation_every,
        "co2_ppm": args.co2_ppm,
        "sweep_spinup_days": args.sweep_spinup_days,
        "sweep_avg_days": args.sweep_avg_days,
        "estimated_spinup_days": spinup_est,
        "ceres_window_target_net_cre": ceres_win["cre_net_gmean"],
        "ceres_annual_target_net_cre": ceres_ann["cre_net_gmean"],
        "tuned_qcl_val": round(tuned_qcl, 4),
        "runs": [r["summary"] for r in results],
    }
    (DEBUG_DIR / "simcloud_sweep.json").write_text(json.dumps(sweep_meta, indent=2))

    npz_payload = {"qcl_values": np.asarray(q_arr, dtype=np.float64)}
    for idx, r in enumerate(results):
        for k, v in r["daily"].items():
            npz_payload[f"run{idx}_{k}"] = v
    np.savez(DEBUG_DIR / "simcloud_sweep.npz", **npz_payload)

    print("\n=== Sweep summary ===", flush=True)
    for r in results:
        s = r["summary"]
        print(
            f"  qcl_val={s['qcl_val']:.3f}: SW={s['sw_cre']:6.2f}, LW={s['lw_cre']:5.2f}, "
            f"Net={s['net_cre']:6.2f} W/m2, CF_raw={s['cf_raw']:5.1f}%, CF_tau03={s['cf_tau03']:5.1f}%",
            flush=True,
        )
    print(
        f"Estimated spin-up day (ref qcl={q_arr[ref_idx]:.3f}): day {spinup_est}; "
        f"interpolated tuned qcl_val = {tuned_qcl:.4f} (target Net CRE = {target:.2f} W/m2)",
        flush=True,
    )
    return sweep_meta


def run_evaluation(args, ceres, qcl_val):
    """Run full-annual-cycle evaluation at tuned qcl_val and save maps + zonal/global stats."""
    if args.eval_mode == "seasonal-parallel":
        # 6 bi-monthly segments covering all 365 days of the year (Jan-Dec)
        month_starts = [
            (datetime(2000, 1, 1), 59, "Jan-Feb"),
            (datetime(2000, 3, 1), 61, "Mar-Apr"),
            (datetime(2000, 5, 1), 61, "May-Jun"),
            (datetime(2000, 7, 1), 62, "Jul-Aug"),
            (datetime(2000, 9, 1), 61, "Sep-Oct"),
            (datetime(2000, 11, 1), 61, "Nov-Dec"),
        ]
        cfgs = [
            {
                "qcl_val": qcl_val,
                "nx": args.nx,
                "ny": args.ny,
                "timestep": args.timestep,
                "radiation_every": args.radiation_every,
                "co2_ppm": args.co2_ppm,
                "spinup_days": args.spinup_days,
                "avg_days": ndays,
                "start_iso": (seg_start - timedelta(days=args.spinup_days)).isoformat(),
                "seed": 100 + idx,
                "label": f"eval-{lbl}",
            }
            for idx, (seg_start, ndays, lbl) in enumerate(month_starts)
        ]
    else:
        cfgs = [
            {
                "qcl_val": qcl_val,
                "nx": args.nx,
                "ny": args.ny,
                "timestep": args.timestep,
                "radiation_every": args.radiation_every,
                "co2_ppm": args.co2_ppm,
                "spinup_days": args.spinup_days,
                "avg_days": args.eval_days,
                "start_iso": datetime(2000, 1, 1).isoformat(),
                "seed": 100,
                "label": "eval-continuous",
            }
        ]

    print(
        f"\n=== Evaluation stage ({args.eval_mode}): qcl_val={qcl_val:.4f}, "
        f"{len(cfgs)} segment(s), spinup={args.spinup_days}d each, "
        f"grid={args.nx}x{args.ny}, dt={args.timestep}s, rad_every={args.radiation_every} ===",
        flush=True,
    )

    results = []
    max_workers = min(args.workers, len(cfgs))
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as pool:
        for res in pool.map(_run_segment, cfgs):
            results.append(res)

    # Day-weighted annual mean across segments
    weights = np.asarray([r["summary"]["avg_days"] for r in results], dtype=np.float64)
    weights /= weights.sum()
    lat = results[0]["lat"]
    lon = results[0]["lon"]
    area_type = results[0]["area_type"]

    acc_keys = ("sw_cre", "lw_cre", "net_cre", "cf_raw", "cf_tau03", "olr", "asr", "t_surf")
    annual_2d = {}
    for k in acc_keys:
        annual_2d[k] = sum(w * r["mean_2d"][k] for w, r in zip(weights, results))

    global_means = {k: area_mean_2d(annual_2d[k], lat) for k in acc_keys}
    global_means["toa_net"] = global_means["asr"] - global_means["olr"]

    ceres_ann = ceres_window_mean(ceres, datetime(2000, 1, 1), 365)
    ceres_gmeans = {
        "sw_cre": ceres_ann["cre_sw_gmean"],
        "lw_cre": ceres_ann["cre_lw_gmean"],
        "net_cre": ceres_ann["cre_net_gmean"],
        "cf": ceres_ann["cld_frac_gmean"],
        "olr": ceres_ann["olr_gmean"],
        "asr": ceres_ann["asr_gmean"],
        "toa_net": ceres_ann["asr_gmean"] - ceres_ann["olr_gmean"],
    }

    DEBUG_DIR.mkdir(parents=True, exist_ok=True)
    eval_meta = {
        "qcl_val": float(qcl_val),
        "eval_mode": args.eval_mode,
        "grid": {"nx": args.nx, "ny": args.ny},
        "timestep": args.timestep,
        "radiation_every": args.radiation_every,
        "co2_ppm": args.co2_ppm,
        "spinup_days": args.spinup_days,
        "total_eval_days": int(sum(r["summary"]["avg_days"] for r in results)),
        "ceres_source": ceres["source"],
        "ceres_clim_period": ceres["clim_period"],
        "model_global_means": global_means,
        "ceres_global_means": ceres_gmeans,
        "segments": [r["summary"] for r in results],
    }
    (DEBUG_DIR / "simcloud_eval.json").write_text(json.dumps(eval_meta, indent=2))

    npz_out = {"lat": lat, "lon": lon, "area_type": area_type}
    for k, v in annual_2d.items():
        npz_out[k] = v
    for idx, r in enumerate(results):
        for k, v in r["daily"].items():
            npz_out[f"seg{idx}_{k}"] = v
    np.savez(DEBUG_DIR / "simcloud_eval.npz", **npz_out)

    print("\n=== Annual-mean evaluation vs CERES EBAF ===", flush=True)
    print(f"  SW CRE   : model {global_means['sw_cre']:6.2f} vs CERES {ceres_gmeans['sw_cre']:6.2f} W/m2")
    print(f"  LW CRE   : model {global_means['lw_cre']:6.2f} vs CERES {ceres_gmeans['lw_cre']:6.2f} W/m2")
    print(f"  Net CRE  : model {global_means['net_cre']:6.2f} vs CERES {ceres_gmeans['net_cre']:6.2f} W/m2")
    print(
        f"  Cloud %  : model raw {global_means['cf_raw']:5.1f}%, tau>0.3 {global_means['cf_tau03']:5.1f}% "
        f"vs CERES-MODIS {ceres_gmeans['cf']:5.1f}%",
        flush=True,
    )
    return eval_meta


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage", choices=("sweep", "eval", "all"), default="all")
    ap.add_argument("--ceres-dir", default=str(DEFAULT_CERES_DIR))
    ap.add_argument("--nx", type=int, default=128)
    ap.add_argument("--ny", type=int, default=62)
    ap.add_argument("--timestep", type=float, default=600.0)
    ap.add_argument("--radiation-every", type=int, default=12)
    ap.add_argument("--co2-ppm", type=float, default=400.0)
    ap.add_argument("--qcl-values", type=float, nargs="+", default=[0.04, 0.08, 0.12, 0.18, 0.26])
    ap.add_argument("--sweep-spinup-days", type=int, default=30)
    ap.add_argument("--sweep-avg-days", type=int, default=30)
    ap.add_argument("--eval-mode", choices=("seasonal-parallel", "continuous"), default="seasonal-parallel")
    ap.add_argument("--spinup-days", type=int, default=30)
    ap.add_argument("--eval-days", type=int, default=365)
    ap.add_argument("--qcl-val", type=float, default=None, help="Override qcl_val for --stage eval")
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()

    # Avoid Numba/OpenMP/BLAS thread oversubscription across parallel worker processes
    if args.workers > 1:
        os.environ.setdefault("NUMBA_NUM_THREADS", "1")
        os.environ.setdefault("OMP_NUM_THREADS", "1")
        os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
        os.environ.setdefault("MKL_NUM_THREADS", "1")

    ceres = load_ceres_climatology(args.ceres_dir)

    tuned_qcl = args.qcl_val
    if args.stage in ("sweep", "all"):
        sweep_meta = run_sweep(args, ceres)
        if tuned_qcl is None:
            tuned_qcl = sweep_meta["tuned_qcl_val"]

    if args.stage in ("eval", "all"):
        if tuned_qcl is None:
            sweep_file = DEBUG_DIR / "simcloud_sweep.json"
            if sweep_file.exists():
                tuned_qcl = json.loads(sweep_file.read_text())["tuned_qcl_val"]
            else:
                tuned_qcl = 0.18
        run_evaluation(args, ceres, tuned_qcl)


if __name__ == "__main__":
    main()
