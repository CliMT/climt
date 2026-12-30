"""Analysis of the slab vs Codron aquaplanet runs (Task 7 Step 5 of
docs/superpowers/plans/2026-12-12-codron-ocean.md).

Reads ``<root>/<arm>/zonal_means/zm_d*.nc`` written by codron_aquaplanet.py and
averages the last ``--average-years`` model years (default 10 of 30). On a
partial run it averages whatever exists inside that window, and it works with
one arm alone (checks that need the other arm are skipped).

Heat transport. Each file holds, per latitude row, the means of the net
downward surface heat flux F, the column heat convergence of each ocean
process (W m^-2) and the heat storage rate S = ρc(Hs ∂Ts/∂t + Hd ∂Td/∂t). The
ocean budget is S = F + Σ convergences, so the northward transport across the
northern edge of row j, summing from the south pole, is

    diagnosed:  T_p(j) = −Σ_{k≤j} A_k · convergence_p,k      (per process p)
    implied:    T(j)   =  Σ_{k≤j} A_k · (F_k − S_k)

where A_k is the area of row k. The two agree by construction (A1 is a
bookkeeping check). The transport implied by the surface flux alone,
Σ A·F, equals T only at equilibrium.

Figures go to ``<root>/figures/``. Usage::

    conda run -n climt python scripts/experiments/codron_aquaplanet_analysis.py
"""
import argparse
import glob
import os

import numpy as np
import xarray as xr

OUTPUT_ROOT = "/Users/joymonteiro/github/climt/debug_data/codron_aquaplanet"
ARMS = ("slab", "codron")
DAYS_PER_YEAR = 360
FREEZING = 271.35
PROCESSES = (("ekman", "Ekman"), ("gent_mcwilliams", "GM"), ("diffusion", "diffusion"))


def _rotation_rate():
    try:
        from sympl import get_constant
        return get_constant("planetary_rotation_rate", "s^-1")
    except Exception:   # sympl unavailable: climt's default
        return 7.292e-5


def load_arm(root, arm, average_years):
    """Time mean of the zonal-mean files in the averaging window, south first."""
    files = sorted(glob.glob(os.path.join(root, arm, "zonal_means", "zm_d*.nc")))
    if not files:
        return None
    datasets = [xr.open_dataset(f) for f in files]
    last_day = max(ds.attrs["end_day"] for ds in datasets)
    window_start = max(0, last_day - int(round(average_years * DAYS_PER_YEAR)))
    used = [ds for ds in datasets if ds.attrs["start_day"] >= window_start]
    weights = np.array([ds.attrs["end_day"] - ds.attrs["start_day"] for ds in used], float)
    mean = sum(w * ds for w, ds in zip(weights, used)) / weights.sum()
    mean.attrs = dict(used[-1].attrs)
    mean.attrs.update(window_start=min(ds.attrs["start_day"] for ds in used),
                      window_end=last_day, n_files=len(used))
    # Time series of global-mean Td for the drift check (A3).
    mid = np.array([(ds.attrs["start_day"] + ds.attrs["end_day"]) / 2 for ds in used])
    area = used[-1]["row_area"].values
    td = np.array([np.sum(area * ds["deep_ocean_temperature"].values) / area.sum()
                   for ds in used])
    mean = mean.sortby("lat")
    for ds in datasets:
        ds.close()
    return {"mean": mean, "td_days": mid, "td_global": td, "arm": arm,
            "annual": sorted(glob.glob(os.path.join(root, arm, "annual_2d", "year_*.nc")))}


def edges_deg(ds):
    """Latitudes of the row edges (south to north), from the row areas."""
    area = ds["row_area"].values
    sin_edge = -1.0 + 2.0 * np.concatenate([[0.0], np.cumsum(area)]) / area.sum()
    return np.degrees(np.arcsin(np.clip(sin_edge, -1, 1)))


def transports(ds):
    """Northward transports (PW) across the northern edge of each row."""
    area = ds["row_area"].values
    out = {}
    for key, label in PROCESSES:
        conv = ds["ocean_heat_convergence_from_" + key].values
        out[label] = -np.cumsum(area * conv) / 1e15
    out["total"] = sum(out[label] for _, label in PROCESSES)
    flux = ds["surface_net_downward_heat_flux"].values
    storage = ds["ocean_heat_storage_rate"].values
    out["implied"] = np.cumsum(area * (flux - storage)) / 1e15
    out["implied_from_F"] = np.cumsum(area * flux) / 1e15
    return out


def ekman_scaling(ds):
    """c (−τx/f) 2πa cosφ (Ts − Td) at the row edges (PW), from the zonal means."""
    a = ds.attrs["planetary_radius"]
    c = ds.attrs["sea_water_heat_capacity"]
    lat_e = np.radians(edges_deg(ds))[1:-1]

    def at_edges(x):
        return 0.5 * (x[1:] + x[:-1])
    taux = at_edges(ds["surface_downward_eastward_stress"].values)
    dt = at_edges(ds["surface_temperature"].values - ds["deep_ocean_temperature"].values)
    f = 2 * _rotation_rate() * np.sin(lat_e)
    with np.errstate(divide="ignore", invalid="ignore"):
        value = c * (-taux / f) * 2 * np.pi * a * np.cos(lat_e) * dt / 1e15
    return np.degrees(lat_e), value


def area_mean(ds, name, mask):
    area = ds["row_area"].values
    return float(np.sum(area[mask] * ds[name].values[mask]) / area[mask].sum())


def verdict(label, ok, detail):
    print("{:4s} {}  {}".format(label, "PASS" if ok else "FAIL", detail))
    return ok


def checks(runs):
    print("\nChecks")
    for arm, run in runs.items():
        t = transports(run["mean"])
        err = np.max(np.abs(t["total"] - t["implied"]))
        verdict("A1", err < 0.02, "{}: max |diagnosed − implied| = {:.2e} PW".format(arm, err))
    if "slab" in runs:
        t = transports(runs["slab"]["mean"])
        worst = np.max(np.abs(t["implied_from_F"]))
        f_global = area_mean(runs["slab"]["mean"], "surface_net_downward_heat_flux",
                             slice(None))
        verdict("A2", worst < 0.05, "slab: max |Σ A F| = {:.3f} PW (global-mean F = "
                "{:+.3f} W m^-2)".format(worst, f_global))
    if "codron" in runs:
        run = runs["codron"]
        ds = run["mean"]
        rho, c, hd = (ds.attrs["sea_water_density"], ds.attrs["sea_water_heat_capacity"],
                      ds.attrs["deep_layer_depth"])
        if len(run["td_days"]) >= 2:
            slope = np.polyfit(run["td_days"] * 86400.0, run["td_global"], 1)[0]
            drift = rho * c * hd * slope
            verdict("A3", abs(drift) < 0.1, "codron: global-mean ρ c Hd ∂Td/∂t = {:+.3f} "
                    "W m^-2 over days {}–{}".format(drift, ds.attrs["window_start"],
                                                    ds.attrs["window_end"]))
        else:
            print("A3   SKIP codron: needs at least two averaging periods")
        lat_e, scale = ekman_scaling(ds)
        ek = transports(ds)["Ekman"][:-1]
        ok = True
        details = []
        for lo, hi, hemi in ((10, 25, "NH"), (-25, -10, "SH")):
            band = (lat_e >= lo) & (lat_e <= hi)
            rel = np.abs(ek[band] - scale[band]) / np.abs(scale[band])
            ok &= bool(np.all(rel <= 0.15))
            details.append("{} max rel. diff {:.2f}".format(hemi, np.max(rel)))
        verdict("A4", ok, "codron: Ekman transport vs c(−τx/f)2πa cosφ(Ts−Td): "
                + ", ".join(details))
        poleward = (np.all(ek[(lat_e >= 10) & (lat_e <= 20)] > 0)
                    and np.all(ek[(lat_e >= -20) & (lat_e <= -10)] < 0))
        equatorward = (np.any(ek[(lat_e >= 35) & (lat_e <= 55)] < 0)
                       and np.any(ek[(lat_e >= -55) & (lat_e <= -35)] > 0))
        detail = "Ekman poleward at 10–20°: {}, equatorward somewhere in 35–55°: {}".format(
            poleward, equatorward)
        ok = poleward and equatorward
        if "slab" in runs:
            trop = np.abs(ds["lat"].values) < 20
            sst_c = area_mean(ds, "surface_temperature", trop)
            sst_s = area_mean(runs["slab"]["mean"], "surface_temperature", trop)
            detail += "; SST |φ|<20°: codron {:.2f} K, slab {:.2f} K".format(sst_c, sst_s)
            ok = ok and sst_c < sst_s
        else:
            detail += "; slab arm missing, SST comparison skipped"
        verdict("A5", ok, detail)
        sst = ds["surface_temperature"].values
        asym = np.max(np.abs(sst - sst[::-1]))
        verdict("A6", asym < 1.0, "codron: max |SST(φ) − SST(−φ)| = {:.3f} K".format(asym))


def reports(runs):
    print("\nReports (no PASS/FAIL)")
    for arm, run in runs.items():
        ds = run["mean"]
        lat = ds["lat"].values
        sst = ds["surface_temperature"].values
        eq = np.argsort(np.abs(lat))[:2]
        trop = np.abs(lat) < 30
        imax = np.argmax(np.where(trop, sst, -np.inf))
        precip = ds["precipitation_rate"].values
        peaks = [i for i in range(1, len(lat) - 1)
                 if precip[i] >= precip[i - 1] and precip[i] >= precip[i + 1]
                 and abs(lat[i]) < 30 and precip[i] > 0.5 * precip.max()]
        itcz = "single" if any(i in eq for i in peaks) or len(peaks) == 1 else "double"
        print("{}: equatorial SST {:.2f} K; tropical SST max {:.2f} K at {:.1f}°".format(
            arm, sst[eq].mean(), sst[imax], lat[imax]))
        print("{}: precipitation maxima at {} (max {:.1f} mm/day) -> {} ITCZ".format(
            arm, ", ".join("{:.1f}°".format(lat[i]) for i in peaks), precip.max(), itcz))
        if run["annual"]:
            frac = []
            for path in run["annual"][-10:]:
                with xr.open_dataset(path) as y:
                    ts = y["surface_temperature"].values
                    w = np.broadcast_to((y["row_area"].values / ts.shape[1])[:, None], ts.shape)
                    frac.append(np.sum(w * (ts < FREEZING)) / np.sum(w))
            print("{}: ocean area below {} K: {:.3f} (2-D means of {} model years)".format(
                arm, FREEZING, np.mean(frac), len(frac)))
        else:
            area = ds["row_area"].values
            print("{}: ocean area below {} K: {:.3f} (from zonal means; no full model "
                  "year yet)".format(arm, FREEZING, area[sst < FREEZING].sum() / area.sum()))


def figures(runs, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(outdir, exist_ok=True)
    style = {"slab": dict(color="C0"), "codron": dict(color="C3")}

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, name), dpi=120)
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4))
    for arm, run in runs.items():
        ds = run["mean"]
        ax.plot(ds["lat"], ds["surface_temperature"], label=arm + " Ts", **style[arm])
        ax.plot(ds["lat"], ds["deep_ocean_temperature"], "--", label=arm + " Td", **style[arm])
    ax.set(xlabel="latitude (°)", ylabel="K", title="Zonal-mean ocean temperatures")
    ax.legend()
    save(fig, "ts_td.png")

    fig, ax = plt.subplots(figsize=(6, 4))
    for arm, run in runs.items():
        ds = run["mean"]
        ax.plot(ds["lat"], ds["surface_temperature"] - ds["deep_ocean_temperature"],
                label=arm, **style[arm])
    ax.set(xlabel="latitude (°)", ylabel="K", title="Ts − Td")
    ax.legend()
    save(fig, "ts_minus_td.png")

    for arm, run in runs.items():
        ds = run["mean"]
        lat_e = edges_deg(ds)[1:]
        t = transports(ds)
        fig, axes = plt.subplots(1, 2, figsize=(11, 4))
        for _, label in PROCESSES:
            axes[0].plot(lat_e, t[label], label=label)
        axes[0].plot(lat_e, t["total"], "k", label="total")
        axes[0].set(xlabel="latitude (°)", ylabel="PW",
                    title="{}: northward ocean heat transport".format(arm))
        axes[0].legend()
        axes[1].plot(lat_e, t["total"], "k", label="diagnosed")
        axes[1].plot(lat_e, t["implied"], "C1--", label="implied by F − storage")
        axes[1].plot(lat_e, t["implied_from_F"], "C2:", label="implied by F alone")
        axes[1].set(xlabel="latitude (°)", ylabel="PW", title="implied vs diagnosed")
        axes[1].legend()
        save(fig, "heat_transport_{}.png".format(arm))

    fig, ax = plt.subplots(figsize=(6, 4))
    for arm, run in runs.items():
        ds = run["mean"]
        ax.plot(ds["lat"], ds["precipitation_rate"], label=arm, **style[arm])
    ax.set(xlabel="latitude (°)", ylabel="mm day$^{-1}$", title="Precipitation")
    ax.legend()
    save(fig, "precipitation.png")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for arm, run in runs.items():
        ds = run["mean"]
        axes[0].plot(ds["lat"], ds["air_temperature_at_2m"], label=arm, **style[arm])
        axes[1].plot(ds["lat"], ds["eastward_wind_at_10m"], label=arm, **style[arm])
    axes[0].set(xlabel="latitude (°)", ylabel="K", title="T2m")
    axes[1].set(xlabel="latitude (°)", ylabel="m s$^{-1}$", title="U10")
    axes[0].legend()
    save(fig, "t2m_u10.png")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--root", default=OUTPUT_ROOT)
    p.add_argument("--average-years", type=float, default=10.0)
    p.add_argument("--figures", default=None, help="Default: <root>/figures")
    args = p.parse_args(argv)
    runs = {}
    for arm in ARMS:
        run = load_arm(args.root, arm, args.average_years)
        if run is None:
            print("{}: no zonal-mean files yet, skipped".format(arm))
            continue
        runs[arm] = run
        a = run["mean"].attrs
        print("{}: averaging model days {}–{} ({} files; run has reached day {})".format(
            arm, a["window_start"], a["window_end"], a["n_files"], a["window_end"]))
    if not runs:
        raise SystemExit("no output under {}".format(args.root))
    checks(runs)
    reports(runs)
    figures(runs, args.figures or os.path.join(args.root, "figures"))
    print("\nfigures in", args.figures or os.path.join(args.root, "figures"))


if __name__ == "__main__":
    main()
