"""Score AMIP screening runs of the cloud schemes against the objective criteria (paper-tasks issue).

One command, the same numbers whoever runs it::

    python scripts/experiments/cloud_scheme_screen.py RUN_DIR [RUN_DIR ...] \
        --ceres-dir CERES --goccp-dir GOCCP [--days 30 90] [--json out.json]

RUN_DIR is an ``amip_runs.py --out-dir`` with daily_means.nc, snapshots.nc (``--snapshot-hours 18``),
latest_state.nc and amip_geography.nc. CERES is the directory holding ``ceres.zarr`` and
``meta.json``; GOCCP holds the 12 ``MapLowMidHigh330m_*_avg_CFMIP2_sat_3.1.2.nc`` climatologies
(both in the paper-tasks release data-2026-12-18). Observations are weighted to the same calendar
months as the window [d0, d1) of days counted from the run's first day.

Gates (a run that fails one is out):
  G1  the run reached d1 days;
  G2  condensate: the largest grid-mean LWP + IWP of any column and snapshot in the window is
      below 2 kg m-2. It comes from the snapshots, not from daily_means.nc: runs made before
      24 Dec 2026 stored the sum of the in-cloud paths there (condensate / cover), which reaches
      several kg m-2 in ordinary Sundqvist columns with a layer of almost no cover;
  G3  upper-tropospheric supersaturation: of the points 30S-30N, 100-440 hPa (cos-lat weighted),
      under 10 % have q above SimCloud's own saturation (Huang mixed phase, ice below 233 K);
  G4  energy: |TOA net - surface net| (global, window mean) differs from the first run given
      (the control) by less than 1 W m-2. A scheme that leaks energy (e.g. latent heat of freezing
      with no snow to carry it) shows here.
Score (lower is better), cloud amounts only, since qcl_val does not change SimCloud's cloud fraction:
  S = sqrt( mean over b in {high, mid, low} of  RMSE_b^2 ),
  RMSE_b = sqrt( sum_i w_i (model_b,i - GOCCP_b,i)^2 / sum_i w_i ) over cells 60S-60N, w = cos(lat),
  with the model's low and mid amounts made lidar-like: a band's cover times (1 - cover of opaque
  cloud above it), opaque = cumulative in-cloud optical depth > 3 from the top,
  tau = 1.5 (LWP / (rho_w 14 um) + IWP / (rho_i 25 um)) per layer. High cloud is taken raw.
CRE (SW, LW, net) against CERES is printed for information: it is tuned afterwards by qcl_val.

Built from the scratch analyses of 17 Dec 2026 (screen_summary, cloud_goccp, ut_rh; ocean-ladder RUNS.md).
"""
import argparse
import glob
import json
import os
import sys

import netCDF4
import numpy as np
import xarray as xr
import zarr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tune_simcloud_offline as t

from climt._core.saturation import huang_q_sat

MONTH_EDGES = np.cumsum([0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
GOCCP_VARS = {'low': 'cllcalipso', 'mid': 'clmcalipso', 'high': 'clhcalipso', 'total': 'cltcalipso'}


def month_weights(days):
    w = np.histogram(np.mod(days, 365.0), bins=MONTH_EDGES)[0].astype(float)
    return w / w.sum()


def load_ceres(ceres_dir, wm, lat, lon):
    with open(os.path.join(ceres_dir, 'meta.json')) as f:
        meta = json.load(f)
    zg = zarr.open_group(os.path.join(ceres_dir, 'ceres.zarr'), mode='r')

    def field(name, scale=1.0):
        a = np.asarray(zg['clim/' + name][:]).astype(float)
        a = np.where(a == -32768, np.nan, a * meta['scale'] * scale)
        return t.area_average_onto(np.tensordot(wm, a, axes=(0, 0)), np.array(meta['lat']),
                                   np.array(meta['lon']), lat[:, 0], lon[0, :])
    out = {k: field(k) for k in ['toa_sw_all', 'toa_sw_clr', 'toa_lw_all', 'toa_lw_clr', 'toa_net_all']}
    out['cloud_total'] = field('cld_frac', 0.01)
    return out


def load_goccp(goccp_dir, wm, lat, lon):
    files = sorted(glob.glob(os.path.join(goccp_dir, '*.nc')),
                   key=lambda f: int(os.path.basename(f).split('_')[2]))
    if len(files) != 12:
        raise SystemExit(f"expected 12 GOCCP monthly files in {goccp_dir}, found {len(files)}")
    out = {}
    for band, var in GOCCP_VARS.items():
        stack = []
        for f in files:
            with netCDF4.Dataset(f) as nc:
                nc.set_auto_mask(False)
                a = np.asarray(nc[var][0], float)
                a[a < 0] = np.nan
                glat, glon = np.asarray(nc['latitude'][:]), np.asarray(nc['longitude'][:])
            stack.append(a)
        stack = np.array(stack)
        ann = (np.nansum(wm[:, None, None] * stack, 0)
               / np.nansum(wm[:, None, None] * np.isfinite(stack), 0))
        out[band] = t.area_average_onto(ann, glat, glon, lat[:, 0], lon[0, :])
    return out


def max_random_cover(cf):
    """Total cover of the layers in cf (top first) under maximum-random overlap."""
    clear = 1 - cf[0]
    for k in range(1, cf.shape[0]):
        clear = clear * (1 - np.maximum(cf[k], cf[k - 1])) / (1 - np.minimum(cf[k - 1], 1 - 1e-9))
    return 1 - clear


def lidar_amounts(cf, ql, qi, p):
    """{'high', 'mid', 'low'}: the lidar-like cloud amounts of one time. In: cloud fraction,
    in-cloud liquid and ice paths (kg m-2) and pressure (Pa), level 0 the lowest."""
    cf, ql, qi, ph = cf[::-1], ql[::-1], qi[::-1], p[::-1] / 100
    if not ph[0].mean() < ph[-1].mean():
        raise ValueError("expected pressure to increase downward after flipping")
    tau = 1.5 * (ql / (1000 * 14e-6) + qi / (917 * 25e-6))
    opaque_cf = np.where(np.cumsum(tau, 0) > 3.0, cf, 0)

    def band(top, bottom, c):
        return max_random_cover(np.where((ph >= top) & (ph < bottom), c, 0))
    return {'high': band(0, 440, cf),
            'mid': band(440, 680, cf) * (1 - band(0, 440, opaque_cf)),
            'low': band(680, 2000, cf) * (1 - band(0, 680, opaque_cf))}


def area_mean(f, lat, mask=None):
    """cos(latitude)-weighted mean of `f` where it is finite, over `mask`."""
    ok = np.isfinite(f) if mask is None else mask & np.isfinite(f)
    ww = np.where(ok, np.cos(np.radians(lat)), 0)
    return float((ww * np.where(ok, f, 0)).sum() / ww.sum())


def amount_rmse(model, goccp, lat):
    """{band: RMSE_b} over cells 60S-60N."""
    return {b: area_mean((model[b] - goccp[b]) ** 2, lat, np.abs(lat) <= 60) ** 0.5 for b in model}


def score(rmse):
    """S, the RMS of the bands' RMSE."""
    return float(np.mean([r ** 2 for r in rmse.values()]) ** 0.5)


def condensate_path(nc, i, hybrid_a, hybrid_b):
    """Grid-mean LWP + IWP (kg m-2) of snapshot i. Interface pressure = hybrid_a + hybrid_b * ps."""
    def field(name):
        return np.asarray(nc[name][i], float)
    carried = 'cloud_liquid_water_mixing_ratio' in nc.variables
    p_int = hybrid_a[:, None, None] + hybrid_b[:, None, None] * field('surface_air_pressure')
    layer_mass = (p_int[:-1] - p_int[1:]) / t.amip_runs.GRAVITY
    return sum(t.amip_runs.grid_mean_condensate(
        field(f'mass_content_of_cloud_{c}_in_atmosphere_layer'), field('cloud_area_fraction_in_atmosphere_layer'),
        field(f'cloud_{c}_mixing_ratio') if carried else None, layer_mass).sum(0) for c in ('liquid_water', 'ice'))


def snapshot_diagnostics(path, d0, d1, lat, t0, hybrid_a, hybrid_b):
    """Lidar-like band amounts, UT supersaturation and the largest condensate path over the window."""
    bands = {k: [] for k in ['high', 'mid', 'low']}
    n_super = n_all = cond_max = 0.0
    saturation_params = t.amip_runs.SimCloud().params
    with netCDF4.Dataset(path) as nc:
        nc.set_auto_mask(False)
        days = np.asarray(nc['time'][:]) / 24.0 - t0
        idx = np.where((days >= d0) & (days < d1))[0]
        trop = np.abs(lat) < 30
        for i in idx:
            cf = np.asarray(nc['cloud_area_fraction_in_atmosphere_layer'][i], float)
            ql = np.asarray(nc['mass_content_of_cloud_liquid_water_in_atmosphere_layer'][i], float)
            qi = np.asarray(nc['mass_content_of_cloud_ice_in_atmosphere_layer'][i], float)
            p = np.asarray(nc['air_pressure'][i], float)
            T = np.asarray(nc['air_temperature'][i], float)
            q = np.asarray(nc['specific_humidity'][i], float)
            # G3 on the native (bottom-first) column
            rh = q / huang_q_sat(T, p, saturation_params)
            sel = (p < 440e2) & (p > 100e2) & trop[None]
            w = np.broadcast_to(np.cos(np.radians(lat))[None], T.shape)[sel]
            n_super += (w * (rh[sel] > 1.0)).sum()
            n_all += w.sum()
            cond_max = max(cond_max, float(condensate_path(nc, i, hybrid_a, hybrid_b).max()))
            for name, amount in lidar_amounts(cf, ql, qi, p).items():
                bands[name].append(amount)
    if len(idx) == 0:
        raise SystemExit(f"{path}: no snapshots between days {d0} and {d1}")
    return {k: np.mean(v, 0) for k, v in bands.items()}, n_super / n_all, cond_max, len(idx)


def screen_run(run, d0, d1, ceres_dir, goccp_dir):
    area = xr.open_dataset(os.path.join(run, 'amip_geography.nc'))['area_type'].values.astype(str)
    ls = xr.open_dataset(os.path.join(run, 'latest_state.nc'))
    lat, lon = ls['latitude'].values[-1], ls['longitude'].values[-1]
    hybrid_a, hybrid_b = (ls[f'atmosphere_hybrid_sigma_pressure_{c}_coordinate_on_interface_levels'].values[-1]
                          for c in 'ab')
    with netCDF4.Dataset(os.path.join(run, 'daily_means.nc')) as nc:
        nc.set_auto_mask(False)
        days = np.asarray(nc['time'][:], float)      # days since 2000-01-01, start of each day
        t0 = days[0]                                  # the run's first day; the window counts from it
        sel = (days - t0 >= d0) & (days - t0 < d1)
        v = {k: np.asarray(nc[k][sel], float).mean(0) for k in [
            'toa_sw_down', 'toa_sw_up', 'toa_sw_up_clear', 'toa_lw_up', 'toa_lw_up_clear',
            'surface_sw_down', 'surface_sw_up', 'surface_lw_down', 'surface_lw_up',
            'sensible_heat_flux', 'latent_heat_flux']}
    reached = int(days.max() - t0) + 1
    wm = month_weights(days[sel])
    ceres = load_ceres(ceres_dir, wm, lat, lon)
    goccp = load_goccp(goccp_dir, wm, lat, lon)
    lidar, supersat, cond_max, n_snap = snapshot_diagnostics(os.path.join(run, 'snapshots.nc'), d0, d1, lat, t0,
                                                             hybrid_a, hybrid_b)

    def gmean(f, mask=None):
        return area_mean(f, lat, mask)

    toa_net = v['toa_sw_down'] - v['toa_sw_up'] - v['toa_lw_up']
    sfc_net = (v['surface_sw_down'] - v['surface_sw_up'] + v['surface_lw_down'] - v['surface_lw_up']
               - v['sensible_heat_flux'] - v['latent_heat_flux'])
    sea45 = (np.abs(lat) <= 45) & (area == 'sea')
    band60 = np.abs(lat) <= 60
    model = lidar
    rmse = amount_rmse(model, goccp, lat)
    sw_cre = v['toa_sw_up_clear'] - v['toa_sw_up']
    lw_cre = v['toa_lw_up_clear'] - v['toa_lw_up']
    c_sw = ceres['toa_sw_clr'] - ceres['toa_sw_all']
    c_lw = ceres['toa_lw_clr'] - ceres['toa_lw_all']
    return {
        'run': run, 'window_days': [d0, d1], 'reached_day': reached, 'snapshots': n_snap,
        'condensate_path_max': cond_max, 'ut_supersaturated_share': float(supersat),
        'toa_minus_surface_net': gmean(toa_net - sfc_net),
        'rmse_60': rmse, 'score': score(rmse),
        'amounts_60': {b: [gmean(model[b], band60), gmean(goccp[b], band60)] for b in model},
        'cre_sea45': {'sw': [gmean(sw_cre, sea45), gmean(c_sw, sea45)],
                      'lw': [gmean(lw_cre, sea45), gmean(c_lw, sea45)],
                      'net': [gmean(sw_cre + lw_cre, sea45), gmean(c_sw + c_lw, sea45)]},
        'toa_net_global': [gmean(toa_net), gmean(ceres['toa_net_all'])],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('runs', nargs='+', help='run directories; the first is the control for G4')
    ap.add_argument('--ceres-dir', required=True)
    ap.add_argument('--goccp-dir', required=True)
    ap.add_argument('--days', nargs=2, type=int, default=[30, 90], metavar=('D0', 'D1'))
    ap.add_argument('--json', help='write the results here')
    args = ap.parse_args()
    d0, d1 = args.days
    results = [screen_run(r, d0, d1, args.ceres_dir, args.goccp_dir) for r in args.runs]
    control = results[0]['toa_minus_surface_net']
    for r in results:
        r['gates'] = {
            'G1_reached': bool(r['reached_day'] >= d1),
            'G2_condensate': bool(r['condensate_path_max'] < 2.0),
            'G3_ut_supersaturation': bool(r['ut_supersaturated_share'] < 0.10),
            'G4_energy': bool(abs(r['toa_minus_surface_net'] - control) < 1.0),
        }
        r['passes'] = all(r['gates'].values())
    print(f"days {d0}-{d1}; model | obs. Score S = RMS of the high/mid/low RMSE vs GOCCP, 60S-60N (lower is better)")
    for r in sorted(results, key=lambda r: (not r['passes'], r['score'])):
        g = ' '.join(f"{k.split('_')[0]}{'ok' if ok else 'FAIL'}" for k, ok in r['gates'].items())
        print(f"\n{os.path.basename(os.path.normpath(r['run']))}: S = {r['score']:.3f}  [{g}]")
        print(f"  RMSE high {r['rmse_60']['high']:.3f}  mid {r['rmse_60']['mid']:.3f}  low {r['rmse_60']['low']:.3f}")
        print('  amounts 60S-60N ' + '  '.join(f"{b} {m:.2f}|{o:.2f}" for b, (m, o) in r['amounts_60'].items()))
        print(f"  max grid-mean LWP+IWP {r['condensate_path_max']:.2f} kg m-2   UT supersaturated {100 * r['ut_supersaturated_share']:.1f} %   "
              f"TOA - surface net {r['toa_minus_surface_net']:+.2f} W m-2 (control {control:+.2f})")
        c = r['cre_sea45']
        print(f"  CRE sea 45S-45N (info, tuned later): SW {c['sw'][0]:.1f}|{c['sw'][1]:.1f}  "
              f"LW {c['lw'][0]:.1f}|{c['lw'][1]:.1f}  net {c['net'][0]:.1f}|{c['net'][1]:.1f}   "
              f"global TOA net {r['toa_net_global'][0]:.1f}|{r['toa_net_global'][1]:.1f}")
    if args.json:
        with open(args.json, 'w') as f:
            json.dump(results, f, indent=1)


if __name__ == '__main__':
    main()
