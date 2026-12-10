"""Atmosphere at rest over the real topography, dynamical core only (after
DCMIP 2012 test 2-0, Jablonowski et al.): how much wind does the GFS dycore
make by itself over steep mountains?

    python rest_test.py                        # T42, 10 days, real / smoothed / flat topography
    python rest_test.py --days 2 --nx 32 --ny 16 --topographies real flat   # quick check

No physics, no moisture, no forcing. The initial state is an exact steady
state of the continuous equations: u = v = 0 and a temperature that depends
on pressure only (300 K at 1000 hPa falling at 6.5 K/km up to a 216.65 K
isothermal stratosphere), with surface pressure in hydrostatic balance with
the surface height. Pressure surfaces are flat, so the true pressure-gradient
force is zero everywhere. On the terrain-following model levels it is the
small difference of two large terms, and any wind that grows is numerical
error (that, plus the dycore's horizontal diffusion of T along model levels
over the mountains). The flat run is the control: it must stay at rest, and
whatever it shows is the floor.

Same dycore settings as test_runs.py (28 levels, 10-minute step, 5 damped top
levels, global-mean surface pressure fixed at climt's reference_air_pressure,
set here to the initial state's). Writes rest_test_output/ with per-run time
series (rest_<topography>.npz) and rest_test.png.
"""
import test_runs as tr   # first: sets the thread defaults before numpy loads
import argparse
import os
import time as walltime

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sympl import set_constant, get_constant
from climt import LandMask, get_grid, get_default_state
from gfs_dynamical_core import GFSDynamicalCore

T0, LAPSE, T_STRAT, P0 = 300.0, 0.0065, 216.65, 100000.0
TIBET = ((27, 40), (75, 105))          # lat, lon box for the near-surface numbers
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'rest_test_output')

parser = argparse.ArgumentParser()
parser.add_argument('--days', type=float, default=10)
parser.add_argument('--nx', type=int, default=128)
parser.add_argument('--ny', type=int, default=64)
parser.add_argument('--topographies', nargs='+', default=['real', 'smoothed', 'flat'],
                    choices=['real', 'smoothed', 'flat'])
args = parser.parse_args()
os.makedirs(OUT, exist_ok=True)
RD = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
G = get_constant('gravitational_acceleration', 'm s^-2')
KAPPA = RD / get_constant('heat_capacity_of_dry_air_at_constant_pressure', 'J kg^-1 K^-1')
P_TROP = P0 * (T_STRAT / T0) ** (G / (RD * LAPSE))


def temperature(p):
    return np.where(p > P_TROP, T0 * (p / P0) ** (RD * LAPSE / G), T_STRAT)


def surface_pressure(phi):
    """Hydrostatic for the profile above; all surface heights are in the troposphere."""
    return P0 * (1.0 - LAPSE * phi / G / T0) ** (G / (RD * LAPSE))


def rest_state(dycore, topography, ny, nx):
    state = get_default_state([dycore], grid_state=get_grid(nx=nx, ny=ny))
    state.update(LandMask()(state))
    phi = state['surface_geopotential'].values
    if topography == 'flat':
        phi[:] = 0.0
    elif topography == 'smoothed':
        phi[:] = tr.smooth_topography(phi.reshape(ny, nx)).reshape(phi.shape)
    ps = surface_pressure(phi)
    a = state['atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels'].values
    b = state['atmosphere_hybrid_sigma_pressure_b_coordinate_on_interface_levels'].values
    shape = (-1,) + (1,) * ps.ndim
    p_int = a.reshape(shape) + b.reshape(shape) * (ps - a[-1])
    lo, hi = p_int[:-1], p_int[1:]
    p = ((lo ** (KAPPA + 1) - hi ** (KAPPA + 1)) / ((KAPPA + 1) * (lo - hi))) ** (1 / KAPPA)
    state['surface_air_pressure'].values[:] = ps
    state['air_pressure_on_interface_levels'].values[:] = p_int
    state['air_pressure'].values[:] = p
    state['air_temperature'].values[:] = temperature(p)
    state['eastward_wind'].values[:] = 0.0
    state['northward_wind'].values[:] = 0.0
    state['specific_humidity'].values[:] = 0.0
    return state, phi.reshape(ny, nx) / G


def run(topography):
    ny, nx = args.ny, args.nx
    lat = np.asarray(get_grid(nx=nx, ny=ny)['latitude'].values)[:, 0]
    lon = np.arange(nx) * 360.0 / nx
    box = ((lat[:, None] >= TIBET[0][0]) & (lat[:, None] <= TIBET[0][1])
           & (lon[None] >= TIBET[1][0]) & (lon[None] <= TIBET[1][1]))
    # reference pressure has to be set before the dycore is built; the grid's
    # topography doesn't depend on it, so build once to get the state, then again
    set_constant('reference_air_pressure', value=101320.0, units='Pa')
    state, height = rest_state(GFSDynamicalCore([], number_of_damped_levels=5), topography, ny, nx)
    w = np.cos(np.deg2rad(lat))[:, None] * np.ones(nx)
    ps0 = state['surface_air_pressure'].values.reshape(ny, nx)
    set_constant('reference_air_pressure', value=float(np.sum(ps0 * w) / w.sum()), units='Pa')
    dycore = GFSDynamicalCore([], number_of_damped_levels=5)
    state, height = rest_state(dycore, topography, ny, nx)
    print(f"{topography}: max height {height.max():.0f} m, global-mean ps {np.sum(ps0 * w) / w.sum() / 100:.1f} hPa",
          flush=True)

    steps = int(round(args.days * tr.STEPS_PER_DAY))
    every = tr.STEPS_PER_DAY // 4                               # 6-hourly records
    rec = {k: [] for k in ('day', 'max_any', 'max_sfc', 'rms', 'tibet_mean', 'tibet_max')}
    last_day = np.zeros((ny, nx))
    n_last = 0
    t0 = walltime.time()
    for i in range(1, steps + 1):
        diag, state = dycore(state, tr.MODEL_TIME_STEP)
        state['time'] += tr.MODEL_TIME_STEP
        u = state['eastward_wind'].values
        v = state['northward_wind'].values
        speed = np.hypot(u, v)
        sfc = speed[0].reshape(ny, nx)
        if not np.isfinite(speed).all():
            raise RuntimeError(f'{topography}: non-finite wind at step {i}')
        if i > steps - tr.STEPS_PER_DAY:
            last_day += sfc
            n_last += 1
        if i % every == 0:
            rec['day'].append(i / tr.STEPS_PER_DAY)
            rec['max_any'].append(speed.max())
            rec['max_sfc'].append(sfc.max())
            rec['rms'].append(np.sqrt(np.sum(speed ** 2 * w.reshape((1,) + speed.shape[1:])) / (w.sum() * len(speed))))
            rec['tibet_mean'].append(sfc[box].mean())
            rec['tibet_max'].append(sfc[box].max())
        if i % tr.STEPS_PER_DAY == 0:
            print(f"  day {i // tr.STEPS_PER_DAY:3d}: max wind {rec['max_any'][-1]:.2f} m/s, lowest level "
                  f"{rec['max_sfc'][-1]:.2f}, Tibet lowest level mean {rec['tibet_mean'][-1]:.2f} "
                  f"max {rec['tibet_max'][-1]:.2f}  ({walltime.time() - t0:.0f}s)", flush=True)
    out = {k: np.array(v) for k, v in rec.items()}
    out.update(lat=lat, lon=lon, height=height, last_day_sfc=last_day / max(n_last, 1),
               zonal_max=speed.reshape((-1, ny, nx)).max(axis=-1),
               p_zonal=state['air_pressure'].values.reshape((-1, ny, nx)).mean(axis=-1) / 100.0)
    np.savez(os.path.join(OUT, f'rest_{topography}.npz'), **out)
    return out


results = {t: run(t) for t in args.topographies}

colors = {'real': '#cf222e', 'smoothed': '#0969da', 'flat': '#57606a'}
fig = plt.figure(figsize=(17, 9.5), layout='constrained')
gs = fig.add_gridspec(2, 3)
for c, (key, title) in enumerate((('max_any', 'Max wind speed, any level'),
                                   ('max_sfc', 'Max wind speed, lowest level'),
                                   ('tibet_mean', 'Tibet box, lowest level: mean (solid), max (dashed)'))):
    a = fig.add_subplot(gs[0, c])
    for t, r in results.items():
        a.plot(r['day'], r[key], color=colors[t], lw=1.8, label=t)
        if key == 'tibet_mean':
            a.plot(r['day'], r['tibet_max'], color=colors[t], lw=1.2, ls='--')
    a.set_title(title)
    a.set_xlabel('Day')
    a.set_ylabel('m s$^{-1}$')
    a.grid(alpha=0.3)
    a.legend(frameon=False)
maps = [t for t in ('real', 'smoothed') if t in results]
for c, t in enumerate(maps):
    r = results[t]
    a = fig.add_subplot(gs[1, c])
    lon = np.where(r['lon'] > 180, r['lon'] - 360, r['lon'])
    order = np.argsort(lon)
    cs = a.contourf(lon[order], r['lat'], r['last_day_sfc'][:, order], levels=np.arange(0, 6.1, 0.5),
                    cmap='viridis', extend='max')
    a.contour(lon[order], r['lat'], r['height'][:, order], levels=[1000, 3000], colors='white', linewidths=0.6)
    a.set_title(f'{t}: lowest-level wind speed, last-day mean\n(white: 1 and 3 km height)')
    a.set_xlim(-180, 180)
    a.set_ylim(-90, 90)
    cb = fig.colorbar(cs, ax=a, shrink=0.9)
    cb.set_label('m s$^{-1}$')
    cb.outline.set_visible(False)
if 'real' in results:
    r = results['real']
    a = fig.add_subplot(gs[1, len(maps)])
    X = np.broadcast_to(r['lat'], r['zonal_max'].shape)
    cs = a.contourf(X, r['p_zonal'], r['zonal_max'], levels=np.arange(0, 6.1, 0.5), cmap='viridis', extend='max')
    a.set_yscale('log')
    a.set_ylim(1000, 10)
    a.set_yticks([1000, 700, 500, 300, 200, 100, 50, 20, 10])
    a.set_yticklabels(['1000', '700', '500', '300', '200', '100', '50', '20', '10'])
    a.minorticks_off()
    a.set_xlabel('Latitude (°N)')
    a.set_ylabel('Pressure (hPa)')
    a.set_title('real: max wind speed around each latitude circle, end of run')
    cb = fig.colorbar(cs, ax=a, shrink=0.9)
    cb.set_label('m s$^{-1}$')
    cb.outline.set_visible(False)
fig.suptitle(f'Atmosphere at rest, GFS dycore only, {args.nx}x{args.ny}, {args.days:g} days '
             '(any wind is numerical error)', x=0.01, ha='left', fontweight='bold')
path = os.path.join(OUT, 'rest_test.png')
fig.savefig(path, dpi=130)
print('wrote', path)
