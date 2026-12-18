"""Re-run the steps before a crash from <run>/latest_state.nc and print, for
one column, what each physics component did to temperature and humidity in
the bottom levels at every step, plus the dynamics (the rest of the change).
Writes nothing into the run folder.

    python diagnose_crash.py <run folder> --radiation grey
    python diagnose_crash.py <run folder> --radiation grey --min-convecting-layer 1   # the old convection setting

The column defaults to the coldest cell in crash_dump.nc's error message.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import amip_runs as tr  # first: sets the thread defaults before numpy loads

import argparse
import json
import re

import numpy as np
import xarray as xr
from sympl import set_constant

parser = argparse.ArgumentParser()
parser.add_argument('run')
parser.add_argument('--radiation', choices=['rrtmg', 'grey'], default='rrtmg', help="as the run used")
parser.add_argument('--clouds', choices=tr.CLOUD_SCHEMES, default='simcloud', help="as the run used")
parser.add_argument('--condensation', choices=['bolton', 'huang'], default=None, help="as the run used (--clouds simcloud)")
parser.add_argument('--steps', type=int, default=300, help="stop after this many steps if nothing breaks")
parser.add_argument('--col', type=int, nargs=2, metavar=('LAT_INDEX', 'LON_INDEX'))
parser.add_argument('--levels', type=int, default=3, help="bottom levels to print")
parser.add_argument('--min-convecting-layer', type=int, default=tr.CONVECTION_MIN_LAYER,
                    help="lowest level Emanuel convection starts from (1 = the old setting)")
args = parser.parse_args()

tr.set_output_directory(os.path.abspath(args.run))
if args.col:
    J, I = args.col
else:
    error = xr.open_dataset(tr.CRASH_PATH).attrs['error']
    J, I = (int(x) for x in re.findall(r'np\.int64\((\d+)\)', error)[1:3])
state, day = tr.load_checkpoint(tr.newest_saved_state())
ny, nx = state['air_temperature'].shape[-2:]
set_constant('stellar_irradiance', value=tr.SOLAR_CONSTANT, units='W m^-2')
# keep the saved run's atmospheric mass, as a restart does (the dycore rescales to this)
weights = np.cos(np.radians(state['latitude'].values))
set_constant('reference_air_pressure', units='Pa',
             value=float((state['surface_air_pressure'].values * weights).sum() / weights.sum()))
tr.register_cloud_tracers(args.clouds)
dycore, boundary = tr.build_components(nx, ny, args.radiation, args.condensation, args.min_convecting_layer,
                                       tr.DAMPED_LEVELS, tr.DAMPING_DAYS, clouds=args.clouds)
with open(os.path.join(args.run, 'run_config.json')) as f:      # the run's ocean, saved by tr.run
    config = json.load(f)
surface = tr.build_surface(tr.build_ocean(config['ocean'], tr.SST_PATH, config['heat_convergence']), args.radiation)
if tr.fields_from_old_coupling(state, surface):
    raise SystemExit(f"{args.run} was saved before one CoupledSurface owned every surface type")
state.update(surface.prime(state))
dt = tr.MODEL_TIME_STEP.total_seconds()
L = args.levels
print(f"{args.run}: from day {day} ({state['time']}), column lat index {J}, lon index {I}, "
      f"min_convecting_layer={args.min_convecting_layer}")

# record what each tendency component returns, by name
RECORD = {}


def instrument(component):
    cls = type(component)
    if getattr(cls, '_recorded', False):
        return
    original = cls.__call__

    def call(self, state, *a, **k):
        out = original(self, state, *a, **k)
        name = type(self._implicit).__name__ if hasattr(self, '_implicit') else type(self).__name__
        tendencies = out[0]
        RECORD[name] = {}
        for var, units in (('air_temperature', 'K s^-1'), ('specific_humidity', 'kg/kg s^-1')):
            if var in tendencies and hasattr(tendencies[var], 'to_units'):
                x = tendencies[var].to_units(units).transpose(*state[var].dims).values
                RECORD[name][var] = np.asarray(x)[:L, J, I] * dt
        return out
    cls.__call__ = call
    cls._recorded = True


for component in dycore._tendency_component.component_list:
    instrument(component)


def column(st, var, scale=1.0):
    return np.asarray(st[var].values)[:L, J, I] * scale


fmt = lambda a: " ".join(f"{x:8.2f}" for x in a)
for step in range(1, args.steps + 1):
    before_T, before_q = column(state, 'air_temperature'), column(state, 'specific_humidity', 1e3)
    lh = float(np.asarray(state['surface_upward_latent_heat_flux'].values)[J, I])    # applied in this step
    RECORD.clear()
    state = tr.advance_one_step(state, dycore, boundary, surface)
    dT = column(state, 'air_temperature') - before_T
    dq = column(state, 'specific_humidity', 1e3) - before_q
    phys_T = sum((r['air_temperature'] for r in RECORD.values() if 'air_temperature' in r), np.zeros(L))
    phys_q = sum((r['specific_humidity'] * 1e3 for r in RECORD.values() if 'specific_humidity' in r), np.zeros(L))
    if step == 1:
        print("recording T/q tendencies from:", ", ".join(RECORD))
    print(f"\nstep {step} ({state['time']})  LH {lh:.0f} W/m2   levels 0..{L - 1}")
    print(f"  {'T before':24s} {fmt(before_T)}   q before (g/kg) {fmt(before_q)}")
    for name, r in RECORD.items():
        if any(np.abs(v).max() > 1e-6 for v in r.values()):
            print(f"  {name:24s} " + (fmt(r['air_temperature']) if 'air_temperature' in r else ' ' * (9 * L - 1))
                  + "   " + (fmt(r['specific_humidity'] * 1e3) if 'specific_humidity' in r else ''))
    print(f"  {'dynamics + clipping':24s} {fmt(dT - phys_T)}   {' ' * 16}{fmt(dq - phys_q)}")
    print(f"  {'total change':24s} {fmt(dT)}   {' ' * 16}{fmt(dq)}")
    try:
        tr.check_sane(state, day + (step - 1) // tr.STEPS_PER_DAY + 1)
    except RuntimeError as error:
        print(f"\nCRASHED at step {step}: {error}")
        break
else:
    print(f"\nno crash in {args.steps} steps ({args.steps / tr.STEPS_PER_DAY:.1f} days)")
