"""Find where and when TRAPPIST-1e's column (dt = 15 min) drives specific humidity negative.

Runs the suite's column exactly as examples/aquaplanet/run.py does and logs, each day,
the minimum q and its level; on the first negative q it saves the state history to
debug_data/aquaplanet/debug/ and stops.
"""
import sys, pickle, os
from collections import deque
from datetime import timedelta
from pathlib import Path
import numpy as np
from sympl import AdamsBashforth
REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from climt import get_grid
from examples.aquaplanet.planets import activate, make_physics, make_surface, make_state, radiative_methane

planet = sys.argv[1] if len(sys.argv) > 1 else "trappist1e"
dt_min = float(sys.argv[2]) if len(sys.argv) > 2 else 15.0
days = int(sys.argv[3]) if len(sys.argv) > 3 else 60
p = activate(planet)
physics = make_physics(p)
surface = make_surface(p)
grid = get_grid(nx=1, ny=1, nz=25, p_surf_in_Pa=p.surface_pressure)
stepper = AdamsBashforth(*physics)
state = make_state(p, grid, physics, surface)
state.update(surface.prime(state, recompute=True))
dt = timedelta(minutes=dt_min)
spd = int(timedelta(days=1) // dt)
hist = deque(maxlen=8)
keys = ["air_temperature", "specific_humidity", "air_pressure", "surface_temperature",
        "surface_specific_humidity", "surface_upward_latent_heat_flux",
        "surface_upward_sensible_heat_flux", "eastward_wind", "northward_wind"]
for day in range(days):
    qmin_day = np.inf
    for step in range(spd):
        hist.append({k: np.array(state[k].values, copy=True) for k in keys if k in state})
        radiative_methane(state)
        diag, new = stepper(state, dt)
        state.update(new); state.update(diag)
        state["time"] += dt
        state.update(surface(state))
        q = state["specific_humidity"].values[:, 0, 0]
        qmin_day = min(qmin_day, q.min())
        if q.min() < 0 or not np.all(np.isfinite(q)):
            k = int(np.nanargmin(q))
            print(f"NEGATIVE q day {day+1} step {step+1}: q[{k}]={q[k]:.3e} at "
                  f"p={state['air_pressure'].values[k,0,0]/100:.1f} hPa")
            out = REPO.parent.parent / "debug_data/aquaplanet/debug" if REPO.parent.name == ".worktrees" else REPO / "debug_data/aquaplanet/debug"
            os.makedirs(out, exist_ok=True)
            with open(out / f"{planet}_dt{int(dt_min)}_negq.pkl", "wb") as f:
                pickle.dump({"hist": list(hist), "after": {k: np.array(state[k].values) for k in keys if k in state},
                             "diag": {k: np.array(v.values) for k, v in diag.items() if hasattr(v, "values")}}, f)
            sys.exit(0)
    print(f"day {day+1}: qmin={qmin_day:.3e} Ts={state['surface_temperature'].values.mean():.2f}", flush=True)
