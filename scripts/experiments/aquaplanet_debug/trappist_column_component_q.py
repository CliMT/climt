"""Per-component specific-humidity tendency in the two lowest levels, step by step,
on the TRAPPIST-1e column (dt = 15 min) in the steps before its q goes negative.

Each physics component inside the AdamsBashforth composite is wrapped by a proxy
that records its q tendency (kg/kg per step) at levels 0 and 1.
"""
import sys
from datetime import timedelta
from pathlib import Path
import numpy as np
from sympl import AdamsBashforth, ImplicitTendencyComponent
REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from climt import get_grid
from examples.aquaplanet.planets import activate, make_physics, make_surface, make_state, radiative_methane

order = int(sys.argv[1]) if len(sys.argv) > 1 else 3
stop_day = int(sys.argv[2]) if len(sys.argv) > 2 else 32
p = activate("trappist1e")
physics = make_physics(p)
surface = make_surface(p)
grid = get_grid(nx=1, ny=1, nz=25, p_surf_in_Pa=p.surface_pressure)
stepper = AdamsBashforth(*physics, order=order)
dt = timedelta(minutes=15)
record = {}

class Proxy:
    def __init__(self, comp, name):
        self._c, self._name = comp, name
    def __getattr__(self, a):
        return getattr(self._c, a)
    def __call__(self, state, timestep=None):
        implicit = isinstance(self._c, ImplicitTendencyComponent)
        out = self._c(state, timestep) if implicit else self._c(state)
        tend = out[0]
        if "specific_humidity" in tend:
            record[self._name] = np.squeeze(np.asarray(tend["specific_humidity"].values))[:2] * dt.total_seconds()
        return out

names = ["SW", "LW", "Huang", "Emanuel", "SimCloud", "SBL"]
comps = stepper.prognostic.component_list
stepper.prognostic.component_list = [Proxy(c, n) for c, n in zip(comps, names)]
state = make_state(p, grid, physics, surface)
state.update(surface.prime(state, recompute=True))
spd = 96
for day in range(stop_day):
    for step in range(spd):
        record.clear()
        radiative_methane(state)
        diag, new = stepper(state, dt)
        state.update(new); state.update(diag)
        state["time"] += dt
        state.update(surface(state))
        q = state["specific_humidity"].values[:2, 0, 0]
        late = day == stop_day - 1 and step >= 56
        if late or q.min() < 0:
            row = "  ".join(f"{n}:{record[n][0]*1e3:+.3f}/{record[n][1]*1e3:+.3f}" for n in names if n in record)
            print(f"d{day+1} s{step+1} q0/q1={q[0]*1e3:.3f}/{q[1]*1e3:.3f} g/kg | dq per step (g/kg) {row}")
        if q.min() < 0:
            sys.exit(0)
    if day % 5 == 0:
        print(f"day {day+1} ok", flush=True)
print("no negative q")
