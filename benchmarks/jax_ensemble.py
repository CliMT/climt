"""Cost of a member of a JAX GCM ensemble (``ensemble_run_function``).

For the Earth aquaplanet of ``examples/aquaplanet`` with CORK radiation (79 x 40, 25
levels) and each batch size, with SPPT on, and for a batch of 1 also with SPPT off:

- seconds of the first call, and of compiling (the first call less a later one);
- ms per member and step, from the later call;
- simulated years per day of wall time, all members together;
- peak memory of the process, compilation included;
- size of one member's checkpoint.

Each case runs in a process of its own, one after the other, so that the peak
memory is that case's. Writes ``benchmarks/results/jax_ensemble.json``, after every
case. Other work on the machine slows it down: run it on an idle one.

Usage:
    python benchmarks/jax_ensemble.py [--batches 1 2 4 8] [--steps 48] [--dt 30] [--out PATH]
"""

import argparse
from datetime import timedelta
import importlib.metadata
import json
import os
import pickle
import platform
import resource
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(HERE)
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

OUT = os.path.join(HERE, "results", "jax_ensemble.json")
SECONDS_PER_YEAR = 365.25 * 86400.0


def _peak_memory_bytes():
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else 1024 * peak


def measure(batch, sppt, steps, dt_minutes, ny, nz):
    """One case, in this process; the first call is not in the speed."""
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    from climt import SPPT, get_grid
    from climt.io import BoxMean, Every, Mean, Output, OutputPlan
    from examples.aquaplanet.planets import activate, make_physics, make_surface
    from examples.aquaplanet.run import _make_jax_model

    dt = timedelta(minutes=dt_minutes)
    planet = activate("earth", radiation="cork")
    grid = get_grid(nx=2 * ny - 1, ny=ny, nz=nz, p_surf_in_Pa=planet.surface_pressure)
    _, model = _make_jax_model(
        "gcm", planet, grid, make_physics(planet, radiation="cork"), make_surface(planet), dt,
        stochastic=SPPT() if sppt else None)

    members = [model.reseed(model.carry, seed) if sppt else model.carry for seed in range(batch)]

    def stack(trees):
        return jax.tree_util.tree_map(lambda *leaves: jnp.stack(leaves), *trees)

    carries = {**stack(members), "step_index": model.carry["step_index"]}
    states = stack([model.state] * batch)
    advance = model.ensemble_run_function(steps, OutputPlan(None, [
        Output("heat", ["air_temperature_at_2m"],
               [BoxMean(lat=(40, 50), lon=(0, 15)), Mean(Every(seconds=steps * dt.total_seconds()))]),
    ]))

    seconds = []
    for _ in range(2):
        start = time.perf_counter()
        states, carries, emitted = jax.block_until_ready(advance(states, model.params, carries))
        seconds.append(time.perf_counter() - start)
        if not jnp.all(jnp.isfinite(emitted["heat"]["air_temperature_at_2m"])):
            raise FloatingPointError("the run went non-finite")
    first, run = seconds
    return {
        "batch": batch,
        "sppt": sppt,
        "first_call_s": first,
        "compile_s": first - run,
        "run_s": run,
        "ms_per_member_step": 1e3 * run / (batch * steps),
        "simulated_years_per_day": (
            batch * steps * dt.total_seconds() / SECONDS_PER_YEAR / (run / 86400.0)),
        "peak_memory_bytes": _peak_memory_bytes(),
        "checkpoint_bytes": len(pickle.dumps(model.checkpoint(), pickle.HIGHEST_PROTOCOL)),
    }


def _commit():
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short=8", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--batches", type=int, nargs="+", default=[1, 2, 4, 8])
    parser.add_argument("--steps", type=int, default=48, help="per call")
    parser.add_argument("--dt", type=float, default=30.0, help="time step, minutes")
    parser.add_argument("--ny", type=int, default=40, help="latitudes; 2 ny - 1 longitudes")
    parser.add_argument("--nz", type=int, default=25)
    parser.add_argument("--out", default=OUT)
    parser.add_argument("--case", nargs=2, metavar=("BATCH", "SPPT"), help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    grid = (args.steps, args.dt, args.ny, args.nz)
    if args.case:
        print(json.dumps(measure(int(args.case[0]), args.case[1] == "on", *grid)))
        return

    record = {
        "machine": f"{platform.system()} {platform.machine()} ({os.cpu_count()} cores)",
        "python": platform.python_version(),
        **{name: importlib.metadata.version(name) for name in ("jax", "jaxlib")},
        "commit": _commit(),
        "grid": [2 * args.ny - 1, args.ny, args.nz],
        "timestep_minutes": args.dt,
        "steps": args.steps,
        "results": [],
    }
    cases = [(batch, sppt) for batch in args.batches
             for sppt in (("on", "off") if batch == 1 else ("on",))]
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    for batch, sppt in cases:
        output = subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--case", str(batch), sppt,
             "--steps", str(args.steps), "--dt", str(args.dt), "--ny", str(args.ny),
             "--nz", str(args.nz)],
            check=True, stdout=subprocess.PIPE, text=True).stdout
        case = json.loads(output.splitlines()[-1])
        record["results"].append(case)
        with open(args.out, "w") as f:
            json.dump(record, f, indent=2)
            f.write("\n")
        print("batch {batch}, SPPT {on}: {ms_per_member_step:.1f} ms per member and step, "
              "{simulated_years_per_day:.1f} years/day, compile {compile_s:.0f} s, peak "
              "{peak:.2f} GB, checkpoint {size:.1f} MB".format(
                  on=sppt, peak=case["peak_memory_bytes"] / 1e9,
                  size=case["checkpoint_bytes"] / 1e6, **case), flush=True)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
