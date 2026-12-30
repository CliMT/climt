"""Benchmark JAX column model build, execution, and 5-day gradient costs.

Measures, for each planet (Earth, TRAPPIST-1e, Titan) using the wrapped demo
column with CORK radiation, Huang condensation, Emanuel convection, SimCloud,
StableBoundaryLayer, and a 1-hour CodronOcean surface (dt = 10 min):

- compile and run seconds of a 1-step forward ``run_function`` call;
- compile and run seconds of a 144-step (1-day) forward ``run_function`` call;
- compile and run seconds of one 720-step (5-day) ``jax.grad`` call;
- steady-state ms/step of JAX vs numba ``build_column_model``.

Writes ``benchmarks/results/jax_column_build.json``.

Usage:
    python benchmarks/jax_column_build.py [--planets earth,trappist1e,titan] [--out PATH]
"""

import argparse
from datetime import datetime, timedelta
import importlib.metadata
import json
import os
import platform
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(HERE)
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

import jax  # noqa: E402

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402
import numba  # noqa: E402
import numpy as np  # noqa: E402
import sympl  # noqa: E402

import climt  # noqa: E402
from climt import CoupledSurface, Surface  # noqa: E402
from tests.column_demo_cases import demo_components, demo_state  # noqa: E402
from tests.jax_cases import PLANETS, planet as planet_context  # noqa: E402

OUT = os.path.join(HERE, "results", "jax_column_build.json")

_FLOOR = {
    "earth": 271.2,
    "trappist1e": 271.2,
    "titan": 90.0,
}

TIMESTEP = timedelta(minutes=10)
FORWARD_STEPS = 144
GRADIENT_STEPS = 720
OUTPUT_EVERY = 6
NUMBA_WARMUP_STEPS = 12
NUMBA_RUN_STEPS = 144


def _slab_ocean(planet):
    return climt.CodronOcean(
        ekman=False,
        gent_mcwilliams=False,
        diffusion=False,
        convective_adjustment=False,
        minimum_temperature=_FLOOR[planet],
    )


def _ocean_state(planet, components):
    state = demo_state(planet, components)
    state["time"] = datetime(2000, 1, 1, 0, 0)
    ts = float(np.asarray(state["surface_temperature"].values).item())
    backend = sympl.get_backend()
    state["deep_ocean_temperature"] = backend.create_quantity(
        np.full((1, 1), ts - 5.0, dtype=np.float64),
        name="deep_ocean_temperature",
        units="degK",
        dims=("lat", "lon"),
    )
    return state


def _make_surface(planet):
    return CoupledSurface([
        Surface(_slab_ocean(planet), where="sea", fluxes="state", interval=timedelta(hours=1)),
    ])


def _commit():
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"], cwd=HERE, text=True
        ).strip()
    except Exception:
        return None


def _time_call(fn, *args):
    start = time.perf_counter()
    out = fn(*args)
    jax.block_until_ready(out)
    return time.perf_counter() - start, out


def _bench_planet(planet, forward_steps, gradient_steps, output_every, numba_warmup, numba_steps):
    sympl.set_backend(sympl.DataArrayBackend())
    with planet_context(planet):
        jax_components = demo_components(planet, cork=True)
        jax_state = _ocean_state(planet, jax_components)
        jax_model = climt.build_column_model(
            jax_state,
            timestep=TIMESTEP,
            surface=_make_surface(planet),
            backend="jax",
            **jax_components,
        )
        carry0 = jax_model.initial_carry()

        f1 = jax_model.run_function(1, outputs=["surface_temperature"], output_every=1)
        f1_first_s, _ = _time_call(f1, jax_model.state, jax_model.params, carry0)
        f1_run_s, _ = _time_call(f1, jax_model.state, jax_model.params, carry0)
        f1_compile_s = max(0.0, f1_first_s - f1_run_s)

        f144 = jax_model.run_function(
            forward_steps, outputs=["surface_temperature"], output_every=output_every
        )
        f144_first_s, _ = _time_call(f144, jax_model.state, jax_model.params, carry0)
        f144_run_s, _ = _time_call(f144, jax_model.state, jax_model.params, carry0)
        f144_compile_s = max(0.0, f144_first_s - f144_run_s)
        jax_ms_per_step = 1e3 * f144_run_s / forward_steps

        f720 = jax_model.run_function(
            gradient_steps, outputs=["surface_temperature"], output_every=output_every
        )

        def loss(params):
            _, _, rec = f720(jax_model.state, params, carry0)
            return jnp.mean(rec["surface_temperature"])

        grad_fn = jax.jit(jax.grad(loss))
        grad_first_s, _ = _time_call(grad_fn, jax_model.params)
        grad_run_s, _ = _time_call(grad_fn, jax_model.params)
        grad_compile_s = max(0.0, grad_first_s - grad_run_s)

        numba_components = demo_components(planet, cork=True)
        numba_state = _ocean_state(planet, numba_components)
        numba_model = climt.build_column_model(
            numba_state,
            timestep=TIMESTEP,
            surface=_make_surface(planet),
            backend="numba",
            threads=1,
            **numba_components,
        )
        numba_model.run(
            numba_warmup, outputs=["surface_temperature"], output_every=output_every
        )
        start = time.perf_counter()
        numba_model.run(
            numba_steps, outputs=["surface_temperature"], output_every=output_every
        )
        numba_elapsed_s = time.perf_counter() - start
        numba_ms_per_step = 1e3 * numba_elapsed_s / numba_steps

    row = {
        "planet": planet,
        "forward_1step_first_call_s": f1_first_s,
        "forward_1step_compile_s": f1_compile_s,
        "forward_1step_run_s": f1_run_s,
        "forward_144_first_call_s": f144_first_s,
        "forward_144_compile_s": f144_compile_s,
        "forward_144_run_s": f144_run_s,
        "grad_720_first_call_s": grad_first_s,
        "grad_720_compile_s": grad_compile_s,
        "grad_720_run_s": grad_run_s,
        "jax_ms_per_step": jax_ms_per_step,
        "numba_ms_per_step": numba_ms_per_step,
    }
    print(
        "{planet:11s} "
        "f1_compile={forward_1step_compile_s:6.2f}s "
        "f144_compile={forward_144_compile_s:6.2f}s "
        "grad720_compile={grad_720_compile_s:6.2f}s "
        "grad720_run={grad_720_run_s:6.3f}s "
        "jax={jax_ms_per_step:7.3f} ms/step "
        "numba={numba_ms_per_step:7.3f} ms/step".format(**row),
        flush=True,
    )
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--planets", default=",".join(PLANETS))
    parser.add_argument("--forward-steps", type=int, default=FORWARD_STEPS)
    parser.add_argument("--gradient-steps", type=int, default=GRADIENT_STEPS)
    parser.add_argument("--output-every", type=int, default=OUTPUT_EVERY)
    parser.add_argument("--numba-warmup", type=int, default=NUMBA_WARMUP_STEPS)
    parser.add_argument("--numba-steps", type=int, default=NUMBA_RUN_STEPS)
    parser.add_argument("--out", default=OUT)
    args = parser.parse_args()

    planets = [p.strip() for p in args.planets.split(",") if p.strip()]
    results = [
        _bench_planet(
            planet,
            args.forward_steps,
            args.gradient_steps,
            args.output_every,
            args.numba_warmup,
            args.numba_steps,
        )
        for planet in planets
    ]

    try:
        jaxlib_version = importlib.metadata.version("jaxlib")
    except importlib.metadata.PackageNotFoundError:
        jaxlib_version = None

    out = {
        "machine": "{} {} ({} cores)".format(
            platform.system(), platform.machine(), os.cpu_count()
        ),
        "python": platform.python_version(),
        "numba": numba.__version__,
        "jax": jax.__version__,
        "jaxlib": jaxlib_version,
        "jax_backend": jax.default_backend(),
        "commit": _commit(),
        "timestep_minutes": int(TIMESTEP.total_seconds() // 60),
        "forward_steps": args.forward_steps,
        "gradient_steps": args.gradient_steps,
        "output_every": args.output_every,
        "outputs": ["surface_temperature"],
        "numba_threads": 1,
        "numba_warmup_steps": args.numba_warmup,
        "numba_run_steps": args.numba_steps,
        "results": results,
    }
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print("wrote", args.out)


if __name__ == "__main__":
    main()
