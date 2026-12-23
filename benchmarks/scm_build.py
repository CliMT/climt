"""Benchmark build_column_model (approach C) against the sympl loop.

The GMD column of examples/gmd_radiative_convective_unyt.py, with
EmanuelConvection and with EmanuelConvectionPython. Times (a) the sympl loop
with the DataArray state (sympl's default backend) and with the unyt state
(UnytBackend), on 1 and 16 columns, and (b) ColumnModel.run (1, 16, 256 and
4096 columns), with 1 and NUMBA_NUM_THREADS threads: 20 warm-up steps, then
200 timed steps. Reports ms per step, ms per step per column and the share of
time spent outside the components' array_call.

Writes benchmarks/results/scm_build.json, and from it the paper's table of the
three ways of running one model (scm_build_table.md and .tex beside it).
``--table-only`` rewrites the table from an existing JSON file.

Usage: python benchmarks/scm_build.py [--steps N] [--warmup N] [--columns 1,16,...]
       python benchmarks/scm_build.py --table-only
"""
import argparse
import json
import os
import platform
import subprocess
import time
from datetime import timedelta

import numba
import numpy as np
import sympl

import climt
from climt._core.column_model import _openmp_modules

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", "scm_build.json")
SYMPL_COLUMNS = (1, 16)
SYMPL_BACKENDS = ("dataarray", "unyt")


class Timer(object):
    """Wraps an array_call, accumulating the time spent in it."""

    def __init__(self, call):
        self.call = call
        self.total = 0.

    def __call__(self, *args, **kwargs):
        start = time.perf_counter()
        try:
            return self.call(*args, **kwargs)
        finally:
            self.total += time.perf_counter() - start


def set_values(quantity, value):
    if hasattr(quantity, "values"):
        quantity.values[:] = value
    else:
        quantity.data[:] = value


def make_column(convection, ncol=None):
    """(state, components, stepper) of the GMD column; ``ncol`` columns along lon."""
    conv = getattr(climt, convection)()
    tendency_components = [conv, climt.RRTMGLongwave(), climt.RRTMGShortwave(),
                           climt.SlabSurface()]
    stepper = climt.SimplePhysics()
    components = [stepper] + tendency_components
    if ncol is None:
        state = climt.get_default_state(components)
    else:
        state = climt.get_default_state(components, grid_state=climt.get_grid(nx=ncol, ny=1))
    values = {
        "air_temperature": 270., "surface_albedo_for_direct_shortwave": 0.5,
        "surface_albedo_for_direct_near_infrared": 0.5,
        "surface_albedo_for_diffuse_shortwave": 0.5, "solar_zenith_angle": np.pi / 2.5,
        "surface_temperature": 300., "ocean_mixed_layer_thickness": 5., "area_type": "sea",
        "eastward_wind": 3.,
    }
    for name, value in values.items():
        set_values(state[name], value)
    return state, tendency_components, stepper


def bench_sympl(convection, ncol, warmup, steps, backend):
    """The sympl loop with the DataArray state (``backend="dataarray"``) or the unyt one."""
    previous = sympl.get_backend()
    if backend == "unyt":
        sympl.set_backend(climt.UnytBackend())
        timestep = climt.UnytTimeDelta(timedelta(minutes=5))
    else:
        sympl.set_backend(sympl.DataArrayBackend())
        timestep = timedelta(minutes=5)
    # One thread, as the compiled rows it is compared with: numba's parallel
    # kernels and RRTMG's OpenMP otherwise start a thread team on every call.
    previous_threads = numba.get_num_threads()
    numba.set_num_threads(1)
    omp = []
    try:
        state, tendency_components, stepper = make_column(convection, ncol)
        # RRTMG's extension modules are loaded once its components exist.
        omp = [(mod, mod.get_max_threads()) for mod in _openmp_modules()]
        for mod, _ in omp:
            mod.set_num_threads(1)
        timers = []
        for c in tendency_components + [stepper]:
            c.array_call = Timer(c.array_call)
            timers.append(c.array_call)
        time_stepper = sympl.AdamsBashforth(*tendency_components, order=3)

        def step(state):
            diagnostics, state = time_stepper(state, timestep)
            state.update(diagnostics)
            diagnostics, new_state = stepper(state, timestep)
            state.update(diagnostics)
            state.update(new_state)
            state["time"] += timestep
            set_values(state["eastward_wind"], 3.)
            return state

        for _ in range(warmup):
            state = step(state)
        for t in timers:
            t.total = 0.
        start = time.perf_counter()
        for _ in range(steps):
            state = step(state)
        elapsed = time.perf_counter() - start
    finally:
        sympl.set_backend(previous)
        numba.set_num_threads(previous_threads)
        for mod, n in omp:
            mod.set_num_threads(n)
    return elapsed, sum(t.total for t in timers)


def bench_compiled(convection, ncol, threads, warmup, steps):
    sympl.set_backend(sympl.DataArrayBackend())
    state, tendency_components, stepper = make_column(convection)
    kwargs = dict(timestep=timedelta(minutes=5), tendency_components=tendency_components,
                  steppers=[stepper], prescribed=["eastward_wind"], threads=threads)
    if ncol > 1:
        kwargs["scenarios"] = climt.Scenarios(ncol)
    model = climt.build_column_model(state, **kwargs)
    timers = []
    for entry in model._tendency_components + model._steppers:
        c = entry.compiled
        c._array_call = Timer(c._array_call)
        timers.append(c._array_call)
    model.run(warmup, outputs=[])
    for t in timers:
        t.total = 0.
    start = time.perf_counter()
    model.run(steps, outputs=[])
    elapsed = time.perf_counter() - start
    return elapsed, sum(t.total for t in timers)


def row(convection, ncol, threads, path, elapsed, inside, steps):
    ms = 1e3 * elapsed / steps
    r = {"convection": convection, "columns": ncol, "threads": threads, "path": path,
         "ms_per_step": ms, "ms_per_step_per_column": ms / ncol,
         "outside_kernels": 1. - inside / elapsed}
    print("{convection:24s} {columns:5d} cols {threads:2d} thr {path:15s} "
          "{ms_per_step:10.3f} ms/step {ms_per_step_per_column:9.4f} ms/step/col "
          "outside {outside_kernels:.0%}".format(**r), flush=True)
    return r


CONVECTION_LABELS = {"EmanuelConvection": "Emanuel (Fortran)",
                     "EmanuelConvectionPython": "Emanuel (numba)"}
PATH_LABELS = (("sympl-dataarray", "sympl loop, DataArray state"),
               ("sympl-unyt", "sympl loop, unyt state"),
               ("compiled", "build_column_model"))


def table_rows(data):
    """[(convection label, path label, {ncol: (ms per step, share outside)})], one thread."""
    rows = []
    for convection, conv_label in CONVECTION_LABELS.items():
        for path, path_label in PATH_LABELS:
            cells = {r["columns"]: (r["ms_per_step"], r["outside_kernels"])
                     for r in data["results"]
                     if r["convection"] == convection and r["path"] == path
                     and r["threads"] == 1 and r["columns"] in SYMPL_COLUMNS}
            if cells:
                rows.append((conv_label, path_label, cells))
    return rows


def caption(data):
    versions = ", ".join("{} {}".format(k, data[k]) for k in
                         ("python", "numpy", "numba", "sympl", "unyt", "climt") if data.get(k))
    return ("Milliseconds per 5-minute step of the GMD radiative-convective column "
            "(RRTMG longwave and shortwave, slab surface, SimplePhysics, 28 levels), "
            "one thread, mean of {steps} steps after {warmup} warm-up steps, and the share "
            "of the step spent outside the components' kernels. {machine}; {versions}; "
            "commit {commit}.".format(versions=versions, **data))


def write_table(data, json_path):
    """Write <json stem>_table.md and _table.tex beside the JSON file."""
    md_path = os.path.splitext(json_path)[0] + "_table.md"
    tex_path = os.path.splitext(json_path)[0] + "_table.tex"
    rows = table_rows(data)
    cols = SYMPL_COLUMNS
    md = ["| Convection | How the model is run | "
          + " | ".join("{0} col: ms/step | {0} col: outside kernels".format(c) for c in cols)
          + " |", "|---|---|" + "---:|---:|" * len(cols)]
    tex = [r"\begin{tabular}{ll" + "rr" * len(cols) + "}", r"\hline",
           " & & " + " & ".join(r"\multicolumn{{2}}{{c}}{{{} column{}}}".format(
               c, "" if c == 1 else "s") for c in cols) + r" \\",
           "Convection & How the model is run & "
           + " & ".join(["ms/step & outside"] * len(cols)) + r" \\", r"\hline"]
    for conv_label, path_label, cells in rows:
        vals = []
        for c in cols:
            ms, out = cells.get(c, (float("nan"), float("nan")))
            vals += ["{:.2f}".format(ms), "{:.0%}".format(out)]
        md.append("| {} | {} | {} |".format(conv_label, path_label, " | ".join(vals)))
        name = (r"\texttt{build\_column\_model}" if path_label == "build_column_model"
                else path_label)
        tex.append("{} & {} & {} \\\\".format(
            conv_label, name, " & ".join(v.replace("%", r"\%") for v in vals)))
    tex += [r"\hline", r"\end{tabular}"]
    with open(md_path, "w") as f:
        f.write("\n".join(md) + "\n\n" + caption(data) + "\n")
    with open(tex_path, "w") as f:
        f.write("% " + caption(data) + "\n" + "\n".join(tex) + "\n")
    print("wrote", md_path, "and", tex_path)


def _version(module):
    try:
        return __import__(module).__version__
    except Exception:
        return None


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=HERE,
                                       text=True).strip()
    except Exception:
        return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--steps", type=int, default=200)
    parser.add_argument("--warmup", type=int, default=20)
    parser.add_argument("--columns", default="1,16,256,4096")
    parser.add_argument("--out", default=OUT)
    parser.add_argument("--table-only", action="store_true",
                        help="rewrite the table from the JSON file at --out")
    args = parser.parse_args()
    if args.table_only:
        with open(args.out) as f:
            write_table(json.load(f), args.out)
        return
    columns = [int(c) for c in args.columns.split(",")]
    thread_counts = sorted({1, numba.config.NUMBA_NUM_THREADS})

    results = []
    for convection in ("EmanuelConvection", "EmanuelConvectionPython"):
        for ncol in columns:
            if ncol in SYMPL_COLUMNS:
                for backend in SYMPL_BACKENDS:
                    elapsed, inside = bench_sympl(convection, ncol, args.warmup, args.steps,
                                                  backend)
                    results.append(row(convection, ncol, 1, "sympl-" + backend, elapsed,
                                       inside, args.steps))
            for threads in thread_counts:
                elapsed, inside = bench_compiled(convection, ncol, threads, args.warmup,
                                                 args.steps)
                results.append(row(convection, ncol, threads, "compiled", elapsed, inside,
                                   args.steps))

    out = {"machine": "{} {} ({} cores)".format(platform.system(), platform.machine(),
                                                os.cpu_count()),
           "python": platform.python_version(), "numpy": np.__version__,
           "numba": numba.__version__, "sympl": sympl.__version__,
           "unyt": _version("unyt"), "climt": climt.__version__,
           "commit": commit(), "approach": "C", "steps": args.steps,
           "warmup": args.warmup, "results": results}
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print("wrote", args.out)
    write_table(out, args.out)


if __name__ == "__main__":
    main()
