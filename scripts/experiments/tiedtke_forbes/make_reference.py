"""Makes tests/data/tiedtke_forbes/ecmwf.npz and random.npz: columns, and what ECMWF's own code makes of them.

    python scripts/experiments/tiedtke_forbes/make_reference.py PATH_TO_DWARF

PATH_TO_DWARF is a checkout of https://github.com/ecmwf-ifs/dwarf-p-cloudsc at commit
f7ba9f85ebd91c710496c680db037f3d46f8e82b. Its file cloudsc_py.py runs as downloaded, but for three things without which it
does not run or is not reproducible: ``log`` is defined, new arrays start at 0, and the two arrays that serve as indices
hold integers.

Both files have ECMWF's argument names in lower case and its level order, the top first:

- ``in_<name>``: inputs. Tendencies that are 0 (``random.npz``) and inputs that the scheme does not read with ECMWF's
  options (aerosols, the budget diagnostics) are left out.
- ``const_<name>``: every constant and parameter, the scheme's own as ``const_yrecldp_<name>``.
- ``dt`` and ``out_<name>`` in ``ecmwf.npz``; ``out60_<name>``, ``out600_<name>``, ``out7200_<name>`` in ``random.npz``:
  the tendencies of the step, 1/s, and the fluxes of rain and snow, kg m-2 s-1.

``ecmwf.npz`` holds every tenth column of ECMWF's case, ``random.npz`` 64 random columns and 16 in which rain falls into
air below 0 C. A random column on which round-off decides (a threshold within 2 units in the last place) is replaced.
"""
import argparse
import ast
import re
import sys
from collections import namedtuple
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[3] / "tests" / "data" / "tiedtke_forbes"
STEPS = (60, 600, 7200)
#: The bounds of test_tiedtke_forbes_kernel.py: K, kg/kg, 1, kg m-2 s-1.
BOUNDS = {"T": 1e-10, "water": 1e-13, "cover": 1e-11, "flux": 1e-13}
OUTPUTS = {"tendency_loc_t": "T", "tendency_loc_q": "water", "tendency_loc_cld": "water", "tendency_loc_a": "cover",
           "pfplsl": "flux", "pfplsn": "flux"}

ON_LEVELS = ("pt pq tendency_tmp_t tendency_tmp_q tendency_tmp_a pvfa pvfl pvfi pdyna pdynl pdyni phrsw phrlw pvervel pap "
             "plu plude psnde pmfu pmfd pa psupsat plcrit_aer picrit_aer pre_ice pccn pnice").split()
NOT_READ = "pvfa pvfl pvfi pdyna pdynl pdyni plcrit_aer picrit_aer pre_ice pccn pnice".split()
ON_INTERFACES = ("pfsqlf pfsqif pfcqnng pfcqlng pfsqrf pfsqsf pfcqrng pfcqsng pfsqltur pfsqitur pfplsl pfplsn pfhpsl "
                 "pfhpsn").split()
CONSTANTS = "RG RD RCPD RETV RLVTT RLSTT RLMLT RTT RV".split()
THERMODYNAMICS = ("R2ES R3LES R3IES R4LES R4IES R5LES R5IES R5ALVCP R5ALSCP RALVDCP RALSDCP RALFDCP RTWAT RTICE RTICECU "
                  "RTWAT_RTICE_R RTWAT_RTICECU_R RKOOP1 RKOOP2").split()


# ---- ECMWF's code and data ----------------------------------------------------------------------------------------

def read_h5(path):
    import netCDF4                                   # not needed by the tests, which import this file
    with netCDF4.Dataset(path) as data:
        data.set_auto_mask(False)
        return {name: np.asarray(field[...]) for name, field in data.variables.items()}


def source(dwarf):
    """cloudsc_py.py with its line numbers unchanged."""
    text = (dwarf / "src/cloudsc_python/src/cloudscf2py/cloudsc_py.py").read_text()
    text = re.sub(r'np\.ndarray\(order="F", shape=\(([^)]*)\)\)', r"np.zeros((\1))", text)
    for name in ("iphase", "imelt"):
        text, found = re.subn(rf"({name} = np\.zeros\(\(.*?\))\)", r"\1, dtype=np.int64)", text)
        assert found == 1, name
    return text


def constants(data):
    """The three groups of numbers that the scheme takes, as plain dictionaries."""
    own = {name[8:].lower(): value[0].item() for name, value in data.items()
           if name.startswith("YRECLDP_") and value.size == 1}
    return ({name.lower(): float(data[name][0]) for name in CONSTANTS},
            {name.lower(): float(data[name][0]) for name in THERMODYNAMICS}, own)


def run(dwarf, fields, dt, numbers, reached=None):
    """ECMWF's code on the columns ``fields``. ``reached`` collects the line numbers that it passes."""
    space = {"log": np.log}
    exec(compile(source(dwarf), "ecmwf", "exec"), space)
    scheme = space["cloudsc_py"]
    levels, columns = fields["pt"].shape
    out = {name: np.zeros((levels, columns)) for name in ("tendency_loc_t", "tendency_loc_q", "tendency_loc_a", "pcovptot")}
    out["tendency_loc_cld"] = np.zeros((5, levels, columns))
    out["prainfrac_toprfz"] = np.zeros(columns)
    out.update({name: np.zeros((levels + 1, columns)) for name in ON_INTERFACES})
    fields = {name: value.copy() for name, value in fields.items()}
    groups = [namedtuple(name, group)(**group) for name, group in zip(("ydcst", "ydthf", "yrecldp"), numbers)]

    def tracer(frame, event, _):
        if frame.f_code.co_filename != "ecmwf":
            return None
        if event == "line":
            reached.add(frame.f_lineno)
        return tracer

    if reached is not None:
        sys.settrace(tracer)
    try:
        with np.errstate(all="ignore"):
            scheme(kidia=1, kfdia=columns, klon=columns, klev=levels, ptsphy=float(dt), **fields, **out,
                   ydcst=groups[0], ydthf=groups[1], yrecldp=groups[2])
    finally:
        sys.settrace(None)
    out["plude"] = fields["plude"]                  # the scheme overwrites this input
    return out


def _run_traced(arguments):
    reached = set()
    return run(*arguments, reached=reached), reached


def run_many(jobs, traced=False):
    with ProcessPoolExecutor(8) as pool:
        return list(pool.map(_run_traced if traced else _run_plain, jobs))


def _run_plain(arguments):
    return run(*arguments)


def columns_of(fields, chosen):
    return {name: value[..., chosen] for name, value in fields.items()}


# ---- which statements ran, and which cannot -----------------------------------------------------------------------

def statements(text):
    """Line numbers of all statements of the scheme."""
    function = next(node for node in ast.parse(text).body if isinstance(node, ast.FunctionDef))
    return {node.lineno for node in ast.walk(function)
            if isinstance(node, ast.stmt) and not isinstance(node, (ast.FunctionDef, ast.Return))}


def switched_off(text, own):
    """Line numbers in branches that ECMWF's options close, and the tests that close them."""
    tree = ast.parse(text)
    stored = [node.id for node in ast.walk(tree) if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store)]
    known = {node.targets[0].id: node.value.value for node in ast.walk(tree)
             if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
             and isinstance(node.value, ast.Constant) and stored.count(node.targets[0].id) == 1}
    space = dict(known, yrecldp=namedtuple("Own", own)(**own))
    lines, tests = set(), set()
    for node in ast.walk(tree):
        if isinstance(node, ast.If):
            test = ast.unparse(node.test)
            try:
                taken = eval(test, {"__builtins__": {}}, space)
            except (NameError, TypeError):
                continue                             # depends on the state
            closed = node.orelse if taken else node.body
            inside = {part.lineno for branch in closed for part in ast.walk(branch) if isinstance(part, ast.stmt)}
            if inside:
                lines |= inside
                tests.add(test)
    return lines, tests


# ---- random columns, for the tests too ----------------------------------------------------------------------------

def random_columns(count, seed, levels=40, freezing=False):
    """Columns with every input different from layer to layer. The top layer is above 100 Pa, all others below."""
    r = np.random.default_rng(seed)
    shape = (levels, count)
    part = lambda share: r.random(shape) < share                                                  # noqa: E731
    some = lambda low, high, share: np.where(part(share), 10**r.uniform(low, high, shape), 0.)    # noqa: E731
    x = np.linspace(0, 1, levels)[:, None]**1.3
    interfaces = np.concatenate([np.full((1, count), 20.), 150. + x * (r.uniform(6e4, 1.03e5, count) - 150.)])
    p = .5 * (interfaces[1:] + interfaces[:-1])
    T = np.maximum(r.uniform(235, 312, count) * (p / interfaces[-1])**r.uniform(.1, .24, count), 190.)
    T = T + r.normal(0, 1.5, shape)
    T = np.where(part(.05), T + r.uniform(-8, 8, shape), T)
    sigma = p / interfaces[-1]
    if freezing:                                     # below 0 C at the ground, above it higher up, then cold
        T = np.where(sigma > .85, 267., np.where(sigma > .7, 277., np.minimum(T, 270.))) + r.normal(0, 2, shape)
    liquid = np.clip((T - 250.16) / 23, 0, 1)**2
    e = 611.21 * (liquid * np.exp(17.502 * (T - 273.16) / (T - 32.19))
                  + (1 - liquid) * np.exp(22.587 * (T - 273.16) / (T + .7)))
    saturated = np.minimum(.622 * e / p, .4)
    cover = np.where(part(.1), 1., np.where(part(.55), r.random(shape), 0.))
    water = np.zeros((5, *shape))
    water[0] = np.where((T > 233) | part(.1), some(-7, -3, .8), 0) * (cover > 0)
    water[1] = np.where(T < 275, some(-7, -3.3, .8), 0) * (cover > 0)
    water[2] = some(-9, -3, .5)
    water[3] = np.where(T < 277, some(-9, -3, .5), 0)
    if freezing:
        water[2] = np.where(sigma > .7, r.uniform(0, 1e-3, shape), 0)
        water[3] = np.where(sigma > .7, r.uniform(0, 1e-3, shape) * (np.arange(count) % 2), 0)
    water[:4] = np.where(r.random((4, *shape)) < .03, -1e-9 * r.random((4, *shape)), water[:4])
    convective = np.arange(count) % 5 < 2
    fields = {name: np.zeros(shape) for name in ON_LEVELS}
    fields.update(
        pt=T, pq=saturated * r.uniform(.02, 1.35, shape), pa=cover, pclv=water, pap=p, paph=interfaces,
        pvervel=r.normal(0, .4, shape), phrsw=r.uniform(0, 3, shape) / 86400, phrlw=-r.uniform(0, 6, shape) / 86400,
        plsm=(np.arange(count) % 3 == 0) * 1., ldcum=convective, ktype=np.where(convective, r.integers(1, 4, count), 0),
        pmfu=convective * r.uniform(0, .05, shape), pmfd=-1. * convective * r.uniform(0, .02, shape),
        plu=convective * r.uniform(0, 2e-3, shape), plude=convective * np.where(part(.4), r.uniform(0, 3e-5, shape), 0),
        psnde=convective * r.uniform(0, 1e-5, shape), psupsat=np.where(part(.1), saturated * r.uniform(0, .1, shape), 0.),
        tendency_tmp_cld=np.zeros((5, *shape)))
    # 24 bits are enough for random numbers, and halve the file.
    return {name: value.astype(np.float32).astype(float) if value.dtype == float else value for name, value in fields.items()}


def columns_for_climt(ncol=200, seed=3, **kwargs):
    """Random columns under climt's names, level 0 at the ground, a third of them over land: the inputs of ``TiedtkeForbesClouds``."""
    fields = {name: value[..., ::-1, :] if value.ndim > 1 else value
              for name, value in random_columns(ncol, seed, **kwargs).items()}
    water = dict(zip(("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio",
                      "mass_fraction_of_liquid_precipitation_in_air", "mass_fraction_of_snow_in_air"), fields["pclv"]))
    return {"air_temperature": fields["pt"], "specific_humidity": fields["pq"], **water,
            "cloud_area_fraction_in_atmosphere_layer": fields["pa"], "air_pressure": fields["pap"],
            "air_pressure_on_interface_levels": fields["paph"], "lagrangian_tendency_of_air_pressure": fields["pvervel"],
            "air_temperature_tendency_from_longwave": fields["phrlw"],
            "air_temperature_tendency_from_shortwave": fields["phrsw"],
            "area_type": np.where(fields["plsm"] > .5, "land", "sea").astype("S100")}


def steady(dwarf, fields, numbers, trials=4):
    """The columns on which moving the inputs by up to 2 units in the last place moves no output by a tenth of BOUNDS."""
    r = np.random.default_rng(0)
    jobs = []
    for dt in STEPS:
        jobs.append((dwarf, fields, dt, numbers))
        for _ in range(trials):
            moved = {name: value * (1 + 2.0**-52 * r.integers(-2, 3, value.shape)) if value.dtype == float else value
                     for name, value in fields.items()}
            jobs.append((dwarf, moved, dt, numbers))
    results = run_many(jobs)
    good = np.ones(fields["pt"].shape[1], bool)
    for n, dt in enumerate(STEPS):
        first, *others = results[n * (trials + 1):(n + 1) * (trials + 1)]
        for other in others:
            for name, kind in OUTPUTS.items():
                change = np.abs(other[name] - first[name]) * (1 if kind == "flux" else dt)
                good &= (change <= .1 * BOUNDS[kind]).reshape(-1, good.size).all(axis=0)
    return good


# ---- the two files ------------------------------------------------------------------------------------------------

def check_ecmwfs_case(data, reference, results):
    """Stops unless ECMWF's whole case agrees with reference.h5 to 1e-13 of each field's largest value."""
    worst = 0.
    for name in ("plude", "pcovptot", "prainfrac_toprfz", *ON_INTERFACES, "tendency_loc_a", "tendency_loc_q",
                 "tendency_loc_t", "tendency_loc_cld"):
        ours = np.concatenate([result[name] for result in results], axis=-1)
        theirs = reference[name.upper()]
        largest = np.abs(theirs).max()
        difference = np.abs(ours - theirs).max()
        if not difference <= 1e-13 * largest:
            sys.exit(f"{name} differs from reference.h5 by {difference:.1e}; its largest value is {largest:.1e}")
        worst = max(worst, difference / largest if largest else 0.)
    print(f"agrees with reference.h5: largest relative difference {worst:.0e}")


def save(name, inputs, outputs, numbers, **more):
    """``outputs`` maps a prefix to the results of a step."""
    contents = dict(more)
    contents.update({f"in_{key}": value for key, value in inputs.items() if key not in NOT_READ
                     and not (key.startswith("tendency_tmp") and not value.any())})
    contents.update({f"{prefix}_{key}": result[key] for prefix, result in outputs.items() for key in OUTPUTS})
    thermodynamic, curves, own = numbers
    contents.update({f"const_{key}": value for key, value in {**thermodynamic, **curves}.items()})
    contents.update({f"const_yrecldp_{key}": value for key, value in own.items()})
    path = DATA / name
    path.parent.mkdir(exist_ok=True)
    np.savez_compressed(path, **contents)
    print(f"{path.name}: {path.stat().st_size / 1e6:.2f} MB")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("dwarf", type=Path)
    dwarf = parser.parse_args().dwarf
    data = read_h5(dwarf / "config-files/input.h5")
    numbers = constants(data)

    case = {name: data[name.upper()].astype(float) for name in ON_LEVELS + ["paph", "plsm", "pclv", "tendency_tmp_cld"]}
    case.update(ldcum=data["LDCUM"].astype(bool), ktype=data["KTYPE"].astype(int))
    dt = data["PTSPHY"][0].item()
    chunks = [columns_of(case, slice(n, n + 10)) for n in range(0, 100, 10)]
    results = run_many([(dwarf, chunk, dt, numbers) for chunk in chunks])
    check_ecmwfs_case(data, read_h5(dwarf / "config-files/reference.h5"), results)
    tenth = columns_of(case, slice(None, None, 10))

    # In the random columns only the top layer is above 100 Pa, so the scheme starts at the second.
    own = {**numbers[2], "ncldtop": 2}
    random_numbers = (*numbers[:2], own)
    parts = []
    for wanted, spare, seed, freezing in ((64, 16, 5, False), (16, 8, 11, True)):
        candidates = random_columns(wanted + spare, seed, freezing=freezing)
        good = np.flatnonzero(steady(dwarf, candidates, random_numbers))
        # Round-off decides on a few; the columns behind them move up.
        if good.size < wanted:
            sys.exit(f"only {good.size} of {wanted + spare} columns are steady against round-off, {wanted} are needed")
        print(f"{'freezing rain' if freezing else 'random'}: {good[wanted - 1] + 1 - wanted} columns replaced")
        parts.append(columns_of(candidates, good[:wanted]))
    random = {name: np.concatenate([part[name] for part in parts], axis=-1) for name in parts[0]}

    jobs = [(dwarf, tenth, dt, numbers)] + [(dwarf, random, step, random_numbers) for step in STEPS]
    (ecmwf, *randoms), lines = zip(*run_many(jobs, traced=True))
    text = source(dwarf)
    missed = statements(text) - set().union(*lines)
    closed, tests = switched_off(text, numbers[2])
    print("options that close a branch:", "; ".join(sorted(tests)))
    print("not reached, by line:", " ".join(map(str, sorted(missed))))
    if missed - closed:
        listing = text.split("\n")
        sys.exit("not reached though switched on:\n" + "\n".join(f"{n} {listing[n - 1]}" for n in sorted(missed - closed)))
    print(f"not reached: {len(missed)} statements, all switched off")

    save("ecmwf.npz", tenth, {"out": ecmwf}, numbers, dt=dt)
    save("random.npz", random, {f"out{step}": result for step, result in zip(STEPS, randoms)}, random_numbers)


if __name__ == "__main__":
    main()
