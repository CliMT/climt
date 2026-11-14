# CCPP Scheme Wrapper Generator Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Generate, from a CCPP scheme's `.meta` file and a short mapping file, the `bind(C)` Fortran wrapper, CFFI build, Fortran-backed sympl component, Python-port stub and parity test that are currently written by hand for every scheme.

**Architecture:** `climt/ccpp/` parses `.meta` into argument tables, combines them with a per-scheme `MAPPING` (a Python dict assigning each argument a role) into one *spec* that fixes the C argument order, and renders the Fortran wrapper, the C declaration and the component from that spec. One generic runtime function marshals arrays for every scheme. A synthetic scheme in the test suite is built with gfortran and checked against a NumPy reference; the real YSU scheme is wrapped when a ccpp-physics checkout is present.

**Tech Stack:** Python ≥ 3.10 standard library, NumPy, sympl, CFFI (out-of-line API mode), gfortran, pytest.

**Spec:** `docs/superpowers/specs/2026-11-14-ccpp-generator-design.md`

## Global Constraints

- All code lives in `climt/ccpp/`; it imports only the standard library, `numpy` and `sympl` at module top. `cffi` is imported inside the functions that build or load an extension. `import climt` must not import `climt.ccpp` or `cffi`.
- No `tomllib`, no YAML: mapping files are Python files exposing a `MAPPING` dict, loaded with `runpy.run_path`.
- Array layout seen by Python: C-contiguous `(columns, levels[, tracers])`. The scheme sees `(im, km[, ntrac])`. All copying between the two happens in the generated Fortran.
- Vertical order default: `"bottom_to_top"` (climt index 0 and CCPP `k = 1` are both the surface) — no flip. A flip is emitted only for `"vertical_order": "top_to_bottom"`.
- Reals are `real(c_double)` / C `double` / NumPy `float64`; integers and logicals are `integer(c_int)` / C `int` / NumPy `intc`. Logicals cross the boundary as `int` (non-zero is true).
- The C function is named `<scheme>_run_c`, returns the CCPP error code as `int` (0 when the scheme has none), and its last two parameters are `char *errmsg, int errmsg_len`.
- The roles, verbatim: `dimension`, `input`, `inout`, `tracer_stack`, `tracer_index`, `constant`, `timestep`, `config`, `fixed`, `omit`, `diagnostic`, `tendency`, `tracer_tendency`, `error_message`, `error_code`, and the placeholder `TODO`.
- sympl dims: `["*", "mid_levels"]` for `(horizontal_loop_extent|horizontal_dimension, vertical_layer_dimension)`, `["*", "interface_levels"]` for `(…, vertical_interface_dimension)`, `["*"]` for column arrays; any other trailing dimension keeps its CCPP dimension name.
- A non-zero error code raises `CCPPSchemeError` carrying the scheme's message.
- Python: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest ...` from the worktree root `/Users/joymonteiro/github/climt/.worktrees/ccpp-generator` (branch `feature/ccpp-generator`). Do not push.
- Lint: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini` stays clean (max line length 150).
- Tests that compile Fortran are skipped when `shutil.which("gfortran")` is `None` or `cffi` is missing; tests that need ccpp-physics are skipped unless the environment variable `CCPP_PHYSICS_DIR` names a directory (on this machine: `/Users/joymonteiro/github/other_libs/ccpp-physics`). Nothing is ever written into that directory.
- Files copied from ccpp-physics into `tests/ccpp_fixtures/meta/` are unmodified and accompanied by a `NOTICE` file naming the source repository and its Apache-2.0 licence.
- Commit messages end with the committing agent's own `Co-Authored-By:` attribution trailer.

## Review Focus

- **A scheme argument the mapping forgot, or a mapping entry for an argument that does not exist:** `validate_mapping` names it; `generate` refuses. Pinned in Task 3.
- **Arrays that are not C-contiguous float64** (a transposed view, float32, a Python list in a raw state): the runtime converts them; results are identical. Pinned in Task 5.
- **One column, one level, one tracer** (`im = 1`, `km = 1`, `ntrac = 1`): shapes survive the round trip. Pinned in Task 5.
- **The scheme reports an error:** the Python caller gets `CCPPSchemeError` with the Fortran message, trailing blanks stripped, and output arrays are not returned. Pinned in Task 5.
- **A `.meta` file with features the tool does not support** (derived types, character arguments, named dimension bounds): `scaffold` marks them, `validate_mapping` reports them, `inventory` counts them; nothing crashes. Pinned in Tasks 3 and 7.

## File Structure

| File | Responsibility | Action |
|---|---|---|
| `climt/ccpp/__init__.py` | public names | Create |
| `climt/ccpp/meta.py` | `.meta` parser | Create |
| `climt/ccpp/units.py` | CCPP unit strings → sympl unit strings | Create |
| `climt/ccpp/names.py` | CCPP standard names → climt names and constants | Create |
| `climt/ccpp/mapping.py` | scaffold, validate, render and load mappings | Create |
| `climt/ccpp/spec.py` | `build_spec`: the one place that fixes argument order | Create |
| `climt/ccpp/emit_fortran.py` | wrapper source and C declaration | Create |
| `climt/ccpp/build.py` | compile Fortran, build the CFFI extension, load it | Create |
| `climt/ccpp/runtime.py` | `call_scheme`, `CCPPSchemeError`, fixtures | Create |
| `climt/ccpp/emit_python.py` | component, port stub, parity test sources | Create |
| `climt/ccpp/cli.py`, `climt/ccpp/__main__.py` | `python -m climt.ccpp ...` | Create |
| `climt/ccpp/mappings/ysuvdif.py` | the reviewed YSU mapping | Create |
| `tests/ccpp_fixtures/toy/` | `machine.F`, `toy_relax.F90`, `toy_relax.meta`, `toy_relax_mapping.py` | Create |
| `tests/ccpp_fixtures/meta/` | vendored `.meta` files + `NOTICE` | Create |
| `tests/ccpp_helpers.py` | toy reference implementation, skip markers, build fixture | Create |
| `tests/test_ccpp_*.py` | one file per module | Create |
| `setup.py`, `requirements_dev.txt` | extra `ccpp = ["cffi"]`; add `cffi` | Modify |
| `docs/user-guide/ccpp_schemes.qmd`, `docs/_quarto.yml`, `HISTORY.rst` | user documentation | Create / Modify |

---

### Task 1: The metadata parser

**Files:**
- Create: `climt/ccpp/__init__.py`, `climt/ccpp/meta.py`, `tests/test_ccpp_meta.py`, `tests/ccpp_fixtures/meta/ysuvdif.meta`, `tests/ccpp_fixtures/meta/machine.meta`, `tests/ccpp_fixtures/meta/NOTICE`
- Modify: `setup.py` (add `"ccpp": ["cffi"]` to `extras_require`, creating the argument if absent), `requirements_dev.txt` (append `cffi`)

Copy `physics/PBL/YSU/ysuvdif.meta` and `physics/hooks/machine.meta` unmodified from `/Users/joymonteiro/github/other_libs/ccpp-physics`.

**Interfaces:**
- Produces (re-exported from `climt.ccpp`):

```python
class MetaError(ValueError): ...

@dataclass(frozen=True)
class MetaArg:
    name: str             # local name, e.g. "ux"
    standard_name: str
    long_name: str        # "" when absent
    units: str
    dimensions: tuple     # of str, exactly as written; () for a scalar
    type: str             # "real", "integer", "logical", "character", or any other word as written
    kind: str             # "" when absent, whitespace stripped
    intent: str           # "in", "out", "inout"
    optional: bool

@dataclass(frozen=True)
class MetaTable:
    name: str             # e.g. "ysuvdif_run"
    type: str             # e.g. "scheme"
    args: tuple           # of MetaArg, file order
    def arg(self, name: str) -> MetaArg      # KeyError if absent

@dataclass(frozen=True)
class MetaFile:
    name: str             # from [ccpp-table-properties]
    type: str
    dependencies: tuple   # every entry of every `dependencies =` line, stripped, in order
    dependencies_path: str   # "" when absent
    tables: tuple         # of MetaTable, file order
    def table(self, name: str) -> MetaTable  # KeyError if absent

def parse_meta(text: str) -> MetaFile
def read_meta(path) -> MetaFile
def parse_dimension(entry: str) -> tuple     # ("vertical_layer_dimension", 1) for "vertical_layer_dimension";
                                             # ("vertical_layer_dimension", 0) for "0:vertical_layer_dimension";
                                             # MetaError when the lower bound is not an integer literal or
                                             # the entry has more than one ":"
```

- Parsing rules: lines starting with `#` and blank lines are ignored; `[ccpp-table-properties]` and `[ccpp-arg-table]` start sections; any other `[name]` starts an argument of the current arg table; `key = value` lines belong to the current section; whitespace around keys and values is stripped. `dimensions = ()` is the empty tuple; otherwise the text between the parentheses split on commas. `optional` is true for `True`/`true`/`.true.`/`T`.
- `MetaError`, naming the line number, for: an argument missing `standard_name`, `units`, `dimensions`, `type` or `intent`; a `key = value` line before any section; an `intent` other than `in`, `out`, `inout`; no `[ccpp-table-properties]` section; an arg table without a `name`.

- [ ] **Step 1: Write the failing tests in `tests/test_ccpp_meta.py`**

```python
import subprocess
import sys
from pathlib import Path

import pytest

META = Path(__file__).parent / "ccpp_fixtures" / "meta"

MINIMAL = """\
[ccpp-table-properties]
  name = demo
  type = scheme
  dependencies = a.F90, b.F
  dependencies = c.F90
  dependencies_path = ../hooks

########################################################################
[ccpp-arg-table]
  name = demo_run
  type = scheme
[im]
  standard_name = horizontal_loop_extent
  long_name = horizontal loop extent
  units = count
  dimensions = ()
  type = integer
  intent = in
[zi]
  standard_name = height_at_interface
  units = m
  dimensions = (horizontal_loop_extent, 0:vertical_layer_dimension)
  type = real
  kind = kind_phys  
  intent = inout
  optional = True
"""


def test_importing_climt_does_not_import_the_ccpp_tools():
    code = "import sys, climt; print([m for m in ('climt.ccpp', 'cffi') if m in sys.modules])"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "[]"


def test_minimal_file():
    from climt.ccpp import parse_meta
    meta = parse_meta(MINIMAL)
    assert (meta.name, meta.type) == ("demo", "scheme")
    assert meta.dependencies == ("a.F90", "b.F", "c.F90") and meta.dependencies_path == "../hooks"
    (table,) = meta.tables
    assert (table.name, table.type) == ("demo_run", "scheme")
    im, zi = table.args
    assert (im.name, im.standard_name, im.long_name, im.units) == (
        "im", "horizontal_loop_extent", "horizontal loop extent", "count")
    assert (im.dimensions, im.type, im.kind, im.intent, im.optional) == ((), "integer", "", "in", False)
    assert zi.dimensions == ("horizontal_loop_extent", "0:vertical_layer_dimension")
    assert (zi.long_name, zi.kind, zi.intent, zi.optional) == ("", "kind_phys", "inout", True)
    assert meta.table("demo_run").arg("zi") is zi
    with pytest.raises(KeyError):
        meta.table("demo_init")
    with pytest.raises(KeyError):
        table.arg("nope")


def test_parse_dimension():
    from climt.ccpp import MetaError, parse_dimension
    assert parse_dimension("vertical_layer_dimension") == ("vertical_layer_dimension", 1)
    assert parse_dimension("0:vertical_layer_dimension") == ("vertical_layer_dimension", 0)
    assert parse_dimension(" 1 : n ") == ("n", 1)
    for bad in ("lower_bound:upper_bound", "1:2:3", ""):
        with pytest.raises(MetaError):
            parse_dimension(bad)


@pytest.mark.parametrize("damage, fragment", [
    (lambda t: t.replace("  standard_name = height_at_interface\n", ""), "standard_name"),
    (lambda t: t.replace("  intent = inout\n", "  intent = sideways\n"), "intent"),
    (lambda t: t.replace("  intent = inout\n", ""), "intent"),
    (lambda t: "  name = orphan\n" + t, "line 1"),
    (lambda t: t.replace("[ccpp-table-properties]\n  name = demo\n  type = scheme\n", ""), "ccpp-table-properties"),
    (lambda t: t.replace("  name = demo_run\n", ""), "name"),
])
def test_malformed_files_raise_meta_error_naming_the_problem(damage, fragment):
    from climt.ccpp import MetaError, parse_meta
    with pytest.raises(MetaError, match=fragment):
        parse_meta(damage(MINIMAL))


def test_real_ysu_metadata():
    from climt.ccpp import read_meta
    meta = read_meta(META / "ysuvdif.meta")
    assert meta.name == "ysuvdif" and meta.dependencies == ("../../hooks/machine.F",)
    assert [t.name for t in meta.tables] == ["ysuvdif_init", "ysuvdif_run"]
    assert [a.name for a in meta.table("ysuvdif_init").args] == ["do_ysu", "errmsg", "errflg"]
    run = meta.table("ysuvdif_run")
    assert len(run.args) == 63
    assert [a.intent for a in run.args].count("in") == 50
    assert [a.intent for a in run.args].count("out") == 12
    assert [a.name for a in run.args][:4] == ["im", "km", "ux", "vx"]
    assert run.arg("qx").dimensions == (
        "horizontal_loop_extent", "vertical_layer_dimension", "number_of_tracers")
    assert run.arg("p2di").dimensions == ("horizontal_loop_extent", "vertical_interface_dimension")
    assert (run.arg("kpbl1d").type, run.arg("kpbl1d").kind, run.arg("kpbl1d").intent) == ("integer", "", "out")
    assert run.arg("dtend").optional is True and run.arg("dtend").intent == "inout"
    assert (run.arg("errmsg").type, run.arg("errmsg").kind) == ("character", "len=*")
    assert run.arg("lssav").type == "logical"
    assert run.arg("ux").units == "m s-1"


def test_module_metadata_and_notice():
    from climt.ccpp import read_meta
    meta = read_meta(META / "machine.meta")
    assert meta.type == "module" and meta.tables
    notice = (META / "NOTICE").read_text()
    assert "ccpp-physics" in notice and "Apache" in notice


def test_every_meta_file_in_a_ccpp_checkout_parses():
    import os
    root = os.environ.get("CCPP_PHYSICS_DIR")
    if not root or not Path(root).is_dir():
        pytest.skip("CCPP_PHYSICS_DIR not set")
    from climt.ccpp import read_meta
    paths = sorted(Path(root).rglob("*.meta"))
    assert len(paths) > 100
    run_tables = 0
    for path in paths:
        run_tables += sum(t.name.endswith("_run") for t in read_meta(path).tables)
    assert run_tables > 100
```

- [ ] **Step 2: Run the tests and confirm they fail**

Run: `CCPP_PHYSICS_DIR=/Users/joymonteiro/github/other_libs/ccpp-physics /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_meta.py -q`
Expected: FAIL with `ModuleNotFoundError: No module named 'climt.ccpp'`.

- [ ] **Step 3: Implement `climt/ccpp/meta.py` and `climt/ccpp/__init__.py`; copy the fixtures; edit `setup.py` and `requirements_dev.txt`**

If the whole-checkout test finds a `.meta` construct the rules above do not cover, extend the parser to accept it and add a line to `MINIMAL` exercising it; say so in your report.

- [ ] **Step 4: Run the tests and lint**

Run: `CCPP_PHYSICS_DIR=/Users/joymonteiro/github/other_libs/ccpp-physics /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_meta.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/ccpp setup.py requirements_dev.txt tests/test_ccpp_meta.py tests/ccpp_fixtures/meta
git commit -m "feat(ccpp): parse CCPP .meta files into argument tables"
```

---

### Task 2: Units and names

**Files:**
- Create: `climt/ccpp/units.py`, `climt/ccpp/names.py`, `tests/test_ccpp_units_names.py`
- Modify: `climt/ccpp/__init__.py`

**Interfaces:**
- Produces:

```python
class CCPPUnitsError(ValueError): ...

def ccpp_units_to_sympl(units: str) -> str
    # "m s-1" -> "m s^-1"; "m2 s-2" -> "m^2 s^-2"; "kg kg-1 s-1" -> "kg kg^-1 s^-1"; "K" -> "K";
    # "frac", "flag", "index", "count", "1", "none", "" -> "dimensionless"; "%" -> "percent";
    # "mixed", "various" and anything sympl cannot parse -> CCPPUnitsError naming the string

DIMENSIONLESS_UNITS: frozenset     # {"frac", "flag", "index", "count", "1", "none", ""}

STATE_NAMES: dict       # CCPP standard name -> climt state name, for names that differ
CONSTANTS: dict         # CCPP standard name -> (sympl constant name, sympl units)
TIMESTEP_NAMES: frozenset          # {"timestep_for_physics"}
ERROR_MESSAGE_NAME = "ccpp_error_message"
ERROR_CODE_NAME = "ccpp_error_code"
HORIZONTAL_DIMENSIONS: frozenset   # {"horizontal_loop_extent", "horizontal_dimension"}
VERTICAL_DIMENSIONS: dict          # {"vertical_layer_dimension": "mid_levels", "vertical_interface_dimension": "interface_levels"}

def climt_name(standard_name: str) -> str        # STATE_NAMES.get(standard_name, standard_name)
```

- `STATE_NAMES` contains at least: `x_wind → eastward_wind`, `y_wind → northward_wind`, `air_pressure_at_interface → air_pressure_on_interface_levels`.
- `CONSTANTS` contains at least: `gravitational_acceleration → ("gravitational_acceleration", "m s^-2")`, `gas_constant_of_dry_air → ("gas_constant_of_dry_air", "J kg^-1 K^-1")`, `specific_heat_of_dry_air_at_constant_pressure → ("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")`, `gas_constant_water_vapor → ("gas_constant_of_vapor_phase", "J kg^-1 K^-1")`, `latent_heat_of_vaporization_of_water_at_0C → ("latent_heat_of_condensation", "J kg^-1")`, `von_karman_constant → ("von_karman_constant", "dimensionless")`. Every sympl constant named here must exist: check with `sympl.get_constant(name, units)` after `import climt`.

- [ ] **Step 1: Write the failing tests in `tests/test_ccpp_units_names.py`**

```python
from pathlib import Path

import pytest

META = Path(__file__).parent / "ccpp_fixtures" / "meta"


@pytest.mark.parametrize("ccpp, expected", [
    ("m s-1", "m s^-1"), ("m2 s-2", "m^2 s^-2"), ("kg kg-1 s-1", "kg kg^-1 s^-1"), ("K", "K"),
    ("Pa", "Pa"), ("W m-2", "W m^-2"), ("J kg-1 K-1", "J kg^-1 K^-1"), ("Pa K2 kg J-1", "Pa K^2 kg J^-1"),
    ("frac", "dimensionless"), ("flag", "dimensionless"), ("index", "dimensionless"),
    ("count", "dimensionless"), ("1", "dimensionless"), ("none", "dimensionless"), ("", "dimensionless"),
    ("  m s-1 ", "m s^-1"), ("%", "percent"),
])
def test_unit_conversion(ccpp, expected):
    from climt.ccpp import ccpp_units_to_sympl
    assert ccpp_units_to_sympl(ccpp) == expected


@pytest.mark.parametrize("bad", ["mixed", "various", "furlongs per fortnight"])
def test_unconvertible_units_raise(bad):
    from climt.ccpp import CCPPUnitsError, ccpp_units_to_sympl
    with pytest.raises(CCPPUnitsError, match=bad.split()[0]):
        ccpp_units_to_sympl(bad)


def test_converted_units_are_accepted_by_sympl():
    import numpy as np
    import sympl
    from climt.ccpp import ccpp_units_to_sympl
    for ccpp in ("m s-1", "kg kg-1 s-1", "W m-2", "J kg-1 K-1", "frac", "K s-1", "m2 s-1"):
        units = ccpp_units_to_sympl(ccpp)
        da = sympl.DataArray(np.ones(2), dims=["x"], attrs={"units": units})
        assert da.to_units(units).values.tolist() == [1.0, 1.0]


def test_every_unit_in_the_ysu_run_table_converts_except_the_mixed_diagnostic():
    from climt.ccpp import CCPPUnitsError, ccpp_units_to_sympl, read_meta
    failed = []
    for arg in read_meta(META / "ysuvdif.meta").table("ysuvdif_run").args:
        try:
            ccpp_units_to_sympl(arg.units)
        except CCPPUnitsError:
            failed.append(arg.name)
    assert failed == ["dtend"]


def test_name_tables():
    import climt  # noqa: F401  (registers climt's constants)
    import sympl
    from climt.ccpp import names
    assert names.climt_name("x_wind") == "eastward_wind"
    assert names.climt_name("y_wind") == "northward_wind"
    assert names.climt_name("air_pressure_at_interface") == "air_pressure_on_interface_levels"
    assert names.climt_name("air_temperature") == "air_temperature"
    assert names.climt_name("something_ccpp_specific") == "something_ccpp_specific"
    assert names.CONSTANTS["specific_heat_of_dry_air_at_constant_pressure"] == (
        "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    for constant, units in names.CONSTANTS.values():
        assert sympl.get_constant(constant, units) is not None
    assert names.ERROR_MESSAGE_NAME == "ccpp_error_message" and names.ERROR_CODE_NAME == "ccpp_error_code"
    assert "timestep_for_physics" in names.TIMESTEP_NAMES
    assert names.VERTICAL_DIMENSIONS == {"vertical_layer_dimension": "mid_levels",
                                         "vertical_interface_dimension": "interface_levels"}
    assert names.HORIZONTAL_DIMENSIONS == {"horizontal_loop_extent", "horizontal_dimension"}
```

- [ ] **Step 2: Run and confirm failure**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_units_names.py -q`
Expected: FAIL with `ImportError`.

- [ ] **Step 3: Implement `units.py` and `names.py`**

Validate a converted string by asking sympl's own unit machinery to parse it (the same path `DataArray.to_units` uses); wrap its failure in `CCPPUnitsError`.

- [ ] **Step 4: Run the tests and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_units_names.py tests/test_ccpp_meta.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/ccpp/units.py climt/ccpp/names.py climt/ccpp/__init__.py tests/test_ccpp_units_names.py
git commit -m "feat(ccpp): unit and standard-name tables between CCPP and sympl"
```

---

### Task 3: Mappings — scaffold, validate, render, load — and the toy scheme

**Files:**
- Create: `climt/ccpp/mapping.py`, `tests/test_ccpp_mapping.py`, `tests/ccpp_fixtures/toy/machine.F`, `tests/ccpp_fixtures/toy/toy_relax.F90`, `tests/ccpp_fixtures/toy/toy_relax.meta`, `tests/ccpp_fixtures/toy/toy_relax_mapping.py`
- Modify: `climt/ccpp/__init__.py`

**The toy scheme.** `tests/ccpp_fixtures/toy/machine.F`:

```fortran
      module machine
      implicit none
      integer, parameter :: kind_phys = selected_real_kind(13, 60)
      end module machine
```

`tests/ccpp_fixtures/toy/toy_relax.F90`:

```fortran
module toy_relax
   use machine, only: kind_phys
   implicit none
   private
   public :: toy_relax_run
contains
   subroutine toy_relax_run(im, km, kmi, ntrac, ntcw, t, p, pint, q, slmsk, tau, cp, dt,   &
                            do_heating, lssav, dtend, ten_t, ten_q, ktop, colint, pbot,    &
                            errmsg, errflg)
      integer, intent(in) :: im, km, kmi, ntrac, ntcw
      real(kind_phys), intent(in) :: t(im, km), p(im, km), pint(im, kmi)
      real(kind_phys), intent(in) :: q(:, :, :)
      integer, intent(in) :: slmsk(:)
      real(kind_phys), intent(in) :: tau, cp, dt
      logical, intent(in) :: do_heating, lssav
      real(kind_phys), intent(inout), optional :: dtend(:, :)
      real(kind_phys), intent(out) :: ten_t(im, km), ten_q(im, km, ntrac)
      integer, intent(out) :: ktop(im)
      real(kind_phys), intent(out) :: colint(im)
      real(kind_phys), intent(inout) :: pbot(im)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      integer :: i, k, n
      real(kind_phys) :: fac, teq

      errmsg = ''
      errflg = 0
      if (tau <= 0.0_kind_phys) then
         errmsg = 'toy_relax_run: tau must be positive'
         errflg = 1
         return
      end if
      if (lssav .and. .not. present(dtend)) then
         errmsg = 'toy_relax_run: dtend required when lssav is true'
         errflg = 2
         return
      end if
      fac = min(1.0_kind_phys, dt / tau)
      do i = 1, im
         ktop(i) = km
         do k = km, 1, -1
            if (p(i, k) < 50000.0_kind_phys) ktop(i) = k
         end do
         colint(i) = 0.0_kind_phys
         do k = 1, km
            teq = 200.0_kind_phys + 100.0_kind_phys * p(i, k) / pint(i, 1)
            if (do_heating) then
               ten_t(i, k) = -(t(i, k) - teq) / tau * fac
            else
               ten_t(i, k) = 0.0_kind_phys
            end if
            do n = 1, ntrac
               ten_q(i, k, n) = -real(n, kind_phys) * q(i, k, n) / tau
            end do
            if (ntcw > 0) ten_q(i, k, ntcw) = 0.0_kind_phys
            colint(i) = colint(i) + (pint(i, k) - pint(i, k + 1)) * t(i, k) / cp
         end do
         if (slmsk(i) == 1) colint(i) = -colint(i)
         pbot(i) = pint(i, 1)
      end do
   end subroutine toy_relax_run
end module toy_relax
```

`tests/ccpp_fixtures/toy/toy_relax.meta` describes exactly that argument list, in order, with `dependencies = machine.F` and these attributes (all reals `kind = kind_phys`):

| arg | standard_name | units | dimensions | type | intent |
|---|---|---|---|---|---|
| `im` | `horizontal_loop_extent` | `count` | `()` | integer | in |
| `km` | `vertical_layer_dimension` | `count` | `()` | integer | in |
| `kmi` | `vertical_interface_dimension` | `count` | `()` | integer | in |
| `ntrac` | `number_of_tracers` | `count` | `()` | integer | in |
| `ntcw` | `index_of_cloud_liquid_water_mixing_ratio_in_tracer_concentration_array` | `index` | `()` | integer | in |
| `t` | `air_temperature` | `K` | `(horizontal_loop_extent,vertical_layer_dimension)` | real | in |
| `p` | `air_pressure` | `Pa` | same | real | in |
| `pint` | `air_pressure_at_interface` | `Pa` | `(horizontal_loop_extent,vertical_interface_dimension)` | real | in |
| `q` | `tracer_concentration` | `kg kg-1` | `(horizontal_loop_extent,vertical_layer_dimension,number_of_tracers)` | real | in |
| `slmsk` | `sea_land_ice_mask` | `flag` | `(horizontal_loop_extent)` | integer | in |
| `tau` | `toy_relaxation_time_scale` | `s` | `()` | real | in |
| `cp` | `specific_heat_of_dry_air_at_constant_pressure` | `J kg-1 K-1` | `()` | real | in |
| `dt` | `timestep_for_physics` | `s` | `()` | real | in |
| `do_heating` | `flag_for_toy_heating` | `flag` | `()` | logical | in |
| `lssav` | `flag_for_diagnostics` | `flag` | `()` | logical | in |
| `dtend` | `cumulative_change_of_state_variables` | `mixed` | `(horizontal_loop_extent,vertical_layer_dimension)` | real | inout, `optional = True` |
| `ten_t` | `tendency_of_air_temperature` | `K s-1` | `(horizontal_loop_extent,vertical_layer_dimension)` | real | out |
| `ten_q` | `tendency_of_tracer_concentration` | `kg kg-1 s-1` | `(horizontal_loop_extent,vertical_layer_dimension,number_of_tracers)` | real | out |
| `ktop` | `toy_top_level_index` | `index` | `(horizontal_loop_extent)` | integer | out |
| `colint` | `toy_column_integral` | `Pa K2 kg J-1` | `(horizontal_loop_extent)` | real | out |
| `pbot` | `surface_air_pressure` | `Pa` | `(horizontal_loop_extent)` | real | inout |
| `errmsg` | `ccpp_error_message` | `none` | `()` | character, `kind = len=*` | out |
| `errflg` | `ccpp_error_code` | `1` | `()` | integer | out |

`tests/ccpp_fixtures/toy/toy_relax_mapping.py`:

```python
MAPPING = {
    "scheme": "toy_relax",
    "module": "toy_relax",
    "class_name": "ToyRelax",
    "base": "ImplicitTendencyComponent",
    "vertical_order": "bottom_to_top",
    "sources": ["toy_relax.F90"],
    "args": {
        "im": {"role": "dimension", "of": "horizontal_loop_extent"},
        "km": {"role": "dimension", "of": "vertical_layer_dimension"},
        "kmi": {"role": "dimension", "of": "vertical_interface_dimension"},
        "ntrac": {"role": "dimension", "of": "number_of_tracers"},
        "ntcw": {"role": "tracer_index", "stack": "q", "of": "mass_fraction_of_cloud_liquid_water_in_air"},
        "t": {"role": "input", "name": "air_temperature", "units": "K"},
        "p": {"role": "input", "name": "air_pressure", "units": "Pa"},
        "pint": {"role": "input", "name": "air_pressure_on_interface_levels", "units": "Pa"},
        "q": {"role": "tracer_stack", "units": "kg kg^-1",
              "members": ["specific_humidity", "mass_fraction_of_cloud_liquid_water_in_air"]},
        "slmsk": {"role": "input", "name": "sea_land_ice_mask", "units": "dimensionless"},
        "tau": {"role": "config", "kwarg": "relaxation_time_scale", "default": 86400.0},
        "cp": {"role": "constant", "name": "heat_capacity_of_dry_air_at_constant_pressure", "units": "J kg^-1 K^-1"},
        "dt": {"role": "timestep"},
        "do_heating": {"role": "config", "kwarg": "do_heating", "default": True},
        "lssav": {"role": "fixed", "value": False},
        "dtend": {"role": "omit"},
        "ten_t": {"role": "tendency", "name": "air_temperature", "units": "K s^-1"},
        "ten_q": {"role": "tracer_tendency", "stack": "q", "units": "kg kg^-1 s^-1"},
        "ktop": {"role": "diagnostic", "name": "toy_top_level_index", "units": "dimensionless"},
        "colint": {"role": "diagnostic", "name": "toy_column_integral", "units": "Pa K^2 kg J^-1"},
        "pbot": {"role": "inout", "name": "surface_air_pressure", "units": "Pa",
                 "output_name": "toy_bottom_interface_pressure"},
        "errmsg": {"role": "error_message"},
        "errflg": {"role": "error_code"},
    },
}
```

**Interfaces:**
- Consumes: `MetaFile`, `parse_dimension`, `ccpp_units_to_sympl`, `CCPPUnitsError`, `names`.
- Produces:

```python
ROLES = ("dimension", "input", "inout", "tracer_stack", "tracer_index", "constant", "timestep", "config",
         "fixed", "omit", "diagnostic", "tendency", "tracer_tendency", "error_message", "error_code")

def scaffold_mapping(meta: MetaFile, table: str = None) -> dict      # table defaults to "<meta.name>_run"
def validate_mapping(meta: MetaFile, mapping: dict) -> list           # problem strings; [] when usable
def render_mapping(mapping: dict) -> str                              # Python source defining MAPPING, one arg per line
def load_mapping(path) -> dict                                        # runpy.run_path(path)["MAPPING"]; ValueError if absent
def unsupported_reason(arg: MetaArg) -> str                           # "" when the argument can be wrapped
```

- Mapping top-level keys: `scheme`, `module`, `class_name`, `base` (`"TendencyComponent"` or `"ImplicitTendencyComponent"`), `vertical_order` (`"bottom_to_top"` or `"top_to_bottom"`), `sources` (list of paths relative to the ccpp-physics root or the meta file's directory), `args` (dict local name → entry).
- Entry keys by role: `dimension`: `of`. `input`: `name`, `units`. `inout`: `name`, `units`, `output_name` (str or `None` to discard). `tracer_stack`: `members` (list of state names), `units`. `tracer_index`: `stack` (local name of a `tracer_stack` arg), `of` (state name; value passed is its 1-based position, 0 when not a member). `constant`: `name`, `units`; or `ratio` (`[[name, units], [name, units]]`) with optional `offset` (float, default 0.0), giving `first / second + offset`. `timestep`: none. `config`: `kwarg`, `default`. `fixed`: `value` (bool, int or float). `omit`: none. `diagnostic`: `name`, `units`. `tendency`: `name` (the state quantity), `units`. `tracer_tendency`: `stack`, `units`. `error_message`, `error_code`: none. `TODO`: `hint`.
- `unsupported_reason`: non-empty for a `type` outside `real`, `integer`, `logical` (except a `character` argument whose standard name is `ccpp_error_message`), for a `kind` that is neither empty nor `kind_phys` on a real, and for a dimension entry `parse_dimension` rejects.
- `scaffold_mapping` rules, first match wins: unsupported → `TODO` with the reason as hint; standard name `ccpp_error_message`/`ccpp_error_code` → error roles; a scalar integer whose standard name occurs as a dimension name in any argument's `dimensions` → `dimension`; standard name in `TIMESTEP_NAMES` → `timestep`; standard name in `CONSTANTS` → `constant`; an array whose last dimension is `number_of_tracers` with intent `in` → `tracer_stack` with `members: []` and hint-free (validation will demand members); with intent `out` → `tracer_tendency` with `stack` set to the scheme's only tracer stack (else `TODO`); `optional` arguments with units that cannot be converted → `omit`; arrays with intent `in` → `input` (`climt_name`, converted units); intent `inout` arrays → `inout` with `output_name: None`; intent `out` arrays whose standard name starts with `tendency_of_` and whose remainder maps (through `climt_name`) to the name of an `input` → `tendency`; other `out` arrays → `diagnostic`; everything else (scalar `in` flags, indices, tunable numbers) → `TODO` with hint `"scalar input: choose config, fixed, constant or tracer_index"`. `scheme`/`module` are `meta.name`; `class_name` is `meta.name` in CamelCase; `base` is `ImplicitTendencyComponent` when a `timestep` role was assigned, else `TendencyComponent`; `sources` is `[meta.name + ".F90"]`.
- `validate_mapping` reports, each as one string naming the argument: an argument of the run table missing from `args`; an `args` key that is not an argument; a role not in `ROLES` (this covers `TODO`); a missing required key for the role; `omit` on a non-optional argument; an `unsupported_reason` on an argument whose role is not `omit` or `fixed`; a role incompatible with the intent (`input`/`tracer_stack`/`constant`/`timestep`/`config`/`fixed`/`tracer_index` need `in`; `diagnostic`/`tendency`/`tracer_tendency` need `out`; `inout` needs `inout`); `units` that sympl cannot parse; a `tracer_index`/`tracer_tendency` whose `stack` is not a `tracer_stack` argument; an empty `members`; a `timestep` role with `base` `TendencyComponent`; a dimension used by a passed array that no `dimension`-role argument provides, or that cannot be measured from any `input`/`inout`/`tracer_stack` array; a `dimension` entry whose `of` is not used by any array; an unknown `base` or `vertical_order`; two outputs with the same `name`.

- [ ] **Step 1: Write the failing tests in `tests/test_ccpp_mapping.py`**

```python
import copy
from pathlib import Path

import pytest

FIX = Path(__file__).parent / "ccpp_fixtures"


def _toy():
    from climt.ccpp import load_mapping, read_meta
    return read_meta(FIX / "toy" / "toy_relax.meta"), load_mapping(FIX / "toy" / "toy_relax_mapping.py")


def test_toy_metadata_matches_the_fortran_argument_list():
    meta, _ = _toy()
    assert [a.name for a in meta.table("toy_relax_run").args] == [
        "im", "km", "kmi", "ntrac", "ntcw", "t", "p", "pint", "q", "slmsk", "tau", "cp", "dt",
        "do_heating", "lssav", "dtend", "ten_t", "ten_q", "ktop", "colint", "pbot", "errmsg", "errflg"]
    assert meta.dependencies == ("machine.F",)


def test_the_committed_toy_mapping_is_valid():
    from climt.ccpp import validate_mapping
    meta, mapping = _toy()
    assert validate_mapping(meta, mapping) == []


def test_scaffold_decides_what_the_metadata_determines():
    from climt.ccpp import scaffold_mapping
    meta, _ = _toy()
    scaffold = scaffold_mapping(meta)
    args = scaffold["args"]
    assert (scaffold["scheme"], scaffold["module"], scaffold["class_name"]) == ("toy_relax", "toy_relax", "ToyRelax")
    assert scaffold["base"] == "ImplicitTendencyComponent" and scaffold["vertical_order"] == "bottom_to_top"
    assert scaffold["sources"] == ["toy_relax.F90"]
    assert list(args) == [a.name for a in meta.table("toy_relax_run").args]
    assert args["im"] == {"role": "dimension", "of": "horizontal_loop_extent"}
    assert args["kmi"] == {"role": "dimension", "of": "vertical_interface_dimension"}
    assert args["ntrac"] == {"role": "dimension", "of": "number_of_tracers"}
    assert args["t"] == {"role": "input", "name": "air_temperature", "units": "K"}
    assert args["pint"] == {"role": "input", "name": "air_pressure_on_interface_levels", "units": "Pa"}
    assert args["q"] == {"role": "tracer_stack", "members": [], "units": "kg kg^-1"}
    assert args["slmsk"]["role"] == "input"
    assert args["cp"] == {"role": "constant", "name": "heat_capacity_of_dry_air_at_constant_pressure",
                          "units": "J kg^-1 K^-1"}
    assert args["dt"] == {"role": "timestep"}
    assert args["dtend"] == {"role": "omit"}
    assert args["ten_t"] == {"role": "tendency", "name": "air_temperature", "units": "K s^-1"}
    assert args["ten_q"] == {"role": "tracer_tendency", "stack": "q", "units": "kg kg^-1 s^-1"}
    assert args["ktop"] == {"role": "diagnostic", "name": "toy_top_level_index", "units": "dimensionless"}
    assert args["pbot"] == {"role": "inout", "name": "surface_air_pressure", "units": "Pa", "output_name": None}
    assert args["errmsg"] == {"role": "error_message"} and args["errflg"] == {"role": "error_code"}
    for undecided in ("ntcw", "tau", "do_heating", "lssav"):
        assert args[undecided]["role"] == "TODO" and args[undecided]["hint"]


def test_a_scaffold_is_not_valid_until_its_todos_are_resolved():
    from climt.ccpp import scaffold_mapping, validate_mapping
    meta, _ = _toy()
    problems = validate_mapping(meta, scaffold_mapping(meta))
    for name in ("ntcw", "tau", "do_heating", "lssav", "q"):
        assert any(name in p for p in problems), name


def test_render_and_load_round_trip(tmp_path):
    from climt.ccpp import load_mapping, render_mapping, scaffold_mapping
    meta, mapping = _toy()
    for original in (mapping, scaffold_mapping(meta)):
        path = tmp_path / "m.py"
        path.write_text(render_mapping(original))
        assert load_mapping(path) == original
    assert render_mapping(mapping).count("\n") >= len(mapping["args"])      # one argument per line
    (tmp_path / "empty.py").write_text("x = 1\n")
    with pytest.raises(ValueError):
        load_mapping(tmp_path / "empty.py")


def _broken(change):
    meta, mapping = _toy()
    mapping = copy.deepcopy(mapping)
    change(mapping)
    return meta, mapping


@pytest.mark.parametrize("change, fragment", [
    (lambda m: m["args"].pop("t"), "t"),
    (lambda m: m["args"].update(ghost={"role": "input", "name": "x", "units": "K"}), "ghost"),
    (lambda m: m["args"]["t"].update(role="sideways"), "t"),
    (lambda m: m["args"]["t"].pop("units"), "t"),
    (lambda m: m["args"]["t"].update(units="furlongs"), "t"),
    (lambda m: m["args"]["t"].update(role="omit"), "t"),                       # not optional
    (lambda m: m["args"]["ten_t"].update(role="input"), "ten_t"),              # intent out
    (lambda m: m["args"]["t"].update(role="diagnostic"), "t"),                 # intent in
    (lambda m: m["args"]["ntcw"].update(stack="t"), "ntcw"),
    (lambda m: m["args"]["q"].update(members=[]), "q"),
    (lambda m: m.update(base="TendencyComponent"), "dt"),
    (lambda m: m.update(base="Stepper"), "base"),
    (lambda m: m.update(vertical_order="inside_out"), "vertical_order"),
    (lambda m: m["args"]["kmi"].update(of="vertical_layer_dimension"), "vertical_interface_dimension"),
    (lambda m: m["args"]["colint"].update(name="toy_top_level_index"), "toy_top_level_index"),
    (lambda m: m["args"]["errmsg"].update(role="fixed", value=0), "errmsg"),   # character argument
])
def test_validation_names_each_problem(change, fragment):
    from climt.ccpp import validate_mapping
    problems = validate_mapping(*_broken(change))
    assert problems and any(fragment in p for p in problems), problems


def test_constant_ratio_entries_are_valid():
    from climt.ccpp import validate_mapping
    meta, mapping = _broken(lambda m: m["args"].__setitem__("cp", {
        "role": "constant", "offset": -1.0,
        "ratio": [["gas_constant_of_vapor_phase", "J kg^-1 K^-1"], ["gas_constant_of_dry_air", "J kg^-1 K^-1"]]}))
    assert validate_mapping(meta, mapping) == []


def test_unsupported_arguments_are_marked_not_fatal():
    from climt.ccpp import parse_meta, scaffold_mapping, unsupported_reason, validate_mapping
    text = (FIX / "toy" / "toy_relax.meta").read_text()
    text += ("[ctl]\n  standard_name = toy_control\n  units = DDT\n  dimensions = ()\n"
             "  type = toy_control_type\n  intent = in\n"
             "[snow]\n  standard_name = toy_snow\n  units = K\n"
             "  dimensions = (horizontal_loop_extent,lower_bound_of_snow:upper_bound_of_snow)\n"
             "  type = real\n  kind = kind_phys\n  intent = in\n"
             "[label]\n  standard_name = toy_label\n  units = none\n  dimensions = ()\n"
             "  type = character\n  kind = len=3\n  intent = in\n"
             "[dyn]\n  standard_name = toy_dyn\n  units = K\n  dimensions = ()\n"
             "  type = real\n  kind = kind_dyn\n  intent = in\n")
    meta = parse_meta(text)
    table = meta.table("toy_relax_run")
    for name in ("ctl", "snow", "label", "dyn"):
        assert unsupported_reason(table.arg(name))
    assert unsupported_reason(table.arg("t")) == "" and unsupported_reason(table.arg("errmsg")) == ""
    scaffold = scaffold_mapping(meta)
    for name in ("ctl", "snow", "label", "dyn"):
        assert scaffold["args"][name]["role"] == "TODO"
    problems = validate_mapping(meta, scaffold)
    assert all(any(name in p for p in problems) for name in ("ctl", "snow", "label", "dyn"))


def test_scaffold_of_real_ysu_metadata_classifies_most_arguments():
    from climt.ccpp import read_meta, scaffold_mapping
    scaffold = scaffold_mapping(read_meta(FIX / "meta" / "ysuvdif.meta"))
    args = scaffold["args"]
    assert len(args) == 63 and scaffold["base"] == "ImplicitTendencyComponent"
    assert args["ux"] == {"role": "input", "name": "eastward_wind", "units": "m s^-1"}
    assert args["qx"]["role"] == "tracer_stack" and args["ten_q"]["role"] == "tracer_tendency"
    assert args["dtend"] == {"role": "omit"}
    assert args["kpbl1d"]["role"] == "diagnostic" and args["hpbl"]["role"] == "diagnostic"
    assert args["dt"] == {"role": "timestep"}
    assert args["errflg"] == {"role": "error_code"}
    todo = [name for name, entry in args.items() if entry["role"] == "TODO"]
    assert len(todo) <= 25, todo
```

- [ ] **Step 2: Run and confirm failure**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_mapping.py -q`
Expected: FAIL with `ImportError`.

- [ ] **Step 3: Write the toy fixtures and implement `climt/ccpp/mapping.py`**

If the YSU scaffold leaves more than 25 `TODO`s because CCPP standard names for constants or the timestep differ from the tables in `names.py`, extend those tables (the names are in `tests/ccpp_fixtures/meta/ysuvdif.meta`) rather than loosening the test.

- [ ] **Step 4: Run the tests and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_mapping.py tests/test_ccpp_units_names.py tests/test_ccpp_meta.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/ccpp/mapping.py climt/ccpp/__init__.py tests/test_ccpp_mapping.py tests/ccpp_fixtures/toy
git commit -m "feat(ccpp): scaffold and validate per-scheme mappings; toy scheme fixture"
```

---

### Task 4: The spec and the Fortran wrapper

**Files:**
- Create: `climt/ccpp/spec.py`, `climt/ccpp/emit_fortran.py`, `tests/test_ccpp_emit_fortran.py`, `tests/ccpp_helpers.py`
- Modify: `climt/ccpp/__init__.py`

**Interfaces:**
- Consumes: Tasks 1–3.
- Produces:

```python
def build_spec(meta: MetaFile, mapping: dict) -> dict     # ValueError listing validate_mapping's problems if any
def emit_capi(spec: dict) -> str                           # Fortran source of <scheme>_capi.F90
def emit_cdef(spec: dict) -> str                           # one C declaration, ending in ";"
```

- The spec (a plain JSON-serialisable dict), keys exactly:
  - `scheme`, `module`, `class_name`, `base`, `vertical_order`, `sources` — copied from the mapping.
  - `function`: `"<scheme>_run_c"`.
  - `dependencies`: `list(meta.dependencies)`.
  - `dimensions`: dimension standard names in order of first use across the run table's passed arrays (toy: `["horizontal_loop_extent", "vertical_layer_dimension", "vertical_interface_dimension", "number_of_tracers"]`).
  - `dimension_args`: `{local name: dimension standard name}` for `dimension`-role arguments.
  - `fixed`: `{local name: value}`; `omitted`: list of local names.
  - `c_args`: a list, in run-table order, of every argument whose role is `input`, `inout`, `tracer_stack`, `tracer_index`, `constant`, `timestep`, `config`, `diagnostic`, `tendency` or `tracer_tendency`. Each item: `arg` (local name), `role`, `ctype` (`"double"` or `"int"`; logicals are `"int"`), `logical` (bool), `intent`, `dims` (list of `[dimension standard name, lower bound]` pairs, empty for scalars), plus the mapping entry's own keys other than `role`.
  - `error_message`, `error_code`: local names, or `None` when the scheme has none.
  - `call_order`: the run table's local names in order (the wrapper needs every argument, including fixed and error ones).
- C declaration: `int <scheme>_run_c(int n0, int n1, ..., <one parameter per c_arg>, char *errmsg, int errmsg_len);` where `n<i>` is the size of `dimensions[i]`, scalars are passed by value (`double x` / `int x`), arrays as `double *x` / `int *x`, parameter names are the local names.
- The wrapper: `subroutine <scheme>_run_c(...) bind(C, name="<scheme>_run_c")` as a function returning `integer(c_int)`; `use, intrinsic :: iso_c_binding`; `use <module>, only: <scheme>_run`. Array dummies are declared with reversed extents (a Python `(ncol, nlev, ntrac)` array is `x(ntrac, nlev, ncol)` here); local copies have the scheme's shape and lower bounds; input copies permute the axes; with `vertical_order == "top_to_bottom"` the copy also reverses every axis whose dimension is in `VERTICAL_DIMENSIONS`, in both directions. The scheme is called with keyword arguments for every non-omitted argument (`name=local`), fixed values as literals (`.true.`/`.false.` for bools), dimension arguments from `n<i>`, logicals converted with `/= 0`. After the call, `out`/`inout` copies are written back, the Fortran message is copied into `errmsg` (at most `errmsg_len - 1` characters, NUL-terminated), and the function result is the error code (0 if none).
- Produces, in `tests/ccpp_helpers.py`:

```python
FIX = Path(__file__).parent / "ccpp_fixtures"
needs_gfortran = pytest.mark.skipif(shutil.which("gfortran") is None, reason="gfortran not available")

def toy_meta_and_mapping() -> tuple                # (MetaFile, mapping dict)
def toy_inputs(ncol=3, nlev=5, seed=0) -> dict     # raw arrays, shapes (ncol, nlev) etc., keys below
def toy_reference(inputs, tau=86400.0, cp=1004.0, dt=600.0, do_heating=True) -> dict
```

  `toy_inputs` returns float64 C-contiguous arrays: `air_pressure_on_interface_levels` `(ncol, nlev+1)` decreasing with index from `1.0e5 + 500*col` to `2000.0`; `air_pressure` the mid-points; `air_temperature` `250 + 40*p/1e5 + rng.normal(0, 1)`; `specific_humidity` and `mass_fraction_of_cloud_liquid_water_in_air` positive random `(ncol, nlev)`; `sea_land_ice_mask` `(ncol,)` alternating 0, 1 (float64, as sympl hands over state); `surface_air_pressure` `(ncol,)` of `9.0e4`. `toy_reference` reimplements `toy_relax_run` in NumPy with loops over the same indices and returns `ten_t`, `ten_q` `(ncol, nlev, 2)` with the cloud-water slot zeroed (`ntcw = 2`), `ktop` (1-based, `intc`), `colint`, `pbot`.

- [ ] **Step 1: Write the failing tests in `tests/test_ccpp_emit_fortran.py`**

```python
import json
import re
import shutil
import subprocess

import pytest

from .ccpp_helpers import FIX, needs_gfortran, toy_meta_and_mapping


def _spec(**mapping_changes):
    from climt.ccpp import build_spec
    meta, mapping = toy_meta_and_mapping()
    mapping = dict(mapping, **mapping_changes)
    return build_spec(meta, mapping)


def test_spec_fixes_the_argument_order():
    spec = _spec()
    json.dumps(spec)                                              # plain data
    assert spec["function"] == "toy_relax_run_c" and spec["dependencies"] == ["machine.F"]
    assert spec["dimensions"] == ["horizontal_loop_extent", "vertical_layer_dimension",
                                  "vertical_interface_dimension", "number_of_tracers"]
    assert spec["dimension_args"] == {"im": "horizontal_loop_extent", "km": "vertical_layer_dimension",
                                      "kmi": "vertical_interface_dimension", "ntrac": "number_of_tracers"}
    assert spec["fixed"] == {"lssav": False} and spec["omitted"] == ["dtend"]
    assert (spec["error_message"], spec["error_code"]) == ("errmsg", "errflg")
    assert [a["arg"] for a in spec["c_args"]] == [
        "ntcw", "t", "p", "pint", "q", "slmsk", "tau", "cp", "dt", "do_heating",
        "ten_t", "ten_q", "ktop", "colint", "pbot"]
    by = {a["arg"]: a for a in spec["c_args"]}
    assert by["t"]["dims"] == [["horizontal_loop_extent", 1], ["vertical_layer_dimension", 1]]
    assert by["q"]["dims"][-1] == ["number_of_tracers", 1] and by["q"]["members"][0] == "specific_humidity"
    assert (by["slmsk"]["ctype"], by["ktop"]["ctype"], by["t"]["ctype"]) == ("int", "int", "double")
    assert by["do_heating"]["ctype"] == "int" and by["do_heating"]["logical"] is True
    assert by["tau"]["dims"] == [] and by["tau"]["kwarg"] == "relaxation_time_scale"
    assert by["pbot"]["intent"] == "inout" and by["pbot"]["output_name"] == "toy_bottom_interface_pressure"
    assert spec["call_order"][0] == "im" and spec["call_order"][-1] == "errflg" and len(spec["call_order"]) == 23


def test_build_spec_refuses_an_invalid_mapping():
    from climt.ccpp import build_spec
    meta, mapping = toy_meta_and_mapping()
    mapping = dict(mapping, args={k: v for k, v in mapping["args"].items() if k != "t"})
    with pytest.raises(ValueError, match="t"):
        build_spec(meta, mapping)


def test_c_declaration():
    from climt.ccpp import emit_cdef
    cdef = " ".join(emit_cdef(_spec()).split())
    assert cdef == (
        "int toy_relax_run_c(int n0, int n1, int n2, int n3, int ntcw, double *t, double *p, double *pint, "
        "double *q, int *slmsk, double tau, double cp, double dt, int do_heating, double *ten_t, "
        "double *ten_q, int *ktop, double *colint, double *pbot, char *errmsg, int errmsg_len);")


def test_wrapper_source_has_the_expected_structure():
    from climt.ccpp import emit_capi
    src = emit_capi(_spec())
    low = src.lower()
    assert 'bind(c, name="toy_relax_run_c")' in low
    assert "use, intrinsic :: iso_c_binding" in low
    assert re.search(r"use toy_relax, only: toy_relax_run", low)
    for keyword in ("im=", "km=", "kmi=", "ntrac=", "ntcw=", "t=", "q=", "lssav=.false.", "errmsg=", "errflg="):
        assert keyword in low.replace(" ", ""), keyword
    assert "dtend" not in low                                     # omitted optional argument
    assert "/= 0" in src                                          # logical conversion
    assert "c_null_char" in low
    assert max(len(line) for line in src.splitlines()) <= 132


def test_no_flip_by_default_and_a_flip_when_asked():
    from climt.ccpp import emit_capi
    default = emit_capi(_spec())
    flipped = emit_capi(_spec(vertical_order="top_to_bottom"))
    assert default != flipped
    assert "top_to_bottom" not in default.lower() or "no vertical flip" in default.lower()
    assert len(flipped) > len(default)


@needs_gfortran
def test_generated_wrapper_compiles(tmp_path):
    from climt.ccpp import emit_capi
    for order in ("bottom_to_top", "top_to_bottom"):
        (tmp_path / "toy_relax_capi.F90").write_text(emit_capi(_spec(vertical_order=order)))
        for name in ("machine.F", "toy_relax.F90"):
            shutil.copy(FIX / "toy" / name, tmp_path / name)
        subprocess.run(["gfortran", "-c", "-fPIC", "-ffree-line-length-none", "-Wall", "-Werror=conversion",
                        "machine.F", "toy_relax.F90", "toy_relax_capi.F90"],
                       cwd=tmp_path, check=True, capture_output=True, text=True)
        assert (tmp_path / "toy_relax_capi.o").exists()
```

- [ ] **Step 2: Run and confirm failure**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_emit_fortran.py -q`
Expected: FAIL with `ImportError`.

- [ ] **Step 3: Implement `spec.py`, `emit_fortran.py` and `tests/ccpp_helpers.py`**

Generate the axis permutation with explicit `do` loops (clear, and correct for any rank) rather than `reshape(..., order=...)`. Keep emitted lines under 132 characters with continuation lines. Name the reversed-extent dummies `<local>_c` and the scheme-shaped locals by their local names.

- [ ] **Step 4: Run the tests and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_emit_fortran.py tests/test_ccpp_mapping.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/ccpp/spec.py climt/ccpp/emit_fortran.py climt/ccpp/__init__.py tests/ccpp_helpers.py tests/test_ccpp_emit_fortran.py
git commit -m "feat(ccpp): generate the bind(C) wrapper and its C declaration from one spec"
```

---

### Task 5: Build and call — numerical parity on the toy scheme

**Files:**
- Create: `climt/ccpp/build.py`, `climt/ccpp/runtime.py`, `tests/test_ccpp_runtime.py`
- Modify: `climt/ccpp/__init__.py`, `tests/ccpp_helpers.py` (add the session-scoped `toy_library` fixture, registered through `tests/conftest.py` with `from .ccpp_helpers import toy_library  # noqa: F401`)

**Interfaces:**
- Consumes: `build_spec`, `emit_capi`, `emit_cdef`, the toy fixtures and helpers.
- Produces:

```python
class CCPPBuildError(RuntimeError): ...        # carries the failing command and its stderr
class CCPPSchemeError(RuntimeError): ...       # attributes: scheme, code, message

def build_extension(spec: dict, source_dirs, out_dir, fc="gfortran", fflags=()) -> pathlib.Path
    # Writes <scheme>_capi.F90 and spec.json into out_dir, compiles spec["dependencies"], spec["sources"] and the
    # wrapper (each located by searching source_dirs in order, dependencies also relative to the directory of the
    # first source), builds the CFFI module "_<scheme>_cffi" in out_dir and returns the path of the built
    # extension. Raises CCPPBuildError on any failure, including a source that cannot be found.

def load_extension(path)                        # -> (ffi, lib) from a built extension file

def call_scheme(ffi, lib, spec, raw_state, timestep_seconds=None, config=None) -> tuple
    # -> (tendencies: dict, diagnostics: dict) of freshly allocated arrays
```

- Compile flags always include `-fPIC -ffree-line-length-none -O2`; `fflags` are appended. Module files and objects go in `out_dir/_build`. The CFFI link line includes the Fortran runtime (`gfortran -print-file-name=libgfortran.dylib` or `.so` gives its directory).
- `call_scheme`:
  - inputs come from `raw_state[name]`, converted with `np.ascontiguousarray(..., dtype=float64 or intc)`; a tracer stack is `np.stack([raw_state[m] for m in members], axis=-1)`; none of the caller's arrays is modified (an `inout` argument is copied first).
  - dimension sizes are measured from the first input, `inout` or tracer-stack array that uses each dimension (adding `lower - 1` back for a lower bound other than 1); an input whose shape disagrees with the sizes raises `ValueError` naming it.
  - `constant` values come from `sympl.get_constant(name, units)` (or the ratio form); `timestep` is `timestep_seconds` (`ValueError` if `None`); `config` values come from the `config` dict by `kwarg`, falling back to the entry's `default`; a `tracer_index` is the 1-based index of `of` in the stack's `members`, or 0.
  - outputs are allocated from `dims`; `tendency` → `tendencies[name]`; `tracer_tendency` → one `tendencies[member]` per member (contiguous copies); `diagnostic` → `diagnostics[name]`; `inout` with an `output_name` → `diagnostics[output_name]`.
  - a non-zero return value raises `CCPPSchemeError` whose `message` is the scheme's text with trailing blanks stripped, and whose `str()` contains the scheme name, the message and the code.

- [ ] **Step 1: Write the failing tests in `tests/test_ccpp_runtime.py`**

```python
import numpy as np
import pytest

from .ccpp_helpers import needs_gfortran, toy_inputs, toy_reference

pytest.importorskip("cffi")
pytestmark = needs_gfortran

RTOL = 1e-13


def _call(toy_library, inputs, **kwargs):
    from climt.ccpp import call_scheme
    ffi, lib, spec = toy_library
    kwargs.setdefault("timestep_seconds", 600.0)
    return call_scheme(ffi, lib, spec, inputs, **kwargs)


def _check(tend, diag, ref):
    np.testing.assert_allclose(tend["air_temperature"], ref["ten_t"], rtol=RTOL)
    np.testing.assert_allclose(tend["specific_humidity"], ref["ten_q"][..., 0], rtol=RTOL)
    assert np.all(tend["mass_fraction_of_cloud_liquid_water_in_air"] == 0.0)
    np.testing.assert_array_equal(diag["toy_top_level_index"], ref["ktop"])
    np.testing.assert_allclose(diag["toy_column_integral"], ref["colint"], rtol=RTOL)
    np.testing.assert_allclose(diag["toy_bottom_interface_pressure"], ref["pbot"], rtol=RTOL)


def test_matches_the_numpy_reference(toy_library):
    import sympl
    inputs = toy_inputs(ncol=3, nlev=5)
    before = {k: v.copy() for k, v in inputs.items()}
    cp = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    tend, diag = _call(toy_library, inputs)
    _check(tend, diag, toy_reference(inputs, cp=cp))
    assert set(tend) == {"air_temperature", "specific_humidity", "mass_fraction_of_cloud_liquid_water_in_air"}
    assert set(diag) == {"toy_top_level_index", "toy_column_integral", "toy_bottom_interface_pressure"}
    assert tend["air_temperature"].shape == (3, 5) and diag["toy_top_level_index"].shape == (3,)
    assert diag["toy_top_level_index"].dtype.kind == "i"
    assert len(set(diag["toy_top_level_index"].tolist())) >= 1 and 1 <= diag["toy_top_level_index"].min()
    for key in inputs:                                            # nothing the caller owns was modified
        np.testing.assert_array_equal(inputs[key], before[key])


def test_orientation_is_not_flipped(toy_library):
    # ktop is the lowest index (surface side) with p < 500 hPa; a flipped wrapper would report nlev + 1 - ktop.
    inputs = toy_inputs(ncol=2, nlev=8)
    _, diag = _call(toy_library, inputs)
    p = inputs["air_pressure"]
    expected = [int(np.argmax(p[i] < 50000.0)) + 1 for i in range(2)]
    assert diag["toy_top_level_index"].tolist() == expected
    assert all(1 < k < 8 for k in expected)                       # the test is not vacuous


@pytest.mark.parametrize("ncol, nlev", [(1, 1), (1, 7), (6, 1), (4, 9)])
def test_degenerate_and_odd_shapes(toy_library, ncol, nlev):
    import sympl
    inputs = toy_inputs(ncol=ncol, nlev=nlev, seed=ncol * 10 + nlev)
    cp = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    tend, diag = _call(toy_library, inputs)
    _check(tend, diag, toy_reference(inputs, cp=cp))
    assert tend["air_temperature"].shape == (ncol, nlev)


def test_non_contiguous_and_float32_inputs_give_identical_results(toy_library):
    inputs = toy_inputs(ncol=3, nlev=5)
    tend, diag = _call(toy_library, inputs)
    awkward = dict(inputs)
    awkward["air_temperature"] = np.asfortranarray(inputs["air_temperature"])
    awkward["air_pressure"] = inputs["air_pressure"].T.copy().T          # a transposed view
    awkward["sea_land_ice_mask"] = inputs["sea_land_ice_mask"].tolist()
    tend2, diag2 = _call(toy_library, awkward)
    np.testing.assert_array_equal(tend2["air_temperature"], tend["air_temperature"])
    np.testing.assert_array_equal(diag2["toy_column_integral"], diag["toy_column_integral"])
    single = dict(inputs, air_temperature=inputs["air_temperature"].astype("float32"))
    tend3, _ = _call(toy_library, single)
    np.testing.assert_allclose(tend3["air_temperature"], tend["air_temperature"], rtol=1e-5)


def test_config_fixed_and_tracer_index_reach_the_scheme(toy_library):
    import sympl
    inputs = toy_inputs()
    cp = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    tend, diag = _call(toy_library, inputs, config={"relaxation_time_scale": 3600.0})
    _check(tend, diag, toy_reference(inputs, cp=cp, tau=3600.0))
    cold, _ = _call(toy_library, inputs, config={"do_heating": False})
    assert np.all(cold["air_temperature"] == 0.0)
    short, _ = _call(toy_library, inputs, timestep_seconds=60.0)
    np.testing.assert_allclose(short["air_temperature"],
                               toy_reference(inputs, cp=cp, dt=60.0)["ten_t"], rtol=RTOL)


def test_a_scheme_error_becomes_a_python_exception(toy_library):
    from climt.ccpp import CCPPSchemeError
    with pytest.raises(CCPPSchemeError) as caught:
        _call(toy_library, toy_inputs(), config={"relaxation_time_scale": -1.0})
    assert caught.value.code == 1 and caught.value.scheme == "toy_relax"
    assert caught.value.message == "toy_relax_run: tau must be positive"
    assert "toy_relax" in str(caught.value) and "tau must be positive" in str(caught.value)


def test_bad_calls_are_reported_before_reaching_fortran(toy_library):
    inputs = toy_inputs(ncol=3, nlev=5)
    with pytest.raises(ValueError, match="timestep"):
        _call(toy_library, inputs, timestep_seconds=None)
    wrong = dict(inputs, air_pressure=inputs["air_pressure"][:, :-1])
    with pytest.raises(ValueError, match="air_pressure"):
        _call(toy_library, wrong)
    missing = {k: v for k, v in inputs.items() if k != "specific_humidity"}
    with pytest.raises(KeyError, match="specific_humidity"):
        _call(toy_library, missing)


def test_a_top_to_bottom_build_flips_levels_in_and_out(tmp_path):
    from climt.ccpp import build_extension, build_spec, call_scheme, load_extension
    from .ccpp_helpers import FIX, toy_meta_and_mapping
    import sympl
    meta, mapping = toy_meta_and_mapping()
    spec = build_spec(meta, dict(mapping, scheme="toy_relax", vertical_order="top_to_bottom"))
    ffi, lib = load_extension(build_extension(spec, [FIX / "toy"], tmp_path))
    inputs = toy_inputs(ncol=2, nlev=6)
    flipped = {k: (v[:, ::-1].copy() if v.ndim == 2 else v) for k, v in inputs.items()}
    cp = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    tend, diag = call_scheme(ffi, lib, spec, flipped, timestep_seconds=600.0)
    ref = toy_reference(inputs, cp=cp)
    np.testing.assert_allclose(tend["air_temperature"][:, ::-1], ref["ten_t"], rtol=RTOL)
    np.testing.assert_allclose(diag["toy_column_integral"], ref["colint"], rtol=RTOL)


def test_build_failures_are_reported(tmp_path):
    from climt.ccpp import CCPPBuildError, build_extension, build_spec
    from .ccpp_helpers import toy_meta_and_mapping
    spec = build_spec(*toy_meta_and_mapping())
    with pytest.raises(CCPPBuildError, match="toy_relax.F90"):
        build_extension(spec, [tmp_path / "nowhere"], tmp_path / "out")
```

`toy_library` (session scope) builds the toy extension once into `tmp_path_factory.mktemp("toy_ccpp")` and yields `(ffi, lib, spec)`; it skips when gfortran or cffi is missing.

- [ ] **Step 2: Run and confirm failure**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_runtime.py -q`
Expected: errors (`ImportError` / fixture `toy_library` not found).

- [ ] **Step 3: Implement `build.py`, `runtime.py` and the `toy_library` fixture**

Use CFFI's out-of-line API mode: `ffibuilder.cdef(emit_cdef(spec))`, `ffibuilder.set_source("_<scheme>_cffi", emit_cdef(spec), extra_objects=[...], libraries=["gfortran"], library_dirs=[...])`, `ffibuilder.compile(tmpdir=out_dir)`. Load with `importlib.util.spec_from_file_location`, giving each loaded module a unique name so two builds of the same scheme (the flip test) can coexist in one process. Pass arrays with `ffi.from_buffer("double[]", array)` / `"int[]"`.

- [ ] **Step 4: Run the tests and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_runtime.py tests/test_ccpp_emit_fortran.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/ccpp/build.py climt/ccpp/runtime.py climt/ccpp/__init__.py tests/ccpp_helpers.py tests/conftest.py tests/test_ccpp_runtime.py
git commit -m "feat(ccpp): build a scheme's CFFI extension and call it from NumPy arrays"
```

---

### Task 6: Generated component, port stub, fixtures and parity test

**Files:**
- Create: `climt/ccpp/emit_python.py`, `tests/test_ccpp_component.py`
- Modify: `climt/ccpp/runtime.py` (fixture functions, `load_generated_library`), `climt/ccpp/__init__.py`

**Interfaces:**
- Consumes: `build_spec`, `build_extension`, `load_extension`, `call_scheme`.
- Produces:

```python
def emit_component(spec: dict) -> str     # source of component.py
def emit_port_stub(spec: dict) -> str     # source of port.py
def emit_parity_test(spec: dict) -> str   # source of test_<scheme>_parity.py
def generate_package(meta, mapping, out_dir) -> dict
    # writes into out_dir: __init__.py, <scheme>_capi.F90, spec.json, component.py, port.py,
    # test_<scheme>_parity.py; returns the spec; ValueError (listing problems) if the mapping is invalid.
    # Never overwrites an existing port.py.

# runtime.py
def load_generated_library(package_dir) -> tuple                # (ffi, lib, spec); CCPPBuildError telling the user to run
                                                                # `python -m climt.ccpp build` if no extension is there
def record_fixture(path, component, state, timestep=None) -> None
def load_fixture(path) -> dict                                  # {"inputs": {...}, "timestep": float|None,
                                                                #  "tendencies": {...}, "diagnostics": {...}}
def check_against_fixture(component, path, rtol=1e-12, atol=0.0) -> dict
    # runs component.array_call on the fixture's inputs; returns {output name: max relative error};
    # AssertionError naming the first output beyond tolerance; integer outputs must match exactly
```

- Generated `component.py` defines `SPEC` (the spec as a literal), `INPUT_PROPERTIES`, `TENDENCY_PROPERTIES`, `DIAGNOSTIC_PROPERTIES`, and `class <ClassName>(<base>)` with those properties, an `__init__(self, <one keyword per config arg, with its default>, **kwargs)` that stores the config and calls `super().__init__(**kwargs)`, and `array_call(self, raw_state[, timestep])` returning `call_scheme(...)` using the library loaded lazily from its own directory. Property dims follow the Global Constraints; each tracer-stack member is an input (and, for a `tracer_tendency`, a tendency) with dims `["*", "mid_levels"]` and the stack's units. An `inout` argument appears in the inputs under `name` and, when `output_name` is set, in the diagnostics.
- Generated `port.py` defines `class <ClassName>Python(<base>)` whose three property dicts are imported from `component.py` (the same objects), with the same `__init__` keywords, and an `array_call` that raises `NotImplementedError("<ClassName>Python is not ported yet")`.
- Generated `test_<scheme>_parity.py` is a pytest module that, for every `*.npz` in a `fixtures` directory next to it, runs `check_against_fixture(<ClassName>Python(), path)`; with no fixtures it has one test that is skipped with reason `"no fixtures recorded"`.
- `record_fixture` calls `component(state, timestep)` (or `component(state)` when `timestep` is `None`) while capturing the `raw_state` and outputs of the underlying `array_call`, and saves them with `np.savez` under keys `input/<name>`, `tendency/<name>`, `diagnostic/<name>` and `timestep`.

- [ ] **Step 1: Write the failing tests in `tests/test_ccpp_component.py`**

```python
import importlib.util
import subprocess
import sys
from datetime import timedelta

import numpy as np
import pytest

from .ccpp_helpers import FIX, needs_gfortran, toy_meta_and_mapping

pytest.importorskip("cffi")


def _generate(out_dir):
    from climt.ccpp import generate_package
    meta, mapping = toy_meta_and_mapping()
    return generate_package(meta, mapping, out_dir)


def _import(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def toy_package(tmp_path_factory):
    from climt.ccpp import build_extension
    if not __import__("shutil").which("gfortran"):
        pytest.skip("gfortran not available")
    out = tmp_path_factory.mktemp("generated") / "toy_relax"
    spec = _generate(out)
    build_extension(spec, [FIX / "toy"], out)
    sys.path.insert(0, str(out.parent))
    yield out
    sys.path.remove(str(out.parent))


def _state(ncol=3, nlev=5):
    import sympl
    from .ccpp_helpers import toy_inputs
    raw = toy_inputs(ncol=ncol, nlev=nlev)
    units = {"air_pressure_on_interface_levels": "Pa", "air_pressure": "Pa", "air_temperature": "degK",
             "specific_humidity": "kg/kg", "mass_fraction_of_cloud_liquid_water_in_air": "kg/kg",
             "sea_land_ice_mask": "dimensionless", "surface_air_pressure": "hPa"}
    state = {"time": sympl.datetime(2000, 1, 1)}
    for name, values in raw.items():
        dims = {1: ["lat"], 2: ["lat", "interface_levels" if "interface" in name else "mid_levels"]}[values.ndim]
        if name == "surface_air_pressure":
            values = values / 100.0                               # stored in hPa: sympl must convert
        state[name] = sympl.DataArray(values.copy(), dims=dims, attrs={"units": units[name]})
    return state, raw


def test_generate_writes_the_package_and_refuses_bad_mappings(tmp_path):
    from climt.ccpp import generate_package
    spec = _generate(tmp_path / "toy_relax")
    names = sorted(p.name for p in (tmp_path / "toy_relax").iterdir())
    assert names == ["__init__.py", "component.py", "port.py", "spec.json", "test_toy_relax_parity.py",
                     "toy_relax_capi.F90"]
    assert spec["class_name"] == "ToyRelax"
    (tmp_path / "toy_relax" / "port.py").write_text("# hand-written port in progress\n")
    _generate(tmp_path / "toy_relax")                             # regenerate
    assert (tmp_path / "toy_relax" / "port.py").read_text() == "# hand-written port in progress\n"
    meta, mapping = toy_meta_and_mapping()
    bad = dict(mapping, args={k: v for k, v in mapping["args"].items() if k != "t"})
    with pytest.raises(ValueError, match="t"):
        generate_package(meta, bad, tmp_path / "bad")
    assert not (tmp_path / "bad" / "component.py").exists()


def test_generated_sources_are_valid_python_and_flake8_clean(tmp_path):
    out = tmp_path / "toy_relax"
    _generate(out)
    for name in ("component.py", "port.py", "test_toy_relax_parity.py", "__init__.py"):
        compile((out / name).read_text(), name, "exec")
    result = subprocess.run([sys.executable, "-m", "flake8", "--max-line-length=150", str(out)],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stdout


def test_component_without_a_built_extension_explains_what_to_do(tmp_path):
    from climt.ccpp import CCPPBuildError
    out = tmp_path / "toy_relax"
    _generate(out)
    module = _import(out / "component.py", "unbuilt_toy_component")
    component = module.ToyRelax()                                 # constructing does not need the library
    with pytest.raises(CCPPBuildError, match="climt.ccpp build"):
        component.array_call({}, timedelta(seconds=600))


@needs_gfortran
def test_generated_component_is_a_working_sympl_component(toy_package):
    import sympl
    from toy_relax.component import ToyRelax
    from .ccpp_helpers import toy_reference
    component = ToyRelax(relaxation_time_scale=7200.0)
    assert isinstance(component, sympl.ImplicitTendencyComponent)
    assert component.input_properties["air_temperature"] == {"dims": ["*", "mid_levels"], "units": "K"}
    assert component.input_properties["air_pressure_on_interface_levels"]["dims"] == ["*", "interface_levels"]
    assert component.input_properties["sea_land_ice_mask"]["dims"] == ["*"]
    assert component.input_properties["specific_humidity"] == {"dims": ["*", "mid_levels"], "units": "kg kg^-1"}
    assert set(component.tendency_properties) == {
        "air_temperature", "specific_humidity", "mass_fraction_of_cloud_liquid_water_in_air"}
    assert component.tendency_properties["air_temperature"]["units"] == "K s^-1"
    assert set(component.diagnostic_properties) == {
        "toy_top_level_index", "toy_column_integral", "toy_bottom_interface_pressure"}
    state, raw = _state()
    tendencies, diagnostics = component(state, timedelta(seconds=600))
    cp = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
    ref = toy_reference(raw, cp=cp, tau=7200.0)
    np.testing.assert_allclose(tendencies["air_temperature"].values, ref["ten_t"], rtol=1e-12)
    assert tendencies["air_temperature"].dims == ("lat", "mid_levels")
    np.testing.assert_allclose(diagnostics["toy_bottom_interface_pressure"].values, ref["pbot"], rtol=1e-12)
    np.testing.assert_array_equal(diagnostics["toy_top_level_index"].values, ref["ktop"])


@needs_gfortran
def test_a_scheme_error_surfaces_through_the_component(toy_package):
    from climt.ccpp import CCPPSchemeError
    from toy_relax.component import ToyRelax
    state, _ = _state()
    with pytest.raises(CCPPSchemeError, match="tau must be positive"):
        ToyRelax(relaxation_time_scale=0.0)(state, timedelta(seconds=600))


@needs_gfortran
def test_port_stub_shares_properties_and_is_not_implemented(toy_package):
    from toy_relax import component, port
    assert port.ToyRelaxPython.input_properties is component.INPUT_PROPERTIES
    assert port.ToyRelaxPython.tendency_properties is component.TENDENCY_PROPERTIES
    assert port.ToyRelaxPython.diagnostic_properties is component.DIAGNOSTIC_PROPERTIES
    state, _ = _state()
    with pytest.raises(NotImplementedError, match="ToyRelaxPython"):
        port.ToyRelaxPython()(state, timedelta(seconds=600))


@needs_gfortran
def test_fixtures_record_the_oracle_and_judge_a_port(toy_package, tmp_path):
    from climt.ccpp import check_against_fixture, load_fixture, record_fixture
    from toy_relax.component import ToyRelax
    state, raw = _state()
    path = tmp_path / "case.npz"
    record_fixture(path, ToyRelax(), state, timedelta(seconds=600))
    fixture = load_fixture(path)
    assert fixture["timestep"] == 600.0
    assert set(fixture["inputs"]) == set(ToyRelax.input_properties)
    np.testing.assert_allclose(fixture["inputs"]["surface_air_pressure"], raw["surface_air_pressure"])  # in Pa
    assert set(fixture["tendencies"]) == set(ToyRelax.tendency_properties)
    assert set(fixture["diagnostics"]) == set(ToyRelax.diagnostic_properties)

    errors = check_against_fixture(ToyRelax(), path)              # the oracle agrees with itself
    assert set(errors) == set(ToyRelax.tendency_properties) | set(ToyRelax.diagnostic_properties)
    assert max(errors.values()) == 0.0

    class Drifting(ToyRelax):
        def array_call(self, raw_state, timestep):
            tendencies, diagnostics = super().array_call(raw_state, timestep)
            tendencies["air_temperature"] = tendencies["air_temperature"] * (1 + 1e-9)
            return tendencies, diagnostics
    with pytest.raises(AssertionError, match="air_temperature"):
        check_against_fixture(Drifting(), path)
    assert check_against_fixture(Drifting(), path, rtol=1e-8)["air_temperature"] > 0

    class OffByOne(ToyRelax):
        def array_call(self, raw_state, timestep):
            tendencies, diagnostics = super().array_call(raw_state, timestep)
            diagnostics["toy_top_level_index"] = diagnostics["toy_top_level_index"] + 1
            return tendencies, diagnostics
    with pytest.raises(AssertionError, match="toy_top_level_index"):
        check_against_fixture(OffByOne(), path, rtol=10.0)        # integers are exact whatever rtol says


@needs_gfortran
def test_generated_parity_test_skips_without_fixtures_and_fails_for_the_stub(toy_package, tmp_path):
    from climt.ccpp import record_fixture
    from toy_relax.component import ToyRelax
    test_file = toy_package / "test_toy_relax_parity.py"
    run = [sys.executable, "-m", "pytest", str(test_file), "-q", "-p", "no:cacheprovider"]
    out = subprocess.run(run, capture_output=True, text=True)
    assert "1 skipped" in out.stdout, out.stdout
    (toy_package / "fixtures").mkdir()
    state, _ = _state()
    record_fixture(toy_package / "fixtures" / "case.npz", ToyRelax(), state, timedelta(seconds=600))
    out = subprocess.run(run, capture_output=True, text=True)
    assert out.returncode != 0 and "NotImplementedError" in out.stdout   # the port is still a stub
```

- [ ] **Step 2: Run and confirm failure**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_component.py -q`
Expected: FAIL with `ImportError`.

- [ ] **Step 3: Implement `emit_python.py`, `generate_package`, the fixture functions and `load_generated_library`**

The generated files import only `sympl`, `climt.ccpp` and each other (`from .component import ...`), so a generated package works wherever it is placed on `sys.path`. Emit the spec and property dicts with `pprint.pformat(..., width=100, sort_dicts=False)`.

- [ ] **Step 4: Run every ccpp test and lint**

Run: `/Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_meta.py tests/test_ccpp_units_names.py tests/test_ccpp_mapping.py tests/test_ccpp_emit_fortran.py tests/test_ccpp_runtime.py tests/test_ccpp_component.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 5: Commit**

```bash
git add climt/ccpp/emit_python.py climt/ccpp/runtime.py climt/ccpp/__init__.py tests/test_ccpp_component.py
git commit -m "feat(ccpp): generate the sympl component, port stub and parity test"
```

---

### Task 7: Command line and inventory

**Files:**
- Create: `climt/ccpp/cli.py`, `climt/ccpp/__main__.py`, `tests/test_ccpp_cli.py`
- Modify: `climt/ccpp/__init__.py`

**Interfaces:**
- Consumes: everything above.
- Produces: `main(argv=None) -> int`; `python -m climt.ccpp <command>`:
  - `scaffold META [--out FILE]`: writes `render_mapping(scaffold_mapping(read_meta(META)))` to FILE or stdout; refuses to overwrite an existing FILE (exit 1, message on stderr). Exit 0.
  - `check META MAPPING`: prints one problem per line and exits 1, or prints `ok` and exits 0.
  - `generate META MAPPING --out DIR`: `generate_package`; on problems prints them to stderr and exits 1; else prints each file written and exits 0.
  - `build META MAPPING --out DIR [--source-dir DIR ...] [--ccpp-root DIR] [--fc gfortran]`: generate, then `build_extension`; source search path is every `--source-dir`, then the META file's directory, then `--ccpp-root`; prints the extension path; exit 1 with the compiler's stderr on failure.
  - `inventory --ccpp-root DIR [--limit N]`: for every `.meta` file under DIR having a table named `<name>_run` with `type = scheme`, one tab-separated line `scheme, relative path, n_args, n_todo, n_unsupported` where `n_todo` counts `TODO` roles in the scaffold and `n_unsupported` counts arguments with an `unsupported_reason`; sorted by `(n_unsupported, n_todo, scheme)`; preceded by the header line `scheme\tpath\targs\ttodo\tunsupported`. A file that fails to parse is listed last with `parse error` in place of the counts. Exit 0.
  - no or unknown command: usage on stderr, exit 2.
- `inventory_rows(ccpp_root) -> list` of tuples `(scheme, relative_path, n_args, n_todo, n_unsupported)` (counts `None` for a parse error) is exported for reuse.

- [ ] **Step 1: Write the failing tests in `tests/test_ccpp_cli.py`**

```python
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from .ccpp_helpers import FIX, needs_gfortran

TOY = FIX / "toy"
PY = [sys.executable, "-m", "climt.ccpp"]


def _run(*args, **kwargs):
    return subprocess.run(PY + [str(a) for a in args], capture_output=True, text=True, **kwargs)


def test_scaffold_to_stdout_and_to_a_file(tmp_path):
    from climt.ccpp import load_mapping, read_meta, scaffold_mapping
    out = _run("scaffold", TOY / "toy_relax.meta")
    assert out.returncode == 0 and out.stdout.startswith("MAPPING = {") or "MAPPING =" in out.stdout
    target = tmp_path / "m.py"
    assert _run("scaffold", TOY / "toy_relax.meta", "--out", target).returncode == 0
    assert load_mapping(target) == scaffold_mapping(read_meta(TOY / "toy_relax.meta"))
    again = _run("scaffold", TOY / "toy_relax.meta", "--out", target)
    assert again.returncode == 1 and "exists" in again.stderr


def test_check(tmp_path):
    ok = _run("check", TOY / "toy_relax.meta", TOY / "toy_relax_mapping.py")
    assert ok.returncode == 0 and ok.stdout.strip() == "ok"
    scaffold = tmp_path / "m.py"
    _run("scaffold", TOY / "toy_relax.meta", "--out", scaffold)
    bad = _run("check", TOY / "toy_relax.meta", scaffold)
    assert bad.returncode == 1 and "tau" in bad.stdout and len(bad.stdout.splitlines()) >= 4


def test_generate(tmp_path):
    out = _run("generate", TOY / "toy_relax.meta", TOY / "toy_relax_mapping.py", "--out", tmp_path / "pkg")
    assert out.returncode == 0 and "component.py" in out.stdout
    assert (tmp_path / "pkg" / "toy_relax_capi.F90").exists()
    scaffold = tmp_path / "m.py"
    _run("scaffold", TOY / "toy_relax.meta", "--out", scaffold)
    bad = _run("generate", TOY / "toy_relax.meta", scaffold, "--out", tmp_path / "bad")
    assert bad.returncode == 1 and bad.stderr.strip() and not (tmp_path / "bad" / "component.py").exists()


@needs_gfortran
def test_build_produces_a_loadable_extension(tmp_path):
    pytest.importorskip("cffi")
    from climt.ccpp import load_generated_library
    out = _run("build", TOY / "toy_relax.meta", TOY / "toy_relax_mapping.py", "--out", tmp_path / "toy_relax")
    assert out.returncode == 0, out.stderr
    built = Path(out.stdout.strip().splitlines()[-1])
    assert built.exists() and built.parent == tmp_path / "toy_relax"
    ffi, lib, spec = load_generated_library(tmp_path / "toy_relax")
    assert hasattr(lib, "toy_relax_run_c") and spec["scheme"] == "toy_relax"


@needs_gfortran
def test_build_reports_compiler_errors(tmp_path):
    pytest.importorskip("cffi")
    broken = tmp_path / "src"
    shutil.copytree(TOY, broken)
    (broken / "toy_relax.F90").write_text("this is not fortran\n")
    out = _run("build", broken / "toy_relax.meta", broken / "toy_relax_mapping.py", "--out", tmp_path / "out")
    assert out.returncode == 1 and "toy_relax.F90" in out.stderr


def test_inventory_on_a_small_tree(tmp_path):
    root = tmp_path / "physics"
    (root / "a").mkdir(parents=True)
    (root / "b").mkdir()
    shutil.copy(TOY / "toy_relax.meta", root / "a" / "toy_relax.meta")
    shutil.copy(FIX / "meta" / "ysuvdif.meta", root / "b" / "ysuvdif.meta")
    shutil.copy(FIX / "meta" / "machine.meta", root / "b" / "machine.meta")      # a module: not listed
    (root / "b" / "broken.meta").write_text("[ccpp-arg-table]\n  type = scheme\n")
    out = _run("inventory", "--ccpp-root", tmp_path)
    assert out.returncode == 0
    lines = out.stdout.splitlines()
    assert lines[0] == "scheme\tpath\targs\ttodo\tunsupported"
    rows = [line.split("\t") for line in lines[1:]]
    assert [r[0] for r in rows][:2] == ["toy_relax", "ysuvdif"]
    assert rows[0][1:] == ["physics/a/toy_relax.meta", "23", "4", "0"]
    assert rows[1][2] == "63" and rows[1][4] == "0"
    assert "parse error" in lines[-1] and "broken.meta" in lines[-1]


def test_inventory_of_a_real_checkout():
    root = os.environ.get("CCPP_PHYSICS_DIR")
    if not root or not Path(root).is_dir():
        pytest.skip("CCPP_PHYSICS_DIR not set")
    from climt.ccpp import inventory_rows
    rows = inventory_rows(root)
    assert len(rows) > 100
    wrappable = [r for r in rows if r[4] == 0]
    assert len(wrappable) >= 20
    assert any(r[0] == "ysuvdif" for r in wrappable)


def test_usage_errors():
    assert _run().returncode == 2
    assert _run("frobnicate").returncode == 2
```

- [ ] **Step 2: Run and confirm failure**

Run: `CCPP_PHYSICS_DIR=/Users/joymonteiro/github/other_libs/ccpp-physics /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_cli.py -q`
Expected: FAIL (`No module named climt.ccpp.__main__`).

- [ ] **Step 3: Implement `cli.py` and `__main__.py`**

If the real-checkout inventory finds fewer than 20 schemes with no unsupported arguments, do not lower the threshold: report the count and the commonest `unsupported_reason`s as DONE_WITH_CONCERNS.

- [ ] **Step 4: Run the tests and lint**

Run: `CCPP_PHYSICS_DIR=/Users/joymonteiro/github/other_libs/ccpp-physics /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_cli.py tests/test_ccpp_component.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent. Paste the first 25 inventory lines for the real checkout into your report.

- [ ] **Step 5: Commit**

```bash
git add climt/ccpp/cli.py climt/ccpp/__main__.py climt/ccpp/__init__.py tests/test_ccpp_cli.py
git commit -m "feat(ccpp): python -m climt.ccpp scaffold/check/generate/build/inventory"
```

---

### Task 8: Wrap YSU, and document the workflow

**Files:**
- Create: `climt/ccpp/mappings/__init__.py`, `climt/ccpp/mappings/ysuvdif.py`, `tests/test_ccpp_ysu.py`, `docs/user-guide/ccpp_schemes.qmd`
- Modify: `docs/_quarto.yml` (add `user-guide/ccpp_schemes.qmd` to the User Guide sidebar after `user-guide/memory_management.qmd`), `HISTORY.rst` (one entry under `Unreleased`)

**Interfaces:**
- Consumes: the CLI and library from Tasks 1–7; `tests/ccpp_fixtures/meta/ysuvdif.meta`; with `CCPP_PHYSICS_DIR`, `physics/PBL/YSU/ysuvdif.F90` and `physics/hooks/machine.F`.
- Produces: `climt/ccpp/mappings/ysuvdif.py` exposing `MAPPING` with `scheme = module = "ysuvdif"`, `class_name = "YSU"`, `base = "ImplicitTendencyComponent"`, `vertical_order = "bottom_to_top"`, `sources = ["physics/PBL/YSU/ysuvdif.F90"]`.

Mapping decisions fixed by this plan:
- Tracer stack `qx`: members `["specific_humidity", "mass_fraction_of_cloud_liquid_water_in_air", "mass_fraction_of_cloud_ice_in_air"]`; `ntqv`, `ntcw`, `ntiw` are `tracer_index` entries for those three; `ntoz` is a `tracer_index` for `"mole_fraction_of_ozone_in_air"` (not a member, so 0); the number-of-diffused-tracers argument `ndiff` is a `dimension` entry `of: "number_of_tracers"` (all members are diffused).
- `lssav`, `ldiag3d`, `qdiag3d`, `flag_for_pbl_generic_tend`: `fixed`, `False`. `dtend`, `dtidx`: `omit`. `index_of_temperature`, `index_of_x_wind`, `index_of_y_wind`, `index_of_process_pbl`: `fixed`, `1` (unused when the diagnostic flags are false).
- Physical constants: `constant` entries from `names.CONSTANTS`; the two gas-constant ratios (`ep1 = rv/rd − 1`, `ep2 = rd/rv`) use the `ratio` form.
- Outputs: `ten_t`, `ten_u`, `ten_v` are tendencies of `air_temperature`, `eastward_wind`, `northward_wind`; `ten_q` is the `tracer_tendency` of `qx`; `hpbl`, `kpbl1d`, `dusfc`, `dvsfc`, `dtsfc`, `dqsfc` are diagnostics named by `climt_name(standard_name)`.
- Every other physical input (winds, temperature, pressures, Exner function, geopotentials, roughness, surface stress, similarity functions, surface fluxes, wind speed, bulk Richardson number, 10-m winds, radiative heating rates, zenith-angle factor, land mask) is an `input` named by `climt_name(standard_name)` with converted units.

If an argument's intent or type makes one of these decisions invalid, follow `validate_mapping`, keep the physical meaning, and record the deviation in your report.

- [ ] **Step 1: Write the failing tests in `tests/test_ccpp_ysu.py`**

```python
import os
from datetime import timedelta
from pathlib import Path

import numpy as np
import pytest

from .ccpp_helpers import FIX, needs_gfortran

CCPP = os.environ.get("CCPP_PHYSICS_DIR", "")


def _mapping():
    from climt.ccpp import load_mapping
    import climt.ccpp.mappings
    return load_mapping(Path(climt.ccpp.mappings.__file__).parent / "ysuvdif.py")


def test_the_committed_ysu_mapping_is_valid_against_the_vendored_metadata():
    from climt.ccpp import build_spec, read_meta, validate_mapping
    meta = read_meta(FIX / "meta" / "ysuvdif.meta")
    mapping = _mapping()
    assert validate_mapping(meta, mapping) == []
    spec = build_spec(meta, mapping)
    assert (spec["class_name"], spec["base"], spec["vertical_order"]) == (
        "YSU", "ImplicitTendencyComponent", "bottom_to_top")
    roles = {name: entry["role"] for name, entry in mapping["args"].items()}
    assert "TODO" not in roles.values()
    assert roles["qx"] == "tracer_stack" and mapping["args"]["qx"]["members"][0] == "specific_humidity"
    assert roles["ten_q"] == "tracer_tendency" and roles["dtend"] == "omit" and roles["lssav"] == "fixed"
    assert mapping["args"]["ten_t"] == {"role": "tendency", "name": "air_temperature", "units": "K s^-1"}
    assert mapping["args"]["ten_u"]["name"] == "eastward_wind"
    assert roles["kpbl1d"] == "diagnostic" and roles["hpbl"] == "diagnostic"
    assert set(spec["omitted"]) == {"dtend", "dtidx"}


@needs_gfortran
@pytest.mark.skipif(not Path(CCPP).is_dir(), reason="CCPP_PHYSICS_DIR not set")
def test_the_real_ysu_scheme_builds_and_runs_on_a_convective_column(tmp_path):
    pytest.importorskip("cffi")
    import importlib.util
    import sys
    from climt.ccpp import build_extension, generate_package, read_meta
    meta = read_meta(Path(CCPP) / "physics" / "PBL" / "YSU" / "ysuvdif.meta")
    out = tmp_path / "ysuvdif"
    spec = generate_package(meta, _mapping(), out)
    build_extension(spec, [Path(CCPP)], out)
    sys.path.insert(0, str(tmp_path))
    try:
        from ysuvdif.component import YSU
        from .ccpp_helpers import ysu_convective_raw_state
        component = YSU()
        raw = ysu_convective_raw_state(ncol=2, nlev=30)
        assert set(raw) == set(component.input_properties)
        tendencies, diagnostics = component.array_call(raw, timedelta(seconds=600))
    finally:
        sys.path.remove(str(tmp_path))
    for name, values in list(tendencies.items()) + list(diagnostics.items()):
        assert np.all(np.isfinite(values)), name
    kpbl = diagnostics["vertical_index_at_top_of_atmosphere_boundary_layer"]
    hpbl = diagnostics["atmosphere_boundary_layer_thickness"]
    assert kpbl.dtype.kind == "i" and np.all((kpbl >= 2) & (kpbl <= 30))
    assert np.all((hpbl > 100.0) & (hpbl < 5000.0))
    dtdt = tendencies["air_temperature"]
    assert dtdt.shape == (2, 30) and np.any(dtdt != 0.0)
    assert np.all(dtdt[:, 0] > 0.0)                              # surface heating warms the lowest layer
    assert np.all(dtdt[:, -5:] == 0.0) or np.max(np.abs(dtdt[:, -5:])) < 1e-6   # nothing far above the PBL
    np.testing.assert_array_equal(tendencies["air_temperature"][0], tendencies["air_temperature"][1])
```

`ysu_convective_raw_state(ncol, nlev)` goes in `tests/ccpp_helpers.py`: identical columns, index 0 at the surface; surface pressure 1000 hPa; a well-mixed layer (potential temperature 300 K) up to about 850 hPa capped by a stable free troposphere (+4 K km⁻¹ in potential temperature); moisture 8 g kg⁻¹ near the surface decaying upward, no cloud water or ice; a 5 m s⁻¹ westerly; hydrostatic geopotentials; ocean surface; an upward kinematic heat flux of 0.1 K m s⁻¹ and moisture flux of 5×10⁻⁵ kg kg⁻¹ m s⁻¹; an unstable bulk Richardson number (−0.5); friction-velocity-consistent surface stress for u* = 0.3 m s⁻¹; similarity functions consistent with unstable conditions; zero radiative heating rates. Use the scenario set-up in `git show ysu-pbl-python-port:climt/_components/ysu/_capi/ysu_driver.F90` (an earlier hand-written driver for the same scheme) as the reference for plausible values and for which inputs are kinematic versus dynamic fluxes; key every array by the names in the generated component's `input_properties`.

- [ ] **Step 2: Run and confirm failure**

Run: `CCPP_PHYSICS_DIR=/Users/joymonteiro/github/other_libs/ccpp-physics /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_ysu.py -q`
Expected: FAIL (`No module named 'climt.ccpp.mappings'`).

- [ ] **Step 3: Write the YSU mapping**

Start from `python -m climt.ccpp scaffold tests/ccpp_fixtures/meta/ysuvdif.meta`, resolve every `TODO` with the decisions above, and iterate with `python -m climt.ccpp check` until it prints `ok`.

- [ ] **Step 4: Build YSU and make the column test pass**

If a physical assertion fails, first check the inputs you constructed against the driver named above (units and sign conventions of the surface fluxes are the usual cause), not the generator. If the generator is at fault (a wrong transposition would show as the two identical columns differing), fix it in its own commit with a toy-scheme test that would have caught it.

- [ ] **Step 5: Write the user-guide page, sidebar entry and changelog entry**

The page covers, in order: what the tool is for (a Fortran-backed component first, a port later, the first as the oracle for the second); the five commands with the toy scheme as the worked example (every command shown must run as written from the repository root); the mapping roles (the table from the design); vertical order, stating that climt and GFS physics both put index 0 / `k = 1` at the surface so no flip is needed; choosing the next scheme with `inventory`; recording fixtures and running the generated parity test while porting; the YSU mapping as the real example; limits (no derived types, no `_init`, double precision, extensions built on demand and not part of the wheel).

- [ ] **Step 6: Run every ccpp test and lint**

Run: `CCPP_PHYSICS_DIR=/Users/joymonteiro/github/other_libs/ccpp-physics /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m pytest tests/test_ccpp_meta.py tests/test_ccpp_units_names.py tests/test_ccpp_mapping.py tests/test_ccpp_emit_fortran.py tests/test_ccpp_runtime.py tests/test_ccpp_component.py tests/test_ccpp_cli.py tests/test_ccpp_ysu.py tests/test_pure_wheel_build.py -q && /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -m flake8 climt --config=tox.ini`
Expected: all PASS, flake8 silent.

- [ ] **Step 7: Commit**

```bash
git add climt/ccpp/mappings tests/test_ccpp_ysu.py tests/ccpp_helpers.py docs/user-guide/ccpp_schemes.qmd docs/_quarto.yml HISTORY.rst
git commit -m "feat(ccpp): YSU wrapped from its metadata; user guide for wrapping CCPP schemes"
```
