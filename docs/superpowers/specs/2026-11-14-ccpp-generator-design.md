# Wrapping CCPP physics schemes from their metadata — design

Date: 2026-11-14. Size: project. Branch: `feature/ccpp-generator`.

## Intent

climt wants major components from NCAR's ccpp-physics (first YSU, the
boundary-layer scheme). The current route is a hand-written playbook: for
each scheme, write a `bind(C)` Fortran wrapper, a CFFI binding, a sympl
component, a reference-data driver, and only then start the Python port.
The YSU attempt (branch `ysu-pbl-python-port`) stopped after the reference
fixtures, before any wrapper or component existed. That hand-written layer
is the friction.

Every CCPP scheme ships a `.meta` file that already states, for each
argument of `<scheme>_run`: its standard name, units, dimensions, type, kind
and intent. A parse of the checkout found 126 `_run` tables and 6,879
arguments with none of those attributes missing. That is enough to generate
the wrapper, the binding and the component. Porting to Python then becomes
optional and incremental: the generated Fortran-backed component is usable
on its own, and is the oracle a port (by a person or an agent) is tested
against.

## Goals

- From a scheme's `.meta` plus a short, reviewable mapping file, generate:
  the `bind(C)` Fortran wrapper, the CFFI declaration and build, a sympl
  component backed by the original Fortran, a stub for the Python port that
  shares the component's properties, and a parity test between the two.
- Scaffold the mapping file automatically, deciding what it can and marking
  what a person must decide.
- An inventory command that reports, for every scheme in a ccpp-physics
  checkout, how much of it the tool can handle, so the next schemes to wrap
  can be chosen by cost.
- Prove it on a small synthetic scheme in the test suite (built with
  gfortran when available) and on the real YSU scheme (when a ccpp-physics
  checkout is available).

## Non-goals

- Translating Fortran to Python. The port stub raises `NotImplementedError`.
- Per-stage instrumentation of a scheme (the playbook's intermediate dumps).
  That needs knowledge of a scheme's internals and stays manual.
- Arguments of derived type, MPI communicators, or character arguments
  other than the CCPP error message. Schemes that need them are reported as
  unsupported by the inventory.
- `_init`, `_finalize` and `_timestep_init` entry points beyond calling
  `_init` once when its arguments can all be supplied from the mapping.
- OpenMP over columns, single precision, and wiring the build into climt's
  `setup.py`. Generated extensions are built on demand by the tool.
- Running CCPP's own framework (`ccpp_prebuild`, suite definition files).

## Anti-goals

- A wrapper that silently reorders or flips data. Layout and vertical
  orientation are explicit in the mapping and tested on a scheme designed
  to expose a transposition, a flip or a tracer-order error.
- A generated component whose properties can drift from its port. The port
  imports its properties from the generated component.
- Ignoring `errflg`. A non-zero error code raises with the scheme's message.

## A correction to the playbook

`ccpp-physics/CLAUDE.md` says climt's `mid_levels` run top to bottom and
must be flipped for GFS physics. Measured on `get_default_state`, climt's
index 0 is the surface (101,044 Pa at index 0, 256 Pa at the last index;
interfaces 101,320 Pa to 20 Pa), the same orientation as GFS physics
(`k = 1` at the surface). The default is therefore **no flip**. The mapping
carries `vertical_order` (`"bottom_to_top"` by default) so a top-to-bottom
scheme can still be wrapped.

## Approaches

1. **Generate from `.meta` plus a per-scheme mapping file, with a small
   generic runtime** (chosen). The generated Fortran does the layout work;
   the generated Python is a class with properties and a declarative spec;
   one runtime function marshals arrays for every scheme. The mapping is the
   only thing a person writes, and most of it is scaffolded.
2. **Drive CCPP's own framework** (`ccpp_prebuild` and a host cap). It
   handles everything CCPP supports, but requires presenting climt as a CCPP
   host model with its own metadata for the whole state, and brings the
   framework's build into climt. Too heavy for wrapping one scheme at a
   time.
3. **f2py on the original subroutine.** No generator to write, but no
   control over layout, logicals, optional arguments or the error message,
   and f2py's distutils-based build is fragile on current NumPy.

## Design

`climt/ccpp/` is a pure-Python, standard-library-only package (CFFI and a
Fortran compiler are needed only to build a wrapper).

- **Metadata parser.** Reads a `.meta` file into tables of arguments.
  Tolerates trailing whitespace, comments, `dependencies` and
  `dependencies_path`, and dimension ranges such as `0:n`.
- **Units and names.** CCPP unit strings (`m s-1`, `kg kg-1 s-1`, `frac`,
  `flag`, `index`, `count`, `1`, `none`) are converted to the form sympl
  parses. A table maps CCPP standard names to climt names where they differ
  (`x_wind` → `eastward_wind`, `air_pressure_at_interface` →
  `air_pressure_on_interface_levels`, ...); a name not in the table is kept,
  since CCPP standard names are already descriptive.
- **Mapping.** A Python file exposing a `MAPPING` dictionary (no parser
  dependency, comments allowed). It names the scheme, its Fortran module and
  sources, the component class and base class, the vertical order, and a
  role for every argument of `<scheme>_run`:

  | role | meaning |
  |---|---|
  | `dimension` | an extent taken from an array shape |
  | `input` | a state quantity (name, units) |
  | `inout` | an input whose updated value is returned as a diagnostic under another name, or discarded |
  | `tracer_stack` | a tracer array assembled from several state quantities |
  | `tracer_index` | the 1-based position of a quantity in a tracer stack, 0 if absent |
  | `constant` | a sympl constant (name, units) |
  | `timestep` | the model timestep in seconds |
  | `config` | a constructor keyword with a default |
  | `fixed` | a literal passed by the wrapper, invisible to Python |
  | `omit` | an optional argument that is not passed |
  | `diagnostic` | an output returned as a diagnostic (name, units) |
  | `tendency` | an output returned as the tendency of a state quantity |
  | `tracer_tendency` | a tracer-array output split into tendencies of a stack's members |
  | `error_message`, `error_code` | CCPP error handling |

  The scaffold assigns roles from the metadata (dimensions, the two error
  arguments, the timestep, known constants, arrays by intent) and writes
  `TODO` for the rest. A checker lists every problem before generation.
- **Fortran wrapper.** One `bind(C)` subroutine per scheme. It receives
  C-contiguous arrays of shape `(columns, levels[, tracers])`, copies them
  into the `(im, km[, ntrac])` arrays the scheme expects (with a vertical
  flip only if the mapping asks), calls `<scheme>_run` with keyword
  arguments, copies outputs back, and returns the error code and message.
- **Build.** Compiles the scheme's dependencies, sources and wrapper with
  gfortran, then builds an out-of-line CFFI extension linked against them.
- **Component.** A generated class with `input_properties`,
  `tendency_properties`, `diagnostic_properties` and constructor keywords
  from the mapping, whose `array_call` hands a declarative spec to one
  runtime function. Horizontal dimensions are sympl's `"*"`, so the scheme
  sees `(columns, levels)`.
- **Port support.** A stub `<Class>Python` importing the generated
  properties, a recorder that saves a component's inputs and outputs to an
  `.npz` fixture, and a generated parity test that runs both components on
  recorded inputs with per-field tolerances (integer fields exact).
- **Command line.** `python -m climt.ccpp scaffold | check | generate |
  build | inventory`.

## Constraints

- `import climt` must not import `climt.ccpp` or `cffi`.
- Works on Python 3.10 (no `tomllib`).
- Real arguments are double precision (`kind_phys` as built by default);
  integer arguments are C `int`.
- Vendored test metadata from ccpp-physics (Apache-2.0) carries an
  attribution notice.
- The YSU mapping is committed and reviewed like code.

## Left to the builder

The exact text of generated code beyond the contracts in the plan; compiler
flags beyond position-independent code and unlimited line length; how the
inventory table is formatted.
