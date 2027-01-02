# AGENTS.md

Rules for anyone, person or agent, who adds to climt. They exist so that climt
keeps one name for each quantity, one value for each constant, one
implementation for each formula, one writer for each field, and one place for
each kind of configuration, and so that no later refactor has to undo a
shortcut. Read this before adding a component, a state field, a constant or a
planet profile.

## Where configuration lives

The split is the one in Monteiro et al. (2018, GMD 11, 3781), Fig. 5 and §5.2:

| What | Where it goes | Examples |
|---|---|---|
| Physical constant | sympl's constants (`get_constant`, `set_constant`). climt's own constants: `CLIMT_CONSTANTS` in `climt/_core/constants.py`. A planet's values: its profile in `climt/_data/atmospheric_properties/`. | `gravitational_acceleration`, `heat_capacity_of_sea_water` |
| Condensible constant | Stored once per species, under sympl's name for it (`density_of_liquid_methane`). Read through sympl's `*_phase` aliases, or `climt._core.condensibles.condensible_constant()` for the few sympl has no alias for. | `gas_constant_of_vapor_phase`, `condensible_constant("triple_point_pressure")` |
| Algorithmic parameter | A keyword of the component's constructor. | entrainment coefficient, update interval, Emanuel's `condensate_heat_capacity` |
| Model quantity (state field) | climt's quantity registry, `default_values` in `climt/_core/initialization.py`. Use the CF standard name where one exists. | `air_temperature`, `mole_fraction_of_hydrogen_in_air` |
| Interfacial configuration | A sympl wrapper. | `TimeDifferencingWrapper`, `UpdateFrequencyWrapper` |
| Swappable sub-parameterisation | A `DiagnosticComponent` in the parent's `diagnostics=` list (see "Composing components"). | drag law, albedo, soil properties |
| Property that depends on a cell's type | A CF type field in the registry, and a `DiagnosticComponent` that maps it to the properties. | `soil_type` → `SoilProperties` |

Never:

- pass a physical constant as a constructor keyword;
- register a state quantity (a gas amount, a field that can vary in space) as a sympl constant;
- write a physical constant as a literal in a kernel. Read it with `get_constant` when the component is built and pass it in.

When two components share an algorithmic parameter (the Louis constants of
`LouisDrag` and `StableBoundaryLayer`), both take its default from one
module-level `NamedTuple`, and their docstrings say that a non-default value
must be passed to both.

## Choosing a component type

A process is a sympl component, and its type follows from how it changes the
state. Pick the type before writing the kernel.

| Type | Call | Use it for | Examples |
|---|---|---|---|
| `DiagnosticComponent` | `diagnostics = c(state)` | A function of the current state, with no memory and no timestep. | `Instellation`, `SurfaceLayerDiagnostics`, a drag law, an albedo, a cloud fraction |
| `TendencyComponent` | `tendencies, diagnostics = c(state)` | A smooth, non-stiff rate that can be added to others and stepped explicitly by a `TendencyStepper` (`AdamsBashforth`, `Leapfrog`, `SSPRungeKutta`). | radiation, `HeldSuarez` |
| `ImplicitTendencyComponent` | `tendencies, diagnostics = c(state, timestep)` | A rate that depends on the timestep, such as a relaxation over Δt. sympl warns when one goes into a `TendencyStepper`: check that its assumptions match the stepper's. | `EmanuelConvection` |
| `Stepper` | `diagnostics, new_state = c(state, timestep)` | Anything stiff, solved implicitly, or adjusting to a constraint: diffusion columns, condensation, convective adjustment, a surface with its own prognostic layers. | `StableBoundaryLayer`, `HuangCondensation`, `SeaIce`, `SecondBEST` |
| `Monitor` | `m.store(state)` | Output and analysis; it changes nothing. | `PlanMonitor` |

Rules that follow:

- A diffusion is a `Stepper` that solves implicitly (see "Coupling and
  conservation"). Don't write an explicit diffusion as a `TendencyComponent`.
- A surface model in `CoupledSurface` is a `Stepper` or a
  `DiagnosticComponent` (`DataOcean`); `Surface` refuses a
  `TendencyComponent`.
- `TimeDifferencingWrapper` turns a `Stepper` into a tendency. That is exact
  only under a forward-Euler physics step, as in `GFSDynamicalCore`. Never put
  one inside `AdamsBashforth`: it extrapolates the implicit step and grows a
  2Δt mode (the TRAPPIST-1e column reached q = −2 g/kg on day 32). In a column,
  the `Steppers` step themselves after the `AdamsBashforth` step.
- A derived field that several components need is a `DiagnosticComponent`, not
  a helper copied into each of them.

## Composing components

climt's unit of modularity is the sympl component. Don't add a second layer of
plug-ins (process objects, protocols, base classes, registries inside a
component). They bypass the property and units checks and the one-name rule,
and each one has so far had to be rewritten as components later (SecondBEST's
`processes/` package). A plan that adds an abstraction says why a plain
component, a constructor keyword or a wrapper would not do.

What crosses a component boundary:

- The only information that passes from one component to another is a field
  declared in the producer's output, tendency or diagnostic properties, read
  by the consumer through its input properties.
- A component's parameters, algorithmic or physical, never leak into another
  component. No component reads another's constructor keywords or attributes,
  and none recomputes another's parameterisation to recover a value it needs.
  If a value has to cross, the component that owns it reports it as a
  diagnostic under a registered name.
- Example: a boundary layer that needs the surface's response doesn't compute
  the surface's evaporation efficiency or its saturation humidity q_sat(T_s).
  It sees the surface only through the fluxes or boundary values the surface
  reports. The coupled boundary layer of the first implicit-coupling plan did
  compute them, and its value of β = 1 before any surface had stepped put water
  into a bone-dry column.
- Shared constants from sympl's registry are not a component's parameters. A
  shared default for an algorithmic parameter, as with the Louis constants
  (see "Where configuration lives"), is passed to each component's own
  keyword; it isn't read from the other component.

To make part of a component swappable, take a list of `DiagnosticComponent`s.

- The parent's constructor takes `diagnostics=`, with `None` meaning its
  default list: `SecondBEST(diagnostics=[SoilProperties(), SurfaceLayerDrag(),
  BareSoilAlbedo()])`, `StableBoundaryLayer(diagnostics=[LouisDrag()])`.
- The parent runs the list on its own input state, in order, through
  `array_call` (`run_diagnostics` and `merge_diagnostic_properties` in
  `climt/_core/diagnostic_lists.py`), and reports the list's outputs as its
  own diagnostics, so it stays their one writer.
- With `diagnostics=[]`, the fields the list would make become the parent's
  inputs, read from the state.
- Two list members writing one name, or disagreeing on a name's units or
  dims, is a `ValueError` at construction that names both.
- To swap, pass another component: `MonthlyAlbedo(...)` for `BareSoilAlbedo()`.

A property that varies with a cell's type follows a CF type field
(`area_type`, `soil_type`) through a `DiagnosticComponent` with a table. An
unknown type raises `ValueError` naming the known ones. Don't add per-type
constructor keywords or per-type defaults.

Ownership of cells:

- A component that serves some cells (SecondBEST owns `area_type == "land"`)
  reports on those cells and passes the state through elsewhere. Its outputs
  stay finite on its cells whatever the other cells hold, NaN included.
- One surface model owns each cell. A second model on the same cells is
  allowed only when it lies under the first (`Surface(..., over=...)`, sea
  ice over the ocean). `SlabSurface` and `SeaIce` on one cell double-count the
  fluxes.

## One name per quantity

Before you add a name, look for it:

1. sympl's constants: `python -c "import climt; climt.list_available_constants()"`, and sympl's condensible map (`sympl.get_condensible_map("water")`).
2. climt's registry and components: `climt._core.initialization.default_values`, and `grep -rn '"<name>"' climt` for the property dictionaries.
3. The CF standard name table.

If the quantity already has a name, use it, even if you would have chosen another.
If you find two names for one quantity, keep the older (`git log -S '"<name>"'`)
and remove the other in the same change, with its tests and docs.

A name says what the quantity is, not who computes it or who reads it. The stress
on a surface is `surface_downward_eastward_stress` whether the air exerts it or
the sea ice above passes it down; it was once also `eastward_wind_stress`, and a
coupler only translated one into the other. When you unify a pair, add it to
`tests/test_quantity_names.py`.

Two traps that one name per quantity exposes:

- A component must not write a diagnostic under the name of one of its own
  inputs. Merged into the state, it replaces the input (`SlabSurface` once
  reported its total q-flux as its input `ocean_heat_transport_convergence`,
  and the Ekman term compounded every step).
- A wrapper must not return a field the state already carries from another
  component (`CoupledSurface` does not return the window-mean stress it forces
  the ocean with).
- Two components that report the same diagnostic in one run (a boundary layer
  and a land model both reporting the drag coefficients) leave whichever ran
  last in the state. Each must use its own value, not the state's: test that,
  and say on both docs pages which value the state ends with.

A registry entry carries real units. A length is in m, not "dimensionless",
even when nothing reads the entry yet.

## One implementation per formula

The same physics is written once, in `climt/_core`, and every component calls
it:

- the turbulent fluxes and stress: `bulk_fluxes`, `bulk_flux_derivatives`
  and `bulk_stress` in `climt/_core/surface_fluxes.py`, with the
  drag coefficient always passed in;
- tridiagonal solves: `solve_tridiagonal` (`climt/_core/tridiagonal.py`) and
  its JAX twin;
- snow and ice columns: `climt/_core/snow_ice_column.py`;
- saturation vapour pressure and humidity of the active condensible:
  `climt/_core/saturation.py` (Huang's mixed-phase fits for water, the
  condensible's own curve otherwise) and its JAX twin
  `climt/_core/saturation_jax.py`, not a local Bolton or Buck fit.

Where a copy is easy to make again, a test reads the source and fails on it
(for example, a grep for `rho * C * wind` outside `surface_fluxes.py`).

A second implementation stays only if it runs in production and has a parity
test: a numba or no-numba fallback, or a JAX twin. The numba kernel is the JAX
kernel's oracle, so the duplication is deliberate. Test-only twins and
`_v2`/`_v3` versions go, with their outputs frozen as golden fixtures.

A component with a JAX path keeps it through every change, and a new component
it depends on gets one too.

## One value per constant

- State each constant once. A profile states only what belongs to its planet.
  Water's properties and other universal values live in sympl or
  `CLIMT_CONSTANTS`, and no profile restates them.
- A scheme's own value for a physical quantity is an algorithmic parameter, not a
  second value of the constant. Emanuel's 2500 J/kg/K for condensate is the
  default of `condensate_heat_capacity`; liquid water's heat capacity stays 4185.5.
- Compute a derived quantity where it is used; don't store it as a constant (the
  reference air density is `reference_air_pressure / (R_d reference_air_temperature)`).

## Planets and condensibles

- The condensible is sympl's. A profile names it in `[condensible] species` as
  sympl does (`water`, `methane`, `carbon_dioxide`), and the loader calls
  `sympl.set_condensible_name`. Components read the `*_phase` aliases. They read
  water's own names only when the physics is water's alone, and then they refuse
  any other condensible (as the Fortran `EmanuelConvection` does).
- A component that melts ice to liquid calls `require_liquid_condensible()`: below
  the triple-point pressure the condensate is a solid that sublimes.
- Nothing is Earth's by default inside a component: gravity, R_d, c_p and the
  reference pressure come from the registry, so loading a profile changes them.

## Coupling and conservation

- Every diffusion (soil, snow, ice, ocean layers, boundary layers) solves
  implicitly with the shared solver, and couples its top to the air through a
  linearised flux, F + (dF/dT_s) ΔT_s. An explicit skin multiplies its error
  by −(dF/dT_s) Δz / k each step, and blows up once that exceeds 1 in size
  (LandIceSurface over Greenland in strong wind: −1.27 per step).
- Implicit in the surface is not enough: the air must get the flux the surface
  applied. The surface owns the turbulent fluxes and reports the flux it
  applied, and the boundary layer takes exactly that flux as a prescribed flux
  at its lower boundary (`surface_fluxes="external"`).
  - A surface that computes its own flux runs as `Surface(..., fluxes="model")`.
  - A surface that solves with a flux it was given (sea ice, an ice sheet)
    reports what it applied beyond that flux, and `CoupledSurface` returns the
    sum. The boundary layer never sees the difference.
- To make the surface implicit in the air's response as well, the boundary
  layer reports that response as one field per column, R
  (`report_air_response=True`), with the change that the last flux made to
  the temperature and humidity of its lowest layer. The surface's bulk
  formula uses R as a resistance in series with the aerodynamic one
  (`air_response=True`; [surface coupling](https://climt.github.io/climt/user-guide/surface_coupling.html)).
- Anything one component computes and another uses at a later call (the
  applied flux, R) is carried in the state, never kept inside a component, so
  a restart is bit for bit.
- The applied flux is the flux of the solve, at the skin temperature of the
  solve, before any phase adjustment (a skin clamped at freezing). Rebuilding
  it from the change in `surface_temperature` is wrong while the surface melts.
- Every phase change carries its latent heat both ways. A scheme that releases
  fusion heat when it freezes must take it back when the ice melts or reaches
  the ground (HuangCondensation once leaked 9.6 W m⁻² at the top of the
  atmosphere this way).
- Every component that changes energy, the condensible's mass or air mass has a
  conservation test: the column budget closes to round-off, or to a bound the
  test states and the docstring explains. Patterns: `ConservationTestBase` in
  `tests/test_conservation.py`, and the closure tests of
  `tests/test_sea_ice_itd_*.py`.
- Where a component does not conserve, by design or by a known flaw, document
  it: what leaks, how much, in which units and under which conditions, in the
  component's docstring and on its docs page. Add a test that pins the size of
  the leak, so that a change to it is seen.
- A coupling between components (`CoupledSurface`, a surface passing heat to the
  one below) reports and tests its interface residual.

## Columns and drivers

- A single column is a grid with one column. Column experiments and tests use
  the real components and `CoupledSurface` on `climt.get_grid(nx=1, ny=1)`,
  not a script that calls kernels and fakes the ocean with its own slab. The
  script only plays the parts of the model it leaves out (the forcing fields).
- `CodronOcean` in one column is a slab: pass `ekman=False,
  gent_mcwilliams=False, diffusion=False` explicitly.
- In a driver loop, merge the stepper's new state first and its diagnostics
  second: `diagnostics, state = stepper(state, dt)`, then
  `state.update(diagnostics)`. The other order brings back stale copies of
  fields and silently zeroes `SlabSurface`'s forcing.
- In a column, the `Steppers` step themselves after the `AdamsBashforth`
  step (see "Choosing a component type").

## Changing behaviour

- A refactor does not move results. Before the first edit, save the outputs of
  the component on the base commit for a fixed state, and check them after the
  change to round-off (rtol 1e-12, or 1e-10 when kernels are reordered). A
  larger difference means the order of operations changed: match the old
  order rather than regenerate the caches.
- A change of physics goes in its own commit, with its measured effect in
  physical units in the message, so that it can be reviewed or reverted alone.
- Defaults don't change with new behaviour. A new scheme or coupling is an
  opt-in keyword value (`fluxes="implicit"`); making it the default is
  a separate decision, taken after measuring it.
- A test for a new mode includes the reduction test: with the new inputs at
  their neutral values (corrections 0, β = 1), it matches the old mode bit for
  bit.
- Diagnostic and experiment scripts go in `scripts/experiments/`, their
  figures in `debug_data/`. `examples/` holds only demos that ship to users.
- Plots of vertical profiles use a log-pressure axis
  (`ax.set_yscale("log")`, `ax.invert_yaxis()`). A linear axis hides the
  stratosphere and has made correct profiles look wrong.

## Before you finish

- Run the full suite:
  `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest -q --ignore=tests/test_hd209458b_reproduction.py tests`.
  Compare failures with the base branch; report any that are new.
- If Earth results move, say which and by how much in the commit message, and
  regenerate only the cached outputs that moved. When only a name changed, rename
  the variable in `tests/cached_component_output/*.cache` instead, so the cached
  values show that nothing else did.
- Update `HISTORY.rst` for every name you add, rename or remove. The docs are in
  [climt-docs](https://github.com/CliMT/climt-docs): a change that alters what a
  page says links to its pull request there (to `main` for a released feature,
  to `next` for an unreleased one).
- Use the `climt-dev` conda environment: it has the Fortran extensions
  (RRTMG, Emanuel). Never run `tests/test_hd209458b_reproduction.py`, also not
  in `--lf` reruns.

## Branches and pull requests

- Work goes through a pull request to `develop`. CI runs only on pull
  requests, so a direct push to `develop` breaks it unseen.
- Branches are often stacked. Before deleting a branch, retarget the open pull
  requests based on it (`gh pr list --json number,baseRefName`): deleting the
  base of an open pull request closes it, and it cannot be reopened until the
  branch is pushed back.
- Name tasks, runs and issues in words ("the AMIP run with observed SST"),
  with an issue number as a link if there is one, never by codes such as E2.

## Releases

- Releasing means merging `develop` into the main branch, which is called
  `master` in this repository. Every release is tagged on `master`: climt
  (`vX.Y.Z`) and `climt-fortran` (`fortran-vX.Y.Z`). Never tag one on `develop`
  or on a work branch.
- Merge through a pull request from `develop` to `master`, with a merge commit,
  not a squash. Nothing else goes into `master`.
- The merge does not publish the docs; climt-docs does that after the release.
  The steps are in `climt_release_checks.txt`.

## sympl

Constants and the condensible map belong to sympl (`github.com/mcgibbon/sympl`,
released to PyPI from there). climt must not shadow a sympl name with one of its
own. A constant that every planet and model shares, but which sympl lacks, goes
to sympl. Import sympl's public names (`from sympl import get_condensible_map`),
not its private modules, where a public one exists; if climt needs a private
one, export it from sympl and raise climt's minimum sympl version.
