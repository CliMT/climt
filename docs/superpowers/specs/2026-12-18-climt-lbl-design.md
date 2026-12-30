# `climt.lbl`: the line-by-line engine as a climt subpackage

Date: 2026-12-18. Status: design, awaiting Joy's approval. Starts only after
the unified spectral builder (feature/unified-spectral, incl. its Task 9 refit
and Task 10 CORK tables) and the SOCRATES/CORK ports have merged.

Branch: `feature/climt-lbl`, from `develop` after those merges.

## Intent

The unified spectral builder grew its own line-by-line engine
(`scripts/spectral/data/`: HITRAN fetch and cache, line adjustment, a
race-free two-grid Voigt kernel, MT_CKD and CIA continua). It is fast,
deterministic and follows SOCRATES's physics, but it lives in `scripts/` and
only the table builders can reach it.

Joy wants it to be a first-class part of climt so that it can be used for
other things. The first use is teaching: students exploring absorption lines
in a **native Jupyter notebook** (local or Colab), and running a
**MODTRAN-style clear-sky column**, as a climt diagnostic component, in the spirit of
climatemodels.uchicago.edu/modtran/ — change CO₂, water vapour or the
temperature profile and watch the outgoing spectrum and OLR respond.

## Goals

1. `pip install climt[lbl]` gives a student, in a notebook:
   - the absorption coefficient of a gas (or a mixture) on a wavenumber grid
     at a chosen p, T and mixing ratio — to see lines, pressure and Doppler
     broadening, isotopologues, cut-off and continuum;
   - a climt **diagnostic component** for clear-sky, non-scattering
     longwave radiation: hand it a climt state, get back spectra at every
     level, heating rates and the OLR spectrum (Joy, 2026-12-18: "I should
     be able to hand it a state").
2. One copy of the line code: the table builders in `scripts/spectral/`
   import it from `climt.lbl` instead of `scripts/spectral/data/`.
3. Fast enough to explore interactively: changing a gas amount on an
   already-computed column takes about a second (see Performance).
4. One worked example notebook that a student can run top to bottom.

## Non-goals

- Running in the browser (Pyodide has no numba). The live Modelling Tour
  keeps its CORK 56-band table. `import climt` in Pyodide must still work.
- Scattering, clouds, aerosols, shortwave. (Shortwave is a possible later
  extension; nothing here should prevent it.)
- A radiation scheme to step a model with. The component is a sympl
  `DiagnosticComponent`: it returns heating rates as diagnostics, not as
  tendencies. (A user can still wrap it with climt's diagnostic-as-tendency
  adapter; nothing here is designed or tested for that.)
- Moving the SOCRATES- or CORK-specific parts of the builder
  (`kappa.py`, `sources.py`, `tables.py`, `socrates/`, `cork/`). They stay in
  `scripts/spectral/` and import from `climt.lbl`.
- Replacing the frozen linepyline figures in `docs/radiative-transfer/`
  (pages 02 and 04). That can follow once this lands; it is not part of it.

## Anti-goals (would make this a failure even if it works)

- `import climt` (no extra) pulls in numba or hapi, gets slower, or breaks in
  Pyodide.
- The builder and `climt.lbl` drift apart (two copies, or the builder
  monkey-patching the package).
- Results that change from run to run or with the number of threads (the
  linepyline race is why this engine exists).
- A student's first cell fails with an obscure error because a network fetch
  or a data file is missing.
- Silent numerical changes to the builder's output from the move: the
  SOCRATES and CORK builds must be bit-identical before and after.

## Constraints

- The move happens after the current ports finish; nothing edits
  `scripts/spectral/` while a build chain runs.
- HITRAN lines come from HITRANonline through PyPI `hitran-api` 1.3
  (`hapi.fetch_by_ids`, **no API key needed** — verified: the Task 9 refit
  fetches with no key configured) and are cached in `~/.cache/climt/hitran`
  (`CLIMT_HITRAN_DIR`), with `CLIMT_HITRAN_OFFLINE=1` to forbid fetching.
  MT_CKD 4.3 is downloaded from AER's GitHub tag and cached the same way.
  Both are as today in `scripts/spectral/data/hitran.py` and `mtckd.py`.
- linepyline is **not** a dependency of `climt.lbl`. It stays in the dev env
  as an independent check.
- The climt base install must not change. numba is already an optional
  extra (`climt[numba]`).
- Citations (HITRAN, HAPI, MT_CKD, Perrin & Hartmann 1989, Humlíček) are
  printed or returned the way the builder does today.

## Approaches considered

1. **A climt subpackage `climt.lbl` behind an optional extra
   `climt[lbl]` (chosen by Joy, 2026-12-18).** The data layer moves into the
   package; the builder imports it. One copy; students install one thing;
   climt takes on supporting the code in every release. Reverses, for the
   line code only, the unified-builder spec's decision to keep the builder
   out of the package.
2. **A separate package (like climt-fv).** Independent releases and a
   smaller climt, but another repo and release process, the builder depends
   on a second package, and students install two things. Rejected.
3. **Leave it in `scripts/` and add it to `sys.path` from notebooks.**
   Not installable, not found in Colab; not first class. Rejected.

## What the package contains

Moved from `scripts/spectral/data/` (code unchanged except imports and the
lazy numba/hapi import below):

| module | role today |
|---|---|
| `hitran.py` | fetch from HITRANonline, cache with sha256 sidecars, offline mode |
| `lines.py` | load `.par` lines; `adjust_lines` to (T, p, gas fraction) — port of SOCRATES `adjust_path.f90` |
| `lbl.py` | `absorption`: race-free two-grid Voigt sum, cut-off, cut-off subtraction, CO₂ χ factor |
| `continua.py` | MT_CKD self/foreign, HITRAN CIA, cross-section (`.xsc`) files |
| `mtckd.py` | MT_CKD download and cache |

New:

- **A student-facing absorption function**, roughly
  `absorption_coefficient(gas, nu, p, T, vmr=..., background="air",
  isotopologues=[1], cutoff=..., continuum=True)` returning k in
  m² kg⁻¹ (and a cross-section per molecule option, cm² molecule⁻¹, since
  that is what textbooks plot). Defaults follow the builder's per-gas
  choices (H₂O cut-off 25 cm⁻¹ with cut-off subtraction and MT_CKD; CO₂
  100 cm⁻¹ with the χ factor). A mixture helper sums gases by mass fraction,
  as `kappa.py` does.
- **A diagnostic component**, e.g. `LineByLineLongwaveRadiation` (name is
  the builder's call), a sympl `DiagnosticComponent` exported from `climt`
  like the other components. It lives in `climt/_components/lbl/` and
  imports `climt.lbl` only when constructed, so `import climt` stays light;
  constructing it without the extra raises the `pip install climt[lbl]`
  error. Details in "The component" below.
- **The column solver** behind it, callable on plain arrays as well (for
  students who want to see the method without sympl): optical depth per
  layer from the per-gas k at the layer's (p, T) times the gas's column
  mass; Schwarzschild integration up and down with a source function
  linear in optical depth within a layer (isothermal layers make OLR depend
  on layer count); fluxes by Gaussian quadrature in μ, with the diffusivity
  approximation 1/μ̄ = 1.66 as an option because students meet it in the
  course notes.
- **Gases:** any HITRAN gas `lines.py` knows; the column's defaults and the
  reference case use H₂O, CO₂, O₃, CH₄ and N₂O (the MODTRAN demo's knobs;
  HITRANonline has N₂O, which linepyline lacked). H₂O gets MT_CKD self and
  foreign continua. CO₂–CO₂ and N₂–N₂ CIA are available as options and off
  by default for Earth.
- **Reuse of computed absorption.** The component keeps per-gas, per-layer k
  from its last call, keyed on the state's p and T.
  Changing only a gas *amount* rescales optical depth and reruns the
  integration (about a second); changing T or p recomputes k. CO₂
  self-broadening depends on its own fraction, so the rescale is exact only
  at fixed fraction — the object either notes this or recomputes when the
  change exceeds a tolerance (builder's call, stated in the docstring).
- **Planck function** in wavenumber, and brightness temperature.

## The component

**Inputs** — the names climt's CORK and RRTMG components already read, so a
state built for them (or by `get_default_state`) works unchanged:
`air_pressure`, `air_pressure_on_interface_levels`, `air_temperature`
(mid levels), `surface_temperature`, `specific_humidity`, and
`mole_fraction_of_{carbon_dioxide,ozone,methane,nitrous_oxide}_in_air`.
Surface emissivity is a constructor argument (scalar, default 1), not a
state input: CORK's `surface_longwave_emissivity` is per CORK band and does
not map onto a line-by-line grid. Level temperatures follow climt's
`get_interface_values` rule, as RRTMG and the Task 9 columns do. Which
gases are active is a constructor argument (default: the five above); a
gas listed but absent from the state is an error, not a silent zero.
Works on any horizontal shape (`"*"`), column by column.

**Spectral dimension.** The line-by-line grid has ~10⁵–10⁶ points, too many
to return at every level (0.01 cm⁻¹ from 10 to 2500 cm⁻¹ × 51 levels ×
8 bytes ≈ 100 MB per flux). So the component computes on its fine grid and
returns spectra averaged onto an **output grid**: a new dimension
`longwave_wavenumber` with its coordinate in cm⁻¹ (bin centres) and bin
edges available on the component. Default: 1 cm⁻¹ bins over the computed
range (MODTRAN's demo resolution). Constructor arguments choose the output
bin width, and a sub-range at native resolution for zooming into lines
(e.g. 660–680 cm⁻¹ at the fine grid).

**Diagnostics** (names the builder's call, but they must not collide with
CORK's or RRTMG's, so the LBL component can run beside either on the same
state for comparison):

| quantity | dims | units |
|---|---|---|
| spectral upwelling flux | interface_levels, *, longwave_wavenumber | W m⁻² (cm⁻¹)⁻¹ |
| spectral downwelling flux | interface_levels, *, longwave_wavenumber | W m⁻² (cm⁻¹)⁻¹ |
| spectral heating rate | mid_levels, *, longwave_wavenumber | K day⁻¹ (cm⁻¹)⁻¹ |
| broadband upwelling / downwelling flux | interface_levels, * | W m⁻² |
| broadband heating rate | mid_levels, * | K day⁻¹ |
| OLR | * | W m⁻² |
| TOA brightness temperature spectrum | *, longwave_wavenumber | K |

The OLR spectrum is the top level of the spectral upwelling flux; the
component also exposes it as its own diagnostic so a student does not need
to index levels. Broadband quantities are integrated on the fine grid, not
from the binned spectra (so they are exact whatever the output bins).
Spectral heating rates integrate over wavenumber to the broadband rate.

## Import behaviour

- `climt.lbl` is a subpackage of climt, present in every wheel (including the
  pure-Python one), but nothing in `climt/__init__.py` imports it.
- `import climt.lbl` without numba or hapi raises an `ImportError` that says
  `pip install climt[lbl]`. In Pyodide the message says LBL needs numba,
  which the browser does not have.
- The extra: `lbl = ["numba>=0.59", "hitran-api==1.3.0.0", <a netCDF reader
  for the MT_CKD file>]`. The MT_CKD file is netCDF read through xarray;
  climt's base deps have xarray but no netCDF engine, so the extra must add
  one (netCDF4 or h5netcdf; builder's call). `climt[dev]` includes `climt[lbl]`.

## Builder after the move

- `scripts/spectral/data/` keeps only builder-specific modules (`kappa.py`,
  `sources.py`, `tables.py`); every other import goes to `climt.lbl`.
- Gate: rebuild a small SOCRATES recipe and a small CORK table before and
  after the move and require byte-identical output (the spectral data files
  and `.build.json` apart from code-path provenance fields). The existing
  `tests/spectral` suite must pass unchanged apart from import paths.
- The no-linepyline grep test extends to `climt/lbl/`.

## Performance (targets, to be measured in the plan)

Reference case: Earth mid-latitude summer column (McClatchey MLS T, H₂O and
O₃, as the Task 9 checks read them from SOCRATES's `data/` CDL files; the
package ships it as a small array file so tests and the notebook need no
SOCRATES checkout), ~50 layers, H₂O + CO₂ + O₃
lines plus MT_CKD, 10–2500 cm⁻¹. On the reference laptop with numba:

- first column at the default notebook resolution: under a minute;
- a gas-amount change on that column: about a second;
- `absorption_coefficient` for one gas over a 200 cm⁻¹ band at 1 bar:
  a few seconds.

The default notebook grid is coarser than the builder's 0.001 cm⁻¹ (the
builder's Task 9 log shows high-pressure CO₂ spectra at 0.001 cm⁻¹ are
slow: about 18–96 s each for a 180 cm⁻¹ band with 114 000 lines). The
default resolution and whether it adapts to pressure (Doppler widths near
10⁻³ cm⁻¹ at the top; pressure widths near 0.1 cm⁻¹ at the surface) are the
builder's call, provided the OLR error from the coarser grid is reported
against a 0.001 cm⁻¹ run of the reference case and is below
0.5 W m⁻².

**Isotopologues: the main one by default** (Joy, 2026-12-18: "make the
default light"). `absorption_coefficient`, the column solver and the
component default to `isotopologues=[1]` for every gas; `"all"` is an
argument away. The moved low-level functions (`hitran.fetch_lines`,
`lines.load_lines`) keep their current signatures, and the builder's
recipes keep stating `"all"`, so the builder's output does not change. The
example notebook shows the cost and the effect (e.g. ΔOLR) of `"all"` on the
reference column; the validation reports OLR at both settings.

## Validation

- **Absorption:** `absorption_coefficient` against linepyline (single
  thread or its numpy path, to avoid the race) for H₂O and CO₂ at two
  (p, T) points, with the expected differences named (profile, cut-off,
  χ factor, isotopologues) rather than hidden by a loose tolerance.
- **Component:** runs on a `get_default_state` state and on a state built
  for CORK; runs beside CORK in one diagnostic call without name clashes;
  binned spectra integrate to the broadband outputs.
- **Column:** OLR and surface downward LW for the reference column against
  RRTMG and CORK (shipped Earth table), and against linepyline's
  `radiative_transfer` on the same profile. Spectral TOA radiance against
  a published MODTRAN clear-sky spectrum is a sanity check for the
  notebook, not a test.
- **Physics checks as tests:** isothermal column → TOA = B(T); zero
  absorbers → OLR = εσTs⁴ (with ε=1); doubling CO₂ lowers OLR by a few
  W m⁻² in the reference column (the expected value given by the RRTMG run
  in the same test, not hard-coded).
- **Tests run offline:** small committed `.par` fixtures and a trimmed
  MT_CKD file; the fetch path is tested with a mocked hapi.

## Example notebook

One notebook (location: `docs/radiative-transfer/`, not executed by the
Quarto build since the docs site build does not install `climt[lbl]` —
builder's call whether CI executes it in a job that does):

1. The CO₂ 15 µm band at 1 bar, then zoomed to a few lines; the same lines
   at 0.1 bar and 0.01 bar (broadening).
2. H₂O: lines vs continuum in the window.
3. The column: build a climt state, hand it to the component, plot the OLR
   spectrum over Planck curves at 300, 260 and 220 K, spectra at a few
   levels, and the heating-rate profile (log-p axis).
4. Knobs: CO₂ ×2 and ×4, H₂O ×0.5, surface +2 K; difference spectra and
   ΔOLR.

Plot style follows `~/github/model_tour_climate/gemini_output`; any profile
plot uses a log-pressure axis.

## Left to the builder

- Exact function and class names and signatures; the module layout inside
  `climt/lbl/`.
- Default wavenumber resolution and any pressure-adaptive grid, subject to
  the 0.5 W m⁻² check above.
- Number of quadrature angles.
- How the component handles CO₂ self-broadening on rescale.
- Diagnostic names (no collisions with CORK/RRTMG) and the default output
  bin width beyond the 1 cm⁻¹ proposal.
- Which netCDF engine the extra adds.
- Whether CI executes the example notebook.

## Calls made by Claude (for Joy to check)

- Diagnostic component, not a tendency component (heating rates as
  diagnostics); scalar surface emissivity as a constructor argument.
- Spectra returned on a binned output grid (default 1 cm⁻¹) plus an optional
  native-resolution sub-range, because full-resolution spectra at every
  level are ~100 MB per flux.
- The builder-specific modules stay in `scripts/`.
- Source function linear in optical depth; Gaussian angles by default with
  the 1.66 diffusivity factor as an option.
- No bundled line data: HITRANonline needs no key, and the cache plus
  offline mode cover classrooms. A class can pre-fill the cache and point
  `CLIMT_HITRAN_DIR` at it.
- Default gases H₂O, CO₂, O₃, CH₄, N₂O; CIA off by default for Earth.
- The MLS reference profile is shipped in the package as a small array file.
