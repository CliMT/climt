# JAX ports for the three-planet slab demo: design

Date: 2026-12-19. Paper task issue: climt-paper-tasks #61.

## Intent

Every component of the three-planet slab-ocean aquaplanet demo (Earth,
Titan, TRAPPIST-1e; `docs/superpowers/plans/2026-12-19-three-planet-aquaplanet.md`)
gets a JAX kernel. These kernels are what a later JAX `build_column_model`
and JAX `build_gcm` (issues #62, #63) compile into one function. Then the
paper can say that a whole model runs on JAX and can be differentiated,
instead of only some kernels. The builders themselves are not part of this
work.

## Approaches (radiation)

The demo uses SOCRATES, which is a Fortran library.

- **CORK in the JAX demo (chosen by Joy).** CORK has tables for all three
  planets, and its longwave already runs on JAX. Port the CORK shortwave and
  widen the CORK optics to these planets' tables. SOCRATES stays in the numba
  demo. The JAX demo is clear-sky, because nothing yet turns SimCloud's cloud
  water into CORK's per-band cloud optics.
- CORK plus a JAX cloud-optics step from SimCloud. Rejected for now: it
  overlaps the cloud work Joy deferred (McICA, cloud calibration).
- SOCRATES called from outside JAX. Rejected: no gradients through radiation
  and no GPU, which defeats the purpose.

## What is ported

The demo's component list is: SOCRATES SW and LW (each hourly),
`HuangCondensation`, Emanuel convection, SimCloud (`use_omega=False`), the stable
boundary layer, and the Codron slab (all transports off, freezing floor)
stepped by `CoupledSurface`.

The demo first listed the simple boundary layer. It is replaced (Joy, 20 Dec)
by `StableBoundaryLayer`, Louis (1979) as implemented by Shijil Amin and
merged into this branch from `feature/stable-boundary-layer`. Under very cold,
stable conditions the simple scheme's surface flux shuts off and the
atmosphere decouples from the surface, which matters for every TRAPPIST-1e
run, not only the JAX ones. The stable scheme computes the surface fluxes
itself (`surface_fluxes="bulk"`), so the slab's `Surface` takes them from the
state (`fluxes="state"`), as in
`scripts/experiments/stable_boundary_layer/night_side_column.py`. Insolation is set once per planet and never updated, so it
needs no port.

1. **A JAX tridiagonal solver**, beside `climt/_core/tridiagonal.py`, for
   the boundary layer. The module's docstring already plans for one.
2. **CORK optics for the planets' tables.** `compute_tau_jax` handles only
   the Earth layout (single premixed gas, H2O and CO2 axes, 7-D k). The
   TRAPPIST-1e tables have an H2O axis but no CO2 axis. The Titan tables
   have neither. Support both layouts, and relax the matching refusal in
   `CorkLongwaveRadiation.array_call`.
3. **CORK shortwave on JAX**: the delta-Eddington two-stream solver with
   adding (`cork/sw/kernels.py`, Meador and Weaver 1980), Rayleigh
   scattering, and the solar source per g-point, in a new `cork/sw/kernels_jax.py`.
   Columns with the sun below the horizon get zero heating.
4. **`HuangCondensation` on JAX.** The demo first listed `GridScaleCondensation`,
   which computes saturation over liquid water only (Bolton). Joy (20 Dec):
   use Huang condensation everywhere. Huang (2018) blends the water and ice
   fits and adds the heat of fusion for the ice share; for any other
   condensible it uses that condensible's Rankine–Kirchhoff curve. It has no
   loop to carry: every level is adjusted on its own.
5. **The stable boundary layer on JAX**: `StableBoundaryLayer`'s kernel
   (`climt/_components/stable_boundary_layer/component.py`) and its stability
   functions (`stability.py`). Every column is independent and the only loop
   with a carry is the height integral, which is a cumulative sum; the four
   implicit solves of `_diffuse_profile` (shared with the simple boundary
   layer) go through item 1. All of the component's options are ported,
   because each is a scalar switch in the surface row or the stability
   function: the three surface-flux modes (`'bulk'`, `'external'`, `None`),
   both `diffuse` choices and both `stable_function` forms. The demo
   uses bulk fluxes, dry static energy and the long tail.
6. **A check of the existing JAX paths under the demo's settings**: Emanuel
   and SimCloud on Titan's methane, and Codron with transports off and the
   freezing floor. Each one matches its numba kernel or refuses with a
   `NotImplementedError` naming what it lacks. The three-planet plan already
   has this check for SimCloud; don't do it twice.

## How (follows the existing ports)

- The JAX kernel goes in a sibling module (`kernels_jax.py`), and the numba
  kernel stays untouched as the reference. `array_call` switches to JAX when
  any state value is a JAX array (`is_jax_array`), after `require_x64`.
  Tables are loaded on the host and enter JAX as constants.
- Tests per component: parity with the numba kernel on Earth, Titan and
  TRAPPIST-1e columns; `jax.jit` gives the same numbers; the gradient with
  respect to the state matches finite differences. The tests go into the
  existing `tests/jax_cases.py` and dispatch/isolation tests.

## Constraints

- `import climt` stays free of JAX (`tests/test_jax_isolation.py`).
- 64-bit only; CPU is enough to test.
- Numba numbers do not change.
- Base: `refactor/condensible-sympl`, because the kernels must follow the
  condensible changes that are not yet on develop, with
  `feature/stable-boundary-layer` merged in. Branch `feature/jax-three-planet`
  (worktree `.worktrees/jax-three-planet`); it supersedes `feature/jax-ports`,
  which holds only the first version of this design.
- `StableBoundaryLayer`'s numba numbers are the reference: they were checked
  against Louis (1979) and a TRAPPIST-1e night-side column on its own branch.

## Non-goals

- SOCRATES on JAX. Cloud optics for CORK.
- JAX `build_column_model` and `build_gcm` (#62, #63), and sympl's wrappers
  (hourly update, time differencing, `DiagnosticAsTendency`) and
  `CoupledSurface`'s flux exchange. These belong to the build step.
- A CORK variant of the numba demo as a whole-model reference. It is needed
  once `build_gcm` exists, not for the kernel ports.
- Diagnostics levels above 0, a JAX port of the simple boundary layer, GPU,
  float32.

## Anti-goals

- A JAX path that runs and gives a wrong answer for a setting it doesn't
  support. Anything outside what is ported must refuse by name.

## Noted, not decided here

- The Titan CORK tables have no methane axis, so the CORK Titan run keeps
  methane's radiative effect fixed. The demo's `radiative_methane` step
  changes nothing under CORK.

- The three-planet plan (`feature/aquaplanet-suite`) still lists
  `TimeDifferencingWrapper(GridScaleCondensation())` (to become
  `HuangCondensation`),
  `SimpleBoundaryLayer(surface_fluxes="external", diffuse="temperature")` and
  a `Surface` without `fluxes="state"`. It must switch to Huang condensation and the stable
  scheme before its runs; that edit belongs to that branch.

- `CodronOcean` computes the surface's saturation humidity with water's
  Buck formula on both paths, even on Titan, where it gives almost no
  methane evaporation. Joy (20 Dec): use Huang's saturation on every planet.
  The plan's last task does this; Earth's sea humidity changes slightly.

## Left to the builder

- Thomas algorithm in `lax.scan` versus `jax.lax.linalg.tridiagonal_solve`.
  Choose by parity and gradient tests.
- Parity tolerances (tight, as in the existing ports), private names, and
  how to split the widened optics into functions.
