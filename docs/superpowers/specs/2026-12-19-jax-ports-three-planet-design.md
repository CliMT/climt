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

The demo's component list is: SOCRATES SW and LW (each hourly), grid-scale
condensation, Emanuel convection, SimCloud (`use_omega=False`), the simple
boundary layer (`surface_fluxes="external"`, `diffuse="temperature"`), and
the Codron slab (all transports off, freezing floor) stepped by
`CoupledSurface`. Insolation is set once per planet and never updated, so it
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
4. **Grid-scale condensation on JAX.** It has no loop to carry: every level
   is adjusted on its own. It must follow the active condensible (Bolton for
   water, the Rankine–Kirchhoff curve otherwise), as the numba kernel does
   on this branch.
5. **The simple boundary layer on JAX**, for the demo's mode (external
   surface fluxes, temperature diffusion): the Richardson-number diffusivity
   and implicit diffusion through item 1. Other modes raise
   `NotImplementedError` naming the mode.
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
  condensible changes that are not yet on develop. Branch `feature/jax-ports`.

## Non-goals

- SOCRATES on JAX. Cloud optics for CORK.
- JAX `build_column_model` and `build_gcm` (#62, #63), and sympl's wrappers
  (hourly update, time differencing, `DiagnosticAsTendency`) and
  `CoupledSurface`'s flux exchange. These belong to the build step.
- A CORK variant of the numba demo as a whole-model reference. It is needed
  once `build_gcm` exists, not for the kernel ports.
- Diagnostics levels above 0, other boundary-layer modes, GPU, float32.

## Anti-goals

- A JAX path that runs and gives a wrong answer for a setting it doesn't
  support. Anything outside what is ported must refuse by name.

## Noted, not decided here

- The Titan CORK tables have no methane axis, so the CORK Titan run keeps
  methane's radiative effect fixed. The demo's `radiative_methane` step
  changes nothing under CORK.

## Left to the builder

- Thomas algorithm in `lax.scan` versus `jax.lax.linalg.tridiagonal_solve`.
  Choose by parity and gradient tests.
- Parity tolerances (tight, as in the existing ports), private names, and
  how to split the widened optics into functions.
