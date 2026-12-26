# YSU nonlocal boundary layer, with climt-fv doing the column mixing

26 December 2026. For Joy's approval; no product code exists yet. It replaces
`2026-06-19-ysu-pbl-port-design.md` on the branch `ysu-pbl-python-port`.

## Intent

On a tidally locked planet the day side is heated from below without a break, so large eddies
should carry heat and vapour through the whole boundary layer whatever the local gradient is.
`StableBoundaryLayer` (Louis 1979) mixes only down the local gradient. We want a scheme with
nonlocal mixing in climt, to measure how much it changes the climate of such a planet.

**Picture.** Large eddies do two things that Louis mixing does not. They carry heat against the
local gradient, and they entrain warm, dry air through the boundary-layer top. The flux of dry
static energy s = c_p T + g z is

    w′s′ = −K (∂s/∂z − γ) + (w′s′)_h (z/h)³

with K the diffusivity, γ the counter-gradient term, h the depth of the layer and (w′s′)_h the
entrainment flux at h.

**Null.** Without the last two terms this is mixing down the gradient, which is Louis mixing with
a different K.

**What to expect.** In a TRAPPIST-1e ocean column (fixed sea temperature, imposed cooling), the
prototype left the latent heat flux within 3 W m⁻² of Louis and made the air near 925 hPa 6 to
28% moister. A column cannot say more, because its energy budget fixes the evaporation. Any larger
effect must come through convection, cloud or the export of moisture, which only the GCM has. If
the GCM's day-side humidity, cloud and day–night temperature contrast also stay within the
run-to-run spread, nonlocal mixing does not matter for this planet.

## Goals

1. A climt component, `YSUBoundaryLayer`, usable wherever `StableBoundaryLayer` is: in a column,
   with `CoupledSurface`, with the GFS core, with NumPy and with JAX.
2. A wrapper of the original Fortran, as the reference the port is tested against.
3. The fluxes between layers as outputs, so that any budget can be closed from them.
4. Energy, vapour and momentum budgets that close to round-off in the component's own terms.
5. Switches for the nonlocal terms, so that an experiment can change them and nothing else.

**Not goals:** the CCPP wrapper generator; replacing `StableBoundaryLayer` or changing any
default; moving other climt components to climt-fv's solver; a boundary-layer scheme that carries
its own cloud water; the climt-fv dycore adapter; the dry-land TRAPPIST-1e set-up.

**It fails, even if it runs, if** the night side decouples from the surface again; if a comparison
with Louis changes the drag or the stable mixing as well; if climt has to carry a second copy of
the scheme for JAX; or if the energy of the column depends on the timestep or the solver.

## Constraints

- climt's `AGENTS.md`: a diffusion is an implicit `Stepper`; the surface owns the fluxes; the
  boundary layer sees the surface only through fluxes and boundary values; constants come from
  sympl; one name per quantity; new behaviour is opt-in.
- climt-fv never imports climt or sympl, and each of its functions is one source for NumPy and JAX.
- climt level 0 is at the ground; climt-fv's dycore has level 0 at the top.
- Shijil's work on `StableBoundaryLayer` (long-tail stable mixing, 1 m/s minimum wind) is kept.

## Approaches

| | What | For | Against |
|---|---|---|---|
| **A. YSU in climt, climt-fv mixes the column (chosen)** | YSU computes depth, K and the nonlocal fluxes. A new climt-fv function does the implicit solve and returns the new profile and its fluxes. | One source for NumPy and JAX. The fluxes are exactly those that changed the state. | climt needs climt-fv for this component. climt-fv needs a new function. |
| B. YSU inside climt-fv | The whole scheme moves. | One repository. | climt's surfaces, drag and constants would have to be passed through. Joy ruled it out. |
| C. YSU in climt with climt's own solver | As `StableBoundaryLayer` does now. | No new dependency. | A numba and a JAX version of everything, and the fluxes rebuilt after the solve. |

Joy chose fluxes as the output, then that YSU should use climt-fv within it (26 December).

## The design

### 1. The column solve, in climt-fv

climt-fv has no implicit diffusion today: its only diffusion is explicit. It gets one core function:

    column_diffusion(c, mass, conductance, flux, dt, exchange, target) -> (new c, fluxes)

It solves, for every column at once along axis 0,

    mass (c′ − c)/dt = −(F above − F below),    F = flux − conductance (c′ above − c′ below)

- `mass` is kg m⁻² per layer and `conductance` is ρK/Δz between layers (kg m⁻² s⁻¹).
  climt passes it as g ρ² K / (p below − p above), the form `StableBoundaryLayer` uses.
- `flux` is explicit, on all interfaces: the ground's flux and YSU's nonlocal fluxes.
- `exchange (target − c′)` is an optional implicit bulk flux at the ground, used for drag, and for
  heat and vapour when the component computes its own surface fluxes.
- It returns F with the new profile. Each layer's change is then the difference of two returned
  fluxes by construction. This is an identity, not an approximation.

F is positive towards increasing index, so the function does not care which end is the ground.

*Tested in a prototype:* layer budgets close to 10⁻¹² of the flux; it matches climt's
`_diffuse_profile` to 3 × 10⁻¹³ K; NumPy and JAX agree to 10⁻¹². On one thread, for 18,048 columns
of 28 levels, one field takes 6.5 ms in NumPy, 3.4 ms in JAX and 17 ms in climt's numba kernel.

It needs the tridiagonal solver `climt_fv.tridiagonal`, which is written but sits on the unmerged
branch `design/dycore-acoustic-substeps`. That module goes to climt-fv's `main` first, by itself.

### 2. The scheme, in climt

`climt/_components/ysu_boundary_layer/`, one source over `xp` (NumPy or JAX), working on all
columns at once. There is no numba kernel. The Fortran is the reference instead.

Each step:

1. **Surface layer.** Drag coefficients from `diagnostics=[LouisDrag()]`. From them
   u*, the bulk Richardson number, and YSU's profile functions κ/√C_m and κ√C_m/C_h.
2. **Depth, K, γ and entrainment** from the published scheme (Hong, Noh & Dudhia 2006), with
   buoyancy from θ_v = θ[1 + (R_v/R_d − 1) q]. Vapour therefore drives the mixing: over the
   prototype's ocean it deepened the layer from about 650 to 900 m. The coefficient is computed, not
   0.61, so other condensibles work, including one lighter or heavier than the air. As in the
   Fortran, γ acts on heat and momentum. The vapour one is computed there but never applied; in the
   prototype, applying it changed humidity by only 0.1 g/kg.
3. **Mixing** of s, q, u, v and every registered tracer with `column_diffusion`. Mixing s and q
   conserves moist static energy. The Fortran mixes θ, which lost 1.8% of a 200 W m⁻² sensible
   heat flux.
4. **Friction heat.** The kinetic energy that the momentum fluxes remove is returned as heat: at
   each interface between layers, −M (ū above − ū below), half to each layer; at the ground, all of
   the drag's −M ū to the lowest layer. M is the upward momentum flux and ū the mean of the old and
   new wind, which makes the sum exact. `StableBoundaryLayer` returns no friction heat, so a switch
   turns it off for a comparison with Louis.

**Outside the convective layer, and wherever the surface is stable,** K is that of
`StableBoundaryLayer` (Louis, long tail). On the night side the scheme is then
`StableBoundaryLayer` plus friction heat, so Shijil's fix is kept by construction.

### 3. Cloud inside the layer

`cloud_buoyancy=False` (default) is the published scheme without its cloud-top term.
`cloud_buoyancy=True` is for the ocean planet. It takes the cloud fraction and the radiative
heating from the state. The cloud is the one SimCloud diagnoses; YSU carries no cloud water.

Condensation makes a moisture flux about five times more buoyant. At 285 K:

    clear:   w′θ_v′ ≈     w′θ′   + 180 K · w′q′
    cloudy:  w′θ_v′ ≈ 0.5 w′θ_l′ + 970 K · w′q_t′

Three parts of YSU change, each written as a correction to the published value:

- **Depth:** the parcel lifted from the surface is saturated in proportion to the cloud fraction.
- **Eddy velocity:** YSU's w*³ = (g/θ_v) h (w′θ_v′)₀ gains (2/0.85) ∫ (g/θ_v) [w′θ_v′ with cloud
  and radiation − w′θ_v′ without] dz over the layer. The factor 2/0.85 is the one that makes the
  integral of YSU's own clear profile equal its own w*³.
- **Entrainment and K:** they use that velocity. The entrainment flux is itself inside the
  integral, and enters it linearly, so w_e is solved for directly. K gains a part driven from the
  cloud top, κ (h − z)(z/h)² [8κ w*³_top (1 − z/h)]^(1/3), where w*³_top is the gain in w*³. This is
  the shape YSU's own cloud-top term has.

With no cloud and no radiative heating all three corrections are zero and the result must equal the
published scheme bit for bit. This closure is mine and untuned. The prototype wrote it as one
formula, not as corrections: in clear air it gave a depth of 698 m against YSU's 693 m.

*Evidence.* On the DYCOMS-II stratocumulus case, which needs about 3.2 mm/s of entrainment, it
gives 3.05 on 25 m layers and 2.1 on 50 m, with the diagnosed cloud. In an ocean column with
sinking dry air (4 × 10⁻⁶ s⁻¹) and the same radiatively cooling cloud in both, the inversion
height was:

| Layers | YSU ignoring the cloud's buoyancy | with cloudy buoyancy |
|---|---|---|
| 50 m | 595 m | 803 m |
| climt's 50 levels | 774 m | 797 m |
| climt's 25 levels | 604 m | 626 m |

YSU's own cloud-top term is left out of the component. It destroyed the cloud deck on layers of
100 m and thicker. It stays in the Fortran.

Radiation has to see the cloud. The present CORK set-up is clear-sky, so the ocean experiment needs
SOCRATES or another cloudy scheme.

### 4. Interface

`YSUBoundaryLayer(Stepper)`: `diagnostics, new_state = ysu(state, timestep)`.

| Keyword | Default | Meaning |
|---|---|---|
| `surface_fluxes` | `'bulk'` | `'bulk'`, `'external'` or `None`, as in `StableBoundaryLayer` |
| `diagnostics` | `[LouisDrag()]` | the drag |
| `counter_gradient` | `True` | γ for heat and momentum |
| `entrainment` | `True` | the flux at h |
| `friction_heating` | `True` | step 4 of section 2 |
| `cloud_buoyancy` | `False` | section 3 |
| `gustiness` | 1 m/s | minimum wind, as in `StableBoundaryLayer` |
| `report_air_response` | `False` | the resistance R that the implicit surfaces read |

YSU's own tuning constants are a `NamedTuple` of defaults, which JAX can differentiate. The Louis
constants come from the existing `StableBoundaryLayerParams`.

New state: temperature, specific humidity, winds and registered tracers. Diagnostics: the surface
fluxes and stresses that `StableBoundaryLayer` reports, `boundary_layer_height` (an existing name)
and, on interface levels, four new registry names built on CF's:

- `upward_sensible_heat_flux_in_air_due_to_boundary_layer_mixing` (W m⁻², the flux of s)
- `upward_water_vapor_flux_in_air_due_to_boundary_layer_mixing` (kg m⁻² s⁻¹)
- `downward_eastward_momentum_flux_in_air_due_to_boundary_layer_mixing` (N m⁻²), and northward

At the ground they equal the surface's flux and stress.

If climt-fv is missing, building the component raises an `ImportError` that gives the install
command, as `ThicknessDistributionSeaIce` does.

### 5. Whose energy closes

There are two energies, and the design must not mix them up.

- **climt's:** c_p T + g z + L q + ½u², with dry c_p. At the heights held fixed over the step,
  and with friction heat, it closes to round-off whatever the timestep. Without friction heat, my
  test column lost 0.7 W m⁻² at 5 m/s and 8 W m⁻² at 20 m/s, with a 15 min step.
- **climt-fv's:** it also counts the mass and heat capacity of the vapour. Against that energy the
  tendencies above still miss 0.2 to 1.5 W m⁻². The climt-fv dycore will not take the tendencies.
  It will take the fluxes through its `Sources` rule, with the energy flux
  E = S + J (h_vapour − h_dry air) + u M, where S, J and M are the heat, vapour and momentum fluxes.

This design delivers the first, plus a column test that passes the fluxes through climt-fv's rule.
Connecting it to the climt-fv dycore waits for that dycore's adapter.

### 6. The Fortran wrapper

`climt_fortran._ysu` wraps `ysuvdif.F90` from ccpp-physics through cffi, like the other wrappers.
The source is unchanged except that the cloud-top switch, a compile-time constant, becomes an
argument. The file is Apache-2.0 and climt is BSD-3-Clause, so its licence and a note of the change
go with it.

It is a function used by tests and scripts, not a second component: it mixes θ, returns no fluxes
and steps with twice the timestep. To be compared with it, the port's internal function (not the
component) accepts θ as the mixed quantity, the doubled timestep and YSU's own stable K. The
prototype matched the Fortran this way, to 3 × 10⁻¹¹ or better, in all five June test cases with
the cloud-top switch on and off.

## Tests

- **Parity:** port against Fortran in the five June cases with the cloud-top term off, to 10⁻¹⁰;
  NumPy against JAX to 10⁻¹².
- **Budgets:** heat with friction, vapour, momentum and a tracer close to round-off at 90 s and
  900 s; the returned fluxes reproduce the new state; the climt-fv `Sources` column.
- **Reduction:** with friction heat off, a stable column equals `StableBoundaryLayer`;
  `cloud_buoyancy` with neutral inputs equals the published scheme bit for bit.
- **Night side:** a column cooled from below in light wind for 50 days keeps its surface
  temperature within 0.1 K of `StableBoundaryLayer`, with friction heat off.
- **Other condensibles:** methane in nitrogen, and water in hydrogen, where vapour is heavy.
- **Coupling:** `CoupledSurface` with `'external'` fluxes and with the reported R, and the interface
  residual.

## Experiments, after the component is merged

1. A column with Emanuel convection and cloud inside the layer, to see whether YSU and Emanuel move
   the same vapour twice. This is the largest untested risk, and it is settled before any GCM run.
2. The existing TRAPPIST-1e ocean GCM with Louis, with YSU with its nonlocal terms off, with YSU,
   and with YSU and cloudy buoyancy. Drag, stable mixing and
   friction heat (off) are the same in all four. Use 50 levels
   or more if a cloud deck matters. The runs are Giri's.
3. Dry land, later. Its GCM set-up does not exist.

## Order of work

1. climt-fv: `tridiagonal`, then `column_diffusion`, then a release.
2. The Fortran wrapper and its fixtures.
3. The published scheme, with its fluxes, budgets and JAX.
4. Cloudy buoyancy.
5. The column experiment with Emanuel, then the hand-over of the GCM runs.

## Calls I made, for Joy to check

1. **climt-fv's gate.** The rule of 13 December keeps climt-fv out of climt until its validation
   against published results passes. That validation is of horizontal transport. I read Joy's request
   as letting this one column function through on its own tests.
2. **No numba version.** One NumPy/JAX source, with the Fortran as the reference. climt's
   `AGENTS.md` makes the numba kernel the reference and names one shared tridiagonal solver, so it
   gets a sentence for this exception.
3. **The Fortran is a function, not a component,** so a GCM cannot run it.
4. **Cloudy buoyancy is off by default,** because it needs a cloud scheme and radiation in the state.
5. **Radiative heating in the cloud is longwave plus shortwave.** The prototype had only longwave;
   on the day side the sun warms the cloud top.
6. **R ignores the nonlocal terms.** It is the lowest layer's response to the surface flux through K
   alone. This affects how implicit the coupling is, not conservation.

## Left to the builder

File layout within the component; how the search for h is vectorised; the wording of errors; how
`_ysu` is added without breaking installs of the present `climt_fortran`; test tolerances where
this document gives none; `HISTORY.rst` entries. The docs page waits for the v1 freeze to end.

The prototype (`scripts/experiments/ysu_prototype/`) is throwaway. It shows the equations at work
and is not a base for the code.
