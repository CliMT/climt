# YSU nonlocal boundary layer, with climt-fv doing the column mixing

26 December 2026. Approved by Joy the same day, and built since: `column_diffusion` on climt-fv's
branch `feature/column-diffusion`, `YSUBoundaryLayerFortran` on climt's `feature/ysu-fortran`, and
`YSUBoundaryLayer` on `feature/ysu-boundary-layer`. None of them is merged. It replaces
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
2. The original Fortran as a component of its own, `YSUBoundaryLayerFortran`, with the same
   interface. It can run in a column or a GCM, and it is also the reference for the port.
3. The fluxes between layers as outputs, so that any budget can be closed from them.
4. Energy, vapour and momentum budgets that close to round-off in the component's own terms.
5. Switches for the nonlocal terms, so that an experiment can change them and nothing else.

**Not goals:** the CCPP wrapper generator; replacing `StableBoundaryLayer` or changing any
default; moving other climt components to climt-fv's solver (section 7 says which could, as later
work of its own); a boundary-layer scheme that carries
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

Joy chose fluxes as the output, then that YSU should use climt-fv within it, and then that the
Fortran should be a component in its own right (26 December).

## The design

### 1. The column solve, in climt-fv

climt-fv has no implicit diffusion today: its only diffusion is explicit. It gets one core function:

    column_diffusion(c, mass, conductance, flux, dt, first=(0, 0), last=(0, 0)) -> (new c, fluxes)

It solves, for every column at once along axis 0,

    mass (c′ − c)/dt = −(F above − F below),    F = flux − conductance (c′ above − c′ below)

- `mass` is kg m⁻² per layer and `conductance` is ρK/Δz between layers (kg m⁻² s⁻¹).
  climt passes it as g ρ² K / (p below − p above), the form `StableBoundaryLayer` uses. For heat in
  ice or soil they are ρ c Δz and the thermal conductance.
- `flux` is explicit, on all interfaces: the ground's flux and YSU's nonlocal fluxes.
- `first` and `last` are optional implicit fluxes at the two ends, each `(exchange, target)` for
  exchange × (target − c′) into the column. They give surface drag, a linearised surface flux, or a face held at a
  fixed value.
- It returns F with the new profile. Each layer's change is then the difference of two returned
  fluxes by construction. This is an identity, not an approximation.

F is positive towards increasing index, so the function does not care which end is the ground.

**Validation.** I ran the prototype against exact solutions, all in under two seconds. These become
climt-fv's tests for the function:

| Exact solution | What it checks | Result |
|---|---|---|
| Decaying cosine, 10 to 80 layers | space, even and stretched layers | second order (stretched: 1.6 rising to 1.9) |
| The same, 10 to 80 steps | time, NumPy and JAX | first order, as backward Euler should be |
| Legendre mode with K ∝ z(H − z) | K that varies as in a boundary layer | second order |
| Half-space under a steady flux (Carslaw & Jaeger) | prescribed surface flux | 0.015% error at the finest |
| Half-space with a bulk flux (Carslaw & Jaeger) | implicit surface flux, and the flux returned | 0.015% |
| Snow on ice, sudden contact | a jump in conductivity | second order |
| Snow on ice, both faces held | implicit fluxes at both ends | flux to 10⁻⁹ |
| Step profile, K dt/Δz² up to 10⁸ | very long steps | no overshoot, no ringing |

Layer budgets close to 10⁻¹² of the flux, NumPy and JAX agree to 10⁻¹², and it matches climt's
`_diffuse_profile` to 3 × 10⁻¹³ K. On one thread, for 18,048 columns of 28 levels, one field takes
6.5 ms in NumPy, 3.4 ms in JAX and 17 ms in climt's numba kernel. The numba kernel also runs on
several threads, which I did not time.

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
   prototype, applying it changed humidity by only 0.1 g/kg. One limit is added (found while
   planning): entrainment never takes more vapour from a layer in a step than it holds. Without it,
   0.03% of random 50-level columns reached negative humidity at 900 s.
3. **Mixing** of s, q, u, v and every registered tracer with `column_diffusion`. Mixing s and q
   conserves moist static energy. The Fortran mixes θ, which lost 1.8% of a 200 W m⁻² sensible
   heat flux.
4. **Friction heat.** The kinetic energy that the momentum fluxes remove is returned as heat: at
   each interface between layers, −M (ū above − ū below), half to each layer; at the ground, all of
   the drag's −M ū to the lowest layer. M is the upward momentum flux and ū the mean of the old and
   new wind, which makes the sum exact. The winds are solved first and this heat enters the solve of
   s, so that it does not pile up in the lowest layer over a long step. `StableBoundaryLayer`
   returns no friction heat, so a switch turns it off for a comparison with Louis.

**Outside the convective layer, and wherever the surface is stable,** K is that of
`StableBoundaryLayer` (Louis, long tail). On the night side the scheme is then
`StableBoundaryLayer` plus friction heat, so Shijil's fix is kept by construction.

### 3. Cloud inside the layer

`cloud_buoyancy=False` (default) is the published scheme without its cloud-top term.
`cloud_buoyancy=True` is for the ocean planet. It takes the cloud fraction and the radiative
heating from the state. The cloud is the one SimCloud diagnoses; YSU carries no cloud water.

Condensation makes a moisture flux about five times more buoyant. At 285 K:

    clear:   w′θ_v′ ≈     w′θ′   + 180 K · w′q′
    cloudy:  w′θ_v′ ≈ 0.5 w′θ_l′ + 1000 K · w′q_t′

In cloud the coefficient of w′θ_l′ is
c_s = [1 − q_s + (1 + ε) q_s (1 + L/(R_v T))] / (1 + (L/c_p) ∂q_s/∂T), with θ_v = θ (1 + (1 + ε) q_s − q_t),
and that of w′q_t′ is c_s (L/c_p)(θ/T) − θ.

Three parts of YSU change, each written as a correction to the published value:

- **Depth:** the parcel lifted from the surface is saturated in proportion to the cloud fraction.
- **Eddy velocity:** YSU's w*³ = (g/θ_v) h (w′θ_v′)₀ gains δ = 2P, with P = ∫ (g/θ_v) [w′θ_v′ with
  cloud and radiation − w′θ_v′ without, at the same w_e] dz over the layer. YSU's own w*³ is 2/(1 − r)
  times the integral of its clear profile, r = 0.15. A w*³ larger by δ also entrains more clear air,
  which takes rδ/2 from that integral and is not in P: δ = 2/(1 − r) (P − rδ/2), so δ = 2P.
  (The factor was first given as 2/0.85, which left this out.) Radiation enters as a flux of θ, so
  the heating of T is multiplied by θ/T.
- **Entrainment and K:** they use that velocity. The entrainment flux is itself inside the
  integral, and enters it linearly, so w_e is solved for directly. K gains a part driven from the
  cloud top, κ (h − z)(z/h)² [8κ w*³_top (1 − z/h)]^(1/3), where w*³_top is the gain in w*³. This is
  the shape YSU's own cloud-top term has.

Three limits go with this:

- **The feedback of entrainment on itself.** With δ = gain − w_e × damping, where the damping is the part of the
  integral that w_e multiplies, and w_m³ = w*³ + 5 u*³ of the surface,

      w_e = F max(w_m³ + gain, 0) / max(1 + F × damping, ½),    F = 0.15 θ_v / (g h Δθ_v)

  with Δθ_v the jump of θ_v across the top. Dry air entrained into cloud evaporates it and sinks, which makes the
  damping negative. At 1 + F × damping = 0 it would entrain as much again without end. The floor of ½ lets the
  feedback at most double w_e.
- **The cap on w_e** stays the surface's own w_m, without the gain. The published scheme has the same cap.
- **The counter-gradient of momentum** keeps the surface's w*³ alone in its numerator. The velocity w_s it is divided
  by has w*³ + w*³_top. The term carries the surface's stress upwards, in eddies that start at the ground. With
  w*³_top in the numerator it could grow as 1/u*² in calm air. As it is, with the larger w_s, this gradient is never
  larger than without cloud.

With no cloud and no radiative heating all three corrections are zero and the result must equal the
published scheme bit for bit. This closure is mine and untuned. The prototype now has it in this
form: with no cloud it equals the published scheme exactly in 40,000 random columns, and the
published scheme written this way matches the Fortran to 10⁻¹² in the four convective June cases.

*Evidence.* On the DYCOMS-II stratocumulus case, which needs about 3.2 mm/s of entrainment, it
gives 3.12 on 25 m layers and 2.24 on 50 m, with the diagnosed cloud. That case cannot tell the size
of the closure: with the gain in w*³ halved it gives 3.05 on 25 m, doubled 3.29, and without it 1.84.
The size rests on the derivation, and on a test: in clear, dry air, radiation that warms the lowest
layer must raise w_e as much as the same sensible heat does.

*Deep cloud.* In a conditionally unstable troposphere the depth grows into the cloud. In a tropical
column (300 K, 6.2 K/km above 550 m, relative humidity 85%, cloud from 550 m to 10 km) h is 824,
1389, 3752 and 7954 m at a cover of 0, 0.3, 0.5 and 0.6. The threshold depends on the sounding:
in more stable or drier columns it is nearly full cover, or there is none. The lift is kept as it is
until this is measured in a column with Emanuel convection.

In an ocean column with sinking dry air (4 × 10⁻⁶ s⁻¹) and the same radiatively cooling cloud in
both, the inversion height in the prototype, which still had the factor 2/0.85, was:

| Layers | YSU ignoring the cloud's buoyancy | with cloudy buoyancy |
|---|---|---|
| 50 m | 595 m | 802 m |
| climt's 50 levels | 774 m | 792 m |
| climt's 25 levels | 604 m | 620 m |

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

### 6. The Fortran component

`YSUBoundaryLayerFortran(Stepper)` runs the original `ysuvdif.F90` from ccpp-physics through
`climt_fortran._ysu` and cffi, like climt's other Fortran. It takes and returns the same state,
surface-flux modes and diagnostics as `YSUBoundaryLayer`, so one can replace the other in a column,
under `CoupledSurface` or in the GFS core. It gets its own docs page, tests and conservation test.

The physics is the published scheme, unchanged. That makes it differ from the port in ways its
docstring must state:

| | `YSUBoundaryLayerFortran` | `YSUBoundaryLayer` |
|---|---|---|
| Heat mixed | θ: loses 0.3% of the sensible heat over the ocean, 1.8% at 200 W m⁻² | s: closes |
| Friction heat | not returned | returned |
| Stable mixing | YSU's own, 1/(1 + 5 Ri)²: **the night side can decouple** | Louis, long tail |
| Cloud | YSU's cloud-top term, `cloud_top_mixing=False` by default, water only | cloudy buoyancy |
| Surface fluxes in `'bulk'` mode | from the start of the step | implicit |
| `report_air_response` | refused | available |
| JAX | none; the JAX builders refuse it | yes |

- **Timestep:** the Fortran solves over twice the `dt` it is given, and uses `dt` for nothing else.
  The component passes half of climt's, so the solve covers one climt step.
- **Friction velocity:** u* is at least 0.01 m/s in both components, because the scheme divides by u*³ and a drag
  law can give no drag at all over a very stable surface. The drag itself does not change.
- **Drag:** the Fortran's drag on the lowest layer is ρ u*² |u₁| / wspd², and its wind speed `wspd` is otherwise only in
  the counter-gradient of momentum, as 1/wspd. The component passes the `wspd` that makes the drag ρ C_m |v|, that of
  `StableBoundaryLayer`, also where u* is at its floor. With `surface_fluxes=None` it passes 10⁸ m/s, which takes away
  both terms. u* is kept, so its turbulence goes on mixing the air; in `YSUBoundaryLayer` it does not.
- **Potential temperature** is relative to the surface pressure, not to 10⁵ Pa. The scheme gives the surface's heat to θ,
  and only with the surface pressure as reference is this, but for the loss in the table, the heat it was given. With `cloud_top_mixing=True` the
  reference must be 10⁵ Pa, which is compiled in, and the column gains about (p_s / 10⁵ Pa)^(R/c_p) times the heat it is given.
- **Fluxes between layers:** the Fortran returns only tendencies. The fluxes are the sum of
  mass × tendency from the top down. For heat, the value at the ground therefore differs from the
  surface flux by the loss in the table. A test pins that loss.
- **Source:** the cloud-top switch, a compile-time constant, becomes an argument. Nothing else
  changes. The file is Apache-2.0 and climt is BSD-3-Clause, so its licence and a note of the change
  go with it.
- **Parity:** for the tests, the port's internal function (not the component) accepts θ as the mixed
  quantity and YSU's own stable K. The prototype matched the Fortran this way, to 3 × 10⁻¹¹ or
  better, in all five June cases with the cloud-top switch on and off.

### 7. Where else climt could use the column solve

I checked every tridiagonal solve in climt. "Same" means the component's own system, solved by
`column_diffusion`, gives the same answer to round-off.

| Component | Now | Could it use it? | Results |
|---|---|---|---|
| `StableBoundaryLayer`, `SimpleBoundaryLayer` | shared `_diffuse_profile`, with a JAX twin for the first | yes | same (3 × 10⁻¹³ K) |
| `SimplePhysics` | its own matrix | yes | same (3 × 10⁻¹⁶, relative) |
| `SecondBEST` soil | its own matrix, linearised surface flux | yes | same (10⁻¹³ K and W m⁻²) |
| `SeaIce`, `LandIce` | `solve_column`, with a JAX twin for land ice | yes, **with the most to gain** | change, see below |
| `ThicknessDistributionSeaIce` | ice has no layers; it diffuses in thickness | yes by its equations, not run; little gain | – |
| `CodronOcean` | explicit horizontal diffusion with coasts | no: two-dimensional | – |
| Spline and monthly-SST interpolation | tridiagonal, but not diffusion | no | – |

**Ice.** `solve_column` is Crank–Nicolson with end nodes that hold no heat. I ran it by itself, with
the melting rule of `SeaIce` and `LandIce` but not the components, against `column_diffusion`:

- *Budget:* in one step it misses up to 9.5 W m⁻² under a daily cycle of 100 W m⁻², because
  half of each step's flux is the previous step's. The error cancels over the following steps (below
  0.001 W m⁻² in the mean over days 11 to 20, with and without a melting skin), so I found no
  long-term leak.
  `column_diffusion` closes every step to 10⁻⁹. Today's conservation tests for ice run with zero
  forcing for this reason.
- *Skin temperature:* the skin sits a whole layer Δz from the first cell instead of half a layer, so
  it is wrong by F Δz/(2k). After a day of 50 W m⁻² into ice, with 0.1 m layers, the exact answer is
  8.05 K, climt gives 9.21 K and the half-layer skin gives 8.09 K. With 0.3 m layers climt gives 11.91 K.
  This comes from the layout of the nodes. Changing the solver alone would not mend it.
- *Ringing:* small. A thin snowpack cooled suddenly warms by up to 0.05 K, where it should only cool.

**What it would take.** climt-fv becomes a required dependency of climt, and it is not on PyPI yet.
The kernels are written per column for numba and would become one NumPy/JAX source each, which would
also give SeaIce, the soil, `SimplePhysics` and `SimpleBoundaryLayer` JAX versions of this step.

**Proposed order, each its own change after YSU:** the soil and the boundary layers first, because
no result moves. Ice last, because its results do, so it needs its own measurement on Earth.

## Tests

- **Column solve:** the exact solutions of section 1, in climt-fv.
- **Parity:** port against Fortran in the five June cases with the cloud-top term off, to 10⁻¹⁰;
  NumPy against JAX to 10⁻¹².
- **Budgets:** heat with friction, vapour, momentum and a tracer close to round-off at 90 s and
  900 s; the returned fluxes reproduce the new state; the climt-fv `Sources` column.
- **Reduction:** with friction heat off, a stable column equals `StableBoundaryLayer`;
  `cloud_buoyancy` with neutral inputs equals the published scheme bit for bit.
- **Night side:** a column cooled from below in light wind for 50 days keeps its surface
  temperature within 0.1 K of `StableBoundaryLayer`, with friction heat off.
- **Other condensibles:** methane in nitrogen, and water in hydrogen, where vapour is heavy.
- **Fortran component:** the June fixtures through the component itself, its heat loss pinned, and a
  run in the GFS core.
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
2. `YSUBoundaryLayerFortran` and its fixtures.
3. The published scheme, with its fluxes, budgets and JAX.
4. Cloudy buoyancy.
5. The column experiment with Emanuel, then the hand-over of the GCM runs.
6. Separately, if Joy wants it: the other components of section 7.

## Calls I made, for Joy to check

1. **climt-fv's gate.** The rule of 13 December keeps climt-fv out of climt until its validation
   against published results passes. That validation is of horizontal transport. Joy asked for the
   diffusion to be validated, and I take the exact solutions of section 1 as its gate.
2. **No numba version.** One NumPy/JAX source, with the Fortran as the reference. climt's
   `AGENTS.md` makes the numba kernel the reference and names one shared tridiagonal solver, so it
   gets a sentence for this exception.
3. **Names.** The port is `YSUBoundaryLayer` and the Fortran `YSUBoundaryLayerFortran`. For Emanuel
   climt does the reverse (`EmanuelConvection` is the Fortran), but here the port is the one meant
   for the planets.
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
