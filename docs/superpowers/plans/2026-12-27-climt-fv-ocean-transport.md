# climt-fv transports the Codron ocean's heat: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `CodronOcean` returns the mass fluxes of its currents and its diffusivity, and climt-fv moves the heat with them, with no result moved beyond round-off.

**Architecture:** climt-fv gets one operator for tracers in stacked layers of fixed mass, and one for horizontal diffusion, both taking fluxes or conductances on faces. Coasts are faces where these are zero. climt keeps the physics (Ekman, Sverdrup and Gent-McWilliams mass fluxes, convective mixing, the freezing floor) in one NumPy/JAX source, and its JAX twin goes.

**Tech Stack:** NumPy, JAX (optional), climt-fv, pytest.

**Spec:** Joy's decision of 27 December that climt's numerics belong to climt-fv; `2026-12-27-climt-fv-column-numerics.md`, which leaves this to a plan of its own. **Status:** approved by Joy on 28 December 2026.

## Coasts are simpler than expected

The ocean's schemes are upstream along longitude and in the vertical, and centred along latitude. Each takes its face value from the two cells beside the face. If the face is open, both are sea; if it is closed, its flux is zero and the value does not matter. So climt-fv needs no notion of a coast here, only fluxes that are zero there. A scheme with a wider stencil would need one (its count of open cells would have to vary over the map), so the operator refuses such schemes for now.

## Measured before planning

A prototype against the present kernels, 27 December, on Gaussian grids with a random 30 % of the cells land, one thread, on a busy machine:

| | 64 × 128 | 128 × 256 |
|---|---|---|
| largest relative difference: transport, diffusion | 9e-17, 1e-16 | 1e-16, 3e-16 |
| heat lost by the transport, relative | 1e-16 | below 1e-16 |
| transport and mass fluxes: today → new, NumPy | 0.39 → 0.41 ms | 1.26 → 1.80 ms |
| diffusion: today → new, NumPy | 0.08 → 0.05 ms | 0.22 → 0.15 ms |
| diffusion, numba | 0.07 ms | 0.31 ms |
| transport without the mass fluxes: NumPy, numba | 0.22, 0.08 ms | 1.12, 0.32 ms |

The new transport times add the 0.19 and 0.68 ms that climt's mass fluxes take. A whole ocean step of one hour takes 0.67 and 2.17 ms today.

**No numba here, at first.** For the diffusion it is no faster. For the transport it would save 0.14 ms per hour of ocean at 64 × 128, about 3 ms per model day. If the timing in Task 1 on a quiet machine shows more than a tenth lost over the whole ocean step, add a numba version of the transport alone, in climt-fv.

`LatLonGrid` gives the areas and face lengths of climt's `OceanGrid` to 5e-15. It lacks the distances between cell centres.

## Global Constraints

- Those of the column plan: branches, review, `PYTHONPATH`, at most five processes, never `tests/test_hd209458b_reproduction.py`.
- The column plan is merged into `post-v1` (climt pull request 277), so this can start. It needs a climt-fv release of its own, 0.5.0. climt's part goes to `post-v1` only, never to `develop` before v1.
- Same results to round-off (`rtol=1e-12`, `atol=1e-12 * max|field|`), on NumPy and JAX. No cached output changes.
- climt-fv's convention for faces along longitude: face `i` lies between cells `i - 1` and `i`. The ocean's `open_z` has face `i` between `i` and `i + 1`, so climt changes to climt-fv's.

## Review Focus

1. Land cells holding NaN: nothing leaks into the sea (Task 2).
2. A strait one cell wide, and a sea cell with no open face: heat is kept, and the lone cell does not change (Task 1).
3. Wind and Gent-McWilliams flows that oppose each other in the vertical: the upstream side is that of the total, for both shares (Task 1).
4. Rows from north to south: the same ocean as from south to north (Task 2).
5. A grid of one cell: both operators return zero (Task 1). `CodronOcean` in one column still needs its transports switched off explicitly.

---

### Task 1: Layered transport and horizontal diffusion in climt-fv

**Files (climt-fv):**
- Create: `climt_fv/layers.py`, `tests/test_layers.py`
- Modify: `climt_fv/grids/latlon.py`, `climt_fv/__init__.py`, `AGENTS.md` ("One of each"), `HISTORY.rst`

**Interfaces, produced:**

```python
class LayeredTransport(NamedTuple):
    inflow: Any   # (process, layer, nlat, nlon): net inflow of q times mass per second into each cell
    upward: Any   # (process, layer - 1, nlat, nlon), kg s-1 through the face below each layer but the last

def layered_transport(q, flux_x, flux_y, *, scheme_x="upwind1", scheme_y="centred2") -> LayeredTransport
def horizontal_diffusion(q, conductance_x, conductance_y) -> inflow      # shape of q
def max_stable_dt(storage, conductance_x, conductance_y) -> float        # inf without an open face
```

- `q` is `(layer, nlat, nlon)`, layer 0 on top. `flux_x` is `(process, layer, nlat, nlon)` and `flux_y` `(process, layer, nlat + 1, nlon)`, kg s-1 through the whole face, in index direction, zero on closed faces and at the poles.
- Layers keep their mass, so the vertical flux follows from continuity, summed from the top. **The fluxes of each process must cancel over the layers of a column.** The docstring says so, and NumPy input that breaks it by more than 1e-10 of the largest flux raises `ValueError`.
- The face value is chosen once, by the flux summed over processes, so the shares of the processes add up to the transport by the total. The vertical is upstream; where the total is not upward, the upper layer's value is taken.
- Schemes other than `"upwind1"` and `"centred2"` raise `ValueError`, which says that wider stencils need coasts.
- `conductance` is diffusivity × face length / distance, times whatever `storage` has beyond area. The tendency is `inflow / storage`. `max_stable_dt` is the smallest storage over the sum of a cell's four conductances.
- `LatLonGrid.spacing_x`, `(nlat, 1)`, and `spacing_y`, `(nlat + 1, 1)`: metres between cell centres, and at a pole from the last row to the pole.

- [ ] **Step 1: Save a golden fixture** `tests/golden/layers.npz` from climt's `transport_tendencies` and `diffusion_tendencies` at `origin/post-v1`: 16 × 32 Gaussian grid, 30 % land, both processes, fluxes already multiplied by face length and moved to climt-fv's convention.
- [ ] **Step 2: Write the failing tests:** golden on NumPy and JAX (`rtol=1e-12`); a uniform `q` gives no inflow; the inflow summed over the globe is zero to 1e-14 of its largest term; two processes add up to one with their sum; opposing vertical flows (Review Focus 3); the strait and the lone cell; one cell; fluxes that do not cancel are refused; a step of `max_stable_dt` keeps a random `q >= 0` positive.
- [ ] **Step 3: Write the operators** with `flux.upwind_value` and `flux.flux_divergence`.
- [ ] **Step 4: Time them** against the table above, on a quiet machine. Run the fast suite and flake8, commit, open the pull request.

---

### Task 2: `CodronOcean` uses them

**Files (climt):**
- Modify: `climt/_components/codron_ocean/{kernels,geometry,component,offline}.py`, `scripts/experiments/ocean_ladder_start_state.py`, the tests that import `kernels_jax`, `docs/user-guide/codron_ocean.qmd`, `HISTORY.rst`
- Delete: `climt/_components/codron_ocean/kernels_jax.py`

**Interfaces:** `ocean_step(ts, td, forcing, grid, params, dt)` keeps its arguments, results and diagnostics, and takes NumPy or JAX arrays. `mass_fluxes(ts, td, tau_x, tau_y, grid, params) -> (flux_x, flux_y)` returns both processes and both layers, the deep layer's the negative of the mixed layer's.

- [ ] **Step 1: Save the outputs** of `ocean_step` and `ocean_step_jax` for one day on 64 × 128 with land, every switch on and each one off, and those of `deep_steady_state` in its test's case.
- [ ] **Step 2: Geometry.** `build_ocean_grid` takes area, lengths and distances from `LatLonGrid`; Coriolis parameters, masks and the row order stay climt's. Test: rows from the north and from the south give the same ocean.
- [ ] **Step 3: One source.** The closures (`wind_mass_fluxes`, `gm_mass_flux`, `convective_adjustment`) and the step are written once over `xp`; `_horizontal`, `transport_tendencies`, `diffusion_tendencies`, `max_stable_substep` and the face-value functions go. The sub-steps are a Python loop on NumPy and `lax.fori_loop` on JAX. The jitted entry keeps its split into static switches and traced numbers. Keep the order of the updates: Ekman, Gent-McWilliams, diffusion.
- [ ] **Step 4: Offline tools.** `offline.py` calls the same functions, and keeps its derivatives.
- [ ] **Step 5: Compare** with Step 1's file: within the global bound. The NumPy and JAX results can no longer check each other's formulas, so the saved case stays as a golden test in `tests/`.
- [ ] **Step 6: Time** a day of ocean at 64 × 128 and 128 × 256, NumPy and JAX, before and after, and the time to compile the JAX step.
- [ ] **Step 7: Run** the `codron_ocean`, coupled-surface, surfaces, column and GCM JAX tests in parallel processes. Commit.

---

### Task 3: The exemption ends

- [ ] Remove the two `codron_ocean` entries from `EXEMPT` in `tests/test_numerics_live_in_climt_fv.py`, run it and the full suite, and compare with `origin/post-v1`. Commit.

---

## What stays in climt, and why

- **The mass fluxes:** they are the model's physics (Codron 2012).
- **Convective mixing, the freezing floor, the order of the processes within a sub-step:** they say what the ocean does, not how a derivative is taken.

## Not in this plan

A higher-order or monotone scheme for the ocean. It would change results, and needs coasts in climt-fv's stencils.
