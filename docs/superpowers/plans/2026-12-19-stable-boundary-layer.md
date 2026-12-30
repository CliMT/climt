# StableBoundaryLayer (Louis 1979, Shijil Amin) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A core climt component `climt.StableBoundaryLayer`: Shijil Amin's Louis (1979) boundary layer, with the improvements agreed with Joy on 19 Dec 2026, a drop-in alternative to `SimpleBoundaryLayer` that keeps the surface coupled to the atmosphere under strong stability (TRAPPIST-1e's night side).

**Architecture:** Same interface as `SimpleBoundaryLayer` (same inputs, outputs, `surface_fluxes` modes `'bulk'`/`'external'`/`None`, `diffuse` option, flux and stress diagnostics), and it reuses its implicit solver `_diffuse_profile`. The physics is Louis (1979): one stability function F(Ri) for the surface exchange (bulk Ri) and for the diffusivity at every interface (layer Ri), with no boundary-layer top. Pure functions in `stability.py`, the column kernel and class in `component.py`.

**Tech Stack:** NumPy, `climt._core.backend.jit_compile` (numba when present, plain Python otherwise), sympl.

**Spec:** this conversation's agreed list, recorded in `scripts/experiments/stable_boundary_layer/README.md` (Shijil's code, thesis Sect. 2.2, the code/paper differences) and summarised below. Louis (1979) equation numbers are cited.

## Physics (decided)

All heights from the hypsometric equation, as in `SimpleBoundaryLayer`. θv uses the active condensible: `eps_v = Rv/Rd − 1` (`get_condensible_constants().RV`), not 0.608.

- Effective wind and shear, in quadrature (smooth; replaces Shijil's 5 m/s floors):
  `U_eff = sqrt(U² + w_g²)`, `S_eff = sqrt((Δv/Δz)² + S_min²)`.
- Surface: `a² = k² / ln²(z₁/z₀)` (Louis 13), `Ri_B = g z₁ (θv₁ − θv_s) / (θv_s U_eff²)` (11).
- Interfaces: `Ri = g Δz (θv_{i+1} − θv_i) / (θ̄v (S_eff Δz)²)` (23), with
  `l = k z / (1 + k z / λ)` (22), `K = l² S_eff F(Ri)` (21).
- Unstable (Ri < 0): `F = 1 − b Ri / (1 + c √|Ri|)` (14), with
  surface `c = C* a² b √(z₁/z₀)` (20) and interior
  `c = C* l² b [((z + Δz)/z)^(1/3) − 1]^(3/2) / (z^(1/2) Δz^(3/2))` (24, units typo corrected).
  `C* = 7.4` for momentum, `5.3` for heat and moisture.
- Stable (Ri ≥ 0): `stable_function='long_tail'` (default)
  `F = 1 / (1 + 2 b′ Ri / √(1 + Ri))`; `'louis1979'` `F = 1 / (1 + b′ Ri)²` (15).
  `b′ = b/2`, `b = 9.4` (F and dF/dRi continuous at 0).
- Exchange coefficients: momentum `C_m = a² F_m`; heat and moisture `C_h = a² F_h / R`, `R = 0.74` (12b). Diffusivity `K_m` for winds, `K_h` for heat and humidity.
- No Ri clamps, no flux caps, no zeroing of small K. Coefficients from the state at the start of the step; surface exchange implicit through `_diffuse_profile` (as in `SimpleBoundaryLayer`).

Constructor (algorithmic constants; physical constants from sympl's registry):
`StableBoundaryLayer(surface_fluxes='bulk', roughness_length=3.21e-5, reference_pressure=1e5, stability_constant=9.4, louis_c_star_momentum=7.4, louis_c_star_heat=5.3, neutral_drag_ratio=0.74, asymptotic_mixing_length=100.0, gustiness=1.0, minimum_shear=1e-3, stable_function='long_tail', diffuse='dry_static_energy')`.
Defaults of `gustiness` and `minimum_shear` are revisited in Task 3 and the chosen values documented.

## Global Constraints

- Branch `feature/stable-boundary-layer`, worktree `.worktrees/stable-boundary-layer`, based on `refactor/condensible-sympl`. Nothing is pushed.
- Environment `conda run -n climt-dev`, `PYTHONPATH=$PWD`. Never run `tests/test_hd209458b_reproduction.py`.
- `SimpleBoundaryLayer`'s numbers do not change.
- Credit: Shijil Amin (MS thesis, IISER Pune, 2025) in the class docstring, the user guide, `AUTHORS.rst` and `HISTORY.rst`.
- Experiment scripts in `scripts/experiments/stable_boundary_layer/`, figures to `debug_data/stable_boundary_layer/` at the repo root.

## Review Focus

- **Calm air (U = 0, zero shear):** finite, non-NaN coefficients and fluxes (gustiness and minimum shear). Test in Task 1 and Task 2.
- **Very strong inversion (Ri_B ≫ 10):** with the long tail, the downward sensible flux keeps growing with the inversion. Test in Task 1.
- **A dry adiabat:** diffusing dry static energy leaves it unchanged. Test in Task 2.
- **Titan (methane condensible):** θv uses methane's Rv; runs without NaN under the Titan profile. Test in Task 2.
- **Night-side step-to-step oscillation** of the lowest-level temperature with lagged coefficients. Checked in Task 3.

---

### Task 1: Stability functions and exchange coefficients

**Files:**
- Create: `climt/_components/stable_boundary_layer/__init__.py`, `climt/_components/stable_boundary_layer/stability.py`
- Test: `tests/test_stable_boundary_layer.py`

**Interfaces:**
- Produces (all `@jit_compile`, scalars in and out):
  `stability_function(Ri, c, b, long_tail) -> F`;
  `surface_c(a2, z, z0, b, c_star) -> c`;
  `interior_c(l, z, dz, b, c_star) -> c`;
  `mixing_length(z, k, lam) -> l`.

- [ ] **Step 1: Write the failing tests**
  - `test_F_is_one_at_neutral`: F(0) == 1 for both tails.
  - `test_F_slope_is_continuous_at_zero`: one-sided finite-difference slopes at ±1e-6 agree to 1e-3 (both tails; slope −2b′ = −b on the stable side, −b on the unstable side as c√|Ri| → 0).
  - `test_louis1979_tail_matches_eq_15`: F(Ri=1) == 1/(1+4.7)².
  - `test_long_tail_flux_grows_with_inversion`: with Ri = g z Δθ/(θ U²), z = 100, U = 5, θ = 250, z0 = 0.1, the product F(Ri)·Δθ increases monotonically for Δθ in 1…80 K; for `louis1979` it decreases past Δθ ≈ 1.4 K.
  - `test_free_convection_limit`: for Ri → −∞, F·U stays finite (F ∝ √|Ri|).
  - `test_interior_c_uses_corrected_eq_24`: `interior_c(l=80.0, z=1000.0, dz=500.0, b=9.4, c_star=7.4)` ≈ 0.0693 (rtol 1e-2), not ≈ 34 (the misprint).
- [ ] **Step 2: Run, expect import failure.** `conda run -n climt-dev python -m pytest -q tests/test_stable_boundary_layer.py`
- [ ] **Step 3: Implement `stability.py`** as specified under Physics.
- [ ] **Step 4: Run, expect PASS.**
- [ ] **Step 5: Commit** `feat(stable-bl): Louis (1979) stability functions with a long stable tail`.

### Task 2: The component

**Files:**
- Create: `climt/_components/stable_boundary_layer/component.py`
- Modify: `climt/_components/__init__.py`, `climt/__init__.py` (export `StableBoundaryLayer` beside `SimpleBoundaryLayer`)
- Test: `tests/test_stable_boundary_layer.py`

**Interfaces:**
- Consumes: Task 1's functions; `_diffuse_profile` from `climt._components.simple_boundary_layer.component`.
- Produces: `climt.StableBoundaryLayer(**constructor above)`, a `sympl.Stepper` with `SimpleBoundaryLayer`'s input, output and diagnostic properties, except no `boundary_layer_height`.

- [ ] **Step 1: Write the failing tests** (mirroring `tests/test_simple_boundary_layer.py`'s helpers):
  - mode handling: invalid `surface_fluxes`, `stable_function` or `diffuse` raise `ValueError`; bulk mode diagnoses the two surface fluxes; external mode requires them as inputs.
  - budgets: bulk-mode column enthalpy and water change equal the diagnosed fluxes × dt (rtol 1e-10); `None` mode conserves enthalpy, water and both momentum components; external mode applies prescribed fluxes exactly; bulk momentum budget closes against the stress diagnostic.
  - physics: warms and moistens over a warm wet surface; over a surface 20 K colder than the air (U = 5 m/s) the sensible flux is downward and larger in magnitude than with `stable_function='louis1979'`; a dry adiabat is left unchanged with `diffuse='dry_static_energy'`; calm air (all winds 0) gives finite outputs.
  - multi-column: a 4×3 grid gives per-column results equal to running each column alone.
  - Titan: under the Titan profile (as `tests/test_condensible_components.py` activates it), one step runs and returns finite fields.
- [ ] **Step 2: Run, expect failure.**
- [ ] **Step 3: Implement `_stable_boundary_layer_kernel` and `StableBoundaryLayer`** following `SimpleBoundaryLayer`'s kernel layout (per-column loop, heights, θv, DSE option, `flux_mode`), with the Physics above; `float(timestep.total_seconds())` as there.
- [ ] **Step 4: Run, expect PASS; also `tests/test_simple_boundary_layer.py` unchanged and passing.**
- [ ] **Step 5: Commit** `feat(stable-bl): StableBoundaryLayer component`.

### Task 3: TRAPPIST-1e night-side column

**Files:**
- Create: `scripts/experiments/stable_boundary_layer/night_side_column.py`

A 1×1-grid column from real components: `CorkLongwaveRadiation` with the `trappist1e_hab1_lw` table, no shortwave, the boundary layer, `CodronOcean` (transports off, 1 m slab, `minimum_temperature=150`) stepped by `CoupledSurface([Surface(slab, where="sea", fluxes="state")])`, and a Newtonian relaxation of T above 700 hPa toward 250 K (5-day timescale) that stands for heat carried from the day side. Wind held at a chosen value at all levels each step. Run to equilibrium for: `SimpleBoundaryLayer('bulk')`, `StableBoundaryLayer` long tail, `louis1979` tail, and long tail with b′ = 0.5 (`stability_constant=1.0`, Shijil's surface value), at 2 and 5 m/s.

- [ ] **Step 1: Run**; record equilibrium surface temperature, sensible flux, lowest-level inversion, and check the flux against the ceiling ρ c_p (a²/R) U³ θ/(4 g z b′) for `louis1979`.
- [ ] **Step 2: Check for 2Δt oscillation** of the lowest-level temperature in the last day. If present, add an over-implicit coefficient (Kalnay and Kanamitsu 1988) as a constructor parameter, with a test, before continuing.
- [ ] **Step 3: Choose `gustiness` and `minimum_shear` defaults** from the runs (free-troposphere K between 0.1 and 1 m² s⁻¹ with 500 m layers); update the constructor and tests.
- [ ] **Step 4: Commit** the script and a results note appended to the README; figure to `debug_data/stable_boundary_layer/`.

### Task 4: Documentation and credit

**Files:**
- Create: `docs/user-guide/stable_boundary_layer.qmd` (mirroring `simple_boundary_layer.qmd`: physics with Louis equation numbers, the eq. 24 typo, the long tail and why, parameters, when to use it, credit)
- Modify: `HISTORY.rst` (Added), `AUTHORS.rst` (Shijil Amin), the user-guide index that lists `simple_boundary_layer.qmd`, `scripts/experiments/stable_boundary_layer/README.md` (status: now a component)

- [ ] **Step 1: Write the pages; run** `conda run -n climt-dev python -m pytest -q tests/test_stable_boundary_layer.py tests/test_simple_boundary_layer.py` once more.
- [ ] **Step 2: Commit** `docs(stable-bl): user guide, history, authors`.
