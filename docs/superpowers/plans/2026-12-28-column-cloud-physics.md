# Cloud and rain in column models: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** a `Stepper`, `BulkMicrophysics`, that carries cloud water and rain, lets the rain fall and evaporate, and closes the column's budgets of heat and water to round-off, for the condensible of the loaded planet.

**Architecture:** The physics exists: `condensing_mass` and `rain_rates` in `climt/_core/cloud_physics.py`. climt-fv gets one new operator, an implicit fall of rain through a column that takes the physics as a function. The component joins the two, in one source for NumPy and JAX.

**Tech Stack:** NumPy, JAX (optional), climt-fv, pytest.

**Spec:** CliMT/climt#266; `docs/superpowers/plans/2026-12-26-cloud-physics-for-climt-fv.md`; `docs/user-guide/cloud_physics.qmd`. **Status:** Joy asked on 29 December for a comparison with published schemes before any code; it is below. Approved by Joy on 29 December, liquid only; to be built after the ocean transport. Earth's ice clouds come from a port of ECMWF's scheme, CliMT/climt#284, without GT4Py.

## The idea

A layer of mass M = Δp/g (kg m⁻²) holds vapour, cloud and rain as fractions q, q_c, q_r of M. In a step:

1. **Condense.** Vapour above saturation becomes cloud; below saturation, cloud evaporates until the air is saturated or the cloud is gone.
2. **Rain,** from the top layer down. Each layer receives the rain that fell out of the one above. Cloud turns into rain, rain evaporates, and the rest falls on.

A drop crosses many layers in one step: at 7 m/s, 42 layers of 100 m in 10 minutes. So the fall is implicit. With A the rain in the layer at the start plus what falls in, S what forms and E what evaporates (all kg m⁻² per step), the rain r that stays solves

    r + (Δt/Δz) V(r/Δz) r = A + S − E,    V(c) = a cᵇ,

and the rest leaves through the bottom. In words: the outflow is that of the rain which is there at the end of the step. The left side is convex and grows with r, so Newton's method from r = A + S − E comes down to the solution without passing it. No step length makes r negative.

S and E depend on r, so each layer is passed twice: r without them, then S and E, then r again. Both are limited so that they cannot overshoot: S = q_c M k/(1 + k) with k = Δt·rate/cloud, and E = E_sat e/(E_sat + e) with e = Δt·rate and E_sat what would saturate the layer.

## Compared with published schemes

Survey of 29 December. Read in full text or in the code: RegCM4.5 (Nogherotto et al. 2016), ICON (Bolt and Omanovic 2026), the rain-shaft tests for E3SM (Dong et al. 2026), ECMWF's `cloudsc.F90`, GFDL's `gfdl_cld_mp.F90`, `kessler.F90` of CAM, the documentation of `CloudMicrophysics.jl`. The other names below are known from abstracts or from papers that cite them. A second search with a local model was stopped for lack of memory, so papers may be missing.

| Piece | Published | Here |
|---|---|---|
| Fall over many layers | ECMWF (since 2006), RegCM and GFDL (its default): backward Euler, upstream, layer by layer from the top. ICON: half implicit. RegCM's paper calls it stable at any step and highly diffusive for fast species. ICON's paper finds some diffusion necessary: one fall speed for all drops otherwise makes shocks that a real spectrum does not have | The same, but V is that of the rain at the end of the step. ECMWF's code has a constant V for rain, GFDL's that of the start |
| Cloud to rain | A rate of 1e-3 1/s above a threshold: 1 g/kg (Klemp and Wilhelmson 1978, CAM's Kessler), 0.5 g/kg (CliMA), 0.5 g/m3 (RegCM's option). Others have a smooth threshold (Sundqvist) or none but the number of droplets (Khairoutdinov and Kogan 2000, ECMWF's present choice) | Klemp and Wilhelmson's |
| Evaporation | Fitted to Earth (Kessler; Klemp and Wilhelmson), or a sum over the spectrum | A sum over the spectrum, for any planet |
| Heat | RegCM, after ECMWF: T - (L/c_p) liquid is conserved, with constant L and c_p. GFDL: rain carries heat | That of RegCM |
| Other planets | Condensate falls out in the step it forms, or above a threshold, and evaporates on the way (LMD's model for exoplanets and for Uranus and Neptune). TitanMPAS keeps no cloud. TRAMS has size bins | Rain stays in the air between steps |

**Measured,** 10 mm/h as in the table below, kg m-2:

- *Evaporation* agrees within 4 % with the textbook sum over a Marshall-Palmer spectrum, from 0.01 to 3 g of rain per m3. Klemp and Wilhelmson's fit gives 1.65 to 1.7 times as much.
- *Which piece matters.* Earth, 2 h, 60 s steps, 9.46 at the ground: threshold 0.25 g/kg +2 %; Khairoutdinov and Kogan or Sundqvist -2 %; half the sweeping up -10 %; half the evaporation +17 %, twice -14 %. Once it rains, rain sweeps up the cloud, and the threshold only sets when the first rain falls. So the guess matters less than feared, on Titan too: cloud after 12 h is 3.05 at 1 g/kg and 2.35 at 0.1 g/kg.
- *Carrying the rain* matters most where drops fall for hours. If it falls out within the step, as in `SundqvistCondensation`, 11.3 instead of 9.5 reach the ground on Earth, and 38 instead of 9 on Titan in 24 h (600 s steps).
- *V at the end of the step* is worth its Newton steps: on Earth at 600 s the rain at the ground is 4 % too high, with V from the start of the step 15 %.

**What follows**

- Nothing in the method is untested, and none of the published codes that were read does it for a condensible of choice. This component is for that: any planet's liquid, rain that takes many steps to fall, and derivatives with JAX.
- For Earth's clouds with ice the work is done. ECMWF's scheme exists in Python as sympl components (`stubbiali/gt4py-dwarf-p-cloudsc`, Apache 2.0; Ubbiali et al. 2025, GMD 18, 529), and in Fortran, C and other Python forms (`ecmwf-ifs/dwarf-p-cloudsc`). It is for water only. Joy decided on 29 December: climt does not use GT4Py, but ports the scheme (CliMT/climt#284).

## Decisions, approved by Joy on 29 December

1. **Which heat budget closes.** Proposed: climt's own, Σ M (c_pd T + L_v q), as in `HuangCondensation` and the boundary layers. Then the column's heat changes only by what radiation and the surface put in. climt-fv's box keeps the complete enthalpy, with the heat capacities of vapour and liquid, and the rain takes its heat along. In climt that would disagree with every other component. The price: the condensed amount differs from the complete one by 1.4 % in the median for water and 2 % for methane, and in 5 % of 5000 random layers (30 to 130 % humidity, 220 to 310 K and 75 to 95 K) by more than 9 % and 16 %.
2. **Liquid only, for now.** Saturation is over liquid at any temperature. Against the curve of climt's other schemes, which goes over to ice between 268 and 233 K, the air can hold 12 % more vapour at 250 K and 53 % more at 230 K. So on Earth this first version is for warm cloud and for comparison with climt-fv's box, not for a whole troposphere. On Titan nothing is lost by it. Ice for any condensible is CliMT/climt#267; for Earth, ECMWF's scheme is ported (CliMT/climt#284).
3. **A layer is all cloud or none.** That suits thin layers and small areas. A GCM cell needs a cloud fraction, as in `SundqvistCondensation`. Nothing here replaces that component or becomes a default.
4. **The name** `BulkMicrophysics`: the usual word for schemes that carry the mass of cloud and rain but not the sizes of drops.

## Measured before planning

A NumPy prototype, 28 December, one column. Vapour is supplied at a fixed rate between 0.4 and 0.7 of the surface pressure, over a layer kept near 60 % humidity. Sums in kg m⁻²:

| | Step | At the ground | Evaporated |
|---|---|---|---|
| Earth, 10 mm/h, 2 h, 30 layers | 20 s | 9.45 | 6.17 |
| | 600 s | 9.80 | 5.96 |
| | 1800 s | 10.66 | 5.44 |
| Earth, 10 mm/h, 2 h, 60 layers | 30 s | 9.32 | 6.15 |
| | 600 s | 9.70 | 5.96 |
| Titan, 10 mm/h, 12 h, 30 layers | 30 s | 0.00 | 104.8 |
| | 600 s | 3.56 | 100.4 |
| | 1800 s | 9.97 | 92.7 |

- **Budgets:** heat and water close to 3 × 10⁻¹⁶ of the column's content in every step. No content fell below 0.
- **Steps:** at 600 s the evaporation is 3 to 4 % low, at 1800 s 12 %. Part of it is the prototype's own forcing, which is split from the step.
- **First rain comes early.** An implicit fall spreads the front of the rain. On Titan, where rain falls for hours, 3 % of it reaches the ground too soon at 600 s and 9 % at 1800 s.
- **Two passes are needed, four are not** (Earth, 1 mm/h, 300 s; ground 0.48 at 5 s): one pass 0.19, two 0.43, four 0.41.
- **Newton steps:** four reach round-off if the slope comes from the saturation curve itself. `condensing_mass` takes it from the latent heat, which under climt's budget leaves 1 × 10⁻¹³ of M after seven.
- **Titan keeps much more cloud.** The threshold for merging, 1 g per kg of air, is a guess off Earth. Titan's air weighs ten times as much per area, so between 0.4 and 0.7 of the surface pressure 30 kg m⁻² of cloud form before the first rain, against 3 on Earth. This follows from `RainParams`, not from this plan.
- **Cost:** 30 × 2048 cells take 0.55 s a step in the unoptimised prototype and 0.017 s with `HuangCondensation` (numba). Good for columns; a GCM should use the JAX path.

## Global Constraints

- `AGENTS.md` of both repositories. climt's part goes to `post-v1` only; climt-fv's to its `main`, through a pull request. Merging into `post-v1` waits for Joy.
- At most five processes; never `tests/test_hd209458b_reproduction.py`.
- No second formula for saturation, fall speed or evaporation. No operator for the fall in climt.
- Results of existing components and of `box_cloud` do not move beyond round-off (`rtol=1e-12`).
- `import climt` loads neither JAX nor climt-fv's box. Level 0 is at the ground.
- Names: `cloud_liquid_water_mixing_ratio` exists. Rain gets the CF name `mass_fraction_of_liquid_precipitation_in_air`, kg/kg, default 0.

## Review Focus

1. Cloud or rain slightly below 0, as transport leaves it: it counts as none, stays as it is, and the budgets close (Tasks 2, 3).
2. A layer with no vapour, and air so warm that e_s exceeds p: finite results, nothing below 0 (Tasks 1, 3).
3. A step of an hour, and one of a second: budgets close, no layer is supersaturated at the end (Task 3).
4. Cloud and rain that are not registered as tracers with `sympl.register_tracer`: the component works, but no other component moves them. The docs page says so and shows how to register them before the boundary layer is built; one built earlier raises, as today (Task 4).
5. A second planet loaded after the component was built: it keeps the first one's constants (Task 3).

---

### Task 1: Condensation from the curve's own slope, and how much rain a layer can take up

**Files (climt):** Modify `climt/_core/cloud_physics.py`, `tests/test_cloud_physics.py`, `tests/test_cloud_physics_jax.py`.

**Interfaces, produced:**

```python
def budget_constants(constants) -> CondensationConstants
    # heat capacities of vapour and condensate set to cp_dry, latent_heat to get_condensible_constants().Lv, same curve
def saturating_mass(mass, vapour, cloud, rain, T, p, depth, fixed_pressure, constants)
    # kg m-2 >= 0: what can evaporate into each layer until it is saturated, however much liquid there is
```

- [ ] **Step 1: Save** what `condensing_mass` returns for 5000 random layers each of water (220 to 310 K) and methane (75 to 95 K), with both values of `fixed_pressure`.
- [ ] **Step 2: Failing tests:** under `budget_constants`, `condensing_mass` leaves cloudy layers saturated to 1e-12, and T changes by L x / (c_pd M) exactly; adding `saturating_mass` as vapour saturates the layer to 1e-12; it is 0 in saturated air; no vapour, and e_s > p; JAX equals NumPy to 1e-12, and `jax.grad` is finite.
- [ ] **Step 3: Implement.** Both functions share one Newton loop with bounds `least, most`. Its slope is e_s (b/T² + a/T) from `SaturationParams.sat_a, sat_b`. Under the complete budget this equals the present one. Compare with Step 1 (`rtol=1e-12`), commit.

### Task 2: Rain falls through a column, in climt-fv

**Files (climt-fv):** Create `climt_fv/settling.py`, `tests/test_settling.py`; modify `climt_fv/__init__.py`, `AGENTS.md` ("One of each"), `HISTORY.rst`.

**Interfaces, produced:**

```python
class Settled(NamedTuple):
    held: Any       # (n, ncol), kg m-2 in each layer after the step
    through: Any    # (n + 1, ncol), kg m-2 that fell through each interface; through[0] reaches the ground, through[n] is 0
    report: Any     # what exchange reported, stacked over the layers

def settle_column(content, depth, dt, speed, exchange=None, layers=None, passes=2) -> Settled
```

- `content` `(n, ncol)` kg m-2, `depth` `(n, ncol)` m. `speed = (factor, exponent, least)`: V = factor · max(c, least)^exponent in m s-1, with c in kg m-3 and `factor` a number or `(n, ncol)`.
- `exchange(layer, held, available) -> (gain, report)`: `layer` is the slice of the pytree `layers`, `held` the present estimate of r, `available` A, and `gain` is S − E in kg m-2, never below −`available`.
- Content below 0 neither falls nor counts as available. It stays in its layer.
- Eight Newton steps. One body for a layer: a loop over it on NumPy, `lax.scan` on JAX.

- [ ] **Step 1: Failing tests:** water closes to 1e-15 per layer and per column; with `exponent=0` the result is that of (1 + V Δt/Δz) r = A by hand; 1 s and 1 h steps; Courant numbers 0.01 to 1000 leave a residual below 1e-14 A; a steady supply from above gives a steady flux whatever Δt; halving Δt halves the error against 1 s steps; negative content; one layer; an `exchange` that evaporates all; JAX equals NumPy to 1e-12, with a finite gradient at no rain; wrong shapes raise `ValueError`.
- [ ] **Step 2: Implement, see them pass.** Fast suite, flake8, pull request. No numba kernel at first: `exchange` is a Python function.

### Task 3: The component

**Files (climt):** Create `climt/_components/bulk_microphysics.py`, `tests/test_bulk_microphysics.py`; modify `climt/_components/__init__.py`, `climt/__init__.py`, `climt/_core/initialization.py`, `tests/test_components.py` and its caches, `HISTORY.rst`.

**Interfaces:** `BulkMicrophysics(merging=1e-3, threshold=1e-3, drops_per_length=None, output_cloud_fraction=True)`, defaults read from `RainParams()`.

- Inputs: `air_temperature`, `specific_humidity`, `cloud_liquid_water_mixing_ratio`, `mass_fraction_of_liquid_precipitation_in_air`, `air_pressure`, `air_pressure_on_interface_levels`. Outputs: the first four.
- Diagnostics: `precipitation_amount` and `stratiform_precipitation_rate`, as `HuangCondensation` has them, and `cloud_area_fraction_in_atmosphere_layer`, 1 where there is cloud and 0 elsewhere, so that `InCloudWaterPath` can hand the cloud to radiation.
- Condensation and `saturating_mass` use `budget_constants`; `rain_rates` uses the complete constants. Layer depth is M/ρ, with ρ of the moist gas.
- The exchange of a layer, with `turned, back, _ = rain_rates(...)` at content `held / depth`:

```python
k = dt * turned * depth / cloud             # 0 without cloud
formed = cloud * k / (1 + k)
wanted = dt * back * depth
evaporated = minimum(room * wanted / (room + wanted), available + formed)       # 0 without either
```

- `has_jax_kernel = True`; `merging` and `threshold` are its JAX parameters.

- [ ] **Step 1: Failing tests:** the evaporation of `rain_rates` on Earth is within 5 % of the sum over a Marshall-Palmer spectrum with ventilation 0.78 + 0.31 Sc^(1/3) Re^(1/2), written out in the test; heat and water close to 1e-14 of the column for water and methane, at steps of 1, 600 and 3600 s, with random contents, some below 0; no layer above saturation by more than 1e-12; no cloud and no supersaturation leaves the state bit for bit; with `threshold=np.inf` and no rain, cloud and vapour are those of `condensing_mass`; the 10 mm/h case of the table at 600 s is within 5 % of 20 s steps in both sums, a bound the docstring states; the planet loaded later; JAX equals NumPy to 1e-12, and `jax.grad` of the ground rain by `threshold` equals a centred difference to 1e-6.
- [ ] **Step 2: Implement.** Conservation case in `tests/test_conservation.py`. Commit.
- [ ] **Step 3: Time** a step on 30 × 1 and 30 × 2048 cells, NumPy and compiled JAX, and write both on the docs page.

### Task 4: A column with it, and the page

**Files (climt):** Modify `docs/user-guide/cloud_physics.qmd`, the site's index, `docs/api/`; create `scripts/experiments/column_bulk_microphysics.py`; test in `tests/test_bulk_microphysics.py`.

- [ ] **Step 1: A test on `climt.get_grid(nx=1, ny=1)`** with a boundary layer that mixes cloud and rain as registered tracers, prescribed cooling and `CoupledSurface` over a slab: ten steps on Earth and on Titan, and the column's heat changes by what cooling and surface put in, to 1e-10. The order of the steps is that of `AGENTS.md`.
- [ ] **Step 2: The page:** what the component adds to the two functions, the implicit fall in one equation, the table of step lengths, and what is left out: ice, a cloud fraction, the heat and momentum that rain carries, and the work of its weight. State the size of each on Earth. Drop "Column models" from "What it does not do".
- [ ] **Step 3: The full suite** in parallel parts, compared with `origin/post-v1`. Commit, pull request to `post-v1`, review.

---

## Not in this plan

- Ice and snow: CliMT/climt#284 for Earth, CliMT/climt#267 for any condensible.
- Air properties of Mars, the hot Jupiter and TRAPPIST-1e (CliMT/climt#264): until then the component raises there, naming the missing constant.
- Layers that lose mass by rain. All of climt's columns keep their pressure; on Earth 10 mm of rain is 1 hPa.
- Simulations. None is needed; a comparison with climt-fv's cloudy box would go through the queue after Joy's agreement.
