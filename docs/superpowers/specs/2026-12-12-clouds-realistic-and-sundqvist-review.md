# Review: Realistic Earth-like clouds with SimCloud, and Sundqvist condensate scheme

**Date:** 2026-12-12  
**Reviewed spec:** `docs/superpowers/specs/2026-12-12-clouds-realistic-and-sundqvist-design.md`  
**Branch / worktree:** `feature/simcloud-grundner` (`.worktrees/simcloud`, HEAD `010e8a77`)

**Resolution (2026-12-12):** every code claim below was checked against the worktree and holds;
all items are folded into the spec. Corrections to this review:
- §1.4: Zhang et al. (2003) is *JGR* 108(D1), 4035 (doi:10.1029/2002JD002523), not *GRL* 30, 1460.
  Neither it nor Rasch & Kristjánsson (1998) is established to be a stateless closure: both are
  Sundqvist-family schemes in a process-split model. The spec makes "stateless" the requirement
  and leaves the equations note to check what those papers need.
- §1.1: Isca's `calc_qcl_rad` returns `cf · in_cloud_qcl` (grid mean) because SOCRATES wants
  grid-mean mixing ratios, so the in-cloud fix is a documented interface difference from Isca,
  not a change to the scheme.
- §1.4: GFS in climt is a 3-stage semi-implicit Runge–Kutta scheme (`_lib/GFS/dyn_run.f90`), not
  leapfrog with a Robert–Asselin filter. The conclusion (no "since last call" memory inside GFS)
  still holds.
- §3: superseded. Joy dropped the acceptance target; the spec now reports the model–CERES
  discrepancy instead.

Overall the structure, scoping, anti-goals, and gating of `SundqvistCondensation` on a reviewed equations note are solid. Below are the technical blockers, design gaps, and open-item notes found by checking the spec against the worktree code.

---

## 1. Blockers (physics, conservation, and tuning validity)

### 1.1 RRTMG expects **in-cloud** water paths, not grid-box mean (Parts 1, 2, 3, 4)

Both `RRTMGLongwave` and `RRTMGShortwave` — with `mcica=True` and `mcica=False` — interpret `mass_content_of_cloud_liquid_water_in_atmosphere_layer` (`clwp`) and `mass_content_of_cloud_ice_in_atmosphere_layer` (`ciwp`) as **in-cloud** water paths, not grid-box mean:

- `fortran/_lib/rrtmg_lw/mcica_subcol_gen_lw.f90:79-81, 480-491` and `fortran/_lib/rrtmg_sw/mcica_subcol_gen_sw.f90:508-520` assign `clwp_stoch = clwp` in cloudy subcolumns (fraction `b`) and `0` in clear subcolumns, so RRTMG implicitly multiplies by cloud fraction `b`. The non-McICA routines (`rrtmg_lw_rad.nomcica.f90:460-461`, `rrtmg_sw_rad.nomcica.f90:460-461`) follow the same in-cloud convention.
- `climt/_components/simcloud/component.py:245-250, 500-502` currently computes `grid_mean_condensate = in_cloud_water_mixing_ratio * total_cloud_fraction` and passes `qcl * dp / g` (grid-box mean) into RRTMG.
- The spec carries the same grid-box-mean assumption in Approaches (line 81) and Part 4 (line 178: *"mass contents `q·Δp/g`, fixed radii as SimCloud uses"*).

**Impact & recommended fix:**
1. Every partially cloudy layer is **double-weighted by cloud fraction** (`cf²` instead of `cf` in grid-mean LWP/IWP). Tuning `qcl_val` in Part 3 to match CERES global-mean net CRE will silently mask this by inflating `qcl_val` (~2–5×), making overcast marine stratocumulus (`cf ≈ 1`) optically far too thick and broken clouds (`cf ≈ 0.1–0.3`) too thin.
2. In `SimCloud`, pass **in-cloud** water paths (`in_cloud * liquid_fraction * dp / g` where `cf > 0`, else `0`) to RRTMG (keeping grid-mean `qcl`/`qci` only if separately needed as diagnostics). Note also why Giri's port multiplied by `cf`: SOCRATES takes grid-mean mixing ratios, whereas RRTMG takes in-cloud paths.
3. In Part 4, when `SundqvistCondensation(output_cloud_fraction=False)` leaves cloud cover `b` to `GrundnerCloudCover`, `SundqvistCondensation` does not know Grundner's `b` and therefore cannot compute in-cloud `(q / b) * dp / g`. Either:
   - introduce a small cloud-optics diagnostic adapter taking `(q_c, q_i, b, p_int) -> (clwp_incloud, ciwp_incloud, r_eff)` with a safe floor on `b`, or
   - have `SundqvistCondensation` output `mass_content_*` only when `output_cloud_fraction=True`, and have `GrundnerCloudCover` (or a bridge diagnostic) produce the in-cloud mass contents when Grundner owns `b`.
4. Specify `cloud_overlap_method="maximum_random"` in Part 2. `RRTMGLongwave` (`climt/_components/rrtmg/lw/component.py:280-282`) and `RRTMGShortwave` (`climt/_components/rrtmg/sw/component.py:361-363`) default to `"random"` when `cloud_overlap_method=None`, which overestimates multi-layer cloud cover and CRE relative to Liu et al. (2021) / Isca.

---

### 1.2 `examples/full_gcm_land_ocean_ice.py` has a frozen desert ocean and soil-bucket ocean evaporation (Parts 2 & 3)

Before running long Earth-like integrations and tuning `qcl_val` against CERES EBAF, three existing bugs in `examples/full_gcm_land_ocean_ice.py` and `BucketHydrology` need fixing:

1. **Frozen `surface_specific_humidity`:** `examples/full_gcm_land_ocean_ice.py:111` sets `state["surface_specific_humidity"] = 0.006` once at initialization and never updates it. Tropical oceans at 300 K (`q_sat ≈ 0.022 kg/kg`) are starved of moisture by ~4×, while cold polar oceans are supersaturated. `SurfaceSpecificHumidity` (`climt/_components/surface_specific_humidity.py`) is already in the worktree specifically to solve this, but Part 2 does not add it to `full_gcm_land_ocean_ice.py`.
2. **`BucketHydrology` ignores `area_type`:** `climt/_components/bucket_hydrology/component.py:81` declares `area_type` in `input_properties` and never uses it in `array_call`. As a result, ocean cells (`area_type == "sea"`) are throttled by the soil-moisture `beta_factor` (`component.py:245-253`) as the ocean's soil bucket dries out, and `land_ice` temperatures are evolved despite the example docstring stating they are static.
3. **Disconnected large-scale precipitation:** `BucketHydrology` reads `stratiform_precipitation_rate` (`component.py:240-242`), whereas `GridScaleCondensation` and `HuangCondensation` emit `precipitation_amount` (`kg m^-2`). Land buckets therefore receive zero large-scale precipitation.

Tuning `qcl_val` against CERES on top of these surface-flux errors will produce unphysical tuning values.

---

### 1.3 Emanuel detrainment (Part 5): four concrete kernel traps

Inspecting `fortran/_lib/emanuel/convect43c.f90`, `climt/_components/emanuel/pure_python_v3.py`, and `climt/_components/emanuel/kernel_jax.py`:

1. **No explicit evaporative-cooling term to "drop" in `FT`:**
   - The spec (line 192) says *"the temperature tendency drops the evaporative cooling of that water."*
   - In `convect43c.f90:1025-1034` (and `pure_python_v3.py:748-772`, `kernel_jax.py:761-778`), there is **no `MENT(k, i)` evaporative-cooling term in `FT`**. Because `HP(i)` is formulated as post-evaporation liquid-water static energy (`convect43c.f90:658`) and mixing fractions solve `H(j) - HP(i)` (`convect43c.f90:726`), evaporative cooling of detrained condensate is implicitly baked into `FT = 0` for `MENT(k, i)`.
   - Keeping retained condensate un-evaporated therefore requires **adding** `+(LV(i) * FQL(i) + (LV(i) + Lf) * FQI(i)) / CPN(i)` to `FT(i)`.
2. **The global enthalpy fixer `ENTS` will cancel `Lf * FQI` unless updated:**
   - `convect43c.f90:1109-1124` computes `ENTS = sum (CPN(i)*FT(i) + LV(i)*FQ(i)) * dp / sum(dp)` and subtracts `ENTS / CPN(i)` from `FT(i)`.
   - If Emanuel adds `+Lf * FQI / CPN` to `FT` without updating `ENTS`, the fixer immediately subtracts `Lf * FQI` back out across the column.
   - If Emanuel *omits* `Lf` from `FT`, then when `SundqvistCondensation` later melts or sublimates that detrained ice using `Lv + Lf`, the coupled column leaks `-Lf * FQI` of energy.
   - **Fix:** Include `Lf` in `FT` and update `ENTS` to conserve frozen moist enthalpy:
     `ENTS = sum (CPN * FT + LV * FQ - Lf * FQI) * dp / sum(dp)`.
     Update the Part 5 conservation test spec accordingly (conserved invariant matching option-off is `∫(CPN * FT + LV * FQ - Lf * FQI) dp`, not `∫(CPN * FT + LV * FQ) dp`). Also note that Emanuel uses `CPN(q)` and temperature-dependent `LV(T)` while `SundqvistCondensation` will likely use constant `Cpd, Lv, Lf`.
3. **Retained condensate formula and the `NENT(i) == 0` double-counting trap:**
   - `QENT(k, i) - AWAT` is **vapour + retained condensate**, not just retained condensate.
   - The retained condensate to transfer from `FQ` to `FQC` is:
     - `k < i` (ascending, loop 480): `ELIJ(k, i) - AWAT = min(ELIJ(k, i), (1 - EP(i)) * CLW(i))`
     - `k > i` (descending, loop 490 and `i = 1` loop 415): `ELIJ(k, i)`
     - **`k == i` (`NENT(i) == 0`, undiluted detrainment):** `convect43c.f90:764-774, 827-838` sets `ELIJ(i, i) = CLW(i)` (total adiabatic condensate), even though `EP(i) * CLW(i)` was already precipitated in `WDTRAIN` (`line 863`) and subtracted from `QENT(i, i) = Q(NK) - EP(i) * CLW(i)`. Using `ELIJ(i, i)` directly would double-count `EP(i) * CLW(i)`. The retained condensate at `k == i` is `(1 - EP(i)) * CLW(i)`.
4. **`INB` / `INB-1` `FRAC` redistribution, API parity, and tracer transport:**
   - Apply the `FRAC` redistribution between `INB` and `INB-1` (`convect43c.f90:1083-1104`) to `FQL` and `FQI` as well. (Note that `FQ`'s `LV(INB)/LV(INB-1)` factor already introduces a tiny water-mass non-conservation at `INB` in original Emanuel; account for this when setting test tolerances.)
   - Both `EmanuelConvection` (`climt/_components/emanuel/component.py`) and `EmanuelConvectionPython` (`climt/_components/emanuel/pure_python_v3.py`) need `detrain_condensate=False`, copying `self.tendency_properties` per instance so the class dict is never mutated. In `kernel_jax.py`, pass `detrain_condensate` as a static JIT argument.
   - Explicitly document whether existing `q_c, q_i` tracers are convectively transported via Emanuel's existing `NTRA` tracer transport (currently `self._ntracers = 0`) or whether Part 5 adds only the detrainment source.

---

### 1.4 Sundqvist time-split closure under `GFSDynamicalCore` + `TimeDifferencingWrapper` (Part 4)

The spec rightly flags the moisture-supply closure as the main design risk and gates implementation on an equations note. For that note:

- **Do not use the *"change in `q_v` and `T` since the component's last call"* option if `SundqvistCondensation` runs inside `GFSDynamicalCore` via `TimeDifferencingWrapper`:**
  - Inside `GFSDynamicalCore`, all physics components evaluate in parallel on the same input state, `TimeDifferencingWrapper` converts `Stepper` outputs into tendencies `(out - in)/dt`, and GFS integrates the summed tendencies with leapfrog (`2Δt`), Robert-Asselin time filtering, and spectral damping.
  - Because the `Stepper`'s output state is never applied directly to the model state, `q_v(t_n) - q_v_prev` is contaminated by leapfrog `2Δt` stepping, Robert-Asselin filtering, and spectral damping — it is not clean non-condensation moisture convergence `M`. It also violates Sympl's stateless component contract (breaking multi-stage steppers like RK/Adams-Bashforth or repeated calls in tests) and creates a step-0 startup transient.
- **Recommended direction for the equations note:**
  - Evaluate a **stateless equilibrium / relaxation formulation** (e.g. Rasch & Kristjánsson 1998, J. Climate 11, 1587; Zhang et al. 2003, GRL 30, 1460) where total water `q_t = q_v + m` and `U₀₀` define the equilibrium partition, while `q_c, q_i` remain prognostic tracers with memory via advection, finite autoconversion, and evaporation. (Rejecting Smith 1990 in Approaches because *"condensate has no memory"* applies only to purely diagnostic condensate without tracers — prognostic `q_c, q_i` with equilibrium condensation still retains cloud lifetime and advected anvils.)
  - If literal SBK89 `M`-driven condensation is preferred instead, it is only clean when `SundqvistCondensation` runs **sequentially outside** `GFSDynamicalCore` (operator-split after dynamics and other physics), not wrapped inside GFS's parallel tendency list.

---

## 2. Design gaps to settle in the spec or equations note

### 2.1 Sundqvist microphysics, conservation, and numerical edge cases (Part 4)

1. **`b = 0` singularity in autoconversion:** `P = c₀ m [1 − exp(−(m / (b m_r))²)]` divides by zero whenever GFS advects or Emanuel detrains condensate into `U ≤ U₀₀` (`b = 0`). Guard `b` or route `b = 0` directly to evaporation.
2. **Ice microphysics (`F_T` Bergeron-Findeisen and `F_co` accretion / ice sedimentation):** SBK89 modulates `c₀` and `m_r` by temperature/ice (`F_T`) and collection by falling precipitation (`F_co`). Without `F_T` or ice fallout, Emanuel-detrained upper-tropospheric anvil ice (`T < 233 K`) may accumulate unrealistically. State in the equations note whether `F_T` and `F_co` are included or deliberately omitted.
3. **Positivity and time-step convergence:** Explicit Euler `m − P Δt` can overshoot below zero at GCM timesteps (`Δt = 600–1200 s`), especially if `F_T`/`F_co` enhance `c₀`. Analytic exponential / implicit integration of autoconversion and evaporation guarantees `m ≥ 0` and cleaner `Δt`-halving convergence.
4. **Negative condensate from GFS spectral advection:** Spectral tracer advection produces small negative `q_c, q_i` values (Gibbs ringing; `GrundnerCloudCover` already clamps them at `grundner_cloud_cover.py:105-108`). Decide and document the policy in `SundqvistCondensation` (clipping creates water; borrowing from `q_v` conserves water but requires a `q_v ≥ 0` guard).
5. **Exact enthalpy budget with ice/snow fallout:** If ice leaves the column as snow without melting, `∫(c_p T + L_v q_v − L_f q_i) dp/g` shifts by `+L_f P_snow`. The exact conserved quantity is `∫(c_p T + L_v q_v − L_f q_i) dp/g − L_f P_snow` (or melt snow in-column with `−L_f` cooling). Pin this down before writing the conservation test.
6. **Saturation formula and `U₀₀`:** Recommend mixed-phase `huang_q_sat` / `_huang_q_sat_and_slope` (consistent with the liquid/ice temperature ramp, rather than liquid-only Bolton), and specify whether `U₀₀` is a scalar (best for teaching) or a land/ocean/vertical profile.
7. **Precipitation diagnostics:** Emit `stratiform_precipitation_rate` (`m s^-1`) alongside `precipitation_amount` (`kg m^-2`) so `BucketHydrology` receives large-scale rain.
8. **Global `sympl.register_tracer` hygiene:** Tests calling `sympl.register_tracer` mutate global state and must reset tracers/packers in a `try/finally` or fixture (`tests/test_simcloud_water_conservation.py:95-98` currently leaks registered tracers at test end). Also consider a clear error/warning if `SundqvistCondensation` is used with GFS without tracers registered.

### 2.2 Sympl mechanics for `SimCloud` `area_type` (Part 1)

- Sympl strips undeclared state keys before calling `array_call` and raises if any key in `input_properties` is missing, so an input cannot be silently optional at call time.
- `climt/_core/initialization.py:926-931` already defines `"area_type"` with default `b"sea"` (`dtype="S100"`). Either add `use_land_mask=True` (mirroring `use_omega=True`, dropping `area_type` from `self.input_properties` when False) or always include `area_type` in `input_properties` (aquaplanet automatically via `get_default_state`). Convert the `S100` bytes array to a boolean `is_ocean` array before entering `simcloud_kernel` (numba).

### 2.3 `LagrangianPressureTendency` Gaussian-grid bug & wiring into `full_gcm_land_ocean_ice.py` (Parts 1 & 2)

- `climt/_components/lagrangian_pressure_tendency.py:73, 79, 93` uses constant `dlat = lat[1, 0] - lat[0, 0]`, which is inaccurate on GFS's default non-uniform Gaussian latitude grid (`climt.get_grid(nx=128, ny=62)`). Replacing with `np.gradient(V * coslat, lat[:, 0], axis=1)` and `np.gradient(p, lat[:, 0], axis=1)` handles non-uniform latitudes cleanly.
- Call `LagrangianPressureTendency`, `SurfaceSpecificHumidity`, and `SimCloud` **outside** `GFSDynamicalCore` in `step()` (alongside `insolation` and `ocean`, before `dycore(state, timestep)`). Putting `LagrangianPressureTendency` inside `dycore` via `DiagnosticAsTendency` will hit the `latitude`/`longitude` `dims: ["*"]` vs `["lat", "lon"]` conflict noted in `examples/full_gcm_land_ocean_ice.py:78-82`, and calling them sequentially before `dycore` removes the 1–2 step lag between `u, v` → `ω` → `SimCloud` → `RRTMG`.

### 2.4 `GrundnerCloudCover` all-zero warning on cold start (Part 6)

- A cold-started GCM (`q_c = q_i = 0` at `t = 0`) legitimately has all-zero condensate on step 0 before Emanuel/Sundqvist runs. Either document that one warning on step 0 is expected or phrase the warning so users are not misled on a valid cold start.

---

## 3. Notes on Open Items (Part 3)

- **Acceptance (±5 W m⁻² on global-mean SW and LW CRE):** Reasonable target (CERES EBAF uncertainty is ~2–4 W m⁻²) and much more achievable with a single `qcl_val` knob once blockers 1.1 and 1.2 are fixed. Also verify ozone and CO₂ defaults in `full_gcm_land_ocean_ice.py` (default `initialization.py` uses 330 ppm CO₂ and check whether an ozone climatology is present, as missing ozone shifts stratospheric `T` and LW CRE).
- **Observed total cloud cover:** Compute model total cloud cover with the same **maximum-random overlap** used in RRTMG. Because raw model cloud cover and satellite retrievals (CERES-MODIS, ISCCP-H, CALIPSO-GOCCP) differ by ~5–15% depending on optical-depth detection thresholds (without a COSP simulator), note that caveat explicitly (or report both raw cover and cover filtered by a simple optical-depth threshold such as `τ > 0.3`).
