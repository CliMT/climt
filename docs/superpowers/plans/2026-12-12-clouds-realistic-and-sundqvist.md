# Realistic Earth-like Clouds (SimCloud) and Sundqvist Condensate Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Match `SimCloud` to Isca's published Liu et al. (2021) scheme with RRTMG in-cloud water paths, fix the Earth-like GCM example's surface water cycle and add SimCloud clouds for the paper evaluation, then add prognostic condensate (`SundqvistCondensation`, `InCloudWaterPath`), Emanuel convective condensate detrainment (Fortran, Numba, JAX), and `GrundnerCloudCover`'s cold-start-safe warning.

**Architecture:** The work splits into two sequential halves on branch `feature/simcloud-grundner` (in `.worktrees/simcloud`). Parts 1–3 (Tasks 1–6) complete the paper path: Isca-matched `SimCloud` + RRTMG McICA + fixed `BucketHydrology` / `GridScaleCondensation` / `LagrangianPressureTendency` + `examples/full_gcm_land_ocean_ice.py` + tuning/evaluation (gated at Task 6 pending observational data from Joy). Parts 4–6 (Tasks 7–12) add prognostic condensate via `InCloudWaterPath`, literal SBK89 `SundqvistCondensation` with time-keyed memory, Emanuel detrainment across all three backends, and the `GrundnerCloudCover` zero-condensate warning. If the branch grows too large to review, Parts 1–3 can ship as PR 1 and Parts 4–6 as PR 2.

**Tech Stack:** Python 3, NumPy, Numba (`climt._core.backend.jit_compile` with pure-NumPy fallback), Sympl, JAX (x64, Emanuel kernel), Fortran 90 + cffi (`climt-fortran`), pytest in conda env `climt-dev`.

**Spec:**
- `docs/superpowers/specs/2026-12-12-clouds-realistic-and-sundqvist-design.md`
- `docs/superpowers/specs/2026-12-12-clouds-realistic-and-sundqvist-review.md`
- `docs/superpowers/specs/2026-12-12-sundqvist-equations-note.md` (authoritative for Part 4)

## Global Constraints

- **Worktree isolation:** All edits and commands run strictly inside `/Users/joymonteiro/github/climt/.worktrees/simcloud` (branch `feature/simcloud-grundner`). **Never touch the main checkout.** (Spec Part 1 item 6 — fixing the CORK spec in the main checkout — is explicitly deferred.)
- **Test runner:** `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest ...` from the worktree root (after Task 11 builds the worktree's `climt-fortran` in place, use `PYTHONPATH=$PWD:$PWD/fortran conda run -n climt-dev python -m pytest ...`).
- **No scipy:** Zero top-level or runtime `scipy` imports in `climt/` (Pyodide wheel constraint; verified by `tests/test_no_scipy_import.py`).
- **Numba pattern:** Use `climt._core.backend.jit_compile` / `prange` with NumPy fallback parity.
- **RRTMG conventions:** Input names stay unchanged; `mass_content_of_cloud_{liquid_water,ice}_in_atmosphere_layer` are **in-cloud** water paths (`kg m^-2`), never grid-box mean.
- **Tracer hygiene:** Any test calling `sympl.register_tracer` must call `reset_tracers()` and `reset_packers()` in a `try/finally` or fixture.
- **Outputs & commits:** Experiment scripts go in `scripts/experiments/`; figures go in `debug_data/`. Commit after every task with an informative summary + body and `Co-Authored-By: Gemini CLI <noreply@google.com>`. Do not push or open a PR without asking.
- **Part 4 open-item defaults (equations note §Open items):** (1) Cold microphysics: `F_Ci` in `m_r` below 250 K and `c0` multiplied linearly `1 -> 5` from 250 K to 232 K (held at 5 below); (2) `U00`: scalar `0.85` default, optional `0.75` over land via `use_land_u00=True`; (3) Restarts: memory held on component, `M = 0` on first call after restart; (4) `E0 = 0` inside SBK89 (3.17)/(3.20), with `E_c` and `E_r` applied outside.
- **Spec-vs-code discrepancies flagged upfront:**
  1. Spec Part 1 item 6 asks to edit the CORK spec in the main checkout; deferred due to worktree-only constraint.
  2. Spec Part 2 item 2 makes `BucketHydrology` evolve `T_s` and soil moisture on `area_type == "land"` only, whereas `get_default_state` defaults `area_type` to `"sea"`. Existing `BucketHydrology` unit tests (`test_bucket_hydrology.py`, `test_bucket_fluxes.py`, `test_bucket_two_layer.py`) and cached component tests (`test_components.py::TestBucketHydrology*`) omit `area_type = "land"`, and adding `stratiform_precipitation_rate` to `GridScaleCondensation` adds a key to its cached output. Task 3 updates those land-test fixtures (matching `TestSecondBEST`/`TestLandIce`) and refreshes `TestGridScaleCondensation` caches.
  3. Spec Part 2 mentions "the existing smoke test of this example", but no pytest test for `examples/full_gcm_land_ocean_ice.py` currently exists in `tests/` (only the example's default 24-step CLI run). Task 5 runs the CLI smoke test and adds a fast pytest smoke test.
  4. In Isca's top-down indexing (`k=1` TOA, `k=k_surf` surface), the second Sc level is `kb = min(kk + 1, k_surf)` (one level toward the surface). In climt's bottom-up indexing (`k=0` surface), this is `kb = max(kk - 1, 0)`.

## Review Focus

1. **`area_type` dtype & value handling (`S100` bytes vs Unicode `U` vs mixed grids):** `get_default_state` initializes `area_type` as `dtype='S100'` (`b'sea'`), while user code may pass Unicode arrays. Both `SimCloud` and `BucketHydrology` must normalize via `.astype(str)` so masks never silently fail to all-False. *(Pinned in Tasks 1 and 3.)*
2. **`UnytTimeDelta` coercion in Steppers:** Under `UnytBackend`, `timestep.total_seconds()` returns a `unyt_quantity`, which breaks NumPy/Numba arithmetic unless converted with `float(timestep.total_seconds())`. *(Pinned in Tasks 3 and 9.)*
3. **Missing or non-monotonic `state["time"]` in `SundqvistCondensation`:** Calling without `"time"`, calling twice at the same `"time"`, or stepping backward (`t_now < t_prev`) must not divide by zero or produce sign-flipped `M`. *(Pinned in Task 9.)*
4. **Class-dict isolation for conditional component properties:** Creating instances with `use_omega=False`, `output_cloud_fraction=False`, `use_land_u00=True`, or `detrain_condensate=True` must copy the property dict on `self`, never mutating the class attribute for other instances. *(Pinned in Tasks 1, 9, 10, and 11.)*
5. **Grid-boundary index safety:** `LagrangianPressureTendency` on `ny=1` or `ny=2`, and `SimCloud` with sharpest inversion at `kk=0` (lowest model level), must not raise `ValueError`/`IndexError` or wrap `kk - 1 = -1` to TOA. *(Pinned in Tasks 1 and 4.)*

---

### Task 1 (Spec Part 1): Match SimCloud physics to Isca and output in-cloud RRTMG water paths

**Files:**
- Modify: `climt/_components/simcloud/component.py`
- Modify: `climt/_components/rrtmg/lw/component.py`
- Modify: `climt/_components/rrtmg/sw/component.py`
- Test: `tests/test_simcloud_components.py`

**Interfaces:**
- Consumes: `climt._core.initialization.default_values["area_type"]` (`b"sea"`, `dtype="S100"`)
- Produces:
  - `simcloud_core(air_pressure, interface_pressure, temperature, q_vapor, surface_pressure, P, omega=None, is_ocean=None) -> dict` with `'qcl'` and `'qci'` as **in-cloud** mixing ratios (`kg/kg`, `0.0` where `cloud_fraction == 0`)
  - `simcloud_kernel(air_pressure, temperature, q_vapor, surface_pressure, omega, use_omega, is_ocean, P) -> tuple[ndarray, ndarray, ndarray, ndarray, ndarray]`
  - `SimCloud`: declares `'area_type'` in `input_properties`; writes in-cloud `mass_content_of_cloud_{liquid_water,ice}_in_atmosphere_layer` (`kg m^-2`); docstring holds complete Isca-vs-climt comparison table

- [ ] **Step 1: Write failing tests for Isca matching, `area_type` mask, two-level Sc, 800 hPa floor, and RRTMG in-cloud CRE linearity**

Add to `tests/test_simcloud_components.py`:

```python
def test_simcloud_area_type_mask_restricts_sc_to_sea_only():
    """Marine stratocumulus forms only on area_type == 'sea' (not land, land_ice, sea_ice);
    works for both S100 bytes and Unicode arrays."""
    # Construct 4 columns with identical dry-below-inversion / strong-inversion profiles
    # at p ~ 850 hPa, omega > 0, and area_type = ['sea', 'land', 'sea_ice', 'land_ice'].
    # Assert sea column gets Sc cover > 0 at inversion; land, sea_ice, land_ice get 0.
    # Repeat with Unicode dtype ('U10') and assert bit-identical cloud_fraction.

def test_simcloud_sc_pressure_floor_is_800hpa_and_populates_kk_and_kb():
    """Matching marine_strat_cloud.F90: premib = 8e4 Pa, and Sc is placed at both
    kk (sharpest inversion) and kb = max(kk - 1, 0) when both satisfy p > 8e4,
    dthdp < -0.05 K/hPa, and omega > 0. Inversion at 750 hPa gets no Sc.
    Inversion at kk == 0 does not wrap to -1 (TOA)."""
    # Column A: sharpest inversion at 750 hPa -> Sc == 0 everywhere.
    # Column B: inversion spanning k=2 (~860 hPa) and k=1 (~910 hPa) with omega > 0
    #   -> both k=2 and k=1 match hand-computed Park ELF low_cld.
    # Column C: sharpest inversion at k=0 (surface) -> k=0 has low_cld, top level k=-1 is 0.
    # Column D: omega <= 0 at kb while omega > 0 at kk -> kk gets Sc, kb gets 0.

def test_simcloud_outputs_in_cloud_water_paths_and_zero_when_clear():
    """SimCloud hands RRTMG in-cloud LWP/IWP (in_cloud_q * f_liq * dp / g), not cf * in_cloud_q,
    and 0 where cf == 0."""
    # Hand-compute in_cloud_q = clip(qcl_val/1000 * (T - 220)/60, 3e-7, qcl_val/1000)
    # and f_liq = clip((T - 233.15)/35.0, 0, 1) on a synthetic column with partial cf in (0.1, 0.9)
    # and a clear layer (cf == 0).
    # Assert LWP == in_cloud_q * f_liq * dp / g (independent of cf!) where cf > 0, and 0 where cf == 0.
    # Assert IWP == in_cloud_q * (1 - f_liq) * dp / g where cf > 0, and 0 where cf == 0.

@pytest.mark.parametrize("mcica", [False, True])
def test_rrtmg_cre_scales_linearly_with_cloud_fraction_at_fixed_in_cloud_lwp(mcica):
    """Anti-goal check: at fixed in-cloud LWP, a single cloud layer's LW and SW CRE
    scale ~linearly with cf (ratio CRE(0.5)/CRE(1.0) close to 0.5, not 0.25)."""
    # Skip if not climt.has_fortran_extensions().
    # Set single warm liquid cloud layer (p ~ 800 hPa, in-cloud LWP = 0.08 kg/m^2, r_eff = 14 um)
    # at cf = 0.5 and cf = 1.0 (average over 8 seeds when mcica=True).
    # Assert 0.42 < sw_cre(0.5) / sw_cre(1.0) < 0.58 and 0.42 < lw_cre(0.5) / lw_cre(1.0) < 0.58.
```

Also update `test_kernel_matches_numpy_reference` to pass `is_ocean` (with mixed `True`/`False` columns) and check in-cloud `qcl`/`qci` parity (`atol=1e-12`).

- [ ] **Step 2: Run tests to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_simcloud_components.py -v`
Expected: FAIL on the new tests (`area_type` not in `input_properties`, 700 hPa floor, single-level Sc, grid-mean LWP/IWP).

- [ ] **Step 3: Update `SimCloud`, `simcloud_core`, `simcloud_kernel`, and RRTMG docstrings**

In `climt/_components/simcloud/component.py`:
- Add `'area_type': {'dims': ['*'], 'units': 'dimensionless'}` to `SimCloud.input_properties`.
- In `SimCloud.__init__`: keep instance copy when `not use_omega` so `SimCloud.input_properties` class dict is never mutated.
- In `SimCloud.array_call`: compute `is_ocean = np.ascontiguousarray(np.asarray(state['area_type']).astype(str) == 'sea', dtype=np.bool_)` and pass to `simcloud_kernel` / `simcloud_core`.
- In `simcloud_core` and `simcloud_kernel`:
  - Add `is_ocean=None` (default all True in `simcloud_core`; explicit 1-D bool array in `simcloud_kernel`).
  - Match `marine_strat_cloud.F90` Sc block:
    - Pressure floor `8.0e4` Pa (`premib = 8.0e4`).
    - Find `kk` = level minimizing `dth_dp` subject to `p > 8.0e4` and `dth_dp * 100.0 < -0.05` (only for `is_ocean[i]`), BEFORE the omega gate.
    - If `kk >= 0`: loop `k` over `(kk,)` if `kk == 0` else `(kk, kk - 1)` (bottom-up equivalent of Isca's `kk, min(kk+1, k_surf)`), and where `air_pressure[k, i] > 8.0e4`, `dth_dp[k] * 100.0 < -0.05`, and `(not use_omega or omega[k, i] > 0.0)`, set `cf[k, i] = max(cf[k, i], low_cld)`.
  - Compute in-cloud condensate mixing ratios: `in_cloud_active = np.where(cf > 0.0, in_cloud_water_mixing_ratio, 0.0)`, returning `qcl = in_cloud_active * liquid_fraction` and `qci = in_cloud_active * (1.0 - liquid_fraction)`.
- Keep `qcl_val=0.18` (the value published in Liu et al. 2021, GMD 14, 2801; Isca's namelist default is `0.2`) and record it in the table.
- Add the complete Isca-vs-climt comparison table (every parameter & branch of `cloud_simple.F90`, `large_scale_cloud.F90`, `marine_strat_cloud.F90`, `lcl.F90`, each tagged `same`, `bug fix (cite)`, or `documented choice`) to `SimCloud`'s class docstring.
- In `climt/_components/rrtmg/lw/component.py` and `climt/_components/rrtmg/sw/component.py`: document in the class/`__init__` docstring that `mass_content_of_cloud_liquid_water_in_atmosphere_layer` and `mass_content_of_cloud_ice_in_atmosphere_layer` are **in-cloud** water paths (RRTMG weights by cloud fraction internally in both McICA and non-McICA modes).

- [ ] **Step 4: Run tests to verify they pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_simcloud_components.py tests/test_no_scipy_import.py -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/simcloud/component.py climt/_components/rrtmg/lw/component.py climt/_components/rrtmg/sw/component.py tests/test_simcloud_components.py
git commit -m "feat(simcloud): match Isca stratocumulus logic and output in-cloud RRTMG water paths

- Declare area_type in SimCloud.input_properties and gate marine stratocumulus to area_type == 'sea'
- Match Isca marine_strat_cloud.F90: 800 hPa floor and two-level Sc (kk and kb = max(kk-1, 0))
- Output in-cloud LWP/IWP (zero where cf == 0) to match RRTMG's in-cloud convention
- Document complete Isca-vs-climt parameter/branch table and RRTMG in-cloud convention

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 2 (Spec Part 1): Drop `SimCloudCondensation` and fix `EmanuelConvection` docstring

**Files:**
- Modify: `climt/_components/simcloud/component.py` (remove `SimCloudCondensation`)
- Modify: `climt/_components/simcloud/__init__.py`
- Modify: `climt/_components/__init__.py`
- Modify: `climt/__init__.py`
- Modify: `climt/_components/emanuel/component.py:129-138`
- Delete: `tests/test_simcloud_water_conservation.py`
- Test: `tests/test_simcloud_components.py`, `tests/test_list_components.py`

**Interfaces:**
- Consumes: Task 1
- Produces: Clean export list without `SimCloudCondensation`; `HuangCondensation` remains exported; accurate `EmanuelConvection` docstring.

- [ ] **Step 1: Write failing test confirming `SimCloudCondensation` is removed, `HuangCondensation` remains exported, and Emanuel docstring describes condensed cloud water**

Add to `tests/test_simcloud_components.py`:

```python
def test_simcloud_condensation_is_removed_and_huang_remains():
    assert not hasattr(climt, "SimCloudCondensation")
    assert hasattr(climt, "HuangCondensation")

def test_emanuel_autoconversion_docstring_refers_to_cloud_water_not_vapour():
    doc = climt.EmanuelConvection.__init__.__doc__
    section = doc.split("autoconversion_water_content_threshold")[1].split("entrainment_mixing_coefficient")[0]
    assert "vapour" not in section.lower() and "vapor" not in section.lower()
    assert "cloud water" in section.lower() or "condensate" in section.lower()
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_simcloud_components.py -k "removed or emanuel_autoconversion" -v`
Expected: FAIL.

- [ ] **Step 3: Remove `SimCloudCondensation` and `tests/test_simcloud_water_conservation.py`, and fix `EmanuelConvection.__init__` docstring**

- Delete `class SimCloudCondensation` from `climt/_components/simcloud/component.py` (also remove now-unused `Stepper`, `get_tracer_names` imports if unused).
- Remove `SimCloudCondensation` from `climt/_components/simcloud/__init__.py`, `climt/_components/__init__.py`, and `climt/__init__.py`.
- Delete `tests/test_simcloud_water_conservation.py`.
- Update `climt/_components/emanuel/component.py:129-138`:
  - `autoconversion_water_content_threshold`: "The cloud water content in :math:`kg/kg` above which condensate converts to precipitation in warm (above freezing) clouds..."
  - `autoconversion_temperature_threshold`: "The temperature in :math:`^\circ C` below which all cloud condensate is converted to precipitation."

- [ ] **Step 4: Run tests to verify they pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_simcloud_components.py tests/test_list_components.py tests/test_no_scipy_import.py -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add -u climt/ tests/test_simcloud_components.py
git rm tests/test_simcloud_water_conservation.py
git commit -m "refactor(clouds): drop SimCloudCondensation and fix Emanuel autoconversion docstring

- Remove SimCloudCondensation and its tracer-leaking test (replaced by SundqvistCondensation in Part 4); keep HuangCondensation exported
- Correct EmanuelConvection docstring: autoconversion thresholds apply to cloud condensate, not water vapour

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 3 (Spec Part 2): Fix `BucketHydrology` `area_type` masking and add `stratiform_precipitation_rate` to `GridScaleCondensation`

**Files:**
- Modify: `climt/_components/bucket_hydrology/component.py`
- Modify: `climt/_components/grid_scale_condensation.py`
- Modify: `tests/test_bucket_hydrology.py`
- Modify: `tests/test_bucket_fluxes.py`
- Modify: `tests/test_bucket_two_layer.py`
- Modify: `tests/test_components.py` (`TestBucketHydrology`, `TestBucketHydrologyTwoLayer`)
- Modify: `tests/cached_component_output/TestGridScaleCondensation-*.cache` (add new diagnostic key)
- Test: `tests/test_bucket_fluxes.py`, `tests/test_gsc_optimization.py`

**Interfaces:**
- Consumes: `BucketHydrology` (`area_type`), `GridScaleCondensation`
- Produces:
  - `BucketHydrology`: `beta = 1` on `sea` and `land_ice`; `surface_temperature` and soil moisture evolve on `area_type == "land"` only (both 1-layer and 2-layer).
  - `GridScaleCondensation.diagnostic_properties['stratiform_precipitation_rate'] = {'dims': ['*'], 'units': 'm s^-1'}` equal to `precipitation_amount / (rho_w * dt)`.

- [ ] **Step 1: Write failing tests for `BucketHydrology` `area_type` behavior and `GridScaleCondensation.stratiform_precipitation_rate`**

Add to `tests/test_bucket_fluxes.py`:
```python
@pytest.mark.parametrize("area_type", ["sea", "land_ice"])
def test_sea_and_land_ice_have_beta_one_and_static_state(area_type):
    """On sea and land_ice, beta=1 even when soil_moisture=0, and surface_temperature
    and soil moisture do not evolve."""
    comp, state = _flux_state(soil_moisture=0.0)
    state["area_type"].values[:] = area_type
    state["downwelling_shortwave_flux_in_air"].values[:] = 400.0
    state["stratiform_precipitation_rate"].values[:] = 1e-5
    t0 = state["surface_temperature"].values.copy()
    w0 = state["lwe_thickness_of_soil_moisture_content"].values.copy()
    diag, new = comp(state, timedelta(seconds=600))
    rho, wind, _, d_q = _expected_terms(state)
    expected_lh = LATENT_HEAT * rho * BULK_COEFFICIENT * wind * d_q
    np.testing.assert_allclose(_scalar(diag["surface_upward_latent_heat_flux"]), expected_lh, rtol=1e-10)
    np.testing.assert_array_equal(new["surface_temperature"].values, t0)
    np.testing.assert_array_equal(new["lwe_thickness_of_soil_moisture_content"].values, w0)

def test_mixed_area_type_grid_evolves_land_only_and_handles_bytes_and_str():
    """On a 3-cell grid [sea, land, land_ice] (tested as S100 bytes and U10 str),
    only the land cell changes temperature/soil moisture and applies beta < 1."""
```

Add to `tests/test_gsc_optimization.py`:
```python
def test_gsc_emits_stratiform_precipitation_rate_and_feeds_bucket_hydrology():
    """stratiform_precipitation_rate == precipitation_amount / (rho_w * dt),
    works with UnytTimeDelta, and increases BucketHydrology land soil moisture."""
    # Run GridScaleCondensation with dt = timedelta(minutes=10) AND with UnytTimeDelta(minutes=10).
    # Assert 'stratiform_precipitation_rate' in diagnostics and equals
    # precipitation_amount / (rho_water * 600.0) to rtol=1e-10.
    # Feed diagnostic into BucketHydrology (area_type='land', soil_moisture=0.05) -> soil moisture increases.
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_bucket_fluxes.py tests/test_gsc_optimization.py -v`
Expected: FAIL.

- [ ] **Step 3: Implement `area_type` masking in `BucketHydrology` and `stratiform_precipitation_rate` in `GridScaleCondensation`, and update land-test fixtures**

- In `climt/_components/bucket_hydrology/component.py`:
  - Normalize `area = np.asarray(state["area_type"]).astype(str)` and `is_land = (area == "land")`.
  - Compute `beta_factor = np.ones(soil_moisture.shape)` and apply the `soil_moisture <= self._g * self._smax` ramp ONLY on `is_land & (soil_moisture <= self._g * self._smax)`.
  - In both `num_layers == 1` and `num_layers == 2`: compute updated `surface_temperature`, `lwe_thickness_of_soil_moisture_content` (and `deep_soil_moisture_content`, `deep_soil_temperature`, `runoff_rate` for 2-layer), then keep non-land cells equal to their input state (`np.where(is_land, updated, original)` and `runoff = np.where(is_land, runoff, 0.0)`).
- In `climt/_components/grid_scale_condensation.py`:
  - Add `"stratiform_precipitation_rate": {"dims": ["*"], "units": "m s^-1"}` to `diagnostic_properties`.
  - Read `self._rho_water = float(get_constant("density_of_liquid_water", "kg m^-3"))` in `_update_constants()`.
  - Compute `dt = float(timestep.total_seconds())` and `precip_rate = precip / (self._rho_water * dt)` in `array_call`.
- Update existing land-bucket test fixtures to set `state["area_type"].values[:] = "land"` in `tests/test_bucket_hydrology.py`, `tests/test_bucket_fluxes.py` (`_flux_state`), `tests/test_bucket_two_layer.py`, and `tests/test_components.py` (`TestBucketHydrology`, `TestBucketHydrologyTwoLayer`, overriding `get_1d_input_state`/`get_3d_input_state` just as `TestSecondBEST` does).
- Refresh `tests/cached_component_output/TestGridScaleCondensation-*.cache` (verify old keys match prior values to machine precision before writing new caches).

- [ ] **Step 4: Run tests to verify they pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_bucket_hydrology.py tests/test_bucket_fluxes.py tests/test_bucket_two_layer.py tests/test_gsc_optimization.py tests/test_components.py -k "Bucket or GridScale" -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/bucket_hydrology/component.py climt/_components/grid_scale_condensation.py tests/test_bucket_hydrology.py tests/test_bucket_fluxes.py tests/test_bucket_two_layer.py tests/test_gsc_optimization.py tests/test_components.py tests/cached_component_output/TestGridScaleCondensation-*.cache
git commit -m "fix(surface): mask BucketHydrology by area_type and emit stratiform_precipitation_rate

- BucketHydrology: beta=1 on sea and land_ice; surface_temperature and soil moisture evolve on land only
- GridScaleCondensation: add stratiform_precipitation_rate (m s^-1) diagnostic for BucketHydrology
- Set area_type='land' in land-bucket tests and refresh GridScaleCondensation caches

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 4 (Spec Part 2): Fix `LagrangianPressureTendency` meridional derivatives on Gaussian latitude grids

**Files:**
- Modify: `climt/_components/lagrangian_pressure_tendency.py:72-96`
- Test: `tests/test_simcloud_components.py`

**Interfaces:**
- Consumes: `LagrangianPressureTendency(ny, nx)`
- Produces: Accurate non-uniform-latitude meridional derivatives via `np.gradient(..., lat[:, 0], axis=1)` and safe handling of `ny == 1`.

- [ ] **Step 1: Write failing analytic Gaussian-grid test and `ny=1` edge-case test**

Add to `tests/test_simcloud_components.py`:
```python
def test_omega_meridional_divergence_and_pressure_advection_on_gaussian_grid():
    """Analytic divergent meridional flow v = A * sin(2 * lat), u = 0 on a non-uniform
    Gaussian latitude grid (ny=32, nx=16) plus meridional p(lat) gradient.
    Uniform-dlat finite differences fail near the poles; np.gradient(..., lat[:, 0], axis=1)
    matches the analytic divergence and v * dp/dy to high accuracy."""
    # Build Gaussian grid (nx=16, ny=32, nz=10).
    # Case 1 (uniform p): v = 10 * sin(2 * lat), analytic div = (10 / (a cos lat)) * d(sin(2 lat) cos lat)/d(lat)
    #   = (10 / (a cos lat)) * (2 cos(2 lat) cos lat - sin(2 lat) sin lat).
    #   Assert interior latitudes (j=1..-2) match -p_mid * div to rtol=2e-2 (old uniform dlat has >15% error).
    # Case 2 (v = 10, p = p0 * (1 + 0.01 * sin(lat)), uniform dp): check v * dpdy term against analytic v * p0 * 0.01 * cos(lat) / a.

def test_omega_handles_single_latitude_grid():
    """ny == 1 (zonal slice) does not crash np.gradient and yields finite omega."""
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_simcloud_components.py -k "omega" -v`
Expected: FAIL on Gaussian-grid accuracy and `ny == 1`.

- [ ] **Step 3: Fix meridional derivatives in `climt/_components/lagrangian_pressure_tendency.py`**

Replace `dlat = lat[1, 0] - lat[0, 0]` and the two `np.gradient(..., axis=1) / (dlat * ...)` calls:
- If `ny > 1`: `lat_1d = lat[:, 0]`, `dVdy = np.gradient(V * coslat, lat_1d, axis=1) / (self._radius * coslat)`, `dpdy = np.gradient(p, lat_1d, axis=1) / self._radius`.
- If `ny == 1`: `dVdy = np.zeros_like(V)`, `dpdy = np.zeros_like(p)`.
- Also guard `nx == 1`: `dUdx = np.zeros_like(U)`, `dpdx = np.zeros_like(p)`.

- [ ] **Step 4: Run tests to verify they pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_simcloud_components.py -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/lagrangian_pressure_tendency.py tests/test_simcloud_components.py
git commit -m "fix(omega): use non-uniform latitude coordinates in LagrangianPressureTendency

Replace constant dlat with np.gradient(..., lat[:, 0], axis=1) so meridional
divergence and pressure advection are accurate on GFS Gaussian grids, and guard
ny == 1 / nx == 1 edge cases.

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 5 (Spec Part 2): Add SimCloud, `LagrangianPressureTendency`, `SurfaceSpecificHumidity`, RRTMG McICA, and present-day CO₂ to `examples/full_gcm_land_ocean_ice.py`

**Files:**
- Modify: `examples/full_gcm_land_ocean_ice.py`
- Create: `tests/test_full_gcm_example.py`

**Interfaces:**
- Consumes: `SimCloud` (Task 1), `BucketHydrology` + `GridScaleCondensation` (Task 3), `LagrangianPressureTendency` (Task 4), `SurfaceSpecificHumidity`
- Produces:
  - `build_model(nx, ny, timestep, radiation_interval, clouds="simcloud", co2_ppm=400.0, qcl_val=0.18)`
  - `set_boundary_conditions(state, mask, co2_ppm=400.0)`
  - `step(state, dycore, pre_step_diagnostics, timestep)` (calls `insolation`, `ocean`, `surface_humidity`, and when `clouds == "simcloud"`, `omega`, `simcloud`, in order before `dycore`)
  - CLI flags `--clouds {simcloud,none}` (default `simcloud`), `--co2-ppm` (default `400.0`), `--qcl-val` (default `0.18`)

- [ ] **Step 1: Write failing smoke test for `examples/full_gcm_land_ocean_ice.py`**

Create `tests/test_full_gcm_example.py`:
```python
@pytest.mark.parametrize("clouds", ["simcloud", "none"])
def test_full_gcm_land_ocean_ice_smoke(clouds):
    """4-step integration on a small GFS grid with clouds='simcloud' and clouds='none':
    - Stays finite
    - SurfaceSpecificHumidity updates surface_specific_humidity (tropical ocean > 0.015 kg/kg, not frozen 0.006)
    - CO2 equals 400 ppm
    - RRTMG LW/SW run with mcica=True and cloud_overlap_method='maximum_random'
    - clouds='simcloud' produces nonzero cloud cover and in-cloud water paths; clouds='none' keeps cover == 0
    - stratiform_precipitation_rate is present in state"""
```
Skip cleanly if `not climt.has_fortran_extensions()` or `gfs_dynamical_core` cannot be imported.

- [ ] **Step 2: Run test to verify it fails**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_full_gcm_example.py -v`
Expected: FAIL (`build_model` does not accept `clouds` / `co2_ppm` / `qcl_val`, RRTMG has `mcica=False`).

- [ ] **Step 3: Update `examples/full_gcm_land_ocean_ice.py`**

- In `build_model(nx, ny, timestep, radiation_interval, clouds="simcloud", co2_ppm=400.0, qcl_val=0.18)`:
  - Validate `clouds in ("simcloud", "none")`.
  - Construct `RRTMGLongwave(mcica=True, cloud_overlap_method="maximum_random")` and `RRTMGShortwave(mcica=True, cloud_overlap_method="maximum_random")`.
  - Build ordered pre-dycore diagnostic list: `[insolation, ocean, SurfaceSpecificHumidity()]` plus `[LagrangianPressureTendency(ny=ny, nx=nx), SimCloud(qcl_val=qcl_val)]` when `clouds == "simcloud"`.
  - Document in module docstring: pre-dycore ordering removes the 1–2 step lag and avoids `dims: ['*']` vs `['lat', 'lon']` conflicts; `GridScaleCondensation` uses Bolton `q_sat` while `SimCloud` uses Huang `q_sat` (small, documented difference); CO₂ is set to 400 ppm (CERES period) while ozone uses climt's single bundled profile (known limitation).
- In `set_boundary_conditions(state, mask, co2_ppm=400.0)`:
  - Set `state["mole_fraction_of_carbon_dioxide_in_air"].values[:] = co2_ppm * 1e-6`.
  - Remove frozen `surface_specific_humidity = 0.006` (let `SurfaceSpecificHumidity` set it in `step()`, and initialize it once from `SurfaceSpecificHumidity()(state)` so `t=0` state is also physical).
- In `step(state, dycore, pre_step_diagnostics, timestep)`:
  - Run each diagnostic in `pre_step_diagnostics` in order via `state.update(diag(state))`, then `diagnostics, state = dycore(state, timestep)`, `state.update(diagnostics)`, `state["time"] += timestep`.
- Update `main()` CLI with `--clouds` (`choices=("simcloud", "none")`, default `"simcloud"`), `--co2-ppm` (default `400.0`), `--qcl-val` (default `0.18`).

- [ ] **Step 4: Run pytest smoke test AND example CLI smoke test**

Run:
1. `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_full_gcm_example.py -v`
2. `PYTHONPATH=$PWD conda run -n climt-dev python examples/full_gcm_land_ocean_ice.py --clouds simcloud`
3. `PYTHONPATH=$PWD conda run -n climt-dev python examples/full_gcm_land_ocean_ice.py --clouds none`
Expected: All PASS and stay finite with realistic `T_surf` and nonzero clouds in `simcloud` mode.

- [ ] **Step 5: Commit**

```bash
git add examples/full_gcm_land_ocean_ice.py tests/test_full_gcm_example.py
git commit -m "feat(examples): wire SimCloud, omega, surface humidity, and RRTMG McICA into Earth GCM

- Add --clouds simcloud|none (default simcloud), --co2-ppm (default 400), --qcl-val
- Run Instellation, DataOcean, SurfaceSpecificHumidity, LagrangianPressureTendency, and SimCloud in order before dycore
- Enable RRTMG McICA with maximum_random cloud overlap
- Add fast pytest smoke test covering both cloud modes

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 6 (Spec Part 3): STOP GATE — Observational evaluation and single-knob `qcl_val` tuning for the paper

> **STOP AND ASK JOY BEFORE STARTING THIS TASK.**
> Do not download any observational dataset automatically. When execution reaches Task 6, stop and ask Joy for:
> 1. Observational dataset paths / download permission: CERES EBAF-TOA climatology (SW, LW, net CRE) and observed total cloud cover (CERES-MODIS, ISCCP-H, or CALIPSO-GOCCP).
> 2. Whether to pause here for a PR of Parts 1–3, or continue straight to Parts 4–6 while awaiting data.

**Files (once unblocked):**
- Modify: `climt/_components/simcloud/component.py` (add `compute_max_random_total_cover` helper if useful, or place in evaluation utility)
- Create: `scripts/experiments/tune_simcloud_earth.py`
- Create: `scripts/experiments/plot_simcloud_evaluation.py`
- Outputs: `debug_data/simcloud_cre_zonal.png`, `debug_data/simcloud_cre_cover_maps.png`, `debug_data/simcloud_summary_table.md`
- Test: `tests/test_simcloud_components.py` (unit test for `compute_max_random_total_cover`)

**Interfaces:**
- Consumes: `examples/full_gcm_land_ocean_ice.py` (Task 5), observational datasets supplied by Joy
- Produces: Tuned `qcl_val` (recorded with rationale), model-vs-CERES CRE & total cloud cover figures (raw and `τ > 0.3` filtered) and discrepancy table in `debug_data/`.

- [ ] **Step 1: Write failing unit test for maximum-random overlap total cloud cover (`compute_max_random_total_cover`)**

Assert: all-clear gives `0.0`; single overcast layer gives `1.0`; two adjacent cloudy layers `(0.4, 0.7)` give `max = 0.7`; two layers separated by a clear layer `(0.4, 0.0, 0.7)` give `1 - (1 - 0.4)*(1 - 0.7) = 0.82`; optical-depth threshold filter zeroes layers with `tau <= 0.3`.

- [ ] **Step 2: Run test to verify it fails, implement `compute_max_random_total_cover`, and verify pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_simcloud_components.py -k "max_random" -v`

- [ ] **Step 3: Measure spin-up timescale, sweep `qcl_val` to match CERES global-mean net CRE, and run long evaluation**

Implement `scripts/experiments/tune_simcloud_earth.py` (fixed RH_c profile; tune ONLY `qcl_val`; log spin-up adjustment curve, chosen spin-up + averaging window, and tuned `qcl_val`) and `scripts/experiments/plot_simcloud_evaluation.py` (zonal-mean SW/LW/net CRE vs CERES; maps of net CRE and total cloud cover — raw and `τ > 0.3` — vs observations; global-mean table stating discrepancies next to CERES ~2–4 W m⁻² uncertainty and COSP caveat).

- [ ] **Step 4: Verify figures & summary table generated in `debug_data/` and commit scripts**

```bash
git add climt/_components/simcloud/component.py tests/test_simcloud_components.py scripts/experiments/tune_simcloud_earth.py scripts/experiments/plot_simcloud_evaluation.py
git commit -m "feat(experiments): add SimCloud Earth tuning and CERES evaluation scripts

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 7 (Spec Part 4): `InCloudWaterPath` cloud-optics adapter diagnostic

**Files:**
- Create: `climt/_components/in_cloud_water_path.py`
- Modify: `climt/_components/__init__.py`
- Modify: `climt/__init__.py`
- Test: `tests/test_in_cloud_water_path.py`

**Interfaces:**
- Consumes: Grid-mean `cloud_liquid_water_mixing_ratio`, `cloud_ice_mixing_ratio`, `cloud_area_fraction_in_atmosphere_layer`, `air_pressure_on_interface_levels`
- Produces:
  - `InCloudWaterPath(min_cloud_fraction=1e-4, reff_liq=14.0, reff_ice=25.0, **kwargs)` (`DiagnosticComponent`)
  - Diagnostics: `mass_content_of_cloud_liquid_water_in_atmosphere_layer` (`kg m^-2`), `mass_content_of_cloud_ice_in_atmosphere_layer` (`kg m^-2`), `cloud_water_droplet_radius` (`micrometer`), `cloud_ice_particle_size` (`micrometer`), `radiatively_ignored_condensate_path` (`dims: ['*'], units: 'kg m^-2'`)

- [ ] **Step 1: Write failing tests for `InCloudWaterPath`**

Create `tests/test_in_cloud_water_path.py`:
```python
def test_in_cloud_water_path_divides_by_cloud_fraction_above_floor():
    """Where b >= min_cloud_fraction, LWP = (q_c / b) * dp / g and IWP = (q_i / b) * dp / g;
    particle sizes match reff_liq and reff_ice."""

def test_in_cloud_water_path_zeros_below_floor_and_reports_ignored_column_mass():
    """Where b < min_cloud_fraction, LWP == IWP == 0 and radiatively_ignored_condensate_path
    equals sum((q_c + q_i) * dp / g) over those layers."""

def test_in_cloud_water_path_clamps_negative_condensate_safely():
    """Negative q_c / q_i (spectral Gibbs ringing) produce 0 LWP/IWP and 0 ignored mass, no NaNs."""

def test_in_cloud_water_path_is_exported_and_listed():
    assert hasattr(climt, "InCloudWaterPath")
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_in_cloud_water_path.py -v`
Expected: FAIL (`ImportError` / `AttributeError`).

- [ ] **Step 3: Implement `InCloudWaterPath` in `climt/_components/in_cloud_water_path.py` and export**

- `dp = np.abs(np.diff(p_int, axis=0))`, `g = get_constant("gravitational_acceleration", "m/s^2")`.
- `qc = np.maximum(q_c, 0.0)`, `qi = np.maximum(q_i, 0.0)`.
- `cloudy = b >= self._min_cf`.
- `safe_b = np.where(cloudy, b, 1.0)`.
- `lwp = np.where(cloudy, (qc / safe_b) * dp / g, 0.0)`, `iwp = np.where(cloudy, (qi / safe_b) * dp / g, 0.0)`.
- `ignored = np.sum(np.where(cloudy, 0.0, (qc + qi) * dp / g), axis=0)`.
- Export in `climt/_components/__init__.py` and `climt/__init__.py`.

- [ ] **Step 4: Run tests to verify they pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_in_cloud_water_path.py tests/test_list_components.py tests/test_no_scipy_import.py -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/in_cloud_water_path.py climt/_components/__init__.py climt/__init__.py tests/test_in_cloud_water_path.py
git commit -m "feat(clouds): add InCloudWaterPath diagnostic adapter for RRTMG

Converts grid-mean cloud liquid/ice mixing ratios and cloud fraction into
RRTMG's in-cloud water paths (q / b) * dp / g with a min_cloud_fraction floor
and reports radiatively ignored condensate mass.

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 8 (Spec Part 4): `SundqvistCondensation` microphysics kernels (SBK89 §3 + equilibrium §4, Numba & NumPy)

**Files:**
- Create: `climt/_components/sundqvist_condensation.py`
- Test: `tests/test_sundqvist_condensation.py`

**Interfaces:**
- Consumes: `_huang_q_sat_and_slope` from `climt._components.simcloud.condensation`
- Produces:
  - `SundqvistParams(NamedTuple)` (`Cpd, Lv, Lf, g, rho_w, T_min, T_max, epsilon, c0, mr, C1, C2, kE, use_autoconversion, use_coalescence, use_cold_microphysics, use_rain_evaporation, use_fill_term, use_phase_split`)
  - `_sundqvist_step_kernel(T, qv, qc, qi, p, p_int, M, u00_col, dt, params)` (Numba `@jit_compile(parallel=True, cache=True)`) and `_sundqvist_step_numpy(...)` (exact pure-NumPy reference for parity tests)
  - `_equilibrium_step_kernel(T, qv, qc, qi, p, p_int, u00_col, dt, params)` (equations note §4 safeguarded Newton-bisection + Steps 4–5)
  - Returns `(T_new, qv_new, qc_new, qi_new, b_out, precip_amt, precip_rate, snowfall_amt, guard_amt, shortfall_amt)`

- [ ] **Step 1: Write failing tests for equations note §5 tests 1, 6, 7, and 9 (kernel parity)**

Create `tests/test_sundqvist_condensation.py`:
```python
def test_cover_identity_matches_sbk89_eq_3_13():
    """§5 test 1: output b equals 1 - sqrt((1 - U) / (1 - u00)) for U > u00 else 0, to round-off."""

def test_conservation_water_and_frozen_moist_enthalpy_all_switches_on():
    """§5 test 6: at dt = 1200 s with all switches on (including negative initial tracers,
    warm rain, cold snow, evaporation, and supersaturation guard):
    - sum((qv + qc + qi) * dp / g) + precip_amount is conserved to < 1e-12
    - sum((Cpd * T + Lv * qv - Lf * qi) * dp / g) - Lf * snowfall_amount is conserved to < 1e-10 relative."""

def test_physical_limits_sbk89():
    """§5 test 7:
    - U <= u00 with m > 0 gives b == 0, m == 0 (E_c evaporates condensate) and exact enthalpy conservation
    - b -> 1 as U -> 1
    - m / b << m_rF gives negligible autoconversion (< 1e-6 of m)
    - rain evaporation is identically 0 at U == 1 or b == 1
    - m >= 0 at dt = 1200 s even for large m and strong F_co * F_BF / F_Ci
    - cold microphysics (T = 225 K < 233 K) accelerates ice fallout via F_Ci and 5x c0."""

@pytest.mark.skipif(not HAS_NUMBA, reason="needs numba")
def test_sundqvist_numba_vs_numpy_parity():
    """§5 test 9 (kernel): numba and numpy kernels agree to atol=1e-12 across warm, mixed, cold, dry,
    and supersaturated columns."""

def test_equilibrium_kernel_conservation_and_cover_identity():
    """§4 equilibrium closure conserves water & frozen moist enthalpy and satisfies cover (3.13)."""
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_sundqvist_condensation.py -v`
Expected: FAIL (`ModuleNotFoundError`).

- [ ] **Step 3: Implement `SundqvistParams`, `_sundqvist_step_kernel`, `_sundqvist_step_numpy`, and `_equilibrium_step_kernel` in `climt/_components/sundqvist_condensation.py`**

Implement Steps 2–6 of `docs/superpowers/specs/2026-12-12-sundqvist-equations-note.md` §3 verbatim:
- Step 2: borrow negative `qc`/`qi` from `qv` (adjusting `T` by `Lv`/`Lv + Lf`, clipping any `qv < 0` shortfall into `shortfall_amt`); compute `q_s` via `_huang_q_sat_and_slope`; where `qv / q_s <= u00` and `m > 0`, evaporate all `m` (`E_c`).
- Step 3: where `U > u00`, compute `b` from (3.13) with `U_eff = min(U, 1.0)`, `dU` from (3.20) with `E_0 = 0` and optional `m / b` fill term, `C` from (3.17) capped at `C >= -m` and `C <= qv`; update `qv -= C`, `m += C`, `T += (Lv / Cpd) * C`.
- Step 4: phase split `f_liq = clip((T - T_min) / (T_max - T_min), 0, 1)` (or `1.0` if `not use_phase_split`), `qi_new = (1 - f_liq) * m`, `qc_new = f_liq * m`, `T += (Lf / Cpd) * (qi_new - qi_old)`.
- Step 5 (top-down `k = nlev - 1 .. 0`): carry `rain_flux`, `snow_flux`; compute `F_co` (3.2a), `F_BF` (3.2b for `T >= 250 K`) or `F_Ci` (3.3a,b) + linear `1 -> 5` `c0` factor (`250 K -> 232 K`, held at `5` below) for `T < 250 K`; exponential autoconversion `m_new = m * exp(-k_auto * dt)` where `b > 0`; rain/snow evaporation (3.4a) capped at arriving flux and `max(q_s - qv, 0)` split proportionally between rain (`Lv`) and snow (`Lv + Lf`). Surface diagnostics: `precip_amt`, `precip_rate = (rain + snow) / rho_w`, `snowfall_amt`.
- Step 6: supersaturation guard via Newton with `_huang_q_sat_and_slope` (preserving `Cpd * T + Lv * qv - Lf * qi` identically), reporting column `guard_amt`.
- Recompute output `b` from (3.13) at the post-Step-6 `U`.
- Implement §4 equilibrium closure solving `Cpd * T* - Lv * m - Lf * (1 - f_liq(T*)) * m = s` with safeguarded Newton-bisection, followed by Steps 4–5.

- [ ] **Step 4: Run tests to verify they pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_sundqvist_condensation.py -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/sundqvist_condensation.py tests/test_sundqvist_condensation.py
git commit -m "feat(clouds): implement Sundqvist SBK89 and equilibrium microphysics kernels

Implement §3 (Steps 2-6) and §4 of the Sundqvist equations note with numba
compilation, pure-numpy fallback, exact water and frozen moist enthalpy
conservation, cold microphysics (F_BF / F_Ci), and all teaching switches.

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 9 (Spec Part 4): `SundqvistCondensation` Sympl `Stepper`, time-keyed memory, full §5 verification, and GFS smoke run

**Files:**
- Modify: `climt/_components/sundqvist_condensation.py` (add `SundqvistCondensation(Stepper)`)
- Modify: `climt/_components/__init__.py`
- Modify: `climt/__init__.py`
- Test: `tests/test_sundqvist_condensation.py`

**Interfaces:**
- Consumes: Kernels from Task 8; `HuangCondensation` (null limit test); `InCloudWaterPath` (Task 7)
- Produces:
  - `SundqvistCondensation(u00=0.85, land_u00=0.75, use_land_u00=False, c0=1e-4, mr=3e-4, C1=300.0, C2=0.5, kE=1e-5, output_cloud_fraction=True, closure="sbk89", use_autoconversion=True, use_coalescence=True, use_cold_microphysics=True, use_rain_evaporation=True, use_fill_term=True, use_phase_split=True, **kwargs)`
  - `SundqvistCondensation.reset_memory()`
  - `require_cloud_tracers_registered()` / GFS missing-tracer guard

- [ ] **Step 1: Write failing tests for equations note §5 tests 2, 3, 4, 5, 8, 9 (GFS smoke) and review-focus items**

Add to `tests/test_sundqvist_condensation.py`:
```python
def test_null_limit_u00_to_one_matches_huang_condensation():
    """§5 test 2: u00 = 1 - 1e-9, use_autoconversion=False, supersaturated start ->
    output T and q_v match HuangCondensation to rtol=1e-6."""

def test_memory_measures_known_forcing_and_tracks_sbk89_reference():
    """§5 test 3: drive a single column with constant A_q (then constant A_T) between calls.
    Measured M from call 2 onward matches SBK89 (3.18) to rtol=1e-12, and condensate history
    tracks a test-local reference integrator of (3.17)-(3.20) to O(dt)."""

def test_equilibrium_crosscheck_and_fill_term_ratio():
    """§5 test 4: starting on §2 equilibrium:
    - use_fill_term=False tracks equilibrium to O(dt) under moistening and within
      (1 - u00) * b * (1 - b) / U under cooling.
    - use_fill_term=True condenses at ratio (3 - 2*b) / (2 - b) relative to fill-off
      while on equilibrium."""

def test_memory_hygiene_same_time_first_call_shape_change_and_non_monotonic():
    """§5 test 5 + Review Focus:
    - first call has M == 0
    - repeated call at same state['time'] returns bit-identical outputs and leaves memory untouched
    - grid shape change resets memory (M == 0)
    - missing time or t_now < t_prev resets memory safely without ZeroDivisionError or NaN
    - UnytTimeDelta works without unit errors."""

def test_timestep_convergence_one_day_single_column():
    """§5 test 8: halving dt (1200 s -> 600 s -> 300 s) over 1 day under steady forcing
    converges monotonically with |result(600) - result(300)| < 0.05 * |result(300)|."""

def test_output_cloud_fraction_false_and_class_dict_isolation():
    """output_cloud_fraction=False omits cloud_area_fraction_in_atmosphere_layer without
    mutating SundqvistCondensation.diagnostic_properties; use_land_u00=True applies 0.75 on land
    and 0.85 on sea without mutating class input_properties."""

def test_sundqvist_gfs_smoke_with_tracers_and_error_without():
    """§5 test 9: in try/finally resetting sympl tracers/packers:
    - Without registered tracers, pairing with GFS raises a clear error mentioning register_tracer.
    - With cloud_liquid_water_mixing_ratio and cloud_ice_mixing_ratio registered,
      GFSDynamicalCore([TimeDifferencingWrapper(SundqvistCondensation())]) runs 4 steps cleanly,
      stays finite, and produces nonzero cloud condensate."""
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_sundqvist_condensation.py -v`
Expected: FAIL (`SundqvistCondensation` not defined).

- [ ] **Step 3: Implement `SundqvistCondensation` in `climt/_components/sundqvist_condensation.py` and export**

- Copy `input_properties` when `use_land_u00=True` (adding `'area_type'`); copy `diagnostic_properties` when `not output_cloud_fraction` (dropping `'cloud_area_fraction_in_atmosphere_layer'`).
- Implement Step 0 and Step 1 memory logic in Python inside `array_call`:
  - Read `t_now = state.get("time")`.
  - If `self._closure == "sbk89"`:
    - Check `_t_prev` and `_shape_prev == T.shape`.
    - If `t_now is None` or `_t_prev is None` or shape changed: `M = np.zeros_like(T)`, `should_update = (t_now is not None)`.
    - Else if `t_now == _t_prev`: `M = _M_prev`, `should_update = False`.
    - Else: compute `dt_mem = float((t_now - _t_prev).total_seconds())` (numeric fallback if scalar float); if `dt_mem <= 0.0`, reset memory (`M = 0`), else compute `M` per equations note §3 Step 1 using `_huang_q_sat_and_slope` at current `(T, p)` and `U = qv / q_s`; `should_update = True`.
  - Call `_sundqvist_step_kernel` (or `_equilibrium_step_kernel` when `closure == "equilibrium"`), coerce `dt = float(timestep.total_seconds())`.
  - When `should_update`, store copies of `t_now`, input `(qv, T, p)`, increment `(qv_new - qv, T_new - T)`, `M`, and `T.shape`.
- Add clear check when `SundqvistCondensation` is used with GFS without tracers registered (check `GFSDynamicalCore`'s behavior during implementation; if `GFSDynamicalCore` does not already raise a clear error, check `require_registered_tracers` or check in a helper/hook when `TimeDifferencingWrapper` / GFS calls it with 3-D GFS state or document & raise a clear `RuntimeError` — report exact `GFSDynamicalCore` behavior if unexpected).
- Export `SundqvistCondensation` in `climt/_components/__init__.py` and `climt/__init__.py`.

- [ ] **Step 4: Run tests to verify they pass**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_sundqvist_condensation.py tests/test_list_components.py tests/test_no_scipy_import.py -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/sundqvist_condensation.py climt/_components/__init__.py climt/__init__.py tests/test_sundqvist_condensation.py
git commit -m "feat(clouds): add SundqvistCondensation stepper with time-keyed SBK89 memory

- Add SundqvistCondensation(Stepper) implementing literal SBK89 (§3) and optional equilibrium (§4)
- Measure moisture supply M from remembered input minus own increment, keyed on state['time']
- Emit precipitation_amount, stratiform_precipitation_rate, snowfall_amount, guard diagnostics, and optional cloud cover
- Verify all §5 tests including GFS smoke run with clean tracer reset

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 10 (Spec Part 5): Emanuel condensate detrainment in Python/Numba (`pure_python_v3.py`) and JAX (`kernel_jax.py`)

**Files:**
- Modify: `climt/_components/emanuel/pure_python_v3.py`
- Modify: `climt/_components/emanuel/kernel_jax.py`
- Create: `tests/test_emanuel_detrainment.py`

**Interfaces:**
- Consumes: `SundqvistCondensation` (Task 9, for coupled column energy/water check), `get_constant("latent_heat_of_fusion", "J/kg")`
- Produces:
  - `EmanuelConvectionPython(detrain_condensate=False, **kwargs)`: when True, instance copies `tendency_properties` and adds `cloud_liquid_water_mixing_ratio` and `cloud_ice_mixing_ratio` (`kg/kg s^-1`); docstring states detrainment-only (no `NTRA` tracer transport).
  - `emanuel_convect_jax(..., detrain_condensate=False, lf=333550.0, t_min=233.15, t_max=268.15)` with `detrain_condensate` as static JIT argument.

- [ ] **Step 1: Write failing tests for Emanuel detrainment (Numba & JAX)**

Create `tests/test_emanuel_detrainment.py`:
```python
def test_emanuel_python_detrain_off_unchanged_and_no_class_dict_mutation():
    """Creating EmanuelConvectionPython(detrain_condensate=True) does not mutate the class
    tendency_properties; detrain_condensate=False matches baseline tendencies."""

def test_emanuel_python_detrain_conserves_frozen_enthalpy_and_water():
    """With detrain_condensate=True on unstable/moist columns:
    - FQL + FQI > 0 in convective layers
    - Column integral sum((CPN * FT + LV * FQ - LF * FQI) * dp) matches option-off
      sum((CPN * FT + LV * FQ) * dp) to atol=1e-10
    - Column total water sum((FQ + FQL + FQI) * dp) matches option-off sum(FQ * dp)
      within 1e-3 relative (INB FRAC LV ratio tolerance), and < 1e-12 when FRAC == 0."""

def test_emanuel_detrain_nent_zero_uses_one_minus_ep_clw():
    """Construct a convective column where NENT[i] == 0 at an active level i with EP[i] > 0:
    verify retained condensate at k == i is (1 - EP[i]) * CLW[i], not ELIJ[i, i] == CLW[i]
    (no double-counting of precipitated EP[i] * CLW[i])."""

def test_emanuel_jax_vs_numba_detrain_parity():
    """Numba and JAX EmanuelConvectionPython(detrain_condensate=True) agree to atol=1e-10, rtol=1e-10
    on FT, FQ, FU, FV, FQL, FQI and all diagnostics across moist/unstable/NENT==0 columns."""

def test_coupled_emanuel_detrain_and_sundqvist_column_budget():
    """Coupled EmanuelConvectionPython(detrain_condensate=True) + SundqvistCondensation column step:
    water closes to < 1e-12 and frozen moist enthalpy closes within stated tolerance (< 1% of
    convective enthalpy exchange, accounting for Emanuel's CPN(q)/LV(T) vs Sundqvist's constant Cpd/Lv)."""
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_emanuel_detrainment.py -v`
Expected: FAIL (`detrain_condensate` not accepted / missing `FQL`/`FQI`).

- [ ] **Step 3: Implement `detrain_condensate` in `pure_python_v3.py` and `kernel_jax.py`**

Apply the 4 exact spec changes in both `_convect_functional_np` and `_convect_functional_jax` (gated by `detrain_condensate`, static arg in JAX):
1. Accumulate `FQL`, `FQI` from retained condensate (split by `f_liq(T[i]) = clip((T[i] - 233.15) / (268.15 - 233.15), 0, 1)`), and subtract `FQL + FQI` from `FQ`:
   - `i = 0`, `j = 1..INB`: `ELIJ[j, 0]`
   - `i = 1..INB`, `k < i`: `min(ELIJ[k, i], (1.0 - EP[i]) * CLW[i])`
   - `i = 1..INB`, `k == i`: `(1.0 - EP[i]) * CLW[i]` (NOT `ELIJ[i, i]`)
   - `i = 1..INB`, `k > i`: `ELIJ[k, i]`
2. Heating for `i = 0..INB`: `FT[i] += (LV[i] * FQL[i] + (LV[i] + LF) * FQI[i]) / CPN[i]`.
3. `INB` / `INB-1` `FRAC` redistribution applied to `FQL` and `FQI` with `ph_ratio = (PH[INB] - PH[INB+1]) / (PH[INB-1] - PH[INB])`.
4. Enthalpy fixer: `ENTS = sum((CPN[i] * FT[i] + LV[i] * FQ[i] - LF * FQI[i]) * dp) / DENOM2`.
- In `EmanuelConvectionPython.__init__(self, detrain_condensate=False, **kwargs)`: store `_detrain_condensate`, read `self._lf = float(get_constant("latent_heat_of_fusion", "J/kg"))`, copy `self.tendency_properties` when True, do NOT forward `detrain_condensate` to `super().__init__`.

- [ ] **Step 4: Run new and existing Emanuel parity tests**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_emanuel_detrainment.py tests/test_emanuel_v3_parity.py tests/test_emanuel_jax_parity.py tests/test_emanuel_jax_budget.py -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/emanuel/pure_python_v3.py climt/_components/emanuel/kernel_jax.py tests/test_emanuel_detrainment.py
git commit -m "feat(emanuel): add detrain_condensate option to Numba and JAX kernels

- Add EmanuelConvectionPython(detrain_condensate=False) transferring retained mixture condensate to cloud_liquid_water_mixing_ratio and cloud_ice_mixing_ratio
- Add corresponding latent heating, INB FRAC redistribution, and frozen-enthalpy ENTS fixer
- Handle k == i (NENT == 0) using (1 - EP) * CLW to avoid double-counting precipitation
- Verify Numba/JAX parity, enthalpy/water invariants, and option-off invariance

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 11 (Spec Part 5): Emanuel condensate detrainment in Fortran (`convect43c.f90`, cffi wrapper, `EmanuelConvection`)

**Files:**
- Modify: `fortran/_lib/emanuel/convect43c.f90`
- Modify: `fortran/_cffi_build.py`
- Modify: `fortran/climt_fortran/_emanuel_convection.py`
- Modify: `climt/_components/emanuel/component.py`
- Test: `tests/test_emanuel_detrainment.py`, `fortran/tests/test_parity.py`, `fortran/tests/test_climt_fortran.py`

**Interfaces:**
- Consumes: Task 10 tests & reference behavior
- Produces:
  - Fortran `bind(c, name='emanuel_convection_detrain')` alongside unchanged ABI `bind(c, name='emanuel_convection')`
  - `_emanuel_convection.convect(..., detrain_condensate=False, dql=None, dqi=None, lf=333550.0, t_min=233.15, t_max=268.15)`
  - `EmanuelConvection(detrain_condensate=False, ...)` with instance-copied `tendency_properties`

- [ ] **Step 1: Write failing Fortran detrainment & 3-way parity tests**

Add to `tests/test_emanuel_detrainment.py`:
```python
def test_emanuel_fortran_detrain_off_is_bit_for_bit_and_no_class_mutation():
    """EmanuelConvection(detrain_condensate=False) matches baseline bit-for-bit;
    detrain_condensate=True does not mutate class tendency_properties."""

def test_emanuel_fortran_matches_numba_and_jax_with_detrain_on():
    """Fortran EmanuelConvection(detrain_condensate=True) agrees with Numba and JAX
    on FT, FQ, FQL, FQI (including the NENT == 0 column) and conserves frozen moist enthalpy."""
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_emanuel_detrainment.py -k "fortran" -v`
Expected: FAIL (`detrain_condensate` unexpected keyword argument).

- [ ] **Step 3: Implement Fortran detrainment, update cffi wrapper & `EmanuelConvection`, and build in-place in worktree**

- In `fortran/_lib/emanuel/convect43c.f90`:
  - Keep `subroutine convect(...) bind(c, name='emanuel_convection')` signature 100% unchanged; delegate to internal `convect_impl(..., detrain_flag=0, ...)`.
  - Add `subroutine convect_detrain(..., LF, T_MIN, T_MAX, FQL, FQI) bind(c, name='emanuel_convection_detrain')` calling `convect_impl(..., detrain_flag=1, ...)`.
  - In `convect_impl`: implement the exact 4 changes from the spec (loop 415, loop 480, loop 490 with `k == i` vs `k > i`, FT heating, INB/INB-1 FRAC redistribution, ENTS fixer) gated by `IF (DETRAIN_FLAG .NE. 0)` so `detrain_flag == 0` is bit-for-bit identical.
- In `fortran/_cffi_build.py`: add `emanuel_convection_detrain` prototype to `EMANUEL_PROTOTYPES`.
- In `fortran/climt_fortran/_emanuel_convection.py`: load `_emanuel_convection_detrain`, add optional `detrain_condensate=False, dql=None, dqi=None, lf=333550.0, t_min=233.15, t_max=268.15` to `convect(...)`, and add `_convect_columns_detrain` numba loop.
- Build in-place inside worktree: `cd fortran && conda run -n climt-dev python setup.py build_ext --inplace`.
- In `climt/_components/emanuel/component.py`: add `detrain_condensate=False` to `EmanuelConvection.__init__`, copy `self.tendency_properties` when True, read `self._Lf = get_constant("latent_heat_of_fusion", "J/kg")`, pass `detrain_condensate=True, dql=..., dqi=..., lf=self._Lf` to `_emanuel_convection.convect` (raising a clear `RuntimeError` if an older `climt_fortran` without `detrain_condensate` support is loaded), and document `detrain_condensate` (no tracer transport).

- [ ] **Step 4: Run Fortran parity, component, and detrainment tests**

Run:
1. `PYTHONPATH=$PWD:$PWD/fortran conda run -n climt-dev python -m pytest fortran/tests/ tests/test_emanuel_detrainment.py tests/test_emanuel_v3_parity.py tests/test_emanuel_jax_parity.py tests/test_components.py -k "Emanuel or emanuel or parity or climt_fortran" -v`
Expected: PASS (Fortran option-off bit-for-bit against `cython_reference.npz`; 3-way Fortran/Numba/JAX agreement with option on).

- [ ] **Step 5: Commit**

```bash
git add fortran/_lib/emanuel/convect43c.f90 fortran/_cffi_build.py fortran/climt_fortran/_emanuel_convection.py climt/_components/emanuel/component.py tests/test_emanuel_detrainment.py
git commit -m "feat(emanuel): add detrain_condensate to Fortran convect43c and cffi wrapper

- Preserve emanuel_convection C ABI bit-for-bit when detrain_condensate=False
- Add emanuel_convection_detrain entry point and cffi/numba wrapper
- Wire detrain_condensate=False into EmanuelConvection with 3-way parity tests

Co-Authored-By: Gemini CLI <noreply@google.com>"
```

---

### Task 12 (Spec Part 6): `GrundnerCloudCover` cold-start-safe zero-condensate warning and coupling check

**Files:**
- Modify: `climt/_components/grundner_cloud_cover.py`
- Test: `tests/test_grundner_cloud_cover.py`

**Interfaces:**
- Consumes: `SundqvistCondensation(output_cloud_fraction=False)` (Task 9), `InCloudWaterPath` (Task 7)
- Produces: `GrundnerCloudCover` warning once after consecutive all-zero condensate calls (never on cold-start call 1), updated docstring.

- [ ] **Step 1: Write failing tests for cold-start-safe warning and Sundqvist + Grundner + InCloudWaterPath wiring**

Add to `tests/test_grundner_cloud_cover.py`:
```python
def test_cold_start_zero_condensate_does_not_warn_but_persistent_zero_warns_once():
    """Call 1 with all-zero condensate (cold start) emits no warning;
    call 2 with all-zero condensate emits UserWarning mentioning no component producing condensate;
    call 3 with all-zero condensate emits no second warning."""

def test_nonzero_condensate_resets_consecutive_zero_counter():
    """Zero on call 1, nonzero on call 2, zero on call 3 does not warn on call 3."""

def test_grundner_pairs_with_sundqvist_and_in_cloud_water_path():
    """SundqvistCondensation(output_cloud_fraction=False) + GrundnerCloudCover() + InCloudWaterPath()
    have disjoint diagnostic keys and produce valid nonzero cover and RRTMG water paths."""
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/test_grundner_cloud_cover.py -v`
Expected: FAIL (no warning emitted on call 2).

- [ ] **Step 3: Update `climt/_components/grundner_cloud_cover.py`**

- Update docstring to pair with `SundqvistCondensation(output_cloud_fraction=False)` and `InCloudWaterPath` (or user-supplied condensate), replacing the stale `SimCloudCondensation` reference.
- Initialize `self._zero_condensate_calls = 0` and `self._warned_zero_condensate = False` in `__init__`.
- In `array_call`: check `if np.all(q_liquid <= 0.0) and np.all(q_ice <= 0.0)`: increment `_zero_condensate_calls`; if `self._zero_condensate_calls >= 2 and not self._warned_zero_condensate`, emit `warnings.warn(..., UserWarning, stacklevel=2)` stating no component appears to be producing `cloud_liquid_water_mixing_ratio` or `cloud_ice_mixing_ratio`, and set `_warned_zero_condensate = True`. Otherwise reset `_zero_condensate_calls = 0`.

- [ ] **Step 4: Run full test suite**

Run: `PYTHONPATH=$PWD:$PWD/fortran conda run -n climt-dev python -m pytest tests/test_grundner_cloud_cover.py tests/test_simcloud_components.py tests/test_in_cloud_water_path.py tests/test_sundqvist_condensation.py tests/test_emanuel_detrainment.py tests/test_bucket_hydrology.py tests/test_bucket_fluxes.py tests/test_bucket_two_layer.py tests/test_gsc_optimization.py tests/test_full_gcm_example.py tests/test_list_components.py tests/test_no_scipy_import.py -v`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/grundner_cloud_cover.py tests/test_grundner_cloud_cover.py
git commit -m "feat(clouds): warn once on persistent zero condensate in GrundnerCloudCover

- Avoid false warning on cold start (call 1); warn once on consecutive all-zero condensate calls
- Document pairing with SundqvistCondensation(output_cloud_fraction=False) and InCloudWaterPath
- Verify end-to-end wiring of Sundqvist + Grundner + InCloudWaterPath

Co-Authored-By: Gemini CLI <noreply@google.com>"
```
