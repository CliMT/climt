# Emanuel cold-parcel cut-off for any condensible: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `EmanuelConvectionPython` convects with methane on Titan while Earth runs keep never convecting from a parcel origin colder than 250 K.

**Architecture:** One saturation-vapour-pressure cut-off, defined from water at 250 K, gates convection in the NumPy/numba and JAX kernels through one helper each. The Python port takes g, cp and R from the loaded profile. The Fortran component refuses non-water condensibles.

**Tech Stack:** Python, numba, JAX, sympl, pytest.

**Spec:** `docs/superpowers/specs/2026-12-18-emanuel-condensible-threshold-design.md` (approved by Joy, 2026-12-18).

## Global Constraints

- Branch `fix/emanuel-condensible-threshold` (worktree `.worktrees/emanuel-condensible`), from `develop` b8066efb.
- Environment: `climt-dev`. This worktree has no built Fortran, so every pytest command is run as `PYTHONPATH=$PWD:/Users/joymonteiro/github/climt/fortran conda run -n climt-dev python -m pytest ...` (the main checkout's `fortran/` is built and its Fortran source is unchanged here).
- Never run `tests/test_hd209458b_reproduction.py`.
- With water, every Earth result stays identical except the ~0.1% shift from reading g, cp and R from the profile (Task 2).
- The cut-off is a vapour pressure compared on the vapour-pressure side (`es(T_origin) < cut-off`), not a temperature solved from it.

## Review Focus

1. A methane column that should convect still returns zero mass flux because of a later Earth-tied gate (the 200–2000 hPa condensation-level bounds, `DTMAX`, the closure). Expected: Task 2's Titan test catches it; the implementer reports the gate (with values) instead of loosening the test.
2. A parcel exactly at 250 K with water. Expected: it convects, as before (`es == cut-off` is not `<`). Pinned in Task 1.
3. Per-column parameters (`with_parameters`) and the scenario path still see the profile's g, cp and R. Expected: `per_column` copies whatever `_params` holds; Task 2's test on `_params` plus the existing `test_column_model.py` cover it.
4. A profile loaded *after* the component is built. Expected: the component keeps the constants it was built with (as the condensible parameters already do); no change, documented in the docstring.
5. JAX gradients through the gate. Expected: the gate is a boolean mask; `tests/test_jax_differentiation.py` stays green.

---

### Task 1: The cut-off and the gate in both kernels

**Files:**
- Modify: `climt/_core/condensibles.py` (add constant and helper after `_sat_vap_pressure`)
- Modify: `climt/_components/emanuel/pure_python_v3.py:455` (gate), `:348` (comment)
- Modify: `climt/_components/emanuel/kernel_jax.py:177` (gate; add a JAX helper next to `_sat_vap_pressure_jax`)
- Test: `tests/test_condensibles.py`

**Interfaces:**
- Produces: `MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA: float` and `_parcel_too_cold(T, species_id) -> bool` (njit) in `climt/_core/condensibles.py`; `_parcel_too_cold_jax(T, species_id) -> jnp bool` in `kernel_jax.py`.

- [ ] **Step 1: Write the failing tests** in `tests/test_condensibles.py`

```python
def test_minimum_convective_vapour_pressure_is_water_at_250K():
    from climt._core.condensibles import MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA, _sat_vap_pressure
    assert MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA == _sat_vap_pressure(250.0, 0)
    assert abs(MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA - 0.75884) < 1e-4

@pytest.mark.parametrize("T, expected", [(249.9, True), (250.0, False), (250.1, False)])
def test_parcel_too_cold_water_is_the_old_250K_test(T, expected):
    from climt._core.condensibles import _parcel_too_cold
    assert _parcel_too_cold(T, 0) is expected

@pytest.mark.parametrize("T, expected", [(61.4, True), (61.5, False), (94.0, False)])
def test_parcel_too_cold_methane_cut_off_near_61_5K(T, expected):
    from climt._core.condensibles import _parcel_too_cold
    assert _parcel_too_cold(T, 1) is expected

@pytest.mark.parametrize("T, species, expected",
                         [(249.9, 0, True), (250.0, 0, False), (61.4, 1, True), (94.0, 1, False)])
def test_parcel_too_cold_jax_matches_numpy(T, species, expected):
    pytest.importorskip("jax")
    from climt._components.emanuel.kernel_jax import _parcel_too_cold_jax
    assert bool(_parcel_too_cold_jax(T, species)) is expected
```

`test_parcel_too_cold_jax_matches_numpy` needs x64; follow how the existing JAX tests enable it (`require_x64` / `jax_cases.py`).

- [ ] **Step 2: Run to verify they fail**

Run: `... -m pytest tests/test_condensibles.py -k "minimum_convective or parcel_too_cold" -v`
Expected: FAIL with ImportError.

- [ ] **Step 3: Implement**
  - `MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA`: computed with the pure-Python body of `_sat_vap_pressure` (`getattr(_sat_vap_pressure, "py_func", _sat_vap_pressure)(250.0, SPECIES_ID["h2o"])`), so importing does not compile numba. Docstring/comment: Emanuel's "parcel level temperature and humidity are reasonable" check, 250 K for water, stated as the vapour pressure water has there; ~61.5 K for CH4, ~133 K for CO2.
  - `_parcel_too_cold(T, species_id)`: `@njit`, returns `_sat_vap_pressure(T, species_id) < MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA` as a Python bool.
  - `_parcel_too_cold_jax(T, species_id)`: same comparison with `_sat_vap_pressure_jax`.
  - `pure_python_v3.py:455`: `T[NK] < 250.0` → `_parcel_too_cold(T[NK], cond.species_id)`.
  - `kernel_jax.py:177`: `(T[NK] < 250.0)` → `_parcel_too_cold_jax(T[NK], cond.species_id)`; update the comment on line 176. Leave the `250.0` fill values on lines 73 and 87.
  - `pure_python_v3.py:348`: replace the TODO with a comment that the 35 K floor is below every species' cut-off (CH4 ~61.5 K), so it never binds for a parcel that is allowed to convect.

- [ ] **Step 4: Run the new tests, then the Emanuel and condensible suites**

Run: `... -m pytest tests/test_condensibles.py tests/test_emanuel_v3_parity.py tests/test_emanuel_constructor.py tests/test_emanuel_detrainment.py tests/test_emanuel_optimization.py tests/test_jax_differentiation.py -q`
Expected: all pass (Earth behaviour identical; nothing else changed yet).

- [ ] **Step 5: Commit**

```bash
git add climt/_core/condensibles.py climt/_components/emanuel/pure_python_v3.py climt/_components/emanuel/kernel_jax.py tests/test_condensibles.py
git commit -m "fix(emanuel): cold-parcel cut-off as a saturation vapour pressure, for any condensible"
```

### Task 2: g, cp and R from the profile; Titan convects

**Files:**
- Modify: `climt/_components/emanuel/pure_python_v3.py:129-131` (`__init__`) and the class docstring
- Test: `tests/test_condensibles.py` (replace `test_emanuel_titan_ch4_smoke`), `tests/test_emanuel_constructor.py`

**Interfaces:**
- Consumes: Task 1's gate.
- Produces: `EmanuelConvectionPython._params.CPD/RD/G` read from `heat_capacity_of_dry_air_at_constant_pressure` (J/kg/K), `gas_constant_of_dry_air` (J/kg/K), `gravitational_acceleration` (m/s^2) at construction; keywords `CPD`, `RD`, `G` still override.

- [ ] **Step 1: Write the failing tests**

In `tests/test_emanuel_constructor.py`:

```python
def test_dry_air_constants_and_gravity_come_from_the_loaded_profile():
    climt.load_atmospheric_properties("titan")
    try:
        p = climt.EmanuelConvectionPython()._params
        assert (p.G, p.CPD, p.RD) == (1.352, 1040.0, 303.4)
    finally:
        climt.reset_atmospheric_properties()
    p = climt.EmanuelConvectionPython()._params
    assert (p.G, p.CPD, p.RD) == (9.80665, 1004.64, 287.0)

def test_constant_keywords_still_override():
    p = climt.EmanuelConvectionPython(CPD=1005.7, RD=287.04, G=9.8)._params
    assert (p.G, p.CPD, p.RD) == (9.8, 1005.7, 287.04)
```

In `tests/test_condensibles.py`, replace `test_emanuel_titan_ch4_smoke` with `test_emanuel_convects_on_titan_with_methane`: Titan profile loaded; `nlev, ncol = 30, 1`; `p = linspace(1467, 10, nlev)` hPa and `ph = linspace(1500, 5, nlev + 1)` as in the old test; `T = max(94 * (p / 1467) ** (303.4 / 1040), 70)`; `q = 0.9 * compute_qs(T, p, get_condensible_params(), 303.4)` on the lowest 5 levels and `1e-6` above; winds zero; `cloud_base_mass_flux` zero; one `array_call(state, timedelta(minutes=15))`. Assert `diagnostics["cloud_base_mass_flux"] > 0`, `np.any(tendencies["air_temperature"] != 0)`, and all outputs finite.

- [ ] **Step 2: Run to verify they fail**

Run: `... -m pytest tests/test_emanuel_constructor.py tests/test_condensibles.py -k "profile or override or titan" -v`
Expected: the profile test fails (G is 9.8); the Titan test fails (zero mass flux) only if Task 1 alone is not enough. If it still fails after Step 3, see Review Focus 1: find the gate with a debugger/prints, report it with its values, and stop.

- [ ] **Step 3: Implement** in `__init__`: set `self.CPD`, `self.RD`, `self.G` from `get_constant` (units above) instead of the literals, before the keyword loop so keywords override. Docstring: the constants are read when the component is built, like the condensible's.

- [ ] **Step 4: Run the tests, then every Emanuel-related suite**

Run: `... -m pytest tests/test_condensibles.py tests/test_emanuel_constructor.py tests/test_emanuel_v3_parity.py tests/test_emanuel_detrainment.py tests/test_emanuel_optimization.py tests/test_jax_differentiation.py tests/test_column_model.py tests/test_compile.py -q`
Expected: all pass. If `test_emanuel_v3_parity.py` (V3 against V1 at atol/rtol 1e-3) or another test pinned to the old constants fails, pass `CPD=1005.7, RD=287.04, G=9.8` to `EmanuelConvectionPython` in that test only, and list each such test in the commit message.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/emanuel/pure_python_v3.py tests/
git commit -m "fix(emanuel): Python port reads g, cp and R from the loaded profile; Titan methane convects"
```

### Task 3: Fortran EmanuelConvection refuses other condensibles

**Files:**
- Modify: `climt/_components/emanuel/component.py` (`__init__`, after the `_FORTRAN_AVAILABLE` check at line 199)
- Test: `tests/test_condensibles.py`

**Interfaces:**
- Consumes: `get_active_condensible()` from `climt/_core/atmospheric_properties.py`.

- [ ] **Step 1: Write the failing test**

```python
def test_fortran_emanuel_refuses_methane():
    from climt._components.emanuel import component
    if not component._FORTRAN_AVAILABLE:
        pytest.skip("Fortran extension not built")
    climt.load_atmospheric_properties("titan")
    try:
        with pytest.raises(ValueError, match="EmanuelConvectionPython"):
            climt.EmanuelConvection()
    finally:
        climt.reset_atmospheric_properties()
```

- [ ] **Step 2: Run to verify it fails**

Run: `... -m pytest tests/test_condensibles.py::test_fortran_emanuel_refuses_methane -v`
Expected: FAIL (no exception raised).

- [ ] **Step 3: Implement:** if `get_active_condensible() != "h2o"`, raise `ValueError` saying the Fortran scheme has water's saturation formulas, Bolton's condensation level and 273.15 K compiled in, and to use `EmanuelConvectionPython` for `<species>`.

- [ ] **Step 4: Run the test and the Fortran Emanuel tests**

Run: `... -m pytest tests/test_condensibles.py tests/test_emanuel_detrainment.py tests/test_emanuel_v3_parity.py -q`
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/emanuel/component.py tests/test_condensibles.py
git commit -m "fix(emanuel): Fortran EmanuelConvection refuses non-water condensibles"
```

### Task 4: Full suite

- [ ] **Step 1:** Run `... -m pytest tests -q --ignore=tests/test_hd209458b_reproduction.py -p no:cacheprovider` in the background (~16 min).
Expected: only the known failures on `develop` (the pure-wheel build test); anything else is a regression to fix in the task that caused it.
