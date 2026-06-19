# YSU PBL scheme — pure-Python/Numba port to climt: design

**Date:** 2026-06-19
**Source:** `ccpp-physics/physics/PBL/YSU/ysuvdif.F90` (+ `.meta`), NCAR ccpp-physics
**Destination:** climt (`climt/_components/ysu/`)
**General playbook:** `ccpp-physics/CLAUDE.md` ("Porting CCPP physics schemes to climt")

## 1. Goal & scope

Port the YSU K-profile PBL vertical-diffusion scheme (Hong, Noh & Dudhia 2006)
from Fortran to pure Python/Numba, validated against the original Fortran, and
delivered as two interchangeable climt components.

`ysuvdif.F90` contains four routines:

| Routine | Disposition |
| --- | --- |
| `ysuvdif_init` | trivial `do_ysu` guard — fold into the component `__init__` |
| `ysuvdif_run` | the ~660-line monolith — the actual work |
| `tridin_ysu` | tridiagonal solver, `nt` RHS (heat, tracers) |
| `tridi1n` | tridiagonal solver, 2 RHS (u, v) |

### Out of scope (replaced with Python-native equivalents)

- CCPP error handling `errmsg` / `errflg`.
- The `dtend` diagnostic blocks (F90 lines 866–871, 980–1001, 1081–1091). These
  index scalar `i,k` **outside** any loop — a pre-existing Fortran bug — and are
  pure CCPP diagnostic plumbing. Not ported.
- `lssav` / `ldiag3d` / `qdiag3d` / `dtidx` / `index_of_*` / optional `dtend`.

Physical outputs that **are** ported: `ten_t, ten_u, ten_v, ten_q, hpbl, kpbl1d,
dusfc, dvsfc, dtsfc, dqsfc`.

## 2. Two climt components

Both subclass `ImplicitTendencyComponent` (YSU needs `dt`), with *identical*
`input_properties` / `diagnostic_properties` / `tendency_properties` so they are
drop-in interchangeable:

- **`YSU`** — wraps the original `ysuvdif.F90` (the validation oracle).
- **`YSUPython`** — the pure-Python/Numba port.

### climt conventions

- Arrays `(cols, levels)` (matches Fortran `(im, km)`). Layer fields
  `["*", "mid_levels"]`; interface fields (`phii`, `p2di`) `["*", "interface_levels"]`
  (`km+1`); column fields `["*"]`.
- **Constants** from sympl `get_constant`: `g`, `cp →
  heat_capacity_of_dry_air_at_constant_pressure`, `rd → gas_constant_of_dry_air`,
  `rv → gas_constant_of_vapor_phase`, `xlv → latent_heat_of_condensation`;
  `ep1 = rv/rd − 1`, `ep2 = rd/rv` derived. `karman` → confirm/register
  `set_constant("von_karman_constant", 0.4, "dimensionless")`.
- The ~30 scheme **tuning parameters** (`xkzminm, xkzminh, xkzmin, xkzmax, rlam,
  prmin, prmax, brcr_ub, brcr_sb, afac, bfac, pfac, pfac_q, phifac, sfcfrac,
  d1, d2, d3, gamcrt, gamcrq, …`, plus integer switches `imvdif`,
  `ysu_topdown_pblmix`) become `__init__` kwargs with the Fortran values as
  defaults.
- `array_call(self, raw_state, timestep)`; use
  `initialize_numpy_arrays_with_properties` + `@ensure_contiguous_state`.

## 3. Fortran interfacing (the `YSU` component): CFFI + `bind(C)` wrapper

```
ysuvdif.F90 (original, untouched)
   ↑ call
ysu_capi.F90  — iso_c_binding / bind(C) wrapper:
   • (cols,levels) C-layout ↔ Fortran layout transpose at Fortran level (no Python copies)
   • TTB↔BTT direction via index mapping (no [::-1] copy)
   • !$omp parallel do over columns
   ↑ CFFI (out-of-line: set_source + cdef, compiled with the .F90 objects + -fopenmp)
ysu_cffi.py  — thin Python binding
   ↑
YSU(ImplicitTendencyComponent)
```

Notes:
- CFFI is a **new interfacing pattern for climt** (current components use Cython
  `.pyx` / f2py). The build must be added to climt's `setup.py`.
- The **same `ysu_capi.F90`** backs the offline validation driver (§5.1) — one
  Fortran entry point to maintain.
- Because direction is handled in Fortran, the Python component does **no** level
  flipping.

## 4. Pure-Python port structure (`YSUPython` core)

NumPy storage, **explicit `i` and `k` loops** (not vectorized), every function
`@njit`-able. The horizontal `i` loop is the parallel axis (`prange`-ready) since
each column is independent — including the tridiagonal solves. Internally the core
works in **BTT** (`k=0` = surface, 0-indexed); the climt wrapper handles the flip.

### Module decomposition

| Module | Stage functions | F90 lines |
| --- | --- | --- |
| `constants.py` | tuning parameters / defaults | 57–72 |
| `thermo.py` | derived fields `thx, thlix, thvx, rhox, govrth, hfx, qfx, ust, znt`; heights `zq, za, dzq, del, dza`; `wspd1` | 226–323 |
| `pbl_height.py` | first-guess bulk-Richardson PBL; similarity `phim/phih/wscale/wstar`; thermal-enhanced PBL; top-down θ_li mix; stable-BL adjustment | 389–597 |
| `entrainment.py` | `cloudflg, we, bfxpbl, h/q/u/vfxpbl, delta, entfac` incl. cloud-top radiative block | 601–706 |
| `diffusivity.py` | below-PBL K (`xkzm/xkzh/xkzq`); free-atmosphere Richardson K | 710–800 |
| `tridiagonal.py` | unified `tridiagonal_solve(a, b, c, rhs_stack)` | (replaces 1104–1259) |
| `vertdiff.py` | matrix assembly + solve + tendency recovery for heat, moisture/tracers, momentum | 804–1091 |
| `ysuvdif.py` | top-level orchestrator calling stages in order | — |

### Tridiagonal unification

`tridin_ysu` and `tridi1n` are the same Thomas algorithm on the same matrix
`(cl, cm, cu)`; the split is bookkeeping (momentum keeps `u`/`v` as named 2-D
fields, heat/moisture pack into an `nt`-indexed array). They collapse to a single
`tridiagonal_solve(a, b, c, rhs_stack)` taking an arbitrary RHS stack that shares
the matrix.

### Conventions & risks

- `kpbl` is a **level index** — port carefully, validate as exact-match integers.
- Sequential `k` dependencies that justify explicit loops: the top-down block
  (F90 507–521) carries `definebrup` and overwrites `brup/brdn/kpbl` across `k`;
  the Richardson `stable` sweeps carry state across `k`. Keep ordered in `k`,
  independent in `i`.
- **Faithful-bug decisions:** F90 636/645 and 637/646 compute `bfx0` then
  immediately overwrite it (the `radsum` variant is discarded). Replicate the
  effective behavior (the overwriting line wins) with a comment, to match
  bit-for-bit rather than "fixing" it.

## 5. Validation — two layers

### 5.1 Offline, per-stage + end-to-end

- `driver.F90` builds edge-case scenarios: unstable convective; stable; cloud-topped
  with `ysu_topdown_pblmix`; ocean vs land (`xland`); multiple `ndiff` tracers;
  small/odd `km`, `im`.
- An instrumented copy of the scheme calls `dump('<stage>_<field>', array)` at each
  stage boundary, writing one raw `float64`/`int32` file per (scenario, stage,
  field) with a small shape header — loadable via `numpy.fromfile`. No NetCDF
  dependency.
- `compare.py` iterates scenarios × stages, loads Fortran dump vs the Python stage
  output, reports max abs/rel error per field.
- **Tolerance:** float64 throughout. Integer index fields (`kpbl`) exact;
  transcendental-heavy fields (`wscale`, `xkz*`, similarity functions) ~`1e-10` rel;
  others ~`1e-13`. Document achieved tolerance per field — bit-for-bit across
  languages is not expected.

### 5.2 Hierarchical, in-climt

Run `YSU` (Fortran-wrapped original) vs `YSUPython` in single-column, RCE, and
aquaplanet setups; compare evolving state/tendencies over many steps. Catches
integration, direction, and units errors that single-call tests miss.

## 6. Build order (phasing)

1. `ysu_capi.F90` wrapper + `driver.F90` + `compare.py` skeleton → generate Fortran
   reference data first.
2. `constants` + `thermo` → validate.
3. `tridiagonal` (standalone, easy) → validate.
4. `pbl_height` → `entrainment` → `diffusivity`, validating each against its stage dump.
5. `vertdiff` (uses the solver) → validate.
6. `ysuvdif` orchestrator → end-to-end offline validation across all scenarios.
7. CFFI build of `YSU` + `YSUPython` climt components → hierarchical validation
   (single column → RCE → aquaplanet).
