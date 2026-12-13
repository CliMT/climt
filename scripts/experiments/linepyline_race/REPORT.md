# linepyline's numba race and the shipped CORK tables

_2026-12-13. Scripts in this folder; logs and rebuilt tables in `debug_data/linepyline_race/`
(not tracked). Run the linepyline scripts in the `linepyline` env and the comparisons in the `climt` env._

## Answer

The race is real in **both** of linepyline's numba line kernels, the binned one included.
**At the settings the shipped tables were built with, however, it almost never fires, and
it leaves no measurable flux error in any shipped table.** In the default Earth LW table it
changed about 20 of 75,264 k-nodes per CO₂ slice, by at most 0.5%, and fluxes by less than
1e-6 W m⁻². In TRAPPIST-1e Hab2 it changed LW k by less than 1e-5 and SW k not at all.

**Recommendation: do not regenerate any shipped table because of the race.** Fix the kernel,
or build serially, before the next build (§8 has a tested drop-in fix). The binned tables
have two more defects, both larger than the race: an edge-weight bug (§4) and a strong
dependence on wavenumber resolution (§5). Only the resolution dependence is large enough
to change fluxes by watts per square metre.

## Fixes (2026-12-13)

- **Race:** fixed in linepyline by rodrigo-caballero/linepyline#1 (branch
  `fix-numba-race`): both kernels split the grid, not the lines, between threads.
  This is the approach of §8, with 64 fixed equal-width chunks.
- **Edge weight (§4):** fixed in linepyline on branch `fix-binning-edge-weight`
  (commit `04540ba`, now part of rodrigo-caballero/linepyline#1), in both the numba and
  numpy binned kernels, with a test that kappa must not depend on where the grid ends.
- **Builder** (`scripts/generate_cork_tables_linepyline.py`): runs numba on one thread
  unless the installed linepyline has the race fix (`--numba-threads` overrides), and
  writes the exact command, linepyline version, thread count and fix status into
  each table's global attributes. Its recorded command rebuilds the shipped
  `trappist1e_hab2_sw.nc` bit for bit.
- **Provenance:** `climt/_data/cork/correlated_k/MANIFEST.md` now lists the exact
  build command of every linepyline table (§3, §5) and these defects.
- **No shipped table was regenerated** (§7).

## 1. Mechanism (tested)

Both kernels run `for i in prange(Nlines): ... kappa[k, i1:i2] += S[k,i]*lineshape`.
(The inner `prange` over levels is nested, so numba runs it serially.) numba gives each
thread one contiguous block of line indices. HITRAN lines are sorted by wavenumber, and
every line costs the same, so thread t and thread t+1 advance in step, one block apart.
Their writes can overlap only if their current lines are within 2 × cutoff = 50 cm⁻¹.
**So the race needs thread blocks that span less than 50 cm⁻¹.**

Test (`race_mechanism.py`): CO₂ at dnu = 0.01, one level and 11 threads, changing only the range:

| range | span of the 11 thread blocks | blocks < 50 cm⁻¹ | race, max \|κ_parallel − κ_serial\| / max κ (4 runs) |
|---|---|---|---|
| 600–750 cm⁻¹ (the repro) | 10–20 cm⁻¹ | 11 | 0.11 – 0.58 |
| 10–3250 cm⁻¹ (table builds) | ≥ 53 cm⁻¹ (median 112) | 0 | ≤ 4e-7 |

The tables sample the whole 10–3250 or 3250–30000 cm⁻¹ range in one call, so they sit in
the second row. The race survives only where line density is extreme. In the shipped
Earth table it appears only in the 630–700 and 1800–3250 cm⁻¹ bands, the CO₂ ν₂ and ν₃
cores. Line contributions are positive, so a lost update lowers κ: the race biases κ low,
at a few nodes, and which nodes are hit changes from run to run.

**This matters for narrow-range calls**, such as the repro or any per-band sampling. The
new SOCRATES builder was right to avoid linepyline's kernels.

## 2. Is `heavy_lifting_with_binning` affected? Yes

`kernel_race.py` compares 11-thread runs with a serial run of the same kernel
(`numba.set_num_threads(1)`). The top 25 cm⁻¹ of the grid is excluded, for the reason given in §4.

| case | κ(ν): max \|Δκ\|/max κ | stored k-coefficients: max rel. error |
|---|---|---|
| repro 600–750, dnu = 0.01, 1 level, **binned** | 0.08 – 0.34 | — |
| repro, non-binned | 0.09 – 0.25 | — |
| Hab2 build settings: CO₂ 10–3250, dnu = 0.5, 15 levels, binned lorentz; 3 T × 4 runs | ≤ 2e-3 | ≤ 1.3e-3 (one run), otherwise ≤ 1e-8 |
| Earth build settings: CO₂ 10–3250, dnu = 0.1, 8 levels, pseudovoigt; 4 runs | ≤ 2e-8 | ≤ 4e-5 |
| Earth build settings, H₂O | 0 (bitwise reproducible) | 0 |

Serial numba matches linepyline's numpy binned kernel to 1e-16; the two implement the
same algorithm.

## 3. Which shipped tables came from linepyline

From each table's `source` attribute and its history (`git log --follow`):

| table | built | kernel and flags |
|---|---|---|
| `earth_low_res_lw.nc` (**the default Earth LW**) and its `.npz` copy | 2026-06-04 (`3e29dfea`, promoted in `b765dbb3`) | `heavy_lifting` (non-binned), pseudovoigt, dnu = 0.1, ngpt = 8, `--decouple-continuum` |
| `trappist1e_hab1_{lw,sw}.nc` | 2026-05-12 (`84e0d21b`) | `heavy_lifting_with_binning`, lorentz, dnu = 0.5 (the defaults then), ngpt = 2 |
| `trappist1e_hab2_lw.nc` | 2026-05-12 (`fa685157`) | same; reproduces exactly at dnu = 0.5 |
| `trappist1e_hab2_sw.nc` | 2026-05-12 (`0e2386fb`) | same, but reproduces **only at dnu = 1.0** (§5) |
| `titan_{lw,sw}.nc` | 2026-05-12 (`688c1565`) | same as Hab1 |

All were built with numba's default thread count. Mars, Venus, Earth SW and
`earth_low_res_lw_4band_ngpt2_before` were rebinned from Chaverot's tables, and the gray
tables are synthetic, so none of these is affected. linepyline itself and its HITRAN
files are unchanged since 2026-05-12.

## 4. A second defect in the binned kernel: the edge weight

linepyline mixes two precomputed line shapes, lineshape = eps·left + (1 − eps)·right,
with eps the line's fractional position between grid points. The code is

    if i0 < 0:     eps = 1
    if i0 > Ngrid: eps = 0
    else:          eps = (nu[i0] - nu_l[i])/dnu

and the `else` binds only to the second `if`. Two cases go wrong:

- A line more than 2·dnu below ν_min but within the cutoff has i0 ≤ −1. Then `nu[i0]`
  wraps round to the top of the grid, eps ≈ (ν_max − ν_l)/dnu (thousands), and the
  line's tail enters κ as roughly eps·(left − right): a large term of either sign.
- A line in [ν_max, ν_max + dnu) reads `nu[Ngrid]`, one element past the end. In numba
  that is uninitialised memory, so two serial runs are not bitwise equal; numpy would
  raise IndexError.

`edge_bug.py` replaces only that line with eps = (ν_min + i0·dnu − ν_l)/dnu, using
i0 = ⌊(ν_l − ν_min)/dnu⌋ + 1, which keeps eps in (0, 1]. Interior bands agree to 1e-16.
Maximum relative k-coefficient error in the edge bands at one temperature (15 levels, 2 g-points):

| absorber | LW band 0 (from 10 cm⁻¹) | LW band 3 (to 3250 cm⁻¹) | SW band 0 (from 3250 cm⁻¹) |
|---|---|---|---|
| Hab2 CO₂ | 0 | 6% | 5% |
| Hab1 CO₂ 400 ppm | 0 | 4% | 5% |
| Hab1 H₂O, X = 1e-2 | 2% | 1e-4 | 8% |
| Titan CH₄ | 3% | 0 | 0.5% |

Over all temperatures, the full Hab2 LW rebuild reaches 32% at about 50 of 1200 nodes
in band 3 (§5).

## 5. One table end to end: TRAPPIST-1e Hab2

Each table was rebuilt with its original flags in several variants:

- **clean** (the reference): the kernel run serially with only the eps fix (`build_clean_table.py`)
- **serial1/2**: `NUMBA_NUM_THREADS=1`, so the edge bug but no race
- **parallel1/2**: 11 threads, so both defects
- **nobin / dnu 0.5** (context only, to scale the other effects)

The tests were the k-coefficients, LW fluxes on three fixed columns, a 1000-day dry RCE
(CORK-LW + slab + SimplePhysics + dry adjustment, 200 W m⁻² absorbed at the surface,
TRAPPIST-1e constants), and SW fluxes at 45° zenith angle with the TRAPPIST-1 spectrum.
Scripts: `compare_hab2_tables.py` and `compare_hab2_sw.py`.

**LW** (`--dnu 0.5 --line-shape lorentz --binning`):

| table vs clean | k error, bands 0–2 | k error, band 3 | \|ΔOLR\|, \|ΔDLR_sfc\| | dry RCE: \|ΔT_s\|, max \|ΔT\| |
|---|---|---|---|---|
| serial1/2 | 0 | ≤ 32% (≈ 52 nodes > 1%) | ≤ 2e-4 W m⁻² | ≤ 1e-4 K, 2e-4 K |
| parallel1/2 | ≤ 7e-6 | same | ≤ 2e-4 W m⁻² | ≤ 1e-4 K, 2e-4 K |
| **shipped** | ≤ 9e-6 | same | ≤ 2e-4 W m⁻² | ≤ 1e-4 K, 2e-4 K |
| nobin (context: no binning, pseudovoigt, dnu = 0.1) | median 98% (binned k far above nobin at most nodes) | | ΔOLR up to **+21 W m⁻²**, ΔDLR_sfc up to **−28 W m⁻²** | ΔT_s **−1.9 K**, max \|ΔT\| **49 K** (upper column) |

Clean reference: OLR 175.76 W m⁻² on the validation column; RCE T_s = 270.85 K.

The shipped LW table is today's serial build plus race noise below 1e-5. The nobin row is not a claim that nobin is correct, since at dnu = 0.1 it under-resolves Doppler cores at low pressure. It shows that the build choices move Hab2 by tens of W m⁻² and tens of K, while the race moves it by 1e-4. The edge bug's
32% sits in band 3 (2500–3250 cm⁻¹), which emits almost nothing at 150–350 K, so it
does not reach the fluxes.

**SW.** The shipped table does not reproduce with the default dnu = 0.5: it is 2–8×
more opaque. With dnu = 1.0 it reproduces exactly (`sw_dnu_provenance.py`; ratio 1.00 in
bands 0 and 1 at every pressure tested). It was evidently built with `--dnu 1.0`, which
nothing records. At dnu = 1.0:

| table vs clean | k error (band 0 / 1 / 2) | Δ surface SW | Δ atmospheric absorption | max \|ΔHR\| |
|---|---|---|---|---|
| serial, parallel1, parallel2, **shipped** (all identical) | 8% (21/900 nodes) / 0 / 0 | +0.04 W m⁻² (of 201) | −0.04 W m⁻² | 0.004 K/day |
| clean at dnu = 0.5 (context) | 88% (450/900 nodes) / 87% / 0 | **+6.2 W m⁻²** | −6.7 W m⁻² | 3.1 K/day |

The race did not fire at all in the SW builds, and the edge bug costs 0.04 W m⁻².
**Halving dnu moves surface SW by 6 W m⁻²**: at low pressure the binned Lorentz SW k
grows roughly as dnu². At dnu = 1 it is 4×, 20× and 280× its value at dnu = 0.5, 0.25
and 0.1. The lines are far narrower than the grid, and binning puts each line centre on a
grid point, so the fraction of grid points that carry a line peak scales with dnu. This
mechanism was not tested separately. Either way, the binned SW tables are set by the
choice of dnu, not converged in it, and the race is irrelevant next to that.

## 6. The default Earth table

`earth_node_check.py` rebuilt two whole CO₂ slices of `earth_low_res_lw` (464 and 10000 ppm,
75,264 k-nodes each) serially, with the same code path as `build_table`.
`earth_flux_check.py` then puts the serial slices into a copy of the table and runs
CORK-LW on a moist column with CO₂ exactly on each slice.

| slice | shipped vs serial: nodes > 1e-4 / > 1e-3 / > 1e-2 | max error (band) | a fresh 11-thread build vs serial: nodes > 1e-2, max error |
|---|---|---|---|
| 464 ppm | 17 / 7 / 0 | 0.54% (1800–3250 cm⁻¹) | 0, max 0.05% (two runs: 0.05%, 0.01%) |
| 10000 ppm | 19 / 1 / 0 | 0.31% (1800–3250 cm⁻¹) | 19 and 10 (two runs), max 3.8% |

The median difference is 2e-8, which is float32 storage rounding: apart from those
nodes, the shipped table *is* the serial build. Flux effect of the shipped race errors,
at q_s = 0 and q_s = 0.015, for both slices: **|ΔOLR|, |ΔDLR_sfc| < 6e-7 W m⁻² and
|ΔHR| < 3e-8 K/day.** The shipped table was lucky: a rebuild today could land up to 4%
off at some nodes. Even then, the errors are confined to saturated band cores, so the
flux effect would very probably stay small. This is untested.

## 7. Recommendation

1. **Do not regenerate any shipped table because of the race.** Its measured flux effect
   is < 6e-7 W m⁻² for the default Earth table, ≤ 2e-4 W m⁻² and ≤ 1e-4 K for Hab2 LW,
   and zero for Hab2 SW.
2. **Do not regenerate because of the edge bug either** (≤ 0.04 W m⁻² for Hab2). The
   Hab1 and Titan flux effects were not run. Their k errors (2–8% in edge bands, §4) are
   of the same size as Hab2's, so they are probably as small.
3. **Before the next build: fix the kernel (§8) or build serially.** Serial builds cost
   46 s per Earth CO₂ slice (about 10 min for the whole earth_hifi table, against about
   2.5 min on 11 threads) and 10 s per binned table. Set `NUMBA_NUM_THREADS=1` or call
   `numba.set_num_threads(1)`. Without that, builds cannot be reproduced bit for bit.
4. **Record the exact build command in `MANIFEST.md`.** The Hab2 SW table needed
   detective work to reproduce (dnu = 1.0, against a default of 0.5).
5. **If the binned tables (Hab1, Hab2, Titan) need to be trusted quantitatively,
   rebuild them without binning**, as `generate_cork_tables_linepyline.py` now does by
   default. Do that for accuracy, not for the race. A dnu change alone moves Hab2 surface
   SW by 6 W m⁻², which is 150× the edge bug. Dropping binning moves Hab2 LW OLR by up to 21 W m⁻²
   and the dry-RCE surface by 1.9 K. Validate any such rebuild against line-by-line
   fluxes first, as was done for the Earth table.

## 8. Proposed fix for linepyline (tested here; linepyline not modified)

**Give each thread a block of the output grid instead of a block of lines.**
`race_free_kernel.py` (`heavy_lifting_blocked`) does this:

1. Split the ν grid into 4 × nthreads blocks of **equal work**. The work at a grid point
   is the number of line windows that cover it; equal-width blocks are badly unbalanced,
   because lines cluster in bands.
2. Within each block, loop over the lines whose window [i1, i2) intersects it, in
   ascending order. Because ν_l is sorted, those lines form a contiguous index range,
   found with `searchsorted`.
3. Evaluate the line shape only on the block's part of each window.

Each κ[k, j] is then written by one thread, and receives its line contributions in the
serial order. The result is **bitwise identical to the serial kernel at any thread
count**, with no extra memory and no extra line-shape evaluations. Measured with 11 threads:

| case | linepyline serial | linepyline 11 threads (racy) | blocked, 11 threads | blocked == serial, bitwise |
|---|---|---|---|---|
| repro CO₂ 600–750, dnu = 0.01, 1 level | 0.11 s | 0.03 s (race 0.28) | 0.03 s | yes |
| Earth CO₂ 10–3250, dnu = 0.1, 8 levels | 1.08 s | 0.23 s | 0.32 s | yes |
| Earth H₂O, same | 0.37 s | 0.09 s | 0.09 s | yes |

Alternatives considered:

- **Per-thread accumulators** ((nchunks, Np, Ngrid) partial sums, then a reduction). Simple
  and race-free, but they cost nchunks × Np × Ngrid × 8 bytes (23 MB for the Earth build),
  and the result depends on nchunks unless it is fixed.
- **prange over pressure levels.** Trivially race-free, but it gives no parallelism for
  single-level calls and at most Np-way otherwise.
- **Atomics.** numba has no atomic float add on CPU arrays.

The binned kernel needs the same restructuring, plus the eps fix from §4.
