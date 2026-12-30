# Sea ice with a thickness distribution, stage 1 (column): implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.
> Dispatch Task 2 to `sdd-implementer-escalated` from the start: it is a decision task with a stop rule.

**Goal:** A climt component `ThicknessDistributionSeaIce` that carries Toppaladoddi's g(h) on
thickness bins in every sea cell, with zero-layer thermodynamics, volume-conserving mechanics and
an exactly closed energy budget, run beside `CodronOcean` in the Codron Earth model for 23.5 years.

**Architecture:** Pure array functions in `climt/_components/sea_ice_itd/` (bins, mechanics,
transport along thickness, thermodynamics, surface and ocean coupling, a column step), wrapped by
one sympl `Stepper` that acts on sea columns only and runs every atmosphere step. The ocean
exchange (merged heat flux, frazil) happens in the driver at the coupling step, through package
helpers. climt-fv's FFSL sweep moves ice along thickness if it passes the gate in Task 2.

**Tech Stack:** Python, NumPy, sympl, climt-fv 0.1.0 (optional import), pytest. Conda env
`climt` for unit tests, `climt-dev` for coupled runs (Fortran RRTMG).

**Spec:** `docs/superpowers/specs/2026-12-15-sea-ice-thickness-distribution-design.md`
(stage 1 only; stage 2, drift, gets its own plan after V6).

## Global Constraints

- **Energy (G1).** Every step, in every sea cell:
  F̄ + H_precip = (E_new − E_old)/Δt + H_ocean, with |residual| ≤ 1e-6 W m⁻². Here
  E = −L_f (ρ_i Σ_n v_n + ρ_s V_s) (J m⁻², liquid water at 0 °C is the zero),
  F̄ = SW↓ − SW↑ + LW↓ − LW↑ − SH − LH at the surface, H_ocean is the merged heat flux into the
  ocean, and H_precip = −ρ_liq L_f·s_frozen is the enthalpy carried by precipitation that reaches
  the surface already frozen (only `SundqvistCondensation` makes it; zero in the Earth run).
  Liquid precipitation that freezes into snow on the ice is internal: the L_f it releases into
  the surface balance is matched by the drop in E as the snow accumulates. No clip, floor or cap whose energy is not routed and
  counted.
- Mechanics and transport change no ice volume: Σ_n v_n to 1e-13 relative. A + Σ_n a_n = 1 to 1e-12.
- The component acts only on `area_type == "sea"` columns. Every output in other columns is
  bit-identical to its input.
- No change to `CodronOcean`, `SeaIce`, `SlabSurface`, `LandIce`, `BucketHydrology` or any
  radiation component.
- climt-fv is imported only in `climt/_components/sea_ice_itd/transport.py`, lazily, raising
  `ImportError("ThicknessDistributionSeaIce needs climt-fv: pip install git+https://github.com/CliMT/climt-fv")`.
  It is not added to
  `pyproject.toml`. Tests that need it start with `pytest.importorskip("climt_fv")`.
- Array code: vectorised over columns (loops over bins are fine), NumPy only, inputs never
  mutated (use `np.where`, not masked assignment), so that an `xp` namespace can replace `np`
  later; no numba or JAX in v1. Inside the package, arrays are `(ncol, N)` with bins last;
  the component transposes from climt's `(sea_ice_categories, column)` order.
- Constants (spec §5.2, §5.8, and correction 3 below): T_f = 271.35 K, T_m = 273.15 K, ρ_i = 917,
  ρ_s = 300, ρ_w = 1026, ρ_liq = 1000 kg m⁻³, k_i = 2.17, k_s = 0.31 W m⁻¹ K⁻¹,
  L_f = 3.34e5 J kg⁻¹, c_w = 3994 J kg⁻¹ K⁻¹, k₂ = 5.625e-8 m² s⁻¹, h_new = 0.10 m, ice–ocean
  transfer coefficient 0.0057, u*_min = 5e-4 m s⁻¹, H₁ = 50 m, H₂ = 150 m, open-water albedo
  0.07, bulk coefficient 0.0011 (BucketHydrology's default); D's latent part uses climt's `latent_heat_of_condensation`, as the stack's bulk formula (Task 6 ruling).
- Unit tests: `conda run -n climt python -m pytest <files> -q`. Never run
  `tests/test_hd209458b_reproduction.py`. Experiment scripts go in `scripts/experiments/`, their
  output in `debug_data/sea_ice_itd/` (column) and `debug_data/codron_ice/` (coupled).
- The control run v2 (PID 84268, `debug_data/codron_earth/`) is not touched. Never open its
  live NetCDF files; copy first, and only when `run/run.log` shows it is not within 2 model days
  of a 1 January or 1 July checkpoint. Coupled runs longer than a 3-day single-thread smoke test
  start only after it prints `Done:`. Runs take turns on 5 threads
  (`OMP_NUM_THREADS=NUMBA_NUM_THREADS=5`).
- Commit at the end of each task on `feature/sea-ice-itd`. Do not push.

## Corrections to the spec made here (for Joy to check)

1. **Surface temperature handed to the atmosphere is the area mean T̄ = Σ_k a_k T_k, not
   (Σ_k a_k T_k⁴)^¼ (spec §5.4, point 3).** The atmosphere computes sensible and latent heat
   from that one temperature, and the flux derivative D is mostly turbulent
   (ρ_a c_p C|U| ≈ 14 W m⁻² K⁻¹ at 10 m s⁻¹, against 4σT³ ≈ 3.5). With the radiative mean the
   closure term D·(T_ref − T̄) has a systematic part D·(T_rad − T̄): ≈ 20 W m⁻² in a half-covered
   cell with a 30 K contrast, routed into the ocean every step. With T̄ it telescopes from step to
   step. Cost: upwelling longwave is underestimated by σ(Σ a T⁴ − T̄⁴) ≈ 6σT̄²·Var(T), ≈ 1 W m⁻²
   for 5 % leads and ≈ 5 W m⁻² in the half-covered extreme.
2. **Albedo values from B26's text, not the rev-3423 code.** Bare ice
   α = α_max − (α_max − 0.07)·e^(−h/0.3 m) with α_max = 0.65 (visible) and 0.31 (near infrared)
   (B26 Sect. 2, Fig. 1a). Snow 0.95 (visible) and 0.56 (near infrared): PCM's wavelength rule
   (`albedo_snow_calc`: 0.95 up to 0.9 µm, linear to 0.05 at 1.4 µm), weighted by a 5778 K Planck
   spectrum split at 0.7 µm, which also gives the visible share 0.49 used for broadband
   albedos. Snow cover fraction min(1, h_s/0.05 m) (`ocean_slab_mod.F90`, `snow_min`). The spec
   quoted `hydrol.F90`, whose thick-ice limit is the snow albedo with a minimum of 0.08.
3. **k₂ = 0.025·H_eq²/t_R with t_R = 10⁶ s**, the L/U (100 km, 0.1 m s⁻¹) of TMW23's own solver
   (`FPT_MU71snow_Semtner.m`), so k₂ = 5.625×10⁻⁸ m² s⁻¹ = 4.9×10⁻³ m² d⁻¹. The spec's ≈ 5×10⁻³
   stands.
4. **V6 starts from the control's checkpoint of 2006-07-01 (day 2373)** in `checkpoints.nc`.
   The day-2434 `latest_state.nc` has since been overwritten by the running control. Window:
   day 2373 to 10950, 8577 days (23.5 years).
5. **Single-column forcing (V4, V5):** the Maykut–Untersteiner (MU71) monthly fluxes as listed in
   TMW23's solver. EW09's own Table S1 is in its SI, which is not on disk. Only the published
   data values are used, not the solver's GPL code.

## Interface amendments (2026-12-18)

Checked against `develop` (b8066efb), `feature/ocean-ladder` (f6698d71), `chore/style-refactor`
and climt-fv v0.2.0 before Task 1.

1. `climt._core.solve_tridiagonal(lower, diag, upper, rhs)` and
   `climt._components.simcloud.component.huang_q_sat(temperature, air_pressure, P)` are unchanged on
   every branch. Tasks 1–3 use them as written.
2. climt-fv: the 1-D FFSL API is unchanged from v0.1.0 to v0.2.0. Task 2 Step 0 installs tag v0.2.0.
3. `feature/ocean-ladder` (which contains `feature/codron-ocean`) moved the bulk formula into
   `climt._core.surface_fluxes` (`bulk_fluxes`, `bulk_flux_derivatives`,
   `lowest_level_air_density`, `TURBULENT_FLUX_DERIVATIVE`), with the Huang q_sat derivative by
   a ±0.01 K centred difference as in `LandIceSurface._linearised_fluxes`. `flux_derivative` moves
   from Task 3 to Task 6 and is built on those helpers; Task 6 Step 0 merges `feature/ocean-ladder`
   (replacing Task 8 Step 1's merge of `feature/codron-ocean`).
4. `feature/ocean-ladder` also couples every surface type through one `CoupledSurface`
   (1fe88e8e), supports stacked surfaces, sea ice over ocean, with pass-down forcing and
   `adjust_below` (3e20ed5e), refuses a model that computes its own turbulent fluxes unless
   `fluxes='model'`, and makes every skin implicit (98eeaf74, 55244291). Tasks 4, 6 and 8 were
   written for an exchange done in the driver. Before Task 4 they must be re-planned so that
   `ThicknessDistributionSeaIce` is the upper surface of a stack over `CodronOcean`. That is a
   design change, so it is left for Joy and not made here.
5. **Task 4 re-planned for the stack (Joy, 2026-12-18).** `feature/ocean-ladder` was merged into
   this branch before Task 4 (e622fcb7), not in Task 6 Step 0. The ice is the upper surface of a
   `CoupledSurface` stack over `CodronOcean`, the top owner of every sea cell (open water included,
   one blended surface per cell). Frazil is the core of the ice model's `adjust_below`: after each
   ocean step it reads the ocean's new `sea_surface_temperature` (T₁) and `deep_ocean_temperature`
   (T₂), returns the increments that set the layers below T_f to T_f as `lower_corrections`, and
   the new ice as `own_updates`. The ocean under the ice runs with `minimum_temperature=None`, so
   frazil, not the freezing floor, takes that heat. The basal flux is drawn during the ice's own
   step from the T₁ the ocean last wrote, and leaves the ocean through
   `heat_flux_into_surface_below` (Task 5's `heat_to_ocean`, a mean over the ice step). Its cap
   uses the ocean's interval, since T₁ is fixed over the ocean's window while the ice may step
   several times in it. Tasks 6 and 8 still need re-planning around the stack (Joy's call).
6. **Tasks 6 and 7 re-planned for the stack (Joy, 2026-12-18).** In climt a single column is a
   grid with one column, so Task 7 runs the real component in the same `CoupledSurface` stack as
   the coupled run, on `climt.get_grid(nx=1, ny=1)`, not a script around `step_columns`. Task 7 now
   follows Task 6. Kept concise and in climt's style:
   - The stack is written as any other: `Surface(ocean, "sea", interval=..., name="ocean")` and
     `Surface(ice, "sea", over="ocean")`. No helper and no check across the two: the ice's
     `mixed_layer_depth`, `deep_layer_depth` and `coupling_interval` are constructor arguments
     whose docstring says they must equal the ocean's depths and interval, and that the ocean
     needs `minimum_temperature=None`. The user keeps them consistent, as with other components.
   - The ice reads `sea_surface_temperature` (the ocean's `surface_temperature`, renamed by the
     stack), writes `surface_temperature` and the four albedos on the sea, reports
     `heat_flux_into_surface_below` (Task 5's `heat_to_ocean`), passes no stress down (the
     ocean gets the atmosphere's), and does the frazil in `adjust_below`. Its radiative and
     turbulent fluxes, stresses and precipitation reach it from the stack as means over its step.
     The ocean under it uses `fluxes="bulk"`, as the stack requires.
   - `mechanics="toppaladoddi2023"` is a documented constructor option (TW17's k₁ thinning and
     10 % yr⁻¹ export; removes ice volume without its latent heat, reported as
     `sea_ice_mechanical_volume_loss_heat_flux`), for reproducing TW17 (V4). It replaces both
     the `ValueError` of the earlier Task 6 and a script-only literal mode.
   - No frazil heat diagnostic: frazil is applied once per ocean step and the ice reports every
     call, so a per-call flux would be wrong in any mean. New ice shows in the ice fields.
   - sympl's wrappers are not needed: `UpdateFrequencyWrapper` duplicates `Surface(interval=)`,
     `ScalingWrapper` only multiplies (ΔF₀ is an offset), `TimeDifferencingWrapper` makes
     tendencies, which nothing here uses.
   - CodronOcean in one column must be a simple slab (`ekman=False, gent_mcwilliams=False,
     diffusion=False`). The code does not enforce it; the `CodronOcean` docstring and the
     manual page say so, and Task 7 sets the flags explicitly.
   Task 8 shrinks to a `CoupledSurface` list (ice over ocean, land, land ice); it is re-planned
   after Task 7.

## Review Focus

1. A checkpoint written by the control (no ice fields, has `freezing_floor_heating`) must start
   an ice run with ice-free sea cells; a checkpoint written by the ice run, category dimension
   included, must round-trip. → Task 6, `test_initial_state_and_netcdf_round_trip`.
2. Land and land-ice columns come out bit-identical. → Task 6, `test_non_sea_columns_untouched`.
3. Empty and nearly empty bins (a = 0; a = 1e-300 with v = 1e-301; a > 0 with v = 0) never give
   NaN, inf or negative area or volume. → Task 2, `test_empty_and_tiny_bins`; Task 5,
   `test_degenerate_states_stay_finite`.
4. Polar night (S = 0) and a fully snow-covered cell (ᾱ = 0.95): the shortwave split stays exact
   and finite. → Task 3, `test_split_shortwave_edge_cases`.
5. Fast thin-ice growth (0.5 m d⁻¹ in the thinnest bins, Courant > 1 at a one-hour step): transport
   sub-steps and keeps conservation and positivity. → Task 2, `test_fast_growth_substeps`.

---

## File structure

| file | responsibility | task |
|---|---|---|
| `climt/_components/sea_ice_itd/__init__.py` | exports | 1, 6 |
| `climt/_components/sea_ice_itd/bins.py` | `ThicknessBins`, `sinh_bins` | 1 |
| `climt/_components/sea_ice_itd/mechanics.py` | `spread_thickness` | 1 |
| `climt/_components/sea_ice_itd/transport.py` | `face_rates`, `advect_thickness`, `rebin`, `step_thickness_space` | 2 |
| `climt/_components/sea_ice_itd/params.py` | `SeaIceParameters` | 3 |
| `climt/_components/sea_ice_itd/surface_coupling.py` | net fluxes, flux derivative, shortwave split | 3 |
| `climt/_components/sea_ice_itd/thermodynamics.py` | albedo, conductance, surface balance, volume and snow change | 3 |
| `climt/_components/sea_ice_itd/ocean_coupling.py` | `basal_heat_flux`, `form_frazil` | 4 |
| `climt/_components/sea_ice_itd/column.py` | `IceState`, `ColumnForcing`, `ColumnOutputs`, `step_columns` | 5 |
| `climt/_components/sea_ice_itd/component.py` | `ThicknessDistributionSeaIce`, `initial_sea_ice_state` | 6 |
| `tests/sea_ice_itd_analytic.py` | TW15 and TW17 analytic references | 1 |
| `tests/test_sea_ice_itd_{mechanics,transport,thermodynamics,ocean_coupling,column,component}.py` | one per task | 1–6 |
| `scripts/experiments/sea_ice_itd_column.py` | V4, V5, V7a | 7 |
| `examples/simcloud_test/amip_codron.py` | the control's driver, copied unchanged | 8 |
| `examples/simcloud_test/amip_codron_ice.py` | coupled driver | 8 |
| `scripts/experiments/codron_ice_analysis.py` | V6 and V7b analysis | 9, 10 |

Bin indices are 0-based: bin j spans [edges[j], edges[j+1]); the top bin also holds ice thicker
than edges[N].

---

### Task 1: Thickness bins and volume-conserving mechanics

**Files:**
- Create: `climt/_components/sea_ice_itd/__init__.py` (module docstring only for now), `bins.py`, `mechanics.py`
- Create: `tests/sea_ice_itd_analytic.py`, `tests/test_sea_ice_itd_mechanics.py`

**Interfaces:**
- Produces:
  - `ThicknessBins` (frozen dataclass): `edges: np.ndarray` (N+1,), `h0: float`, `ds: float`;
    properties `n`, `widths` (N,), `centres` (N,, midpoints); methods `s(h) = asinh(h/h0)`,
    `ds_dh(h) = 1/sqrt(h² + h0²)`.
  - `sinh_bins(n_bins=26, h0=0.04, ds=0.25) -> ThicknessBins`, edges = h0·sinh(k·ds), k = 0…n.
  - `spread_thickness(area, volume, bins, k2, dt, *, edge0_rate=None) -> (area, volume, opened)`:
    arrays `(ncol, N)`, `opened` `(ncol,)` ≥ 0 is the area moved into open water. `edge0_rate`
    (scalar or `(ncol,)`, units of thickness per time, may be ±inf) is the growth rate at h = 0;
    only its positive part is used (amended 2026-12-18, Step 3 item 2). None means 0.
  - `tests.sea_ice_itd_analytic.tw17_reference_bins(bins, phi, k2, decay, t) -> (area, volume)`, each
    (N,): TW17 eq. 16 with the Green's function of eq. 15,
    G(y, s; y₀) = (4πk₂s)^(−½)·[exp(−(y−y₀)²/(4k₂s)) − exp(−(y+y₀)²/(4k₂s) + φy₀/k₂)], evaluated at
    y = h + φt by trapezoidal quadrature over y₀ ∈ [0, 12] (20 000 points), for
    g₀(y₀) = decay²·y₀·e^(−decay·y₀), then integrated over each bin (and times h for volume) on a sub-grid
    of 200 points per bin. At t = 0 it returns the projection of g₀.
  - `tests.sea_ice_itd_analytic.tw15_steady_bins(bins, q, H) -> area` (N,): ∫ h^q e^(−h/H) over each
    bin, normalised to sum 1.

- [ ] **Step 1: Write the failing tests** in `tests/test_sea_ice_itd_mechanics.py`.

```python
NONDIM = dict(n_bins=26, h0=0.04 / 1.5, ds=0.25)          # default bins in units of H_eq = 1.5 m

def test_sinh_bins_edges():
    b = sinh_bins()
    assert b.n == 26 and b.edges[0] == 0.0
    assert b.edges[1] == pytest.approx(0.0101045, rel=1e-5)
    assert b.edges[-1] == pytest.approx(13.3029, rel=1e-4)
    assert np.all(np.diff(b.edges) > 0)

def test_spread_conserves_area_and_volume():              # V3, mechanics
    rng = np.random.default_rng(0); b = sinh_bins()
    a = rng.uniform(0, 0.04, (50, b.n))
    v = a * (b.edges[:-1] + rng.uniform(0, 1, (50, b.n)) * b.widths)
    a2, v2, opened = spread_thickness(a, v, b, k2=5.625e-8, dt=3600.0)
    np.testing.assert_allclose(a2.sum(1) + opened, a.sum(1), rtol=0, atol=1e-12)
    np.testing.assert_allclose(v2.sum(1), v.sum(1), rtol=1e-13)
    assert (a2 >= 0).all() and (v2 >= 0).all() and (opened >= 0).all()

def test_spread_only_opens_water():
    b = sinh_bins(); a = np.zeros((1, b.n)); a[0, 0] = 0.5; v = a * 0.005
    a2, v2, opened = spread_thickness(a, v, b, k2=5.625e-8, dt=86400.0)
    assert opened[0] > 0 and v2.sum() == pytest.approx(v.sum(), rel=1e-13)

def test_spread_keeps_bin_means_in_range():            # amended 2026-12-18: rebin must never fire
    # V2 start (tw17, phi = 0, decay = 2) on NONDIM bins, 264 steps of 1/264: after every step no
    # bin with a > 1e-12 has v/a outside [edges_j, edges_{j+1}]

def test_spread_edge0_growth_suppresses_opening():      # amended 2026-12-18
    # one column, area in bins 0-3: edge0_rate = 0 gives the same result as None; opened falls
    # strictly as edge0_rate goes 0 -> 0.1 -> 1 -> 10 (NONDIM, k2 = 0.025, dt = 0.01); inf gives
    # opened == 0 exactly; a negative rate gives the same as 0; conservation and positivity hold
    # in every case; a (ncol,) edge0_rate acts per column

def test_spread_matches_absorbing_diffusion():          # V2 with phi = 0
    for n, ds, tol in ((26, 0.25, 0.05), (52, 0.125, None)):
        b = sinh_bins(n, NONDIM["h0"], ds)
        a, v = (x[None] for x in tw17_reference_bins(b, phi=0.0, k2=0.025, decay=2.0, t=0.0))
        lost = 0.0
        for _ in range(264):
            a, v, o = spread_thickness(a, v, b, k2=0.025, dt=1 / 264); lost += o[0]
        ref, _ = tw17_reference_bins(b, phi=0.0, k2=0.025, decay=2.0, t=1.0)
        err = np.abs(a[0] - ref).sum() / ref.sum()
        if tol: assert err < tol; err26 = err
        else: assert err < err26 / 1.5
        assert lost == pytest.approx(1 - ref.sum(), rel=0.05)
```

- [ ] **Step 2: Run them and see them fail**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_mechanics.py -q`
Expected: FAIL, `ModuleNotFoundError: climt._components.sea_ice_itd`.

- [ ] **Step 3: Implement `bins.py`, `mechanics.py` and the analytic helpers.**

`spread_thickness` is backward-Euler diffusion of g = a/width, written so that area and volume
change only by face fluxes:
1. Solve (I − Δt·k₂·L) g* = g, where L is the finite-volume Laplacian on the bin centres with
   g = 0 at edges[0] (distance centres[0] − edges[0]) and zero flux at edges[N]. The matrix
   depends only on (bins, k2, dt): build its inverse once by calling `climt._core.solve_tridiagonal`
   on the N unit vectors, cache it (`functools.lru_cache` keyed on `(edges.tobytes(), k2, dt)`),
   and apply it to all columns with one matmul. The inverse of this M-matrix is non-negative.
2. Area crossing each edge over the step, towards thicker ice:
   F_j = −Δt·k₂·(g*_j − g*_{j−1})/(centres_j − centres_{j−1}) for interior edges,
   F_0 = −Δt·k₂·g*_0/(centres_0 − edges_0), F_N = 0.
3. a_j += F_j − F_{j+1}; opened = −F_0.
4. **Volume** (amended 2026-12-18, third time, Joy's decision on the Task 2 gate): volume diffuses
   with the exact volume flux of the area diffusion, not as a tracer of the area flux. For
   ∂g/∂t = k₂ ∂²g/∂h², the volume density m = h·g obeys ∂m/∂t = ∂_h[k₂(h ∂g/∂h − g)] =
   ∂_h[k₂ h² ∂(m/h²)/∂h], whose flux vanishes at h = 0 whatever g does there, so no volume
   reaches open water (spec §5.3). Discretely, with u_j = v_j/(w_j c_j²) (w = widths, c = centres)
   solve per column, backward Euler,
   w_j c_j² u_j − Δt k₂ [e_{j+1}² (u_{j+1} − u_j)/(c_{j+1} − c_j) − e_j² (u_j − u_{j−1})/(c_j − c_{j−1})] = v_j,
   with zero flux at edges 0 and N; v_new = w c² u. The matrix is symmetric with positive diagonal,
   non-positive off-diagonals and row sums w_j c_j² > 0, so u ≥ 0 at any Δt, and summing the rows
   gives Σv_new = Σv exactly. It depends only on (bins, k2, dt): cache the map v → v_new as a matrix
   (as in item 1). Why: the earlier donor-cell tracer carried the donor's mean thickness across each
   edge, so a receiving bin's mean left its range and Task 2's `rebin` sent the area straight back,
   collapsing g(h) (Decision log, 2026-12-18). With this flux area and volume are discretisations of
   the same continuum solution, so v/a stays in range up to truncation error: in the V2 φ = 0 run
   `rebin` fires 0 times, against 1884 (N = 26) and 3645 (N = 52) with the tracer.
5. **Edge 0 with growth** (amended 2026-12-18, Joy's decision): the edge-0 coefficient in item 1
   is k₂/(c₀ − e₀)·B(P) instead of k₂/(c₀ − e₀), with P = (c₀ − e₀)·max(edge0_rate, 0)/k₂ and
   B(x) = x/(eˣ − 1) (B(0) = 1, B(+∞) = 0; evaluate stably: 1 for x < 1e-12, 0 for x > 700, ±inf
   handled). This is the Scharfetter–Gummel (exponentially fitted) flux of drift plus diffusion
   between open water (g = 0) and bin 0: growth at h = 0 pushes ice away from the edge that the
   diffusion would open. With TW15's growth ε/h (infinite at h = 0) it becomes TW15's zero-flux
   entrance boundary; with no growth it is the absorbing edge of item 1. Melt (edge0_rate < 0) is
   left to the transport (Task 2), so B uses only the positive part. Because the coefficient now
   varies by column, the area system is no longer one cached inverse: solve it per call with
   `climt._core.solve_tridiagonal_batched` (diagonal per column). Why: without it the split step
   opened 0.068 of the area in V1 started from the steady state, against TW15's none; with it,
   0 (Decision log, 2026-12-18).
6. Both systems are M-matrices, so a, v ≥ 0 at any Δt: the step-halving safety net of the earlier
   version is removed.

- [ ] **Step 4: Run the tests and see them pass**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_mechanics.py -q`
Expected: 4 passed.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/sea_ice_itd tests/sea_ice_itd_analytic.py tests/test_sea_ice_itd_mechanics.py
git commit -m "feat(sea-ice-itd): thickness bins and volume-conserving mechanics"
```

---

### Task 2: Transport along thickness with climt-fv (decision task)

**Files:**
- Create: `climt/_components/sea_ice_itd/transport.py`, `tests/test_sea_ice_itd_transport.py`
- Modify: this plan, section "Decision log" (numbers and the decision)

**Interfaces:**
- Consumes: `ThicknessBins`, `sinh_bins`, `spread_thickness` (Task 1); the analytic helpers.
- Produces:
  - `face_rates(area, volume, dvolume, bins, dt) -> (ncol, N+1)` m s⁻¹ at edges 0…N. Bin growth
    rate f_j = dvolume_j/(area_j·dt) where area_j > 0. Edge j (1 ≤ j ≤ N−1): linear interpolation in
    thickness between the mean thicknesses of bins j−1 and j; the value of the one non-empty
    neighbour if only one is non-empty; 0 if neither. Edge 0: f_0 if bin 0 is non-empty, else 0
    (amended 2026-12-18: signed; `advect_thickness` uses only its negative part, since open water
    never feeds the ice through transport, and `spread_thickness` only its positive part, as
    `edge0_rate`). Edge N: 0 (closed).
  - `advect_thickness(area, volume, face_rate, bins, dt) -> (area, volume, opened)`: moves area
    along h with the edge rates, carrying volume. Conserves Σv exactly; Σa + opened exactly.
    Volume that crosses edge 0 is put back into bin 0.
  - `rebin(area, volume, bins) -> (area, volume)`: a bin whose mean thickness lies outside its
    range moves all its area and volume to the bin that contains its mean thickness.
  - `step_thickness_space(area, volume, dvolume, bins, k2, dt, *, face_rate=None) -> (area, volume, opened)`:
    raises `ValueError` if any dvolume < −volume; then volume += dvolume exactly; bins left with
    area > 0 and volume = 0 send their area to `opened`; `advect_thickness` with
    `face_rate` (default `face_rates(...)` from the pre-source state); `spread_thickness` with
    `edge0_rate = face_rate[:, 0]`; `rebin`.
    `opened` sums all three routes.

- [ ] **Step 0: Install climt-fv v0.2.0 into both environments** (corrected 2026-12-18: it is not
  installed; an earlier amendment mistook an import from inside the climt-fv checkout for an
  install). Install the tag, not the working tree, which is on another branch:
  `conda run -n climt pip install --no-deps "git+file:///Users/joymonteiro/github/climt-fv@v0.2.0"`
  and the same for `climt-dev`. Its 1-D API (`ffsl_sweep`, `CartesianGrid`) is unchanged from v0.1.0.
  Check: `conda run -n climt python -c "import climt_fv; print(climt_fv.__version__)"` → `0.2.0`.

- [ ] **Step 1: Write the failing tests** in `tests/test_sea_ice_itd_transport.py`.

Test-mode stepping, shared by the V1 and V2 tests (a helper in the test file): with a rate
function r(h), dvolume = max(−v, a·r(h_mean)·dt), face_rate = r(edges) (edge 0 included; the
transport ignores inflow there), then `step_thickness_space(a, v, dvolume, bins, k2, dt, face_rate=...)`.

```python
pytest.importorskip("climt_fv")

def test_rebin_moves_out_of_range_bins():      # bin 2 holds ice of bin-5 thickness → moved whole
def test_face_rates_interpolation():           # two filled bins: linear in h; one-sided; edge 0 outflow only; edge N zero
def test_advect_conserves():                   # 50 random states, rates uniform in ±0.3 m/d, dt = 600 s:
    np.testing.assert_allclose(a2.sum(1) + opened, a.sum(1), rtol=0, atol=1e-12)
    np.testing.assert_allclose(v2.sum(1), v.sum(1), rtol=1e-13)
    assert (a2 >= 0).all() and (v2 >= 0).all()
def test_step_applies_dvolume_exactly():       # Σv_new == Σ(v + dvolume) to 1e-13; ValueError if dvolume < -volume
def test_fast_growth_substeps():               # Review Focus 5: 0.5 m/d in bins 0-3, dt = 3600 s; conservation and positivity as above
def test_empty_and_tiny_bins():                # Review Focus 3: a = 0; a = 1e-300, v = 1e-301; a > 0, v = 0 → all finite, ≥ 0
def test_v2_growth_and_melt():                 # phi = -0.4 and +0.5, k2 = 0.025, decay = 2, t = 1, dt = 1/264, NONDIM bins
    assert err26 < 0.05 and err52 < err26 / 1.5          # L1 of bin areas vs tw17_reference_bins
    assert opened_total == pytest.approx(1 - ref.sum(), rel=0.05)   # melt case
def test_v1_steady_state():                    # rate = eps/h - k1, eps = 1.849*0.025, k1 = 0.048, k2 = 0.025
    # amended 2026-12-18 (Joy's decision): start FROM ref = tw15_steady_bins(q=1.849, H=0.025/0.048),
    # area = ref, volume = ref * centres; dt = 0.01, to t = 40; compare a/a.sum() with ref.
    # (From the decay = 2 start no scheme can pass at t = 40: the converged continuum solution is
    # still 0.108 from the steady state, the slowest mode decaying at about k1²/(4 k2) = 0.023.
    # Starting from the steady state tests what V1 is for, that TW15's steady state is the
    # discrete step's equilibrium up to a discretisation error that falls with N.)
    assert err26 < 0.05 and err52 < err26 / 1.5
    assert opened_total < 0.01
```

- [ ] **Step 2: Run them and see them fail**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_transport.py -q`
Expected: FAIL on import of `transport`.

- [ ] **Step 3: Implement `transport.py`, option (a) of spec §5.7.**

`advect_thickness` uses `climt_fv.ffsl_sweep` in mode 1 on the mapped coordinate
s = asinh(h/h0), whose spacing is uniform (`ds`):
- `grid = climt_fv.CartesianGrid((N + 1,), (bins.ds,), (False,))`. Cell 0 is a receiver for open
  water (s from −ds to 0), empty at entry; cells 1…N are the bins.
- Courant numbers on the N+2 faces: `[0, min(rate_0, 0)·ds_dh(0)·dt/ds, rate_j·ds_dh(edges_j)·dt/ds for j = 1…N−1, 0]`.
- n_sub = ceil(max|C|/0.9); call `ffsl_sweep(mass, q, grid, -1, courant=C/n_sub)` n_sub times, with
  mass = area and tracer q = mean thickness (in empty cells q = the bin centre, so stencils stay
  finite).
- Afterwards area = mass[:, 1:], volume = mass·q with 0 where mass = 0, opened = mass[:, 0], and the
  receiver's volume is added to bin 0.

Rebin: one pass, vectorised with `np.searchsorted` on the edges and `np.add.at`.

- [ ] **Step 4: Run the tests**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_transport.py tests/test_sea_ice_itd_mechanics.py -q`
Expected: all pass, the transport file in under a minute (amended 2026-12-18: about 2 min, the
V1 test alone about 95 s; accepted, no slow marker).

- [ ] **Step 5: Gate and decision.** Write in the Decision log: the V1 and V2 errors at N = 26 and
  52, the opened areas, the largest sub-step count, the run times. If every gate in Step 1 passes,
  record "option (a) adopted". If any fails, **stop**: do not loosen a threshold. Bring Joy the
  numbers and the two remaining routes (spec §5.7): (b) add a non-uniform 1-D grid and an open end
  face to climt-fv, with tests there; or Lipscomb (2001) linear remapping inside climt, behind the
  same `advect_thickness` signature.

- [ ] **Step 6: Commit**

```bash
git add climt/_components/sea_ice_itd/transport.py tests/test_sea_ice_itd_transport.py docs/superpowers/plans/2026-12-15-sea-ice-thickness-distribution.md
git commit -m "feat(sea-ice-itd): transport along thickness with climt-fv FFSL"
```

---

### Task 3: Parameters, surface coupling and zero-layer thermodynamics

**Files:**
- Create: `climt/_components/sea_ice_itd/params.py`, `surface_coupling.py`, `thermodynamics.py`
- Test: `tests/test_sea_ice_itd_thermodynamics.py`

**Interfaces:**
- Produces:
  - `SeaIceParameters` (frozen dataclass). Fields and defaults: `freezing_temperature=271.35`,
    `melting_temperature=273.15`, `ice_density=917.0`, `snow_density=300.0`,
    `sea_water_density=1026.0`, `sea_water_heat_capacity=3994.0`, `liquid_water_density=1000.0`,
    `ice_conductivity=2.17`, `snow_conductivity=0.31`, `latent_heat_of_fusion=3.34e5`,
    `bulk_coefficient=0.0011`, `thickness_diffusivity=5.625e-8`,
    `frazil_thickness=0.10`, `ice_ocean_heat_transfer=0.0057`, `minimum_friction_velocity=5e-4`,
    `mixed_layer_depth=50.0`, `deep_layer_depth=150.0`, `open_water_albedo=0.07`,
    `bare_ice_albedo_visible=0.65`, `bare_ice_albedo_near_infrared=0.31`,
    `ice_albedo_thickness_scale=0.3`, `snow_albedo_visible=0.95`, `snow_albedo_near_infrared=0.56`,
    `snow_cover_depth=0.05`, `visible_fraction=0.49`, `minimum_thickness=1e-3`,
    `minimum_area=1e-12`, `snowfall_temperature=273.15`, `albedo_scheme="b26"`.
  - `net_downward_fluxes(sw_down, sw_up, lw_down, lw_up, sensible, latent) -> (net, shortwave)`.
  - (`flux_derivative` moved to Task 6, amended 2026-12-18: on `feature/ocean-ladder` the bulk
    formula and its derivative live in `climt._core.surface_fluxes` (`bulk_flux_derivatives`,
    `lowest_level_air_density`, `TURBULENT_FLUX_DERIVATIVE`), which this branch gets only at the
    Task 8 merge. The thermodynamics here takes D as an argument and needs nothing else.)
  - `split_shortwave(shortwave, fractions, albedo) -> (ncol, K)`: S_k = S·(1 − α_k)/(1 − ᾱ),
    ᾱ = Σ fractions·albedo; column 0 is open water, K = N + 1.
  - `bin_albedos(thickness, snow_depth, params) -> (visible, near_infrared)` and
    `broadband_albedo(visible, near_infrared, params)` (correction 2). With
    `albedo_scheme="tmw23"` bare ice uses TMW23 eq. 15 in both bands,
    α = (0.07 + 0.68)/2 + (0.07 − 0.68)/2·tanh(−h/0.67 m) (α_i = 0.68 as in TMW23's solver; open water
    kept at 0.07); snow is unchanged.
  - `conductance(thickness, snow_depth, params) -> K` = 1/(h/k_i + h_s/k_s).
  - `surface_temperature_and_melt(shortwave_bins, rest, D, t_ref, K, snowfall_heat, params) -> (T, melt_flux)`:
    T = (S_n + R + D·T_ref + Q + K·T_f)/(D + K); where T > T_m: T = T_m and
    melt_flux = S_n + R + D(T_ref − T_m) + Q + K(T_f − T_m), else 0. Q = ρ_liq·L_f·snowfall_liquid
    (liquid precipitation freezing on the ice; frozen snowfall releases nothing here).
  - `ThermoChange` NamedTuple: `dvolume (ncol, N)`, `snow_volume (ncol,)`, `heat_to_ocean (ncol,)`,
    `surface_melt_heat (ncol,)`, `basal_heat (ncol,)`, all heats in W m⁻² per unit cell area.
  - `ice_and_snow_change(area, volume, snow_volume, open_water, K, T, melt_flux, basal_flux, snowfall_liquid, snowfall_frozen, params, dt) -> ThermoChange`.
    Rules:
    - evaporation changes no ice or snow mass (its heat is already in F̄);
    - snow depth h_s = V_s/(1 − A), 0 where there is no ice; snowfall of both kinds adds
      (ρ_liq/ρ_s)·(snowfall_liquid + snowfall_frozen)·(1 − A)·Δt to V_s (both in m s⁻¹ of liquid);
    - surface melt energy a_n·M_n·Δt melts snow first, each bin at most its share a_n·h_s, then
      that bin's ice from the top; the snow left is spread evenly again;
    - basal: a_n·[K_n(T_f − T_n) − F_B]·Δt/(ρ_i L_f) (positive = growth);
    - a bin's total loss is capped at v_n, and the energy left over goes to `heat_to_ocean`;
    - a bin left thinner than `minimum_thickness`, or with 0 < a_n < `minimum_area`, melts
      completely, its latent heat taken from the ocean (negative `heat_to_ocean`).

- [ ] **Step 1: Write the failing tests.**

```python
def test_albedo_limits():
    p = SeaIceParameters()
    assert bin_albedos(np.array([[1e-9]]), np.array([[0.0]]), p) == approx((0.07, 0.07))
    assert bin_albedos(np.array([[10.0]]), np.array([[0.0]]), p) == approx((0.65, 0.31), abs=1e-6)
    assert bin_albedos(np.array([[10.0]]), np.array([[0.05]]), p) == approx((0.95, 0.56))
    assert bin_albedos(np.array([[10.0]]), np.array([[0.025]]), p) == approx((0.80, 0.435), abs=1e-6)

def test_tmw23_albedo_option():             # albedo_scheme='tmw23': h → 0 gives 0.07, h = 0.67 m gives 0.375 - 0.305*tanh(-1)

def test_split_shortwave_exact():            # random fractions summing to 1: Σ f·S_k == S to 1e-12; open water absorbs most
def test_split_shortwave_edge_cases():       # Review Focus 4: S = 0 → zeros; all-snow ᾱ = 0.95 exact; zero-area surfaces finite
def test_surface_balance_closes():           # below T_m: S + R + D(T_ref-T) + Q + K(T_f-T) == 0 to 1e-9; at T_m: equals melt_flux ≥ 0
def test_thin_ice_surface_near_freezing():   # h = 1 cm, T_ref = 240 K, R = -100 W/m2 → |T - T_f| < 1 K
def test_thermo_energy_exact():
    # 200 random cells, random liquid and frozen snowfall:
    # Σ_n a_n (F_n + F_B) - ρ_liq L_f s_frozen (1 - A) == ΔE/dt + heat_to_ocean to 1e-6 W/m2,
    # with F_n = S_n + R + D (T_ref - T_n) and E = -L_f (ρ_i Σv + ρ_s V_s) (new snow included)
def test_melt_cap_returns_heat():            # 2 cm bin, melt 500 W/m2 for 1 h → dvolume == -v; heat_to_ocean equals the excess
def test_snow_melts_before_ice():            # 0.2 m snow, 1 h of 100 W/m2 → dvolume == 0, snow decreases
def test_frozen_snowfall_releases_no_heat(): # same s on ice as frozen vs liquid: same snow added; Q only for liquid (T lower for frozen)
```

- [ ] **Step 2: Run and see them fail**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_thermodynamics.py -q`
Expected: FAIL on import.

- [ ] **Step 3: Implement the three modules** with the signatures and rules above.

- [ ] **Step 4: Run and see them pass**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_thermodynamics.py -q`
Expected: 10 passed.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/sea_ice_itd/{params,surface_coupling,thermodynamics}.py tests/test_sea_ice_itd_thermodynamics.py
git commit -m "feat(sea-ice-itd): zero-layer thermodynamics and the flux-derivative split"
```

---

### Task 3b: Manual — numerics in thickness space (added 2026-12-18 at Joy's request)

Joy asked for the mathematical justification of the thickness-space numerics chosen on
2026-12-18 to go into the climt manual, as its own task. Written by the controller after Task 2's
gate is rerun, so that it quotes the final numbers.

**Files:**
- Create: `docs/user-guide/sea_ice_itd.qmd` (Task 6 Step 5 extends this page; it no longer
  creates it), sidebar entry in `docs/_quarto.yml` under User Guide → Components, after
  `sea_land_ice.qmd`.

**Content** (one section, "Numerics in thickness space"; LaTeX, rendered by Quarto):
1. The equation the step solves (spec §3.1 with k₁ = 0, plus the thermodynamic drift), and the
   three things a discretisation must keep: Σv changes only by the thermodynamic source, Σa + A is
   conserved, a, v ≥ 0, and the bin means stay in their bins.
2. Why the volume diffuses with its own flux: derivation of
   ∂(hg)/∂t = ∂_h[k₂ h² ∂_h(hg/h²)] from ∂g/∂t = k₂ ∂²g/∂h²; the zero volume flux at h = 0;
   the discrete system in u = v/(w c²), why it is an M-matrix (u ≥ 0 at any Δt) and why the flux
   form conserves Σv exactly. The null it replaces: the donor-cell tracer, and why it makes the
   receiving bin's mean leave its range, so `rebin` undoes the spreading (with the numbers).
3. Why the edge-0 flux is exponentially fitted: the continuum flux J = −r g + … at h = 0, the
   split step's leak, the Scharfetter–Gummel flux between g = 0 and bin 0 with the Bernoulli
   function, its two limits (absorbing edge with no growth; TW15's entrance boundary for
   r = ε/h, where 1 + ε/k₂ ≥ 2), and what it does in the dimensional model (weak suppression,
   mechanics still opens water as spec §5.3 intends).
4. The test that checks it: V1 from the TW15 steady state, and why V1 from the decay start
   cannot pass at t = 40 (slowest mode ≈ k₁²/(4k₂)); the gate table.
5. Scope and limits: drawn from the method (split error O(Δt) at edge 0 when growth is finite;
   `rebin` acts as a remap for the thinnest bins when growth·Δt exceeds a bin width).

- [ ] **Step 1:** Write the page; `quarto render docs/user-guide/sea_ice_itd.qmd` (or the project's
  docs build) without errors.
- [ ] **Step 2: Commit** `docs(sea-ice-itd): manual page, numerics in thickness space`.

---

### Task 4: Ocean coupling helpers

**Files:**
- Create: `climt/_components/sea_ice_itd/ocean_coupling.py`, `tests/test_sea_ice_itd_ocean_coupling.py`

**Interfaces:**
- Consumes: `SeaIceParameters` (Task 3), `ThicknessBins` (Task 1).
- Produces:
  - `basal_heat_flux(sea_surface_temperature, tau_x, tau_y, params, coupling_interval) -> F_B`
    (ncol,), W m⁻² per unit ice area, ≥ 0:
    min(c·ρ_w c_w u*·(T₁ − T_f)⁺, ρ_w c_w H₁ (T₁ − T_f)⁺/coupling_interval), u* = max(u*_min, √(|τ|/ρ_w)).
    The cap is per unit ice area, so the cell's draw (1 − A)·F_B never exceeds it.
    `coupling_interval` is the interval of the ocean under the ice (amendment 5): T₁ is the value
    the ocean last wrote and stays fixed over the ocean's window, so k ice steps of Δt = interval/k
    together draw at most ρ_w c_w H₁ (T₁ − T_f)⁺ per unit ice area. `sea_surface_temperature` is
    the state's `sea_surface_temperature` (the ocean's renamed `surface_temperature`).
  - `Frazil` NamedTuple: `open_water, area, volume, t1, t2, heat` (heat in J m⁻²).
  - `form_frazil(open_water, area, volume, t1, t2, bins, params) -> Frazil`: deficit
    E = ρ_w c_w [H₁(T_f − T₁)⁺ + H₂(T_f − T₂)⁺]; ΔV = E/(ρ_i L_f); new area ΔA = min(A, ΔV/h_new) into
    the bin containing h_new with volume ΔA·h_new; the rest of ΔV is added to the thinnest
    non-empty bin (to the h_new bin if none); layers below T_f are set to T_f.
    This is the array core of the ice model's `adjust_below` (amendment 5): `t1`, `t2` are the
    ocean's `sea_surface_temperature` and `deep_ocean_temperature` after its step; Task 6 turns
    `Frazil.t1 − t1`, `Frazil.t2 − t2` into `lower_corrections` and the new `open_water`, `area`,
    `volume` minus the old into `own_updates`. H₁, H₂ are `params.mixed_layer_depth`,
    `params.deep_layer_depth`, which must equal the ocean's depths (checked in Task 6). Pure
    numpy, no sympl.

- [ ] **Step 1: Write the failing tests.**

```python
def test_basal_flux_formula():   # tau = (0.1, 0), T1 = T_f + 0.5 → 115.30 W/m2 (rel 1e-4)
def test_basal_flux_floor_and_freezing():   # tau = 0 → 5.84 W/m2; T1 <= T_f → 0
def test_basal_flux_cap():       # mixed_layer_depth = 0.01 → 1026*3994*0.01*0.5/3600 = 5.692 W/m2
def test_basal_cap_over_ocean_window():   # mixed_layer_depth = 0.01, T1 = T_f + 0.5, tau = 1 N/m2, coupling_interval = 86400:
    # 24 ice steps of 3600 s at the same T1 draw sum(F_B*3600) == 1026*3994*0.01*0.5 (rel 1e-12), never more
def test_frazil_energy_exact():  # T1 = T_f - 0.1, T2 = T_f - 0.05:
    assert f.heat == approx(rho_w*c_w*(50*0.1 + 150*0.05))
    assert rho_i*L_f*(f.volume.sum() - volume.sum()) == approx(f.heat, rel=1e-13)
    assert f.t1 == T_f and f.t2 == T_f
def test_frazil_new_area_at_h_new():   # A = 1, T1 = T_f - 0.1, T2 warm: area 0.66898 in bin 6 ([0.0852, 0.1116) m), A = 0.33102
def test_frazil_open_water_used_up():  # A = 0.01: area 0.01 at h_new, the rest thickens the thinnest ice; A + Σa == 1
def test_no_frazil_above_freezing():   # arrays returned unchanged, heat == 0
```

- [ ] **Step 2: Run and see them fail**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_ocean_coupling.py -q`
Expected: FAIL on import.

- [ ] **Step 3: Implement `ocean_coupling.py`.**

- [ ] **Step 4: Run and see them pass**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_ocean_coupling.py -q`
Expected: 8 passed.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/sea_ice_itd/ocean_coupling.py tests/test_sea_ice_itd_ocean_coupling.py
git commit -m "feat(sea-ice-itd): basal heat flux and frazil"
```

---

### Task 5: The column step

**Files:**
- Create: `climt/_components/sea_ice_itd/column.py`, `tests/test_sea_ice_itd_column.py`

**Interfaces:**
- Consumes: everything in Tasks 1–4.
- Produces:
  - `IceState` NamedTuple: `open_water (ncol,)`, `area (ncol, N)`, `volume (ncol, N)`,
    `snow_volume (ncol,)`, `bin_temperature (ncol, N)`.
  - `ColumnForcing` NamedTuple, all `(ncol,)`: `sw_down, sw_up, lw_down, lw_up, sensible, latent`
    (surface values), `surface_temperature` (T_ref, the value the atmosphere used),
    `sea_surface_temperature` (T₁), `air_temperature, air_pressure` (lowest level),
    `surface_pressure, wind_speed`, `snowfall_liquid` (m s⁻¹, liquid precipitation that turns to
    snow on the ice; already zero where the lowest-level air is at or above `snowfall_temperature`),
    `snowfall_frozen` (m s⁻¹ of liquid, precipitation that arrives frozen; zero unless the
    atmosphere has an ice phase), `tau_x, tau_y`.
  - `ColumnOutputs` NamedTuple, all `(ncol,)`: `surface_temperature, albedo_visible,
    albedo_near_infrared, heat_to_ocean, surface_melt_heat, basal_heat, snowfall_heat` (L_f released
    at the surface by liquid snowfall, diagnostic only), `frozen_snowfall_heat` (H_precip),
    `closure_heat, energy_residual`. No surface humidity: `SurfaceSpecificHumidity` sets it from
    `surface_temperature` inside the dycore every step, which matches the q_sat derivative in D.
  - `step_columns(ice, forcing, bins, params, dt, coupling_interval) -> (IceState, ColumnOutputs)`.
    `coupling_interval` is the ocean's interval (amendment 5); `heat_to_ocean` is what the
    component reports as `heat_flux_into_surface_below`, a mean over `dt`.

Order inside `step_columns` (decided here):
1. Albedos of open water and of each bin from the start-of-step state; broadband for the split.
2. F̄ and S (`net_downward_fluxes`); R = F̄ − S; D; S_k (`split_shortwave`); F_B.
3. Q = ρ_liq L_f·snowfall_liquid; per-bin T_n and melt flux.
4. `ice_and_snow_change`.
5. Open water F_0 = S_0 + R + D(T_ref − T₁). T̄ = A·T₁ + Σ a_n T_n with start-of-step areas and the
   new temperatures. closure = D·(T_ref − T̄) (spec §5.4, point 2, routed into the ocean).
6. heat_to_ocean = A·F_0 − (1 − A)·F_B + thermo leftovers − closure − A·ρ_liq L_f·snowfall_frozen
   (frozen snow falling into open water is melted by the ocean).
7. `step_thickness_space(area, volume, dvolume, bins, params.thickness_diffusivity, dt)`; A += opened.
8. If no ice is left in a cell and V_s > 0: heat_to_ocean −= ρ_s L_f V_s/Δt and V_s = 0.
9. Outputs: surface_temperature = T̄ from step 5 (correction 1); albedos from the end-of-step state;
   energy_residual from the Global Constraints formula. `bin_temperature` = T_n in non-empty
   bins, T_f elsewhere.

- [ ] **Step 1: Write the failing tests.**

```python
def test_energy_closes_every_step():        # V3: 200 random columns x 50 steps of 600 s, T_ref fed back, random liquid and frozen snowfall
    assert np.abs(out.energy_residual).max() <= 1e-6
    np.testing.assert_allclose(ice.open_water + ice.area.sum(1), 1.0, atol=1e-12)
def test_ice_free_columns_match_open_ocean():   # A = 1, no ice, T1 > T_f
    np.testing.assert_allclose(out.heat_to_ocean, F_bar, atol=1e-9)
    np.testing.assert_array_equal(out.surface_temperature, forcing.sea_surface_temperature)
    assert (out.albedo_visible == 0.07).all() and (out.albedo_near_infrared == 0.07).all()
    # and with snowfall_frozen = s: heat_to_ocean == F_bar - ρ_liq L_f s
def test_closure_telescopes():              # fixed forcing, 100 steps, T_ref = last output: |mean closure| < 0.01 W/m2
def test_cold_column_grows_ice():           # 1 m ice, LW down 150 W/m2, snowfall on: Σv and V_s increase
def test_mechanics_opens_water_without_changing_volume():   # compact 2 m pack, A = 0, no net heat: A > 0 after a day, Σv change == thermodynamic change (1e-13)
def test_degenerate_states_stay_finite():   # Review Focus 3, through step_columns
```

- [ ] **Step 2: Run and see them fail**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_column.py -q`
Expected: FAIL on import.

- [ ] **Step 3: Implement `column.py`** in the order above.

- [ ] **Step 4: Run all sea-ice tests**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_*.py -q`
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add climt/_components/sea_ice_itd/column.py tests/test_sea_ice_itd_column.py
git commit -m "feat(sea-ice-itd): column step with exact energy closure"
```

---

### Task 6: The climt component, exports and documentation

**Files:**
- Create: `climt/_components/sea_ice_itd/component.py`, `tests/test_sea_ice_itd_component.py`,
  `docs/api/ThicknessDistributionSeaIce.qmd`, `docs/user-guide/sea_ice_itd.qmd`
- Modify: `climt/_components/sea_ice_itd/__init__.py`, `climt/_components/__init__.py`,
  `climt/__init__.py`, `docs/api/index.qmd`, `docs/_quarto.yml`, `HISTORY.rst`

**Interfaces:**
- Consumes: `step_columns` and the NamedTuples (Task 5), `form_frazil` (Task 4), `sinh_bins`,
  `SeaIceParameters`, `CoupledSurface`/`Surface` (feature/ocean-ladder).
- Produces (amendment 6: the ice is the upper surface of a `CoupledSurface` stack):
  - `ThicknessDistributionSeaIce(Stepper)`,
    `__init__(self, bins=None, coupling_interval=3600.0, mechanics="volume_conserving", frozen_snowfall=False, **kwargs)`.
    Keyword arguments named like `SeaIceParameters` fields override parameters; the rest go to
    `Stepper`. The parameters are kept as `self.params`, the bins as `self.bins`. The docstring
    says that `mixed_layer_depth`, `deep_layer_depth` (and ρ_w, c_w) must equal the ocean's
    under it, `coupling_interval` must equal that ocean's `Surface` interval, and the ocean
    needs `minimum_temperature=None`; nothing checks this.
  - `mechanics`: `"volume_conserving"` (approach B) or `"toppaladoddi2023"`, TW17's setup: k₁ =
    0.048·1.5/10⁶ m s⁻¹ of thinning and an export of 10 % per year (−0.1 yr⁻¹·h), both added to the
    bin growth rates. The docstring says it removes volume without its latent heat, so energy is
    not conserved, and that it exists to reproduce TW17. The volume it removes is reported as
    `sea_ice_mechanical_volume_loss_heat_flux` (ρ_i L_f × the volume rate, W m⁻²), is not charged
    to `heat_flux_into_surface_below`, and is added to the energy residual's budget so that
    `sea_ice_energy_residual` still closes. Any other value raises `ValueError`.
  - `adjust_below(lower_outputs) -> (lower_corrections, own_updates)`: `form_frazil` on the sea
    cells from `lower_outputs["sea_surface_temperature"]` and `["deep_ocean_temperature"]` and the
    ice fields of its last step (kept on the instance; `adjust_below` only follows its own step
    in the same call). Returns `{sea_surface_temperature: Frazil.t1 − t1,
    deep_ocean_temperature: Frazil.t2 − t2}` and the increments of `open_water_area_fraction`,
    `sea_ice_area_fraction_in_category`, `sea_ice_volume_in_category`, and of
    `sea_ice_concentration`, `sea_ice_volume`, `sea_ice_mean_thickness` to match. Raises if
    |ρ_w c_w (H₁ΔT₁ + H₂ΔT₂) − ρ_i L_f ΔV| > 1e-6 J m⁻² anywhere.
  - `frozen_snowfall=True` is for atmospheres with an ice phase (`SundqvistCondensation`, i.e.
    `--clouds sundqvist` or `grundner`): it adds `snowfall_amount` and `precipitation_amount`
    (kg m⁻², over the condensation step) to the inputs. Then
    snowfall_frozen = `stratiform_precipitation_rate`·`snowfall_amount`/`precipitation_amount`
    (0 where `precipitation_amount` ≤ 0; the ratio does not depend on the condensation step), and
    snowfall_liquid = (convective + stratiform − snowfall_frozen) where `air_temperature[0]` <
    `snowfall_temperature`, else 0. With `frozen_snowfall=False`, snowfall_frozen = 0, and a state
    that contains `snowfall_amount` raises `ValueError` naming the flag, so the L_f that Sundqvist
    already released in the air is never added a second time.
  - State fields. Category fields have dims `["sea_ice_categories", "*"]`, units of fractions
    `"dimensionless"`:
    - in and out: `open_water_area_fraction`, `sea_ice_area_fraction_in_category`,
      `sea_ice_volume_in_category` (m, per unit cell area), `snow_volume_on_sea_ice` (m),
      `sea_ice_surface_temperature_in_category` (K), `surface_temperature`, and the four RRTMG albedos
      (`surface_albedo_for_{direct,diffuse}_{shortwave,near_infrared}`; visible value in the
      shortwave pair, near-infrared value in the other).
    - in only: `sea_surface_temperature` (K, ocean layer 1: the ocean's `surface_temperature`,
      renamed by the stack), the four
      radiative fluxes (dims as in `LandIce`, surface = interface 0),
      `surface_upward_sensible_heat_flux`, `surface_upward_latent_heat_flux` (from the stack),
      `air_temperature`,
      `air_pressure`, `surface_air_pressure`, `eastward_wind`, `northward_wind` (lowest level used),
      `convective_precipitation_rate`, `stratiform_precipitation_rate` (m s⁻¹),
      `eastward_wind_stress`, `northward_wind_stress` (Pa), `area_type`.
    - diagnostics (W m⁻² unless stated, 0 off sea): `heat_flux_into_surface_below` (what the
      stack passes to the ocean, a mean over the step),
      `sea_ice_concentration` (1 − A), `sea_ice_volume` (m), `sea_ice_mean_thickness` (m, 0 where
      no ice), `snow_depth_on_sea_ice` (m), `sea_ice_surface_melt_heat_flux`,
      `sea_ice_basal_heat_flux`, `sea_ice_snowfall_heat_flux`, `sea_ice_frozen_snowfall_heat_flux`,
      `sea_ice_closure_heat_flux`, `sea_ice_energy_residual`, and with
      `mechanics="toppaladoddi2023"` `sea_ice_mechanical_volume_loss_heat_flux`. No stresses
      and no freshwater are reported, so the stack passes the atmosphere's stress to the ocean.
  - `initial_sea_ice_state(state, bins=None) -> dict[str, DataArray]`: A = 1, a = v = 0, V_s = 0,
    bin temperatures T_f, and `sea_surface_temperature` = the state's `surface_temperature`. The
    caller adds only the fields the state lacks.
  - Exported from `climt`: `ThicknessDistributionSeaIce`, `initial_sea_ice_state`.

- [ ] **Step 0 (amended 2026-12-18): Merge `feature/ocean-ladder`** — already done before Task 4
  (amendment 5, e622fcb7); merge again only if it has moved. Add to `component.py`
  `flux_derivative(t_ref, air_temperature, air_pressure, surface_pressure, wind_speed, params) -> D`
  (W m⁻² K⁻¹) = 4σT_ref³ + the sum of `bulk_flux_derivatives(wind_speed,
  lowest_level_air_density(air_pressure, air_temperature), dq_sat, bulk_coefficient=params.bulk_coefficient,
  latent_heat=None)` (the stack's latent heat, Task 6 ruling), dq_sat the ±0.01 K centred difference of
  `huang_q_sat(T, p_s, SimCloud().params)` as in `LandIceSurface._linearised_fluxes`. Test:
  `test_flux_derivative_matches_finite_difference` (LW + `bulk_fluxes` SH + LH with huang_q_sat,
  central difference at ±0.01 K agrees with D within 5 %).

- [ ] **Step 1: Write the failing tests.** Build the state by hand (helper `_state()`): 4 columns
  (sea with 2 m ice and 5 % leads, open sea, land, land_ice), 2 model levels, realistic winter
  fluxes. The component tests call it directly; the stack tests run it in
  `CoupledSurface([Surface(slab, "sea", interval=HOUR, name="ocean"), Surface(ice, "sea", over="ocean"), ...])`
  with `slab = CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False, minimum_temperature=None)`,
  as `tests/test_surfaces.py::config7` does with its stub ice.

```python
def test_one_step_on_mixed_state():         # runs; |sea_ice_energy_residual| <= 1e-6 in sea columns
def test_non_sea_columns_untouched():       # Review Focus 2: every output in columns 2, 3 equals its input (array_equal)
def test_initial_state_and_netcdf_round_trip(tmp_path):
    # Review Focus 1: state without ice fields (+ freezing_floor_heating) → initial_sea_ice_state → one step;
    # write all DataArrays with xarray to netCDF, read back as DataArrays, step again:
    # outputs array_equal to stepping the in-memory state
def test_rejects_unknown_mechanics():       # mechanics="other" → ValueError
def test_literal_mechanics_reports_volume_loss():   # mechanics="toppaladoddi2023", 1 day:
    # Σv falls by k1 and export; ρ_i L_f × that rate == sea_ice_mechanical_volume_loss_heat_flux; residual <= 1e-6
def test_stack_over_slab_ocean():          # 12 calls of 10 min, ocean hourly:
    # ice writes surface_temperature and albedos on sea; the ocean's SST stays in sea_surface_temperature;
    # |interface_residual| < 1e-10; |sea_ice_energy_residual| <= 1e-6
def test_frazil_through_adjust_below():    # sea cell with SST = T_f + 0.05 and strong cooling, 1 day in the stack:
    # sea_surface_temperature never below T_f; new ice appears; per ocean step
    # ρ_w c_w (H1 ΔT1 + H2 ΔT2) of the correction == ρ_i L_f ΔΣv (rel 1e-12)
def test_parameter_override():              # ThicknessDistributionSeaIce(frazil_thickness=0.15).params.frazil_thickness == 0.15
def test_frozen_snowfall_input():           # frozen_snowfall=True, state with snowfall_amount = half of precipitation_amount:
    # residual <= 1e-6; sea_ice_frozen_snowfall_heat_flux == -ρ_liq L_f · strat_rate/2 in sea columns
def test_refuses_unflagged_frozen_snowfall():   # frozen_snowfall=False and snowfall_amount in state → ValueError
```

- [ ] **Step 2: Run and see them fail**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_component.py -q`
Expected: FAIL on import.

- [ ] **Step 3: Implement `component.py` and the exports.** `array_call` selects sea columns,
  builds `IceState` and `ColumnForcing` (snowfall split as under `frozen_snowfall` above), calls `step_columns(..., timestep.total_seconds(), self._coupling_interval)`,
  and writes results into copies of the inputs.

- [ ] **Step 4: Run all sea-ice tests and the export test**

Run: `conda run -n climt python -m pytest tests/test_sea_ice_itd_*.py -q && conda run -n climt python -c "import climt; climt.ThicknessDistributionSeaIce()"`
Expected: all pass; no error.

- [ ] **Step 5: Documentation.**
  - `docs/api/ThicknessDistributionSeaIce.qmd`, `docs/api/index.qmd` and the `docs/_quarto.yml`
    quartodoc list, following `docs/api/LandIce.qmd`.
  - `docs/user-guide/sea_ice_itd.qmd` (created in Task 3b with the numerics section; extend it), with:
    - the thickness equation and the k₁ identity (spec §3.1, §3.2);
    - the zero-layer surface balance and its cost (§5.2);
    - the flux split and the closure term, with correction 1;
    - frazil and the basal flux;
    - the parameter table;
    - how to stack it over an ocean with `CoupledSurface` (amendment 6): which depths and
      interval must match, `minimum_temperature=None`, and that CodronOcean in a single column
      must be a slab (`ekman=False, gent_mcwilliams=False, diffusion=False`);
    - the limits: stage 1, no drift, no heat capacity, one snow depth, no snow-to-ice conversion,
      `mechanics="toppaladoddi2023"` does not conserve energy (for reproducing TW17 only).
  - `CodronOcean` docstring: one sentence that in a single column it must be configured as a
    slab (the three flags above); the code does not enforce it.
    Log-pressure axes where any profile is plotted.
  - `HISTORY.rst`, Unreleased: one entry.

- [ ] **Step 6: Commit**

```bash
git add climt docs HISTORY.rst tests/test_sea_ice_itd_component.py
git commit -m "feat(sea-ice-itd): ThicknessDistributionSeaIce component and docs"
```

---

### Task 7: Single-column experiments (V4, V5, V7a)

(Re-planned in amendment 6: the column is the climate run's stack on a one-column grid.)

**Files:**
- Create: `scripts/experiments/sea_ice_itd_column.py`
- Output: `debug_data/sea_ice_itd/` (NetCDF and figures)
- Modify: this plan, "Decision log"

**Interfaces:**
- Consumes: `ThicknessDistributionSeaIce`, `initial_sea_ice_state`, `sinh_bins` (Task 6),
  `CodronOcean`, `CoupledSurface`, `Surface`, `MonthlyClimatology`, `climt.get_grid`,
  `climt.get_default_state`.

The script runs one column for 30 years with a 10-minute step and analyses the last 5:
- **Grid and state:** `climt.get_grid(nx=1, ny=1, nz=2)`, latitude 80° N, `area_type` sea;
  `get_default_state([atmosphere, ocean, ice])` plus `initial_sea_ice_state`; both ocean layers
  start at T_f; winds 0, so the stack's bulk fluxes on the ocean and D are radiative only
  (D = 4σT³).
- **Ocean:** `CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False,
  minimum_temperature=None)` (50 m + 150 m; convective adjustment at its default), set
  explicitly with a comment that a single-column Codron must be a slab.
- **Surface:** `CoupledSurface([Surface(ocean, "sea", interval=timedelta(hours=1), name="ocean"),
  Surface(ice, "sea", over="ocean", fluxes="state")])`; the ice steps every call,
  `coupling_interval=3600`.
- **Atmosphere:** `MU71Atmosphere(DiagnosticComponent)` in the script (~30 lines). Constructor
  `delta_f0=2.0, snow=True`. From MU71 monthly means (×15.9 W m⁻²; correction 5), interpolated by
  `MonthlyClimatology` (built from an in-memory 1×1 `xarray.Dataset`, so the monthly means are
  kept exactly):
  - SW↓ = [0, 0, 1.9, 9.9, 17.7, 19.2, 13.6, 9.0, 3.7, 0.4, 0, 0];
  - LW↓ = [10.4, 10.3, 10.3, 11.6, 15.1, 18.0, 19.1, 18.7, 16.5, 13.9, 11.2, 10.9], + ΔF₀;
  - sensible heat towards the surface [1.18, 0.76, 0.72, 0.29, −0.45, −0.39, −0.30, −0.40, −0.17, 0.10, 0.56, 0.79];
  - latent [0, −0.02, −0.03, −0.09, −0.46, −0.70, −0.64, −0.66, −0.39, −0.19, −0.01, −0.01].
  It writes the four radiative fluxes (surface = interface 0) with SW↑ = the state's albedo × SW↓
  (visible/near-infrared halves) and LW↑ = σ·T_s⁴ of the state's `surface_temperature`, the two
  turbulent fluxes upward (negatives of the above), and the snow (our choice, stated in the
  docstring): a constant `stratiform_precipitation_rate` from 20 August to 31 May, 0.35 m of snow
  in all, with `air_temperature[0]` = 250 K so it falls as `snowfall_liquid`; `--no-snow` sets
  `snow=False`.
- **Loop** (as climt's examples): `state.update(atmosphere(state))`; `state["time"] += dt`;
  `state.update(surface(state))`; `surface.prime(state, recompute=True)` once before it.
- **Checks every step:** |`sea_ice_energy_residual`| ≤ 1e-6 W m⁻²; |`surface.interface_residual`|
  ≤ 1e-10 W m⁻²; the ocean's `last_closure` ≤ 1e-6 W m⁻². **Over the run:** the column's heat
  E = ρ_w c_w (H₁T₁ + H₂T₂) − ρ_i L_f Σv − ρ_s L_f V_s against the time integral of the net
  surface forcing the ice was given (radiative + turbulent − frozen-snowfall heat, plus, in the
  literal mode, `sea_ice_mechanical_volume_loss_heat_flux`). Pass: |ΔE − ∫F dt|/(30 yr) <
  0.01 W m⁻². This is the only check that catches ice depths that differ from the ocean's.
- `--mechanics conserving` (default) or `--mechanics literal` (`mechanics="toppaladoddi2023"`,
  V4 only).
- `--n-bins/--ds/--dt-minutes` for V7a.

Outputs: daily ⟨h⟩, A, g(h), T₁ and the residuals to `debug_data/sea_ice_itd/column_<tag>.nc`;
figures of the ⟨h⟩ seasonal cycle and of the annual-mean g(h) (log axis, exponential fit for
h > 1.5 m).

- [ ] **Step 1: Write the script**, with `main(argv)` and a `--years` option.
- [ ] **Step 2: Smoke run** — `conda run -n climt python scripts/experiments/sea_ice_itd_column.py --years 1 --tag smoke`.
  Expected: it finishes, max |energy residual| ≤ 1e-6 W m⁻² (printed).
- [ ] **Step 3: V4** — `--mechanics literal --years 30 --tag v4`. Record the ⟨h⟩ maximum and minimum
  against TW17 Fig. 2 (2.36 m and 1.72 m at ΔF₀ = 2 W m⁻²). Qualitative: report either way.
- [ ] **Step 4: V5** — `--years 30 --tag v5`. Record the e-folding length of the thick tail (TW15:
  0.78 m), the August open-water maximum (TMW23: 6.7 % in mid-August), and the ⟨h⟩ trend over the
  last 10 years. If the tail collapses (more than 90 % of the area in one bin) or runs away
  (e-folding over 3 m, or ⟨h⟩ drifting by more than 0.1 m yr⁻¹), **stop** and bring it to Joy
  (spec §8, V5).
- [ ] **Step 5: V7a** — repeat V5 with `--n-bins 52 --ds 0.125` and with `--dt-minutes 5`. Pass: annual
  mean and range of ⟨h⟩ within 5 %, tail e-folding within 10 %.
- [ ] **Step 6: Decision log, then commit**

```bash
git add scripts/experiments/sea_ice_itd_column.py docs/superpowers/plans/2026-12-15-sea-ice-thickness-distribution.md
git commit -m "exp(sea-ice-itd): single-column V4, V5 and convergence"
```

---

### Task 8: Coupled driver, run worktree and smoke test

**Files:**
- Merge: `feature/codron-ocean` into `feature/sea-ice-itd`
- Create: `examples/simcloud_test/amip_codron.py` (copied unchanged from
  `/Users/joymonteiro/github/climt-runs/codron-earth/examples/simcloud_test/amip_codron.py`),
  `examples/simcloud_test/amip_codron_ice.py`
- Outside git: the run worktree `/Users/joymonteiro/github/climt-runs/codron-ice`, `debug_data/codron_ice/`

**Interfaces:**
- Consumes: `ThicknessDistributionSeaIce`, `initial_sea_ice_state`, `form_frazil` (with the
  component's `params` and `bins`), and from the driver modules: `amip_runs` (`build_components`,
  `PeriodMeans`, `save_checkpoint`, `save_latest`, `newest_saved_state`, `load_checkpoint`,
  `check_sane`), `amip_codron` (`LandIceColumns`, `surface_field`, `COUPLING_STEPS`),
  `SurfaceForcingAccumulator`.

- [ ] **Step 1: Merge the ocean** — done in Task 6 Step 0 (amended 2026-12-18: `feature/ocean-ladder`,
  which contains `feature/codron-ocean`); merge it again here only if it has moved. Run:
  `conda run -n climt python -m pytest tests/test_codron_ocean_*.py tests/test_sea_ice_itd_*.py -q`.
  Expected: all pass. (Known failures in `climt`, unrelated: `test_jax_dispatch.py` on Metal and
  `test_dev_env_scripts::test_verify_json_output_and_exit_status_follow_required_checks`.)
- [ ] **Step 2: Add the control's driver** unchanged, and commit it on its own
  ("examples: add the Codron Earth driver of run v2").
- [ ] **Step 3: Write `amip_codron_ice.py`.** It imports `amip_codron as base` and keeps its
  structure:
  - `CoupledOceanWithIce`:
    - built like `CoupledOcean`. `SurfaceForcingAccumulator` is used for the stresses only, and
      the ice's `heat_flux_into_sea_water_from_sea_ice` is summed separately.
    - `step(state)` writes into the ocean state the mean ice flux as
      `surface_net_downward_heat_flux`, the mean stresses, `surface_air_pressure`, and
      `surface_temperature` ← `state['sea_surface_temperature']`, `deep_ocean_temperature` ←
      the state. Then it steps the ocean.
    - Then `form_frazil` on the sea columns, using the ice fields of the atmosphere state.
    - It writes back the ice fields and, on sea columns, `sea_surface_temperature` and
      `deep_ocean_temperature`. It sets `sea_ice_frazil_heat_flux` = heat/coupling seconds.
    - It raises if |ρ_w c_w (H₁ΔT₁ + H₂ΔT₂) − ρ_i L_f ΔV| > 1e-6 J m⁻² anywhere.
    - It never writes the atmosphere's `surface_temperature` (the ice component owns it on sea
      columns) or `surface_specific_humidity` (`SurfaceSpecificHumidity` sets it from
      `surface_temperature` inside the dycore; the base driver's copy from the ocean was
      overwritten anyway).
    - It passes `frozen_snowfall=(clouds != 'simcloud')` to the ice component.
  - `prepare_state(state, sea_ice)` adds what `initial_sea_ice_state` gives and the state lacks,
    and removes `freezing_floor_heating`.
  - `load_checkpoint_entry(path, day)`: like `amip.load_checkpoint`, but selects the entry whose
    `checkpoint` equals `day`.
  - New options:
    - `--start-from PATH --start-day DAY` (a fresh output folder starting from that entry);
    - `--coupling-steps` (default 6);
    - `--n-bins` (default 26, with ds = 6.5/n_bins).
  - Loop:
    1. dycore, then advance time;
    2. land ice;
    3. `diagnostics, new = sea_ice(state, amip.MODEL_TIME_STEP)`, then `state.update` with both;
    4. `ocean.add(state)`;
    5. at a coupling step, `ocean.step(state)`.
  - Daily fields:
    - from the base: all but `freezing_floor_heating`;
    - from the ice: `open_water_area_fraction` and every 2-D diagnostic of the component;
    - `sea_surface_temperature`, `sea_ice_frazil_heat_flux`.
  - Monthly report line:
    - NH and SH extent in 10⁶ km² (cells with concentration > 0.15; cell areas from
      `numpy.polynomial.legendre.leggauss(ny)` weights × 2π R²/nx);
    - ice volume in 10³ km³;
    - the largest |energy residual| this month;
    - the cumulative global-mean energy error in W m⁻².
- [ ] **Step 4: Check the `sea_ice` branches and commit.** `surface_ice.py`, `slab_surface.py`,
  `sea_ice/component.py` and `second_best/processes/surface_layer.py` branch on
  `area_type == "sea_ice"`. Confirm that none of them is in `amip.build_components` or the ice
  driver; the new component keeps `area_type` at `"sea"`. Then commit the driver
  ("feat(examples): Codron Earth driver with thickness-distribution sea ice").
- [ ] **Step 5: Run worktree and Fortran.**
  - `git worktree add --detach /Users/joymonteiro/github/climt-runs/codron-ice HEAD`
    (W below). After any later fix on the branch, move it with
    `git -C $W checkout --detach feature/sea-ice-itd`.
  - Check `git diff --stat 4dcac91b HEAD -- fortran ':(exclude)fortran/tests'`. If it is empty,
    reuse the control's built extensions with
    `PYTHONPATH=$W:/Users/joymonteiro/github/climt-runs/codron-earth/fortran`. If it is not
    empty, stop and ask Joy where to build them.
- [ ] **Step 6: Starting state.**
  - Check that `debug_data/codron_earth/run/run.log` is not within 2 days of a 1 January or
    1 July checkpoint.
  - Copy `checkpoints.nc` to the scratchpad.
  - Write the day-2373 entry (verify `restart_time` 2006-07-01 00:00:00) with
    `amip.save_checkpoint` to `/Users/joymonteiro/github/climt/debug_data/codron_ice/start_2006-07-01.nc`.
  - Delete the copy.
- [ ] **Step 7: Smoke test.** Single thread, allowed while the control runs. From
  `$W/examples/simcloud_test`, with D = `/Users/joymonteiro/github/climt/debug_data/codron_ice`:
  `OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu PYTHONPATH=$W:/Users/joymonteiro/github/climt-runs/codron-earth/fortran /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python amip_codron_ice.py --days 2 --out-dir $D/smoke --start-from $D/start_2006-07-01.nc --start-day 2373`,
  then the same with `--restart --days 1`.
  Expected:
  - both finish;
  - the final lines show max |residual| ≤ 1e-6 W m⁻²;
  - SH concentration > 0 in some cells after 2 days (southern winter, ocean at T_f);
  - the restart resumes at day 2375 with ice present.
- [ ] **Step 8: Full suite** — from the branch checkout,
  `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests --ignore=tests/test_hd209458b_reproduction.py -q`.
  Expected: only the failures develop has in `climt-dev` (the pure-wheel build test), no new ones.
- [ ] **Step 9: Run notes.** Write `debug_data/codron_ice/RUNS.md` (git-ignored, like the
  control's): the run worktree and its commit, the start file, how to launch and resume, the
  copy-before-read rule, and the smoke-test result.

---

### Task 9: Coupled convergence (V7b)

Starts after the control prints `Done:`. Three 60-day runs from `start_2006-07-01.nc`, one after
another, 5 threads, into `debug_data/codron_ice/v7b_{default,coupling3,bins52}`:
the default, `--coupling-steps 3`, and `--n-bins 52`.

- [ ] **Step 1: Run the three.**
- [ ] **Step 2: Compare at day 60** with `scripts/experiments/codron_ice_analysis.py --v7b`
  (written here; it reads copies). Measures: SH extent and volume, and the zonal-mean concentration.
  Pass: extent and volume within 5 % of the default, and every step's |residual| ≤ 1e-6 W m⁻².
- [ ] **Step 3: Decision log; commit** the analysis script.

---

### Task 10: The 23.5-year coupled run (V6) and its analysis

- [ ] **Step 1: Launcher.** Write `debug_data/codron_ice/launch.sh`, modelled on
  `debug_data/codron_earth/launch.sh`:
  - W = the run worktree, OUT = `debug_data/codron_ice/run`, 5 threads, `caffeinate`, climt-dev
    python;
  - first launch:
    `amip_codron_ice.py --days 8577 --out-dir $OUT --start-from ../start_2006-07-01.nc --start-day 2373`;
  - `--restart` with the remaining days when `latest_state.nc` exists.
- [ ] **Step 2: Launch** detached, as the control was:
  `nohup python3 -c "import os; os.setsid(); os.execv('./launch.sh', ['./launch.sh'])" >> run/run.log 2>&1 &`.
  Record the PID and stop command in `RUNS.md`.
- [ ] **Step 3: Watch.** Check `run.log` once a day. After a crash, resume with `launch.sh` and
  note it in `RUNS.md`.
- [ ] **Step 4: Analysis** (`codron_ice_analysis.py --v6`, on copies of the outputs; figures in
  `debug_data/codron_ice/figures/`):
  - (a) Global, NH and SH extent: seasonal cycle over the last 10 years, against B26
    (16–23 × 10⁶ km² global) and NSIDC (18–27).
  - (b) Ice volume, next to TOA net and the deep-layer temperature, for both the ice run and the
    control over the same window.
  - (c) Cumulative global-mean energy error. Pass: |time mean| < 0.01 W m⁻².
  - (d) March and September maps of concentration and mean thickness.
  - (e) g(h) in each hemisphere on 1 January and 1 July, from the checkpoints.
- [ ] **Step 5: Report to Joy.** Give V6 pass or fail (no blow-up; energy error), the extent and
  volume numbers as report-only, and anything that points to stage 2. Then write the Decision log
  and commit the analysis script.

---

## Decision log

(Filled in during execution: the Task 2 gate numbers and the transport decision; V4, V5, V7a
results; V7b; V6. One dated entry per result, with the command that produced it.)

### 2026-12-18 — Task 2 gate: failed; option (a) not adopted (stopped per the stop rule)

**Environment.** Step 0 failed as written: climt-fv is not installed in `climt` or `climt-dev`.
Nothing was installed. Runs used `PYTHONPATH=~/github/climt-fv` (branch
fix/departure-point-courant, an ancestor of v0.2.0; `transport.py`, `flux.py`, `reconstruct.py`,
`limiters.py`, `grids/cartesian.py` identical to v0.2.0).

**Gate numbers, step as planned** (source, `advect_thickness`, `spread_thickness`, `rebin`).
Command: `PYTHONPATH=~/github/climt-fv:. conda run -n climt python
scripts/experiments/sea_ice_itd_transport_gate.py v2 plan` (and `v1 plan`).

| test | N = 26 | N = 52 | gate |
|---|---|---|---|
| V2 growth φ = −0.4, L1 error | 0.0808 | 0.1113 | < 0.05 and err52 < err26/1.5: fail |
| V2 melt φ = +0.5, L1 error | 0.0635 | 0.1371 | same: fail |
| V2 melt, opened area (analytic 0.2996) | 0.2676 | 0.2703 | within 5 %: fail (−10.7 %) |
| V1, L1 error at t = 40 | 1.700 | 1.705 | < 0.05 and err52 < err26/1.5: fail |
| V1, opened area | 0.0013 | 0.0011 | < 0.01: pass |

Largest sub-step count: 46 (V1, N = 52); 12 (V1, N = 26); 1 in V2; 3 in the 0.5 m/d test.
Run times: V1 19 s (N = 26) + 71 s (N = 52); V2 about 2 + 11 s (growth) and 2 + 5 s (melt).
The transport test file would take about 2 min with the gates running (the V1 test alone 90 s).

**What fails, by counterfactual runs** (same script, variants `norebin`, `moment`, `continuum`;
the k₂ = 10⁻³, steady-start and dt runs are scratch variants of it).

1. *The FFSL advection is not what fails.* Without `rebin`: V2 growth 0.0053 / 0.0008, melt
   0.0026 / 0.0027 (opened 0.301 / 0.302). With k₂ = 10⁻³ (advection dominates), no rebin:
   growth 0.0036 / 0.0014, melt 0.0044 / 0.0033.
2. *`rebin` undoes the diffusion.* `spread_thickness` alone, φ = 0: error 0.0016 / 0.0004 and
   opened 0.0640 (analytic 0.0643). With `rebin` after each step: 0.097 / 0.082, opened 0.0026.
   Mechanism: since the Task 1 amendment the mechanics moves volume as a donor-cell tracer, so
   area diffused across edge j carries the donor bin's mean thickness, which lies outside the
   receiving bin. Where the receiver is empty or thin, the merged mean is out of range and
   `rebin` sends the whole bin back. Over V1's 4000 steps this collapses g into one bin (bin 17,
   99 % of the area), hence error 1.70.
3. *A moment-consistent diffusive volume flux removes the conflict.* Replacing the donor-cell
   volume flux by the exact volume flux of the diffusion, −k₂(h ∂g/∂h − g) at the edge, that is
   e_j F_j + k₂ Δt g(e_j) with F_j the area flux (diagnostic only: no positivity proof):
   `rebin` never fires in the φ = 0 and growth runs. V2 growth 0.0053 / 0.0008 (pass); melt
   0.0041 / 0.0035, opened 0.2986 (pass on the 0.05 and 5 % thresholds, fail on the ratio, 1.17).
   The melt N = 52 error is the time step's: at dt = 1/1056 (no rebin) 0.00098 / 0.00055.
4. *V1 as written cannot be passed by any scheme.* The converged continuum solution
   (Scharfetter–Gummel, 6000 cells, implicit Euler; zero flux at h = 0, an entrance boundary since
   the Bessel dimension 1 + ε/k₂ = 2.849 ≥ 2) is 0.108 (N = 26) and 0.109 (N = 52) in L1 from the
   TW15 steady state at t = 40; 0.062 at t = 60, 0.038 at 80, 0.015 at 120. The slow decay fits a
   spectral gap of about k₁²/(4k₂) = 0.023, so t = 40 is about one e-folding. The transient is
   already resolved at N = 26, so err52 < err26/1.5 cannot hold either.
5. *V1's opened area is a splitting leak.* With the moment flux, starting from the exact steady
   state (no transient), 4000 steps open 0.062 / 0.060 of area and end 0.034 / 0.033 from steady. At
   t = 10 the opened area falls slowly with dt (0.0167, 0.0106, 0.0079 at dt = 0.01, 0.0025,
   0.000625) and the error floors at 0.013. Source: the mechanics' absorbing edge at h = 0
   (flux k₂Δt·g₀/(c₀ − e₀)) is split from the advection that cancels it in the continuum
   (ε/h → ∞ there; the transport takes only outflow at edge 0). That is a property of the split
   step, not of climt-fv. (With the planned step the leak is hidden by the collapse in 2.)

**Decision.** Option (a) is not adopted; stopped, for Joy. Routes (b) and (c) of spec §5.7 replace
the advection engine, which passes (1), so neither would fix 2, 4 or 5. Questions:
(i) mechanics volume flux: keep the donor-cell flux (v ≥ 0 at any dt) and drop or restrict
`rebin`, or adopt the moment flux of 3 (a Task 1 change, needs a positivity limiter or proof);
(ii) V1: compare with the continuum solution at t = 40 (the script's `continuum` variant), or
start from the steady state, or run to t ≳ 150; (iii) V1's opened area against the absorbing
mechanics edge: accept a tolerance, or treat bin 0 unsplit; (iv) V2 melt convergence at fixed
dt = 1/264: refine dt with N, or test the ratio at dt/4. The gate tests are committed as strict
xfails (V1 not run) with these numbers.

### 2026-12-18 — Joy's decisions on the Task 2 gate

Joy chose, for questions (i)–(iii): (i) volume diffuses with the exact volume flux of the area
diffusion, solved implicitly (Task 1 Step 3 item 4); (ii) V1 starts from the TW15 steady state
(Task 2 Step 1); (iii) the edge-0 area flux of the mechanics is the exponentially fitted flux
with the growth rate at h = 0 (Task 1 Step 3 item 5). (iv) needs no change: with (i) the V2 melt
ratio passes at dt = 1/264. Thresholds unchanged.

Prototype numbers before implementation (scratch scripts, the step of Task 2 with (i) and (iii)):

| test | N = 26 | N = 52 | gate |
|---|---|---|---|
| V2 growth φ = −0.4, L1 error | 0.0053 | 0.0008 | pass |
| V2 melt φ = +0.5, L1 error | 0.0055 | 0.0019 | pass (ratio 2.9) |
| V2 melt, opened (analytic 0.2996) | 0.2997 | 0.3005 | pass |
| V1 from steady, L1 error at t = 40 | 0.0128 | 0.0036 | pass (ratio 3.6) |
| V1 from steady, opened | 0 | 0 | pass |
| V1 from steady, opened, without (iii) | 0.068 | 0.062 | fail |
| V1 from decay = 2 at t = 40 (for reference) | 0.116 | 0.112 | (continuum 0.108) |

`rebin` still fires in V1, in bins 2–5 at nearly every step (13 198 times at N = 26): thin ice
grows by ε/h·Δt ≈ 0.02–0.05 per step, several bin widths, so the bin's mean leaves its range and
`rebin` remaps it, as designed. The converged errors show it does no harm here; it says the
Δt = 0.01 step is a remap, not a small transport step, for the thinnest bins. V1 takes about
110 s (N = 52 needs 46 FFSL sub-steps).

### 2026-12-18 — Task 2 gate rerun: passed

**Option (a) adopted.** The step as planned, with Joy's decisions (i)–(iii): `face_rates` keeps
the edge-0 rate signed, `advect_thickness` uses its negative part and `step_thickness_space`
hands it to `spread_thickness` as `edge0_rate = face_rate[:, 0]`, which uses its positive part.
V1 starts from the TW15 steady state (area = ref, volume = ref × bin centres), dt = 0.01 to
t = 40. Thresholds unchanged. The xfail markers are removed; all gate tests pass.

**Environment.** Step 0 done: climt-fv v0.2.0 (tag c607f5be) installed with `pip install
--no-deps "git+file:///Users/joymonteiro/github/climt-fv@v0.2.0"` into `climt` and `climt-dev`;
`import climt_fv` gives 0.2.0 in both, with no PYTHONPATH to the checkout.

Commands: `PYTHONPATH=. conda run -n climt python scripts/experiments/sea_ice_itd_transport_gate.py
v2 plan` and `... v1steady plan`; tests: `PYTHONPATH=. conda run -n climt python -m pytest
tests/test_sea_ice_itd_transport.py -q`.

| test | N = 26 | N = 52 | gate |
|---|---|---|---|
| V2 growth φ = −0.4, L1 error | 0.0053 | 0.0008 | pass (ratio 6.6) |
| V2 melt φ = +0.5, L1 error | 0.0055 | 0.0019 | pass (ratio 2.9) |
| V2 melt, opened (analytic 0.2996) | 0.2997 | 0.3005 | pass (+0.0 %, +0.3 %) |
| V1 from steady, L1 error at t = 40 | 0.0128 | 0.0036 | pass (ratio 3.6) |
| V1 from steady, opened | 0.0000 | 0.0000 | pass |

The numbers agree with the prototype of the previous entry to the digits shown. Largest
sub-step count: 46 (V1, N = 52); 12 (V1, N = 26); 1 in V2. `rebin` moved a bin 7 / 23 times in V2
melt (N = 26 / 52), never in V2 growth, and 13 198 / 37 596 times in V1 (at N = 26: bins 2, 3, 4
at every one of the 4000 steps and bin 5 at 1199; the thin-ice remap of the previous entry).
Run times (script): V2 1.4 + 3.0 s (growth), 1.5 + 3.3 s (melt); V1 20 + 75 s. In pytest the V1
test takes 96 s and the two V2 tests 5 s each; the transport test file runs in 105 s, the four
Task 1–3 test files in 111 s.

### 2026-12-18 — Task 4 re-planned for the CoupledSurface stack

Joy approved the controller's proposal: merge `feature/ocean-ladder` first (done, e622fcb7, no
conflicts; `tests/test_sea_ice_itd_*.py tests/test_surfaces.py tests/test_coupled_surface.py`:
161 passed in 137 s, `conda run -n climt`), frazil as the core of `adjust_below`, basal flux
inside `heat_flux_into_surface_below` with the cap on the ocean's interval. See Interface
amendment 5. Task 4's functions keep their signatures; one test added (the cap over an ocean
window of 24 ice steps). Tasks 6 and 8 are still written for a driver exchange and wait for Joy.

### 2026-12-18 — Tasks 6 and 7 re-planned for the stack (amendment 6)

Joy: Task 7 must use the coupled surface too ("in climt we don't differentiate between single
and multiple columns"), and a single-column CodronOcean should be a simple slab, documented, not
enforced. After a review for concision against climt's components and examples and sympl's
wrappers, Joy approved: no stack helper or cross-check (documented constructor arguments),
literal mechanics as a documented `mechanics="toppaladoddi2023"` option, no frazil diagnostic,
the column's atmosphere as a `DiagnosticComponent` using `MonthlyClimatology`, and a 30-year
column heat budget as the stage-1 pass. Task 7 now follows Task 6. Task 8 is re-planned after
Task 7.
