# Codron Ocean Currents Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Give `CodronOcean`'s mixed layer its own currents (a shallow-water momentum equation), so that it has pressure-driven flow, western boundary currents and a net current around an ocean planet, and runs under sea ice on a tidally locked planet.

**Architecture:** The mixed layer's mass flux through each face, which Codron diagnoses from the wind, becomes a prognostic variable on the same faces. It feels the wind, the planet's rotation, friction, the pressure gradient that follows from the heat in the two layers, and its own advection. climt-fv's `layered_transport` moves the heat with it, as now. Both options are off by default, so existing runs do not change.

**Tech Stack:** Python, NumPy and JAX from one source, climt-fv ≥ 0.6, sympl, pytest.

**Spec:** the "Design" section below (agreed in conversation with Joy, 29 December 2026). Science context: `~/Dropbox/IISER_Stuff/Brainstorming/Atmospheric-and-Climate-Modelling/tidally-locked-water-mass-transformation-methodology.md`, §8.3.

## Status (29 December 2026)

| Task | State |
|---|---|
| 1 Western boundary current | done, bcfd7a2fc: 0.79 % rms from Stommel's solution after 8 years |
| 2 Other limits | done, ee45ecd2d |
| 3 Momentum advection, double gyre | done, 2db2aabde. **Joy has the double-gyre figure and has not yet said to go on to Task 4** |
| 4–7 | not started |

**Double gyre in climt** (`scripts/experiments/codron_double_gyre.py`). Largest standard deviation of the height in years 5–10: 23 cm without momentum advection, 22 cm with it, 22 cm with it at 0.1°, 1 cm with viscosity and heat diffusion of 1000 m² s⁻¹ (0.2 cm in years 10–15). The swings are therefore not the 0.2° grid's. Their mechanism is unknown.

**Where the code departs from the tasks below**
- Joy asked for the prototype's code to be used. The tests were still written, and seen to fail, first.
- `spin_up` calls `ocean_step` once a year with hourly sub-steps, not once an hour.
- `max_stable_substep` takes the wave speed from the Laplacian of the grid's own faces (`climt_fv.layers.max_stable_dt`). The formula in Task 2 is too long next to the poles, where a cell's area is 0.80 dx dy. The current adds `largest_current` √(1/dx² + 1/dy²) and the viscosity A times the Laplacian's largest eigenvalue to the frequency.
- A row of cells on a pole feels no zonal pressure force: its dx is round-off.
- `shallow_water` with another condensible, or with `ekman=False`, is refused only when the registry fills the parameters in, because `per_column` rebuilds complete instances from arrays. `OceanParameters._replace(shallow_water=True, ekman=False)` is not refused.
- `codron_ocean/currents.py` is in the exempt list of `tests/test_numerics_live_in_climt_fv.py`: climt-fv's C-grid operators know walls and poles but no coasts. Moving the operators there is a separate job.
- Task 3's NaN test is Task 2's, which now runs with advection on by default.

**For the tasks to come**
- Task 5: on Earth `max_stable_substep` is 7634, 2783 and 545 s at 32, 64 and 128 rows (40 K, 3 m s⁻¹), so the default sub-step of an hour would be refused from 64 rows on. Decide what the component does about it.
- Task 5: `test_default_ocean_is_unchanged` is still to be written. The default kernel was compared with 30021f7f6 bit for bit, NumPy and JAX, by a throwaway script.
- The tests of this ocean and of the constants pass. The full suite has not been run on this branch.

**Away from Joy's Mac** the paths under Global Constraints don't exist. climt-fv is not on PyPI: `pip install "git+https://github.com/CliMT/climt-fv@v0.6.0"`, or install a checkout of that tag, before climt. Then run `python -m pytest -q` from the repository's root with `OMP_NUM_THREADS=1`.

## Design

### Why
The energy budget of a tidally locked ocean planet needs the ocean's heat transport. Codron's scheme (2012, Eq. 3) replaces rotation by a friction ε = 10⁻⁵ s⁻¹ wherever |f| ≲ ε. That is within 4° of the equator on Earth but 25° on TRAPPIST-1e. It has no pressure gradient, hence no gyres, no western boundary currents and no equatorial waves, and its deep layer returns all that the mixed layer moves, hence no net current around the planet.

### The equation
M is the mixed layer's mass flux (kg m⁻¹ s⁻¹), positive east and north, on the faces of `OceanGrid`:

    ∂M/∂t = −f k×M + τ − r M − ρ H₁ ∇P + ρ H₁ N(u),      P = g α (H₁ T₁ + H₂ T₂)/2,      u = M/(ρ H₁)
    N(u) = −ζ k×u − ∇(|u|²/2) − max(∇·u, 0) u + A ∇²u

- P is the pressure of the mixed layer over a deep layer at rest: with the pressure gradient zero in the deep layer, hydrostatic balance leaves (H₁+H₂)/2 times the gradient of the column-mean buoyancy. A warm column pushes surface water outwards.
- r is `current_friction`, A is `current_viscosity`, ζ = k·∇×u.
- The first two terms of N are −u·∇u. The third is water that rises from the deep layer, which is at rest: it brings no momentum. Water that sinks leaves with the layer's own. This is the R term of Showman & Polvani (2011, ApJ 738, 71) for the upper layer of their 1½-layer model, and it matters for the equatorial current.
- `momentum_advection=False` drops the first three terms of N. Stommel's gyre and Codron's limit are tested that way, because both are linear.
- Dropping ∂M/∂t, P and N gives Codron's Eq. 3 with r = ε. This is the first limit to test.
- Gravity waves travel at c = √(g α (T₁−T₂) H₁/2): 0.6 m/s for 10 K and the default depths.

### Approaches weighed
| Option | For | Against |
|---|---|---|
| climt-fv's nonlinear shallow water (`shallow_water.sphere`) as a layer of varying depth | Momentum advection; angular momentum to round-off | Needs rows of equal width, so regridding from the Gaussian grid both ways; no coasts; a cell that empties stops the run |
| **Momentum equation on Codron's own faces (chosen)** | No regridding; coasts, heat transport, ice coupling and JAX are kept; Codron is an exact limit | We write the advection ourselves, since climt-fv's C-grid operators know walls and poles but no coasts. Angular momentum is conserved to truncation error, not round-off. The deep layer is at rest, so there is no baroclinic instability |

### Not in this plan
A moving deep layer, hence no baroclinic instability; salinity; an expansion coefficient that varies with temperature (it falls several-fold towards freezing, so pressure gradients in cold water are too strong here); **sea-ice drift, which gets its own plan next** (stage 2 of `2026-12-15-sea-ice-thickness-distribution-design.md`; its drift law also uses ε = 10⁻⁵ s⁻¹ and must be revisited for slow rotators).

### Prototype results the tests rest on (scratch code, 29 December 2026)
| Check | Result |
|---|---|
| Basin 15–45° N, 50° wide, 1°, H = 500/1500 m, r = 10⁻⁵ s⁻¹, year 8, against Stommel | 0.8 % rms; middle of the basin at 19 % of its final flow after year 1 |
| Same, r = 3×10⁻⁶ s⁻¹ (boundary current 1.4 cells wide) | 2.9 % rms |
| Codron's own flux at 30° N in that basin (τ = 0 there) | 0: no gyre |
| No pressure, steady, against Codron's Eq. 3, TRAPPIST-1e | 2.9 % largest error at 32 rows, 1.5 % at 64 |
| Same, Earth | 16 % at 32 rows, 6.8 % at 64 |
| Half period of the gravest wave, no rotation | 5 % longer than theory |
| Random stress of 0.2 N m⁻², a continent, one year, hourly steps, 128×64 | stable; heat conserved to round-off |
| Vorticity flux, work done, over the sum of magnitudes | 6×10⁻¹⁸ |
| Solid-body flow, largest error of N within 80° of the equator, 32 / 64 / 128 rows | 1.1 % / 0.27 % / 0.08 % |
| TRAPPIST-1e, 64×32, 3 years, A = 2000 m² s⁻¹, r = 10⁻⁶ and 3×10⁻⁷ s⁻¹ | stable; advection changes the mean equatorial current from 0.30 to 0.29 and from 0.33 to 0.38 m/s |

Double gyre, 25–45° N, 12° wide, 0.2°, H = 500/1500 m, T₁/T₂ basin means held at 293/273 K, r = 10⁻⁷ s⁻¹, τ_x = −0.1 cos(2π(φ − 25°)/20°) N m⁻², 12–15 years:

| Momentum advection | Heat transport | A (m² s⁻¹) | Outcome |
|---|---|---|---|
| no | linear (fixed T₁−T₂) | 300 | steady; 0.27 m/s in the current at 34° N |
| yes | linear | 300 | steady; 0.62 m/s. Also steady at 2 to 3 times the wind, and at A = 150 with twice the wind |
| no | full | 300 | **unsteady**, over several years; the current at 34° N averages below 0.1 m/s |
| yes | full | 300 | **unsteady**, likewise |
| either | full | 1000 | steady to a few mm of height |

So the advection of momentum strengthens the boundary current, and the advection of heat makes the gyre unsteady. The mechanism of the second is not known: it may be a real instability of layers with a varying temperature or a fault of layers of fixed depth. With centred heat transport along x the run without momentum advection blew up, so `upwind1` stays.

Without the held means, wind pumping (about 120 m a year) exchanged the water of the fixed layers and brought T₁−T₂ from 20 K to about 5 K in 6 years.

## Global Constraints

- Branch `feature/codron-currents`, worktree `~/github/climt/.worktrees/codron-currents`, from `origin/post-v1` (30021f7f6). Read `AGENTS.md` first. No push, no PyPI, unless Joy asks.
- With default arguments `CodronOcean` gives bit-for-bit what it gives now, NumPy and JAX.
- One source for NumPy and JAX (`array_namespace`); no numba kernel. The JAX path is kept and tested.
- Physical constants come from the registry, never from a constructor keyword or a literal.
- No state is hidden in the component: a restart is bit for bit.
- No heat is discarded. Heat closes to round-off (relative 1e-12).
- Do not upgrade packages in `climt-dev`: other runs use it, and it holds climt-fv 0.2.0. Put 0.6.0 on the path:
  `D=$HOME/github/climt-runs/deps/climt-fv-0.6.0; mkdir -p $D && git -C $HOME/github/climt-fv archive v0.6.0 climt_fv | tar -x -C $D`
- Every command below runs in the worktree, with `PYTHONPATH=$PWD:$D OMP_NUM_THREADS=1 ~/miniconda3/envs/climt-dev/bin/python -m pytest -q` written as `PYT`.
- Never run `tests/test_hd209458b_reproduction.py`.
- Don't start the runs of Task 7 while another simulation holds the performance cores.

## Review Focus

1. A polar row at high resolution, where cells are a few km wide: too long a sub-step must raise `ValueError` that names the largest stable one, not blow up (Task 2).
2. NaN in land cells of temperature or stress: must not reach the sea (Task 2).
3. A checkpoint written before this change, without the current fields: a clear error that names the missing field (Task 5).
4. A planet whose condensible is not water, with `shallow_water=True`: refused, because the expansion coefficient is sea water's (Task 1).
5. Latitude rows partly land: no net current there, and no mass through a coast (Task 4).

## File Structure

| File | Responsibility |
|---|---|
| `climt/_components/codron_ocean/currents.py` (new) | The momentum equation: pressure, rotation, advection, viscosity, one sub-step, its stability limit, the net zonal current's heat |
| `climt/_components/codron_ocean/kernels.py` | New parameters and switches; `_step` calls `currents.py` |
| `climt/_components/codron_ocean/component.py` | Constructor options, state fields, guard |
| `climt/_core/constants.py`, `climt/_core/initialization.py` | One constant, two registry fields |
| `tests/codron_basin.py` (new) | The ocean basin and Stommel's solution, shared by tests and script |
| `tests/test_codron_currents_gyre.py`, `tests/test_codron_currents.py`, `tests/test_codron_currents_advection.py`, `tests/test_codron_currents_component.py`, `tests/test_codron_ocean_under_ice.py` (new) | Tests |
| `scripts/experiments/codron_gyre_spinup.py`, `scripts/experiments/codron_double_gyre.py`, `scripts/experiments/locked_ocean.py` (new) | Figures of the two gates; the locked-planet experiment |
| `docs/user-guide/codron_ocean.qmd`, `HISTORY.rst` | Docs |

---

### Task 1: Currents in the kernel. Gate: a western boundary current spins up

Joy's first validation. Nothing later starts until this passes.

**Files:**
- Create: `climt/_components/codron_ocean/currents.py`, `tests/codron_basin.py`, `tests/test_codron_currents_gyre.py`, `scripts/experiments/codron_gyre_spinup.py`
- Modify: `climt/_components/codron_ocean/kernels.py`, `climt/_core/constants.py`

**Interfaces:**
- Consumes: `OceanGrid`, `transport_rates(q, wind, grid, params)`, `ocean_step(ts, td, forcing, grid, params, dt)`.
- Produces:
  - Constant `thermal_expansion_coefficient_of_sea_water` = 1.67e-4 K⁻¹ in `CLIMT_CONSTANTS`.
  - `OceanParameters` fields, added at the end: `shallow_water: bool = False` (also in `OceanSwitches`), `current_friction: float = 1e-6`, `thermal_expansion: Optional[float] = None`, `gravity: Optional[float] = None` (None: registry, the last from `gravitational_acceleration`). Linear until Task 3, which adds the advection and makes it the default.
  - `currents.face_stress(tau_x, tau_y, grid) -> (stress_x, stress_y)`: N m⁻² on west faces (nlat, nlon) and on meridional faces (nlat+1, nlon), 0 on closed faces.
  - `currents.pressure(q, params)`: P in m² s⁻², (nlat, nlon).
  - `currents.rotate_zonal(m_y, grid)` = f·M_y at west faces; `currents.rotate_meridional(m_x, grid)` = f·M_x at meridional faces.
  - `currents.step_currents(m_x, m_y, q, stress, grid, params, dt) -> (m_x, m_y)`.
  - `ocean_step(..., dt, currents=None)`: `currents` is `(m_x, m_y)`, needed with `shallow_water`; `diagnostics["currents"]` returns the new pair.
  - `tests/codron_basin.py`: `basin(friction) -> Basin(grid, params, ts, td, tau_x, row, distance)`, `stommel(basin) -> M_y` on row 30° N, `spin_up(basin, years) -> list of M_y` on that row at the end of each year (hourly `ocean_step` from rest).

- [x] **Step 1: Write `tests/codron_basin.py`**

Global 1° grid (`build_ocean_grid` on latitudes −89.5…89.5, 360 columns, a = 6.371e6 m, Ω = 7.292e-5 s⁻¹), sea in rows 105–134 and columns 3–52, then cropped to rows 100–139 and columns 0–56 (all lengths, faces and masks with it). H₁ = 500 m, H₂ = 1500 m, T₁ = 290 K, T₂ = 275 K, `gent_mcwilliams=False, diffusion=False, convective_adjustment=False, shallow_water=True`. τ_x = −0.02 cos(π(φ − 15°)/30°) N m⁻² on sea, τ_y = 0, no heat flux.

`stommel` is the closed form for a basin of width X (at 30° N) and height Y = 30° of latitude, with d = β/r, l = π/Y, x from the western coast:

```python
q = math.sqrt(d * d / 4 + l * l)
A, B = -d / 2 + q, -d / 2 - q
psi0 = TAU0 * math.pi / Y / friction / l**2
c1 = -psi0 * (1 - math.exp(B * X)) / (math.exp(A * X) - math.exp(B * X))
return c1 * A * np.exp(A * x) - (psi0 + c1) * B * np.exp(B * x)     # M_y = dpsi/dx
```

- [x] **Step 2: Write the failing gate in `tests/test_codron_currents_gyre.py`**

```python
YEAR = 365 * 86400

def test_western_boundary_current_spins_up_to_stommels_solution():
    b = basin(friction=1e-5)
    exact = stommel(b)
    history = spin_up(b, years=8)            # M_y on b.row at the end of each year, hourly steps
    middle = b.distance.size // 2
    # The basin's middle waits for the Rossby wave from the east; year 1 is too early for it.
    assert abs(history[0][middle]) < 0.35 * abs(exact[middle])
    # The current is on the western side, against the interior flow, and carries what the interior does.
    final = history[-1]
    assert np.argmax(np.abs(final)) == 0 and final[0] > 0 > final[middle]
    assert abs(final.sum()) < 0.01 * np.abs(final).sum()
    assert np.sqrt(np.mean((final - exact)**2) / np.mean(exact**2)) < 0.02

def test_a_weaker_friction_makes_the_current_narrower():
    b = basin(friction=3e-6)
    final = spin_up(b, years=8)[-1]
    assert np.sqrt(np.mean((final - stommel(b))**2) / np.mean(stommel(b)**2)) < 0.05

def test_codrons_own_flux_has_no_gyre():
    b = basin(friction=1e-5)
    north, _ = wind_mass_fluxes(b.tau_x, 0 * b.tau_x, b.grid, b.params)
    assert np.abs(north[b.row]).max() < 0.01 * np.abs(stommel(b)).max()

def test_spin_up_keeps_the_heat():     # one year, relative change of sum(area * (H1 T1 + H2 T2)) < 1e-12
def test_shallow_water_refuses_other_condensibles_and_a_switched_off_wind():
    # Titan loaded: ValueError matching "sea water"; ekman=False: ValueError matching "ekman"
```

- [x] **Step 3: Run it.** `PYT tests/test_codron_currents_gyre.py`. Expected: FAIL, no module `currents`.

- [x] **Step 4: Add the constant and the parameters.** Check 1.67e-4 K⁻¹ against Vallis (2017), Table 1.2, and cite the source beside the constant; if the table differs, use its value. For a condensible other than water `thermal_expansion` is 0.0 and `shallow_water=True` raises. `thermal_expansion` and `gravity` join `REGISTRY_DEFAULTS`, so that `jax_parameters()` leaves them out.

- [x] **Step 5: Write `currents.py`.** The discrete choices that the tests don't fix:
  - `face_stress` averages as `wind_mass_fluxes` does (zonal mean of two, meridional by area).
  - Rotation is paired so that it does no work: with A_y = `len_m*dy_m` and weight `f_m*A_y/4` for each pair of a meridional face and one of its four neighbouring west faces, `rotate_zonal` divides the sum by the cell's `area` and `rotate_meridional` by A_y. Both are 0 on closed faces.
  - Sub-step: first M_x with the old M_y, then M_y with the **new** M_x, friction implicit: `M = (M + dt*(±rotation + stress - rho*H1*dP))/(1 + r*dt)`. The order is fixed. Alternating it would be state that a restart loses; the prototype gave the same gyre either way.
  - Divide by `dx_z` and `dy_m` only where a face is open: with rows on the poles both are 0.

- [x] **Step 6: Wire `_step`.** With `shallow_water`, each sub-step calls `step_currents` and passes `(m_y, m_x)` to `transport_rates` as `wind`; `wind_mass_fluxes` and `sverdrup` are not used. The carry holds the currents.

- [x] **Step 7: Run the gate and the old tests.** `PYT tests/test_codron_currents_gyre.py` and, at the same time, `PYT tests/test_codron_ocean_*.py`. Expected: all pass, the gate in under a minute.

- [x] **Step 8: Draw it.** `scripts/experiments/codron_gyre_spinup.py --out FIG.png`: northward current at 30° N against distance from the western coast, for years 1–4 and 8, with Stommel's solution dashed. A second panel maps the height (α(H₁T₁+H₂T₂), m) and the currents at years 1, 2, 4 and 8. Send the figure to Joy. **Stop here for Joy's look.**

- [x] **Step 9: Commit.** `feat(ocean): the Codron mixed layer can have its own currents; a western boundary current spins up`

### Task 2: The other limits, and what must not break

**Files:**
- Modify: `climt/_components/codron_ocean/currents.py`
- Test: `tests/test_codron_currents.py`

**Interfaces:**
- Consumes: Task 1's functions.
- Produces: `currents.max_stable_substep(grid, params, temperature_difference=40.0) -> float`, seconds: 0.9·2/ω with ω² = max f² + 4c²(1/dx² + 1/dy²) over open faces, c from the given difference.

- [x] **Step 1: Write the failing tests**

```python
def test_without_pressure_the_steady_current_is_codrons_eq_3():
    # thermal_expansion=0, friction 1e-5, 60 days, sverdrup=False; TRAPPIST-1e radius and rotation (6.1 d)
    # tau_x = 0.05 cos(phi)(1 + 0.3 cos(lon)), tau_y = 0.03 sin(2 phi) cos(lon)
    assert error(rows=64) < 0.02 and error(rows=64) < 0.6 * error(rows=32)   # largest error over largest flux

def test_rotation_does_no_work():
    # random M_x, M_y on open faces, with a continent
    work = (area * m_x * rotate_zonal(m_y, grid)).sum() - (a_y * m_y * rotate_meridional(m_x, grid)).sum()
    assert abs(work) < 1e-12 * (area * abs(m_x * rotate_zonal(m_y, grid))).sum()

def test_gravest_wave_has_the_speed_of_theory():
    # no rotation, no friction, T1 - T2 = 10 K, T2 perturbed by 1e-3 cos(phi) cos(lon) K
    assert half_period == pytest.approx(math.pi * radius / (math.sqrt(2) * c), rel=0.10)

def test_random_wind_and_a_continent_stay_bounded_and_keep_heat():   # 90 days hourly, 0.2 N m-2; |T| finite, 1e-12
def test_nan_on_land_does_not_reach_the_sea():                        # NaN in ts, td, tau on land: sea bit for bit equal
def test_rows_on_the_poles_run():                                     # linspace(-90, 90) latitudes, finite after 10 steps
def test_max_stable_substep_is_a_limit():
    # T1 - T2 = 40 K, no friction, 64 x 32: stable for 2000 steps at 0.9 of the returned value; largest |M| grows past 1e3 times at 1.5 times it
```

- [x] **Step 2: Run.** `PYT tests/test_codron_currents.py`. Expected: FAIL on `max_stable_substep`; fix in `currents.py` whatever else fails.
- [x] **Step 3: Implement `max_stable_substep`.** Run again; expected: PASS.
- [x] **Step 4: Commit.** `test(ocean): the currents' limits: Codron's Eq. 3, waves, rotation without work, coasts`

### Task 3: Momentum advection. Gate: the double gyre

Asked for by Joy on 29 December 2026.

**Files:**
- Modify: `climt/_components/codron_ocean/currents.py`, `climt/_components/codron_ocean/kernels.py`
- Create: `tests/test_codron_currents_advection.py`, `scripts/experiments/codron_double_gyre.py`

**Interfaces:**
- Produces: `OceanParameters` fields `momentum_advection: bool = True` (a switch, used only with `shallow_water`) and `current_viscosity: float = 2000.0` (m² s⁻¹); `currents.corner_vorticity(u, v, grid)`, shape (nlat+1, nlon); `currents.advection(u, v, grid, params) -> (du, dv)`, m s⁻², N(u) above, 0 on closed faces. `max_stable_substep` takes the current speed and the viscosity into account and gains the argument `largest_current=3.0` (m s⁻¹).
- Changes: the tests of Tasks 1 and 2 that compare with a linear theory pass `momentum_advection=False, current_viscosity=0.0`.

- [x] **Step 1: Write the failing tests**

```python
def test_vorticity_flux_does_no_work():            # random u, v, with a continent: < 1e-12 of the sum of magnitudes
def test_solid_body_flow_feels_its_curvature():
    # u = cos(phi), v = 0: dv = -u**2 tan(phi) / a and du = 0. Largest error within 80 degrees, over the largest value
    assert error(rows=64) < 0.004 and error(rows=128) < 0.35 * error(rows=64)
def test_water_that_rises_brings_no_momentum():
    # f = 0, no pressure, no viscosity: d/dt of sum(u * area) from advection equals minus the momentum that sinks
def test_viscosity_only_removes_energy_and_leaves_solid_body_rotation_nearly_alone():
def test_nothing_crosses_or_pulls_at_a_coast():     # du, dv exactly 0 on closed faces; vorticity 0 at corners touching land
def test_nan_on_land_does_not_reach_the_sea():      # as in Task 2, advection on
def test_advection_is_off_without_shallow_water():  # default CodronOcean bit for bit unchanged
def test_a_weak_gyre_does_not_notice_advection():
    # Task 1's basin, r = 1e-5, its wind: final M_y within 2 % rms of the linear run
```

- [x] **Step 2: Run it.** `PYT tests/test_codron_currents_advection.py`. Expected: FAIL.
- [x] **Step 3: Implement.** The discrete choices that the tests don't fix:
  - Vorticity is the circulation around a corner over its area, and 0 at any corner that touches land or a pole (free slip).
  - ζ k×u is Sadourny's (1975) energy-conserving form, with ζ at corners, averaged velocity times face length, and the result over `dx_z` or `dy_m`. Rotation keeps its own pairing from Task 1.
  - Kinetic energy at a cell is the area-weighted mean over its four faces: `(u² dx_z len_z summed over 2 + v² dy_m len_m summed over 2) / (4 area)`.
  - Viscosity is A(∇(∇·u) − ∇×ζ), with the same ζ.
  - Time: N by the midpoint rule (evaluate at u, then at u + dt/2·N(u)), added explicitly to Task 1's sub-step. Forward Euler alone lets waves grow slowly.
- [x] **Step 4: Run.** `PYT tests/test_codron_currents_advection.py tests/test_codron_currents.py tests/test_codron_currents_gyre.py`. Expected: PASS.
- [x] **Step 5: The gate.** `codron_double_gyre.py --advection/--linear --years N --out DIR`: the double gyre of the prototype table, with full heat transport and the layers' basin means held by a uniform `net_downward_heat_flux`-like correction in the script (not in the component). Three arms of 15 years at once, one thread each: linear and with advection at A = 300, with advection at A = 1000. Must hold: every arm is finite, heat closes to 1e-12 apart from the correction, and the last arm is steady (standard deviation of the height over the last 5 years below 1 cm). Whether the arms at A = 300 are unsteady is reported, not required. Then repeat the unsteady arm at 0.1° for 5 years: if the variability goes, it was the grid's. Send Joy a figure of the height, its standard deviation and the energy against time. **Stop here for Joy's look.**
- [x] **Step 6: Commit.** `feat(ocean): the currents carry their own momentum`

### Task 4: The net current around the planet

**Files:**
- Modify: `climt/_components/codron_ocean/currents.py`, `climt/_components/codron_ocean/kernels.py`
- Test: `tests/test_codron_currents.py`

**Interfaces:**
- Produces: `OceanParameters.net_zonal_current: bool = False` (a switch; needs `shallow_water`); `currents.split_net_current(m_x, grid) -> (returned, net)`; `currents.net_current_rate(t1, net, grid, params)`: K s⁻¹ of the mixed layer.

The deep layer returns M_x less its mean around the latitude circle, in rows that are sea all the way round. That mean has no divergence, so nothing is lifted. `layered_transport` refuses fluxes that don't cancel over the layers, so the net part goes separately, with `climt_fv.flux.upwind_value` and `flux_divergence`. Its heat is added to the diagnostic `ekman`.

- [ ] **Step 1: Write the failing tests**

```python
def test_net_current_carries_heat_around_the_planet():
    # uniform westerly stress, T1 = 290 + cos(lon): after 30 days the phase of wavenumber 1 has moved east;
    # with net_zonal_current=False the column heat's phase moves less than half as far
def test_net_current_keeps_heat_and_a_uniform_temperature():          # 1e-12; uniform stays uniform to 1e-12
def test_no_net_current_in_a_row_with_land():                          # split_net_current gives 0 there
def test_the_two_parts_add_up():                                       # returned + net == m_x to round-off
def test_net_zonal_current_needs_shallow_water():                      # ValueError
```

- [ ] **Step 2: Run, implement, run.** Expected: FAIL, then PASS, with Tasks 1 and 2 still passing.
- [ ] **Step 3: Commit.** `feat(ocean): a net current around rows without a coast`

### Task 5: The component

**Files:**
- Modify: `climt/_components/codron_ocean/component.py`, `climt/_components/codron_ocean/offline.py`, `climt/_core/initialization.py`, `docs/user-guide/codron_ocean.qmd`, `HISTORY.rst`
- Test: `tests/test_codron_currents_component.py`

**Interfaces:**
- Produces: `CodronOcean(shallow_water=False, net_zonal_current=False, momentum_advection=True, current_friction=1e-6, current_viscosity=2000.0, ...)`. With `shallow_water` only:
  - inputs and outputs `ocean_mixed_layer_eastward_velocity_at_western_face`, `ocean_mixed_layer_northward_velocity_at_southern_face`, m s⁻¹, M/(ρH₁), registry default 0, domain `ocean_horizontal`. The northern polar face is closed, so nlat rows hold every open face.
  - diagnostics `eastward_sea_water_velocity`, `northward_sea_water_velocity` (CF names), m s⁻¹, means of the two faces of a cell.

- [ ] **Step 1: Write the failing tests** (both sympl backends, as in `test_codron_ocean_component.py`)

```python
def test_default_ocean_is_unchanged():            # properties equal to post-v1's; ocean_step equal bit for bit to saved values
def test_restart_is_bit_for_bit():                # 10 steps == 5 steps, copy the state, new component, 5 steps
def test_north_first_grid_gives_the_mirrored_answer():
def test_jax_matches_numpy():                     # 24 steps, rtol 1e-10, with land and with net_zonal_current
def test_gradient_with_respect_to_current_friction():      # jax.grad against centred differences, rel 1e-4
def test_coupled_surface_closes():                # CoupledSurface with shallow_water: abs(last_closure) < 1e-9 W m-2
def test_missing_current_field_is_named():        # state without the fields: error names the field
def test_too_long_a_substep_is_refused():         # 512 x 256, diffusion=False (its own limit is shorter): ValueError naming the largest stable substep
def test_offline_tools_refuse_shallow_water():    # layer_convergence: ValueError; there is no flux for given temperatures
```

Save the reference values of the first test from `origin/post-v1` before changing `component.py`.

- [ ] **Step 2: Run, implement, run.** The guard goes where the diffusion's is, in `_ocean_grid`. Expected: FAIL, then PASS.
- [ ] **Step 3: Docs.** In `codron_ocean.qmd`: the equation, when to use it (slow rotators, basins), the table of new arguments, and the limits: deep layer at rest (no baroclinic eddies), layers of fixed depth, one expansion coefficient, wind pumping that mixes the layers unless the surface restores them, and that **`current_friction` sets the strength of the current around an ocean planet**, u = τ/(ρ H₁ r), so results must be given for a range of it. `current_viscosity` must be chosen for the grid. `HISTORY.rst`: one "Added" entry.
- [ ] **Step 4: Run the suite against the base.** The command in `AGENTS.md`, on this branch and on `origin/post-v1` in turn. Expected: no new failures. List any that were there before.
- [ ] **Step 5: Commit.** `feat(ocean): CodronOcean(shallow_water=True, net_zonal_current=True)`

### Task 6: Under sea ice, with transport on

Until now the ice has been tested over a slab only.

**Files:**
- Test: `tests/test_codron_ocean_under_ice.py`
- Modify: only what the tests show to be wrong

**Interfaces:**
- Consumes: Task 5; `CoupledSurface([Surface(ocean, "sea", interval=HOUR, name="ocean"), Surface(ThicknessDistributionSeaIce(), "sea", over="ocean")])`; `initial_sea_ice_state(state)`. The ocean has `minimum_temperature=None`.

- [ ] **Step 1: Write the tests** on a 32×16 TRAPPIST-1e grid, sunlight on one hemisphere, prescribed air and wind, for `CodronOcean()` and for `CodronOcean(shallow_water=True, net_zonal_current=True)`

```python
def test_heat_and_ice_close_together():
    # 60 days: change of rho c (H1 T1 + H2 T2) - L_f (ice and snow mass), area sum, equals the surface heat put in;
    # abs(residual) < 1e-6 W m-2, and |sea_ice_energy_residual| <= 1e-6 in every cell at every step
def test_warm_water_from_the_day_side_thins_the_ice():
    # 1 year: mean ice thickness of the night cells next to the terminator is less than over the slab
def test_no_layer_ends_below_freezing():     # both layers >= 271.35 K after adjust_below, every step
```

- [ ] **Step 2: Run.** `PYT tests/test_codron_ocean_under_ice.py`. If a test fails, find the cause (superpowers:systematic-debugging) and fix it in its own commit.
- [ ] **Step 3: Commit.** `test(ocean): sea ice over an ocean that moves heat closes its budget`

### Task 7: The locked ocean, without an atmosphere

What the currents do on the planet they are for, before any GCM run. A trial without ice let the night-side water lose its heat within a few hundred km of the terminator, so ice, which insulates, must be in.

**Files:**
- Create: `scripts/experiments/locked_ocean.py`

**Interfaces:**
- Consumes: Task 6's stack.
- Produces: `locked_ocean.py --ocean {slab,codron,shallow} --friction R --viscosity A --diffusivity K --advection/--linear --net-current/--no-net-current --years N --out DIR`, writing `summary.json` and `fields.nc`.

- [ ] **Step 1: Write the script.** 64×32, TRAPPIST-1e profile, prescribed air temperature, humidity, downward radiation and a wind stress made of flow towards the substellar point (0.05 N m⁻²) plus an equatorial westerly (0.03 N m⁻², 20° wide). `summary.json` holds: ocean heat import of the night hemisphere (W m⁻² and PW, the area sum of the three heat-convergence diagnostics), the part through each terminator, ice cover and mean thickness by hemisphere, largest current, mean equatorial current, closure.
- [ ] **Step 2: Time 5 days of each arm,** then choose the length so that all arms take under an hour together, and say what was chosen.
- [ ] **Step 3: Run the arms:** slab; Codron; shallow with r = 1e-5, 3e-6, 1e-6, 3e-7 s⁻¹, net current on; shallow with 1e-6 and, one change at a time: net current off, linear, viscosity 500 and 8000 m² s⁻¹, `horizontal_diffusivity` 2000 and 32000 m² s⁻¹ (it stands in for the eddies we don't have). Two at a time, one thread each.
- [ ] **Step 4: Report to Joy:** one table, one figure of ice edge and currents, and two answers. How much of the night side's import depends on r, on the viscosity and on the diffusivity? How much does the advection change it? No pass mark is set: this is a measurement.
- [ ] **Step 5: Commit** the script. `feat(experiments): the ocean of a tidally locked planet under a prescribed wind`

---

## After this plan
1. Sea-ice drift (own plan). Yang et al. (2019, Nature Astronomy) found that drift turns TRAPPIST-1e into a snowball.
2. The all-ocean moist runs of the science plan (M1–M3), using this ocean and the ice.
