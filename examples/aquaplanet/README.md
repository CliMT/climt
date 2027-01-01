# Three-Planet Aquaplanet Suite (Earth, Titan, TRAPPIST-1e)

This example runs **Earth**, **Titan**, and **TRAPPIST-1e** (THAI Hab1) as both
a single-column model and a T24 GCM from the exact same component list.

## What it shows

Every planet and both modes share the same six-component `TendencyComponent`
list (in order) and coupled slab surface:

1. `UpdateFrequencyWrapper(SocratesShortwave(...), 1 h)`
2. `UpdateFrequencyWrapper(SocratesLongwave(...), 1 h)`
3. `TimeDifferencingWrapper(HuangCondensation())`
4. `EmanuelConvectionPython()`
5. `DiagnosticAsTendency(SimCloud(use_omega=False))`
6. `TimeDifferencingWrapper(StableBoundaryLayer())`
7. Surface: `CoupledSurface([Surface(CodronOcean(...transports off...), where="sea", fluxes="state", interval=1 h)])`

Per planet, only the atmospheric profile (`load_atmospheric_properties`),
spectral files, insolation geometry, slab liquid properties (read from the
active profile's constants), and initial state differ. All background gas
abundances come from `get_default_state()` via each profile's `[composition]`
section; only Titan's radiative methane is updated from the condensible tracer
each step.

Moving between a single column and a T24 GCM is a change of grid and stepper,
not a rewrite. In `examples/aquaplanet/run.py`, the entire difference between
the two modes is:

```python
    # The only difference between column and GCM is the grid and the stepper.
    # GFS takes the whole list; in the column the wrapped Steppers step themselves.
    if mode == "gcm":
        from gfs_dynamical_core import GFSDynamicalCore
        grid = get_grid(nx=nx, ny=ny, nz=nz, p_surf_in_Pa=p.surface_pressure)
        stepper, steppers = GFSDynamicalCore(physics, number_of_damped_levels=3), []
    else:
        grid = get_grid(nx=1, ny=1, nz=nz, p_surf_in_Pa=p.surface_pressure)
        stepper, steppers = make_column_stepper(physics)
```

GFS steps the physics tendencies with forward Euler, so a
`TimeDifferencingWrapper` tendency, (x_implicit − x)/Δt, reproduces the wrapped
Stepper's implicit step exactly. sympl's `AdamsBashforth` is order 3 and would
extrapolate those tendencies instead (TRAPPIST-1e's column grew a 2Δt mode in
its lowest levels and reached q = −2 g/kg on day 32). So in the column,
`make_column_stepper` gives `AdamsBashforth` only the tendency components
(radiation, convection, clouds), and `HuangCondensation` and
`StableBoundaryLayer` step themselves after it, in list order.

## Choosing the boundary layer

`--boundary-layer` replaces item 6 of the list and nothing else:

| Choice | Component | What it adds to the row above |
|---|---|---|
| `louis` (default) | `StableBoundaryLayer()` | – |
| `ysu-local` | `YSUBoundaryLayer(counter_gradient=False, entrainment=False, friction_heating=False)` | in a layer heated from below, a diffusivity with a profile over the whole depth of the layer |
| `ysu` | `YSUBoundaryLayer(friction_heating=False)` | the nonlocal terms: heat and momentum carried against the local gradient, and entrainment through the top |
| `ysu-cloudy` | `YSUBoundaryLayer(cloud_buoyancy=True, friction_heating=False)` | the buoyancy of cloud and of radiative heating inside the layer |

All four have the same drag and, wherever the surface does not heat the air, the same
mixing. That is not the whole night side of TRAPPIST-1e: a slab that starts at 280 K stays
warmer than the air over most of it for months, and YSU acts there too. None returns the
kinetic energy that friction removes as heat, because `StableBoundaryLayer` cannot.

`ysu-cloudy` reads the cloud fraction from `SimCloud` and the heating rates from the
radiation. In the column both are those of the current step, in the GCM those of the step
before; the radiation behind them is at most an hour old. It is refused with radiation that
does not see the cloud (`--radiation cork` on any planet, and Titan, whose SOCRATES files have
no cloud optics): the cloud's top would not cool, and half of the closure would be missing.

`louis` writes to the same directory as before. The others add their name:
`trappist1e_gcm_ysu-cloudy/`.

Global and zonal means cannot tell the day side from the night side.
`--maps-every 10` adds `time_mean_maps`: 10-day means, on the model's own grid, of
temperature, humidity, cloud, the surface fluxes, precipitation, the outgoing
longwave and the net flux at the top, and YSU's `boundary_layer_height`. For YSU, `time_max_maps`
adds the largest depth of any step in the same periods: over all steps, and over the steps in which
the surface's flux of buoyancy is upward (`convective_boundary_layer_height`, 0 where it never is).
`--maps-every` is off by default, and a run can only be continued with the setting it began with.

`--seed 1` starts a GCM from other random winds and adds `_seed1` to the name. Two runs that
differ only in the seed show how large a difference chance alone can make.

`--sppt 0.5` (JAX GCM only) multiplies the summed physics tendencies of temperature, wind and
humidity by a random pattern with that standard deviation (`climt.SPPT`), so that runs from one
start part; `--sppt-seed 1` draws other noise. Together they add `_sppt0.5_n1` to the name. SPPT
does not conserve water or energy: see
[the guide](../../docs/user-guide/compiled_models_jax.qmd#random-physics-tendencies-sppt).

`--vorticity-noise 1e-5` (JAX GCM only) adds a random wind tendency without divergence that gives
the air that much kinetic energy, in m² s⁻³ (`climt.VorticityNoise`); `--noise-seed 1` draws other
noise. Together they add `_vort1e-05_n1` to the name. It may be combined with `--sppt`: see
[the guide](../../docs/user-guide/compiled_models_jax.qmd#random-rotational-wind-vorticitynoise).

### How fast do clones part?

`clone_spread.py` starts many members from one checkpoint of an Earth JAX GCM run *without* noise and
measures how fast they part over 40–50° N:

```bash
PYTHONPATH=$GFS_PURE_STEP:$PWD conda run -n climt-dev python examples/aquaplanet/clone_spread.py \
    --checkpoint debug_data/aquaplanet/earth_gcm_cork_jax/checkpoints/<newest>/checkpoint.pkl \
    --members 16 --days 14 --method vorticity
```

`--method` is `sppt`, `vorticity` or `pressure`, a single perturbation of ln(surface pressure) at the
start with no noise afterwards; `--amplitude` changes its size. For `pressure` it is the ε of AI+RES
(arXiv:2510.27066), 3e-3 by default. The paper does not give the normalisation of its harmonics, so
this follows PlaSim's code: noise of standard deviation ε/√24 on each real number of PlaSim's
coefficients with zonal wavenumber above 0, which is about 15 hPa at a grid point at T24. Its authors
may have changed that routine. Each member's daily means of the
temperature at 2 m and of the height of 500 hPa are in `member_<i>.nc`. `spread.nc` has the standard
deviation between the members, at the grid points and for means over boxes about 1000 km wide, of
daily and of running 7-day means. The members run `--batch` at a time (default 4); a repeated
command runs those that are missing. The top of the script says how each method and average is
defined.

## Running the suite

Run a single planet and mode (output defaults to `debug_data/aquaplanet/` at the
repository root):

```bash
PYTHONPATH=$PWD conda run -n climt-dev python examples/aquaplanet/run.py \
    --planet earth --mode column --days 730 --dt 5

PYTHONPATH=$PWD conda run -n climt-dev python examples/aquaplanet/run.py \
    --planet earth --mode gcm --days 730 --dt 5

PYTHONPATH=$PWD conda run -n climt-dev python examples/aquaplanet/run.py \
    --planet titan --mode gcm --days 730 --dt 30

PYTHONPATH=$PWD conda run -n climt-dev python examples/aquaplanet/run.py \
    --planet trappist1e --mode gcm --days 730 --dt 15
```

Or run the full batch via `examples/aquaplanet/run_all.sh`.

## Output and restarts

Each run writes one `climt.io` store, `{out}/{planet}_{mode}[_cork][_{boundary layer}][_seed{n}][_sppt{std}_n{n}][_vort{rate}_n{n}][_jax]/`,
through a single `OutputPlan` (`make_plan` in `run.py`; see the
[output plans guide](../../docs/user-guide/output.qmd)):

- `time_mean_1d_global_mean`: daily area-weighted means of the profiles
  (`air_temperature`, `specific_humidity`, `eastward_wind`,
  `cloud_area_fraction_in_atmosphere_layer`, and `air_pressure` for the level
  pressures), the surface fields (`surface_temperature`, the two precipitation
  rates, which keep their components' units: `convective_precipitation_rate`
  in mm day^-1 and `stratiform_precipitation_rate` in m s^-1;
  `ocean_freezing_floor_heat_flux`) and
  `toa_net_downward_radiative_flux`;
- `time_mean_1d_zonal_mean`: daily zonal means of the profiles, with
  `air_pressure` and `latitude`;
- `time_mean_maps`, and for YSU `time_max_maps`: only with `--maps-every`, see above;
- `checkpoints/`: a checkpoint every `--checkpoint-every` days (default 30;
  0 turns them off) and at the end of the run;
- `attributes.json`: planet, radiation scheme, boundary layer, spectral files or CORK tables,
  and `radiation_note`.

Read it with `climt.io.open_run`:

```python
from climt.io import open_run
ds = open_run("debug_data/aquaplanet/earth_column")["time_mean_1d_global_mean"]
```

Each day's means are committed when the day ends, so a crash keeps the days
before it. A blow-up stops the run with a `FloatingPointError`: the numba loop
checks every step, so the day it blows up is not committed; the JAX models are
checked at the end of each day, after that day is committed, and its means show
NaN (means propagate NaN, so a blown-up column is never averaged away). Repeating a command continues the run from its newest checkpoint, so
a run that was killed, or one given a larger `--days`, picks up where it
stopped; a finished run does nothing. Without a checkpoint, a directory that
already holds output is refused: delete it to start again. The JAX models
restore themselves bit for bit. The numba column and GCM are sympl loops: the
script saves the loop's state (`loop_state.pkl`) beside each of the plan's
checkpoints, and the resumed loop restarts Adams-Bashforth at first order (and
GFS rebuilds its spectral arrays from the grid), so it continues the run
without repeating it bit for bit. In a 2-day Earth CORK test (dt = 30 min,
restart after day 1) the column's day-2 mean air temperature moved by up to
2e-3 K; the GCM's (32 x 16) by up to 7e-13 K (round-off).

Draw the 3 × 3 column-vs-GCM comparison figure once the six stores exist:

```bash
PYTHONPATH=$PWD conda run -n climt-dev python examples/aquaplanet/figure.py \
    --dir debug_data/aquaplanet \
    --out debug_data/aquaplanet/aquaplanet_suite.png
```

## Titan spectral files

Earth uses the packaged GA9 files (`sp_sw_ga9`, `sp_lw_ga9`) and TRAPPIST-1e
uses the THAI files (`sp_sw_42_trappist1e`, `sp_lw_17_trappist1e`) from climt's
download manifest.

Titan uses `sp_sw_14_dsa_titan_sun` and `sp_lw_10_dsa_titan` (with their `_k`
companion files) from SOCRATES 25.11's `examples/titan` directory. These files
are not yet in climt's download manifest (they will be archived with W10). Point
`TITAN_SOCRATES_DIR` to the directory containing them (default:
`~/github/other_libs/socrates_2511/examples/titan`).

## What each planet leaves out

- **No haze on Titan.** The DSA Titan spectral files include CH₄ lines and
  N₂–N₂, N₂–CH₄, N₂–H₂ collision-induced absorption, but no organic haze
  anti-greenhouse or stratospheric heating, and no cloud optical blocks
  (SOCRATES runs with `cloud_overlap_method="clear_only"` on Titan).
- **Titan is a spin-up, not an equilibrium.** Titan's lower-tropospheric
  radiative timescale is centuries; the panel shows a spin-up of stated length.
- **Untuned clouds.** `SimCloud(use_omega=False)` keeps its default Earth
  `qcl_val` on all three planets without per-planet tuning.
- **No sea ice.** All three planets use a 50 m slab ocean (`CodronOcean` with
  transports off) with a freezing floor (`271.35 K` for sea water on Earth and
  TRAPPIST-1e; `80 K` for liquid methane–nitrogen on Titan, inactive at ~90 K).
  The heat injected by the floor (largest on TRAPPIST-1e's night side) is
  recorded as `ocean_freezing_floor_heat_flux` and reported in the figure row
  titles.
- **Perpetual insolation, no seasons or topography.** Earth and Titan use
  diurnal-mean equinox insolation (global mean `S / 4`); TRAPPIST-1e uses a
  fixed substellar point (THAI Hab1, `S = 900 W m^-2`).

## CORK instead of SOCRATES

The JAX version of this demo (`feature/jax-three-planet`) uses CORK clear-sky
radiation because SOCRATES is Fortran and has no JAX kernel. To provide a
numba reference run with identical non-radiative physics, `run.py` accepts
`--radiation {socrates,cork}` (default: `socrates`):

```bash
PYTHONPATH=$PWD conda run -n climt-dev python examples/aquaplanet/run.py \
    --planet trappist1e --mode gcm --days 730 --dt 15 --radiation cork
```

With `--radiation cork`, the two SOCRATES components are replaced by
`CorkShortwaveRadiation` and `CorkLongwaveRadiation` (still updated every
1 h); every other component, setting, and time step stays unchanged. Output is
written to `{out}/{planet}_{mode}_cork/`, whose `attributes.json` holds
`radiation="cork"`, the two table names, and `radiation_note`.

| Planet | CORK SW table | CORK LW table |
|---|---|---|
| Earth | `earth_low_res_sw` | `earth_low_res_lw` |
| Titan | `titan_sw` | `titan_lw` |
| TRAPPIST-1e | `trappist1e_hab1_sw` | `trappist1e_hab1_lw` |

What CORK leaves fixed (also stored in `radiation_note`):

- **Titan's methane has a fixed radiative effect.** `titan_lw` and `titan_sw`
  are premixed for 95% N₂ + 5% CH₄ (see
  `climt/_data/cork/correlated_k/MANIFEST.md`) and have no methane axis.
  `radiative_methane` still updates `mole_fraction_of_methane_in_air` from the
  tracer each step, but CORK does not read it, so evaporating, condensing, or
  raining methane changes nothing in the radiation (unlike SOCRATES).
- **TRAPPIST-1e's CO₂ is fixed** by the `trappist1e_hab1` tables, which have
  an H₂O axis but no CO₂ axis.
- **Clear sky on every planet.** `SimCloud` still runs and writes its cloud
  fraction, but nothing turns cloud water into CORK's band optics, so clouds
  have no radiative effect (unlike SOCRATES on Earth and TRAPPIST-1e).

## JAX backend

Pass `--backend jax` with `--radiation cork` to run the same `make_physics` and
`make_surface` setup through `climt.build_column_model(..., backend="jax")`
(`--mode column`) or `climt.build_gcm(..., backend="jax")` (`--mode gcm`):

```bash
PYTHONPATH=$GFS_PURE_STEP:$PWD conda run -n climt-dev python examples/aquaplanet/run.py \
    --planet earth --mode column --days 1 --dt 30 --radiation cork --backend jax

PYTHONPATH=$GFS_PURE_STEP:$PWD conda run -n climt-dev python examples/aquaplanet/run.py \
    --planet trappist1e --mode gcm --days 1 --dt 30 --radiation cork --backend jax
```

Outputs are written to `{out}/{planet}_{mode}_cork_jax/` with `backend="jax"`
and `radiation="cork"` in its `attributes.json`.

Requirements and differences from `--backend numba`:

- **`--radiation cork` is required.** Passing `--backend jax --radiation socrates`
  raises `ValueError` naming CORK, because SOCRATES is Fortran and has no JAX
  kernel.
- **Lazy JAX import and 64-bit precision.** `run.py` imports `jax` and calls
  `jax.config.update("jax_enable_x64", True)` only when `--backend jax` is
  selected, keeping `--backend numba` free of JAX.
- **Gauss–Legendre longitude count in GCM mode.** `build_gcm` requires
  `n_lon == 2 * n_lat - 1` (for example `nx=79, ny=40` at T24). When `--nx` is
  omitted, `run.py` defaults to `2 * ny - 1` for `--backend jax` and `80` for
  `--backend numba`; an explicit incompatible `--nx` raises `CompileError`.
- **Fields near the surface.** The JAX GCM's state also has `air_temperature_at_2m`,
  `specific_humidity_at_2m` and the wind at 10 m (`SurfaceLayerDiagnostics`), for output plans.
  They are of the state each step starts from, with the drag that the boundary layer reported
  in the step before. Checkpoints of JAX GCM runs made before they were added cannot be
  continued.
- **Single-column time stepping.** Just as `make_column_stepper` keeps
  `HuangCondensation` and `StableBoundaryLayer` outside `AdamsBashforth` under
  numba, the JAX column path passes their unwrapped `Stepper` instances via
  `steppers=...` to `build_column_model(..., backend="jax")`.

### Single-column JAX vs numba cost (Task 7 benchmark)

From `benchmarks/results/jax_column_build.json` (`benchmarks/jax_column_build.py`,
Darwin arm64, 11 cores, Python 3.11.18, JAX 0.10.1 / jaxlib 0.10.1 on CPU,
numba 0.68.1, commit `37b86d56`). Both backends run the wrapped three-planet
CORK column with `dt = 10 min`, `outputs=["surface_temperature"]`, and
`output_every=6`; numba runs with `threads=1` (144 steps after 12 warm-up
steps).

| Planet | Forward 1-step compile (s) | Forward 144-step compile (s) | 720-step grad compile (s) | 720-step grad run (s) | JAX (ms/step) | numba (ms/step) |
|---|---:|---:|---:|---:|---:|---:|
| Earth | 1.84 | 1.81 | 19.13 | 0.813 | 0.141 | 0.796 |
| TRAPPIST-1e | 1.30 | 1.61 | 16.38 | 0.682 | 0.126 | 1.495 |
| Titan | 1.56 | 1.51 | 16.22 | 0.491 | 0.116 | 0.690 |
