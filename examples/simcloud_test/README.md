# SimCloud test runs

Scripts used to test SimCloud in full GCM runs with the GFS dynamical core
(`gfs_dynamical_core`, installed separately).

| Script | What it does |
|---|---|
| `amip_runs.py` | AMIP-style runs: real land, observed SST (climt's `DataOcean`) or a coupled slab/Codron ocean (`--ocean`, from a `--start-from` file), with sea, land and land ice behind one `CoupledSurface`, RRTMG with SimCloud, Sundqvist or Grundner clouds (`--clouds`), the JAX AMIP's physics with CORK or SOCRATES radiation (`--radiation cork`, `socrates`), or grey radiation (`--radiation grey`). Writes snapshots, daily and monthly means, and restartable checkpoints. |
| `diagnose_crash.py` | After a run of `amip_runs.py` has stopped with a `crash_dump.nc`, re-runs the steps before the crash from the run's `latest_state.nc` and prints, for one column, what each physics component and the dynamics did to temperature and humidity at every step. |
| `rest_test.py` | Atmosphere at rest over real, smoothed or flat topography with the dynamical core only (after DCMIP 2012 test 2-0): measures how much spurious wind the dycore makes over mountains. |
| `run_aquaplanet.py` | Aquaplanet with a slab ocean, RRTMG and SimCloud, daily-mean insolation. Writes to `aquaplanet_run_output/` next to the script. |
| `run_aquaplanet_diurnal.py` | The same with a diurnal cycle, writing to `aquaplanet_diurnal_run_output/`. |

A quick check that everything is wired up (1 day on a 32x16 grid):

```bash
python amip_runs.py --smoke-test --out-dir /tmp/simcloud_smoke
python amip_runs.py --smoke-test --clouds sundqvist --out-dir /tmp/sundqvist_smoke
python run_aquaplanet.py --smoke-test
python run_aquaplanet_diurnal.py --smoke-test
```

A full run is `python amip_runs.py --days 1095 --out-dir <folder>`; see
`python amip_runs.py --help` for the options (condensation scheme, topography,
convection and damping settings).

Use `--topography spectral` for runs with real continents. GFS truncates the
surface height at its spectral resolution (T40 on a 128x64 grid), and cutting
the coastlines off at that wavenumber leaves Gibbs ripples all over the sphere:
fake hills and dips of tens of metres over the open ocean, which pin fixed
patches of rain and ring-shaped patterns in sea-level pressure. `spectral`
applies a Hoskins (1980) filter up to the same truncation first, which removes
the ripples while keeping the mountains much higher than the grid smoothing
(`smoothed`) does.

Thread counts default to 8 and are set at the top of each script, before
numpy loads; override them by setting `OMP_NUM_THREADS` (and the others
listed there) before launching.

## Components used

The GFS dycore accepts only tendency components, so diagnostics are wrapped
with `DiagnosticAsTendency`:

- `SimCloud`: cloud fraction and condensate for RRTMG. Its liquid and ice
  water paths are in-cloud values, which is what RRTMG expects, and its
  marine stratocumulus forms only where `area_type` is `'sea'` (the default
  state is all sea, so the aquaplanets get it everywhere; in `amip_runs.py`
  `LandMask` sets the land).
- `LagrangianPressureTendency`: vertical velocity (omega), which SimCloud uses
  to allow stratocumulus only in sinking air.
- `SurfaceSpecificHumidity`: saturation humidity at the surface, needed for
  evaporation (no other component sets it). In `amip_runs.py`,
  `CoupledSurface` computes it instead.
- `HuangCondensation` (`--condensation huang`, the default): grid-scale
  condensation with the same mixed-phase saturation formula as SimCloud. The
  ice it makes melts on the way down, in layers warmer than freezing or else
  in the lowest layer, so the column keeps only the vapourisation heat.
  `--condensation bolton` (`GridScaleCondensation`, liquid only) reproduces
  runs made before the default changed.

Every condensation scheme reports `stratiform_precipitation_rate`, which
refills `BucketHydrology`'s bucket.

### The JAX AMIP's physics (`--radiation cork`)

For a like-for-like comparison with the JAX AMIP (`examples/amip/run.py`):

```bash
python amip_runs.py --radiation cork --days 425 --out-dir <folder>
```

The physics comes from the function the JAX driver calls (`examples/amip/physics.py`), so
more than the radiation differs from an RRTMG run:

| | `--radiation rrtmg` | `--radiation cork`, as the JAX AMIP |
|---|---|---|
| radiation, cloud optics | RRTMG with McICA | CORK, `CorkCloudOptics` |
| insolation | `Instellation`; RRTMG finds the Earth-Sun distance from the date | `KeplerInstellation`, which gives CORK the distance |
| convection | `EmanuelConvection` (Fortran) | `EmanuelConvectionPython` |
| clouds the radiation sees | those of the step before (10 minutes) | those of its own state |
| rotation rate (s⁻¹) | 7.292e-5 | 7.292115e-5 (climt's Earth profile) |
| default grid, topography | 128x64, `real` | 95x48, `spectral` |

So don't read the difference between an RRTMG and a CORK run as the effect of the radiation
alone. Options the JAX driver lacks (`--clouds`, `--condensation bolton`, `--linear-*`,
`--convection-min-layer`, `--save-radiation-states`) are refused. CORK reports no clear-sky
fluxes, so `daily_means.nc` has no `toa_sw_up_clear` and `toa_lw_up_clear`. A CORK run can
`--start-from` a state saved by an RRTMG run.

`--radiation socrates` is the same physics with `SocratesShortwave` and `SocratesLongwave` (GA9
spectral files, maximum-random cloud overlap) in place of CORK's two components and
`CorkCloudOptics`, so a SOCRATES run differs from a CORK run in the radiation alone. It takes the
same options, grid and topography as `--radiation cork`, writes the clear-sky fluxes, and can
also `--start-from` an RRTMG state.

### Cloud schemes in `amip_runs.py` (`--clouds`)

| `--clouds` | Condensation | Cloud cover | RRTMG water paths |
|---|---|---|---|
| `simcloud` (default) | `--condensation huang` (default) or `bolton`, which rains out supersaturation at once | `SimCloud`, from relative humidity, plus marine stratocumulus | `SimCloud` |
| `sundqvist` | `SundqvistCondensation`: cloud liquid and ice carried as GFS tracers, autoconversion to rain and snow | Sundqvist's own, from relative humidity above 0.85 (SBK89 eq. 3.13) | `InCloudWaterPath` |
| `grundner` | the same | `GrundnerCloudCover` (Grundner et al. 2024) from the Sundqvist condensate | `InCloudWaterPath` |

With `sundqvist` and `grundner` the condensation steps after the dycore, on the state
that the dynamics, the boundary layer and convection have updated; with `simcloud` it is
one of the tendencies the dycore adds.

`--condensation` applies only to `simcloud`. A restart must use the `--clouds`
of the original run; the Sundqvist runs keep the condensate in their saved
states. From the script's dry, isothermal start, Sundqvist forms no cloud on the
first day (no air reaches 85% relative humidity), while SimCloud gives some
partial cloud below saturation; Sundqvist clouds appear on day 2 to 3 at 32x16.
With `grundner`, condensate in layers whose Grundner cover is below
`InCloudWaterPath`'s minimum (1e-4) does not reach the radiation; the column
total is in `radiatively_ignored_condensate_path`.

The boundary layer is `StableBoundaryLayer`, as in the JAX AMIP
(`examples/amip`); it mixes dry static energy. Runs made before 23 December 2026
(`huang_4yr` and the `qcl_val` tuning among them) used `SimpleBoundaryLayer` mixing
temperature, so they are not a like-for-like reference for newer ones.

**The change removes most of the marine low cloud**, so `qcl_val` alone can no longer be
tuned to CERES. Two runs from the last state of `huang_4yr` (`qcl_val` 0.070, day 5, sea
within 45° of the equator) differ only in the boundary layer:

| | `SimpleBoundaryLayer`, temperature | `StableBoundaryLayer` |
|---|---|---|
| relative humidity at the lowest level | 0.93 | 0.75 |
| low cloud amount | 0.66 | 0.14 |
| net cloud radiative effect (W m⁻²; CERES annual mean −20.9) | −30 | −4 |

The old scheme kept a cold, moist layer against the sea, and `SimCloud` filled its lowest
levels with cloud. The new one mixes the lowest kilometre to a uniform potential temperature,
and `SimCloud`'s critical humidity is then not reached.

### Tuning `SimCloud`'s clouds

Two settings, in this order:

1. **How much cloud there is.** A layer is cloudy above the relative humidity 1 − 1/a, with a =
   `--linear-a-surf` (36) at the surface, tending to `--linear-a-top` (13) aloft, the faster the larger
   `--linear-power` (12). Fit them to CALIPSO-GOCCP's high, mid and low cloud.
2. **How much water it holds**: `--qcl-val`. Tune it to CERES' net cloud radiative effect.

Both are fitted offline, on the states one run saves (`RUN` and `GOCCP` are directories):

```
python examples/simcloud_test/amip_runs.py --out-dir RUN --save-radiation-states RUN/radiation_states ...
python scripts/experiments/fit_simcloud_cloud_amounts.py --states RUN/radiation_states --goccp-dir GOCCP
python scripts/experiments/tune_simcloud_offline.py --states RUN/radiation_states --qcl 0.07 \
    --linear-a-surf A --linear-a-top B --linear-power N
```

Then run `amip_runs.py` with the four values as a check: the offline fit holds the humidity fixed,
so it leaves out how the new clouds change it.

**Matching the mean amount is not enough.** A first fit, on seven times from five October days with
`StableBoundaryLayer` (60S-60N; too short to give values to use):

| | default | fitted | GOCCP |
|---|---|---|---|
| low cloud amount | 0.12 | 0.34 | 0.36 |
| mid cloud amount | 0.07 | 0.06 | 0.16 |
| high cloud amount | 0.31 | 0.28 | 0.32 |
| low cloud, RMSE against GOCCP | 0.295 | 0.193 | 0.196 for a uniform cover |

The fit gets the mean low cloud by letting it form near the surface at a relative humidity of about
0.3, and its map is no closer to GOCCP's than a uniform cover would be. Mid cloud stays at less than
half of GOCCP's. Quite different values gave the same score from another starting point
(`linear_a_surf` 1.5 and `linear_power` 15, or 2.4 and 1.9). The script prints these checks.

### Surfaces in `amip_runs.py`

One `CoupledSurface`, made by `build_surface`, owns every surface model. It is
called as `state.update(surface(state))` after each step's time advance, not
inside the dycore.

| Cells | Model | Steps every | Turbulent fluxes |
|---|---|---|---|
| sea | the `--ocean` choice, from `build_ocean` | 10 min (`data`) or 1 h (the others, on the mean forcing) | bulk formula |
| land | `BucketHydrology` | 10 min | its own, with evaporation limited by soil moisture |
| land ice | `LandIceSurface`: 100 m of ice in 2000 layers, albedo 0.6 | 10 min | bulk formula |

The fluxes the models are stepped with are the fluxes `StableBoundaryLayer`
applies to the atmosphere over the next step. The run log prints two checks
each day, as the day's largest absolute value in W m-2. Both are 0 up to
round-off:

- `interface residual`: the heat the surface models were forced with, less the
  heat in the fluxes returned to the atmosphere.
- `sea closure`: the heat budget of a two-layer ocean over its step (about
  1e-9; not printed for `data`).

#### Oceans (`--ocean`)

The two-layer oceans all have a freezing floor of 271.35 K.

| `--ocean` | Ocean | Needs |
|---|---|---|
| `data` (default) | `DataOcean`: observed monthly SST climatology | nothing |
| `slab` | `CodronOcean` with Ekman, GM, diffusion and convective adjustment off | `--start-from`; `--heat-convergence FILE` optional |
| `slab-fixed` | as `slab`, plus a prescribed monthly mixed-layer heat convergence | `--start-from`, `--heat-convergence FILE` |
| `codron` | `CodronOcean`, Case 7b defaults | `--start-from`; `--heat-convergence FILE` optional |

`--start-from FILE` starts a new run (day 0, outputs in `--out-dir` cleared)
from the last state in a file written by the driver (`checkpoints.nc` or
`latest_state.nc`), keeping its time, mass and topography; `--restart`
instead continues the run already in `--out-dir`. A coupled ocean needs
`deep_ocean_temperature` in that state; the driver does not invent one.
A file saved before one `CoupledSurface` owned every surface still works with
`--start-from`: the sea and land-ice fluxes are computed afresh and the land ice
starts 100 m thick, keeping its saved temperatures. `--restart` refuses such a run.
Starting `--ocean data` from a file saved by another ocean keeps that file's SST
for the first 10-minute step.
The `--heat-convergence` file holds `ocean_mixed_layer_heat_convergence`
(W m-2) on `(month=12, lat, lon)`, on the model grid.
The atmosphere heats the observed ocean by about 24 W m-2 over ice-free sea, so
the ocean ladder's `slab` and `codron` runs take a constant heat sink of that size, a
flux correction written from the AMIP run by
`scripts/experiments/ocean_ladder_heat_sink.py`. Don't add it to `slab-fixed`: the
convergence of a Codron run with the sink already includes it.

Every Earth run uses the same frozen atmosphere, set in `examples/amip/settings.py`:
`SOLAR_CONSTANT` (1361 W m-2), `GAS_MOLE_FRACTIONS` (1991-2020 NOAA GML global
means, sources in `GAS_SOURCES`), the clouds (`SIMCLOUD_CRITICAL_HUMIDITY`,
`SIMCLOUD_QCL_VAL`) and the damping of the top levels (`DAMPED_LEVELS`,
`DAMPING_DAYS`). The run log's header prints them with the `--ocean` choice.
