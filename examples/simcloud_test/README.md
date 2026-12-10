# SimCloud test runs

Scripts used to test SimCloud in full GCM runs with the GFS dynamical core
(`gfs_dynamical_core`, installed separately).

| Script | What it does |
|---|---|
| `test_runs.py` | AMIP-style runs: real land, observed SST (climt's `DataOcean`), RRTMG + SimCloud clouds, or grey radiation without clouds (`--radiation grey`). Writes snapshots, daily and monthly means, and restartable checkpoints. |
| `diagnose_crash.py` | Re-runs the steps before a crash from a run's `latest_state.nc` and prints, for one column, what each physics component and the dynamics did to temperature and humidity at every step. |
| `rest_test.py` | Atmosphere at rest over real, smoothed or flat topography with the dynamical core only (after DCMIP 2012 test 2-0): measures how much spurious wind the dycore makes over mountains. |
| `run_aquaplanet.py` | Aquaplanet with a slab ocean, RRTMG and SimCloud, daily-mean insolation. |
| `run_aquaplanet_diurnal.py` | The same with a diurnal cycle. |

A quick check that everything is wired up (1 day on a 32x16 grid):

```bash
python test_runs.py --smoke-test --out-dir /tmp/simcloud_smoke
```

A full run is `python test_runs.py --days 1095 --out-dir <folder>`; see
`python test_runs.py --help` for the options (condensation scheme, topography,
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

- `SimCloud`: cloud fraction and condensate for RRTMG.
- `LagrangianPressureTendency`: vertical velocity (omega), which SimCloud uses
  to allow stratocumulus only in sinking air.
- `SurfaceSpecificHumidity`: saturation humidity at the surface, needed for
  evaporation (no other component sets it).
- `HuangCondensation` (`--condensation huang`): grid-scale condensation with
  the same mixed-phase saturation formula as SimCloud.

`SimpleBoundaryLayer` is run with `diffuse='temperature'`, matching the
original runs; climt's default is now to mix dry static energy.
