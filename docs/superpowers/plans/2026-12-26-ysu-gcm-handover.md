# Hand-over: does nonlocal boundary-layer mixing change the climate of TRAPPIST-1e?

26 December 2026. For whoever runs the GCM. The design is in
`docs/superpowers/specs/2026-12-26-ysu-boundary-layer-design.md`.

**Status.** Nothing described here is merged, and nothing will be until climt v1 is out. This note is
posted only when Joy says so. The fourth run below, `ysu-cloudy`, waits for a decision of Joy's.

## The question

The day side of a tidally locked planet is heated without a break. Over a heated surface, large eddies
carry heat and vapour through the whole boundary layer, also against the local gradient, and pull in
warm, dry air at its top. climt's present scheme, `StableBoundaryLayer` (Louis 1979), mixes only down the
local gradient. `YSUBoundaryLayer` (Hong, Noh and Dudhia 2006) has both effects. How much does the
climate change if one replaces the other?

A column cannot answer this, because its energy budget fixes the evaporation. Only the GCM has the
circulation that takes the moisture away. If day-side humidity, cloud and the day–night contrast of
temperature stay within what chance alone produces, nonlocal mixing does not matter for this planet.
That is a result too.

## Getting the code

Two branches are needed. Neither has been pushed yet; that also needs Joy's go-ahead.

| Repository | Branch |
|---|---|
| `CliMT/climt` | `feature/ysu-boundary-layer` |
| `CliMT/climt-fv` | `feature/column-diffusion` |

YSU mixes the column with a function that is only on that branch of climt-fv, and in no release yet
(0.3.0 is to be the first). Until then, put a checkout of the branch on the path. Do not install it into
an environment that others use.

```bash
git clone -b feature/ysu-boundary-layer https://github.com/CliMT/climt.git climt-ysu
git clone -b feature/column-diffusion https://github.com/CliMT/climt-fv.git climt-fv-column-diffusion
cd climt-ysu
export PYTHONPATH=$PWD:$PWD/../climt-fv-column-diffusion
python -c "from climt_fv import column_diffusion; import climt; print(climt.__file__)"
```

The last line must print a path inside `climt-ysu`. The Python environment is the one of the earlier
aquaplanet runs: climt's dependencies, `climt-fortran` 2 (2.0.0 from PyPI will do), and
`gfs_dynamical_core` 0.3.2 or later from its repository (the one on PyPI is too old). climt downloads
the SOCRATES files for TRAPPIST-1e itself.

## What to run

The TRAPPIST-1e ocean planet of `examples/aquaplanet`: T24, 50 levels, 15-minute steps, SOCRATES once an
hour, a 50 m slab ocean. Choose one directory for `--out`.

```bash
python examples/aquaplanet/run.py --planet trappist1e --mode gcm --nz 50 --dt 15 --days 730 --maps-every 10 --boundary-layer louis --out debug_data/ysu_gcm
python examples/aquaplanet/run.py --planet trappist1e --mode gcm --nz 50 --dt 15 --days 730 --maps-every 10 --boundary-layer ysu-local --out debug_data/ysu_gcm
python examples/aquaplanet/run.py --planet trappist1e --mode gcm --nz 50 --dt 15 --days 730 --maps-every 10 --boundary-layer ysu --out debug_data/ysu_gcm
python examples/aquaplanet/run.py --planet trappist1e --mode gcm --nz 50 --dt 15 --days 730 --maps-every 10 --boundary-layer ysu-cloudy --out debug_data/ysu_gcm
```

And one more for the yardstick, the first again from other random winds:

```bash
python examples/aquaplanet/run.py --planet trappist1e --mode gcm --nz 50 --dt 15 --days 730 --maps-every 10 --boundary-layer louis --seed 1 --out debug_data/ysu_gcm
```

- Use 50 levels or more. With fewer, a cloud deck at the top of the boundary layer is not resolved.
- Repeating a command goes on from the last checkpoint (one every 30 days). Changing `--maps-every` on the way is
  refused.
- Cost: one model day took 9 minutes on a busy machine with 3 threads, so 730 days take 4 to 5 days per run. That was
  a single day; time ten of yours first.

| Run | Compared with | What the difference shows |
|---|---|---|
| `louis` | – | the baseline |
| `ysu-local` | `louis` | the diffusivity: a profile over the depth of the heated layer in place of Louis's |
| `ysu` | `ysu-local` | **the nonlocal terms**: transport against the gradient, and entrainment at the top |
| `ysu-cloudy` | `ysu` | the buoyancy of cloud, and of radiative cooling at its top |
| `louis`, seed 1 | `louis` | chance |

The drag, the mixing wherever the surface does not heat the air, and the treatment of friction heat (not
returned) are the same in all of them.

## What to compare

On the day side: humidity near 925 hPa, cloud, evaporation and rain, and the outgoing longwave. Then the
contrast of surface temperature between day and night, and the net flux at the top. Global means hide
all of this, so use the maps. The script below prints them for the two sides:

```python
import sys
import numpy as np
from climt.io import open_run

store, first_record = sys.argv[1], int(sys.argv[2])       # records are --maps-every days long
maps = open_run(store)["time_mean_maps"].isel(time=slice(first_record, None))
lat, lon = np.radians(maps["latitude"]), np.radians(maps["longitude"])
cos_zenith = np.cos(lat) * np.cos(lon - np.pi)            # the star stands over 180 E
sides = {"day": cos_zenith > 0, "night": cos_zenith <= 0}


def mean(field, where):
    return float(field.where(where).weighted(np.cos(lat)).mean())


cloud, pressure = maps["cloud_area_fraction_in_atmosphere_layer"], maps["air_pressure"]
level = int(abs(pressure.mean(("time", "lat", "lon")) - 925e2).argmin())
heated = maps["surface_upward_sensible_heat_flux"] > 0    # where YSU differs from Louis
fields = {
    "surface temperature, K": maps["surface_temperature"],
    "humidity near 925 hPa, g/kg": 1e3 * maps["specific_humidity"].isel(mid_levels=level),
    "evaporation, W m^-2": maps["surface_upward_latent_heat_flux"],
    "convective rain, mm/day": maps["convective_precipitation_rate"],
    "outgoing longwave, W m^-2": maps["toa_outgoing_longwave_flux"],
    "net flux at the top, W m^-2": maps["toa_net_downward_radiative_flux"],
    "largest cloud cover": cloud.max("mid_levels"),
    "largest cloud cover below 800 hPa": cloud.where(pressure > 800e2).max("mid_levels"),
    "share heated from below": heated.astype(float),
}
if "boundary_layer_height" in maps:
    h = maps["boundary_layer_height"]
    fields["h where heated, m"] = h.where(heated)
    fields["share of the heated area with h > 3 km"] = (h > 3000).astype(float).where(heated)
for name, field in fields.items():
    print(f"{name:42s}" + "".join(f"  {side} {mean(field, where):9.3f}" for side, where in sides.items()))
```

Save it as `day_night.py`; then, for the last 100 days:

```bash
python day_night.py debug_data/ysu_gcm/trappist1e_gcm 63
python day_night.py debug_data/ysu_gcm/trappist1e_gcm_ysu 63
```

**The yardstick** is the spread between runs. A difference counts only if it is clearly larger than both

1. the same difference between `louis` and `louis` with seed 1, and
2. how much that quantity varies among blocks of 100 days within one run, once its drift is taken off.

**Compare the same days.** A 50 m slab adjusts over about three years, so after 730 days the runs still
drift. Two runs at the same day have drifted for equally long; a run at day 700 and another at day 500
have not. Report the net flux at the top next to every result: it says how far each run is from
equilibrium.

## What the columns show

Single columns with the same components, 50 levels, 15-minute steps, the last 50 days of each run.
"Day side" has twice the mean sunlight, 5 m/s of wind, a sea at a fixed temperature and an imposed cooling;
"global mean" has mean sunlight, calm air and a 2 m slab, which ends at the freezing point of sea water.

| | Louis | YSU | cloudy YSU |
|---|---|---|---|
| Day side, sea at 290 K: humidity at 925 hPa, g/kg | 4.56 | 5.32 | 5.42 |
| – outgoing longwave, W m⁻² | 278.2 | 277.4 | 277.3 |
| – evaporation, W m⁻² | 129.4 | 129.6 | 129.6 |
| Day side, sea at 300 K: humidity at 925 hPa, g/kg | 10.75 | 11.84 | 11.91 |
| – outgoing longwave, W m⁻² | 294.8 | 289.2 | 289.1 |
| – net flux at the top, W m⁻² | 140.7 | 115.6 | 115.7 |
| – cloud cover below 800 hPa | 0.00 | 0.39 | 0.39 |
| Global mean, 2 m slab: humidity at 925 hPa, g/kg | 0.42 | 0.65 | 0.66 |
| – outgoing longwave, W m⁻² | 225.9 | 226.2 | 225.6 |

YSU moistens the air near 925 hPa and leaves the evaporation nearly as it was. Over the warm sea it also makes low
cloud that Louis does not, worth 25 W m⁻² at the top of the atmosphere. That is the effect to look for on the
day side of the GCM.

## Why `ysu-cloudy` waits

The worry was that YSU and Emanuel convection carry the same vapour twice. Inside cloud, the cloudy scheme can
let the boundary layer grow far above cloud base, where convection already does the work. In a prescribed
tropical column its depth goes from 0.8 km without cloud to 3.8 km at half cover and 8 km at 0.6.

The test was to take YSU's mixing away above the condensation level and see whether the climate changes. It
changed by exactly nothing, in all four column set-ups. **This does not show that double counting is harmless.
It shows that the case never came up.** On every day of every run the top of the boundary layer was more than 130 m
below the condensation level, typically 240 to 320 m, so there was nothing to take away.

It did not come up in a small GCM either: `ysu-cloudy`, 32 × 16 columns, 50 levels, 40 days from the
start. Wherever the surface heated the air, the layer was at most 910 m deep and never reached the condensation level
(daily means of every column after day 10, and single steps on days 20 and 40). Low cloud with more than half cover lay over
three quarters of the day side where the surface did *not* heat the air, and over 4% of it where it did. My reading, which is a
conjecture, is that the two exclude each other: where the surface heats the air, convection dries the layer from
its top, and where thick cloud persists the surface is cooler than the air.

Forty days are the beginning of a spin-up, at low resolution. The long run may find what this one did not. So
Joy decides whether `ysu-cloudy` starts now or after the other runs. If it runs, look every 100 days or so at the last line the
script prints, the share of the heated area where the layer is deeper than 3 km. It was zero in every test. If it is not
zero, stop there and report: the run then rests on the untested case.

## Known limits

- **Deep cloud under `ysu-cloudy`.** Nothing in the scheme limits the depth in a conditionally unstable,
  cloudy troposphere (see above). The size of the cloud's effect is untuned.
- **Overshoot at long steps.** Entrainment is explicit in time, as in the published scheme. With steps of 900 s
  and more, the layer above the boundary layer can overshoot the value it is mixed towards for a step. The
  15 minutes used here are 900 s. In the small GCM entrainment reached through a whole layer in 6 to 10% of
  the heated area, but the overshoot was at most 0.16 m/s in wind and 0.08 K in temperature. At 1800 s it can
  be 2 m/s. Do not lengthen the step; if a wind near the top of the layer looks wrong, repeat some days with `--dt 10`.
- **The night side.** Wherever the surface does not heat the air, YSU is Louis by construction. That is *not* the
  whole night side here. The slab starts at 280 K everywhere, and in the small GCM two thirds of the night
  side were still warmer than the air on day 40. YSU acts there as well, so a difference on the night side is
  not an error.
- **`boundary_layer_height`** is the depth of a mixed layer only where the surface heats the air. Elsewhere it is
  just the height at which the air becomes stable enough, and over the cloudy day side it can read 2 km. The script
  leaves those columns out.
- **Friction heat** is lost in all runs, 0.2 to 0.4 W m⁻² at 5 m/s of wind and 7 to 9 at 20 m/s, because
  `StableBoundaryLayer` cannot return it.
- **Radiation.** `ysu-cloudy` needs radiation that sees the cloud. With `--radiation cork`, and on Titan, the script
  refuses it.
- No sea ice, an untuned cloud scheme, and a freezing floor under the slab, as in the earlier aquaplanet runs.
