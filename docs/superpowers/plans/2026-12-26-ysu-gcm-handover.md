# Hand-over: does nonlocal boundary-layer mixing change the climate of TRAPPIST-1e?

26 December 2026. For whoever runs the GCM. The design is in
`docs/superpowers/specs/2026-12-26-ysu-boundary-layer-design.md`.

**When.** Not yet. These runs start after all runs for the climt manuscript are done (Joy, 27 December).
Until then please leave them, whatever the machine has free. The fourth run below, `ysu-cloudy`, also waits for a
decision of Joy's.

**Status of the code.** Finished and tested, on climt's branch `post-v1`. It goes into `develop` once climt v1 is out.

## The question

The day side of a tidally locked planet is heated without a break. Over a heated surface, large eddies
carry heat and vapour through the whole boundary layer, also against the local gradient, and pull in
warm, dry air at its top. climt's present scheme, `StableBoundaryLayer` (Louis 1979), mixes only down the
local gradient. `YSUBoundaryLayer` (Hong, Noh and Dudhia 2006) has both effects. How much does the
climate change if one replaces the other?

A column cannot answer this. It has no circulation to carry the moisture away, and for a day side part of its cooling has to be
imposed. Its energy budget also constrains the evaporation: the heat that the surface gives to the air must balance the
air's radiative cooling, so evaporation changes only as far as that cooling does, for instance with the cloud. In the
GCM, moisture and heat can leave the day side. If day-side humidity, cloud and rain stay within what chance alone
produces, nonlocal mixing does not matter for them on this planet. That is a result too. It would not settle
the surface temperature, because the slab ocean needs about three years to adjust and the runs are two years long.

## Getting the code

If climt's `develop` has `YSUBoundaryLayer` by the time you start, use `develop`. Otherwise use the branch
`feature/ysu-boundary-layer`: `develop` of 26 December plus YSU and nothing else.
YSU mixes the column with a function of climt-fv, new in its version 0.3.0. Neither line below installs anything into an
environment that others use.

```bash
git clone -b feature/ysu-boundary-layer https://github.com/CliMT/climt.git climt-ysu
git clone -b v0.3.0 https://github.com/CliMT/climt-fv.git climt-fv-0.3.0
cd climt-ysu
export PYTHONPATH=$PWD:$PWD/../climt-fv-0.3.0
python -c "from climt_fv import column_diffusion; import climt; print(climt.__file__)"
```

The last line must print a path inside `climt-ysu`. The Python environment is the one of the earlier
aquaplanet runs: climt's dependencies, `climt-fortran` 2 built from a checkout's `fortran/` directory (PyPI has only 1.0.0 so far), and
`gfs_dynamical_core` from https://github.com/CliMT/gfs_dynamical_core, tag `v0.3.8`, which was used here (the
one on PyPI is too old). climt downloads the SOCRATES files for TRAPPIST-1e itself.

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
all of this, so use the maps. `--maps-every 10` writes 10-day means and, for YSU, the largest depth of the boundary
layer in any step of those ten days. The script below prints the means for the two sides:

```python
import sys
import numpy as np
from sympl import get_constant
from climt._core.saturation import huang_q_sat, saturation_params
from climt.io import open_run
from examples.aquaplanet.planets import activate

activate("trappist1e")                                    # its constants
store, first_record = sys.argv[1], int(sys.argv[2])       # records are --maps-every days long
run = open_run(store)
maps = run["time_mean_maps"].isel(time=slice(first_record, None))
lat, lon = np.radians(maps["latitude"]), np.radians(maps["longitude"])
cos_zenith = np.cos(lat) * np.cos(lon - np.pi)            # the star stands over 180 E
sides = {"day": cos_zenith > 0, "night": cos_zenith <= 0}


def mean(field, where):
    return float(field.where(where).weighted(np.cos(lat)).mean())


def condensation_level():
    """Height in m at which air lifted from the lowest layer becomes saturated."""
    kappa = (get_constant("gas_constant_of_dry_air", "J/kg/K")
             / get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K"))
    T, q, p = (maps[name].isel(mid_levels=0) for name in ("air_temperature", "specific_humidity", "air_pressure"))
    shape = (-1,) + (1,) * T.ndim
    lifted = np.linspace(1.0, 0.3, 701).reshape(shape)    # pressure over that of the lowest layer
    saturated = q.values > huang_q_sat(T.values * lifted**kappa, p.values * lifted, saturation_params())
    saturated[-1] = True
    x = lifted.ravel()[saturated.argmax(axis=0)]
    return (T * (1.0 - x**kappa) * get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
            / get_constant("gravitational_acceleration", "m/s^2"))


cloud, pressure = maps["cloud_area_fraction_in_atmosphere_layer"], maps["air_pressure"]
level = int(abs(pressure.mean(("time", "lat", "lon")) - 925e2).argmin("mid_levels"))
heated = maps["surface_upward_sensible_heat_flux"] > 0    # the surface is warmer than the air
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
    h, cloud_base = maps["boundary_layer_height"], condensation_level()
    largest = run["time_max_maps"].isel(time=slice(first_record, None))
    fields["h where heated, m"] = h.where(heated)
    fields["condensation level where heated, m"] = cloud_base.where(heated)
    for label, depth, where in (
            ("A  mean h above it, share of heated area", h, heated),
            ("B  largest h above it, share of heated area", largest["boundary_layer_height"], heated),
            ("C  largest convective h above it, all columns", largest["convective_boundary_layer_height"], None)):
        above = (depth > cloud_base).astype(float)
        fields[label] = above if where is None else above.where(where)
for name, field in fields.items():
    print(f"{name:45s}" + "".join(f"  {side} {mean(field, where):9.3f}" for side, where in sides.items()))
if "boundary_layer_height" in maps:
    deepest = largest["convective_boundary_layer_height"]     # a maximum over columns and time, not a mean
    print(f"{'D  largest convective h anywhere, m':45s}"
          + "".join(f"  {side} {float(deepest.where(where).max()):9.3f}" for side, where in sides.items()))
```

Save it as `day_night.py` in the repository's root; then, for the last 100 days:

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
equilibrium. For the same reason, two runs with nearly the same surface temperature at day 730 may still part later.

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
| – evaporation, W m⁻² | 152.2 | 159.4 | 159.3 |
| – net flux at the top, W m⁻² | 140.7 | 115.6 | 115.7 |
| – cloud cover below 800 hPa | 0.00 | 0.39 | 0.39 |
| Global mean, 2 m slab: humidity at 925 hPa, g/kg | 0.42 | 0.65 | 0.66 |
| – outgoing longwave, W m⁻² | 225.9 | 226.2 | 225.6 |
| – evaporation, W m⁻² | 15.9 | 16.7 | 16.7 |

YSU moistens the air near 925 hPa in every set-up. Evaporation does not change over the 290 K sea, and rises by 5% in
the other two. Over the 300 K sea, and only there, YSU also makes low cloud that Louis does not, worth
25 W m⁻² at the top of the atmosphere. The GCM starts at 280 K, so this cloud may not appear in it unless the day side warms a
good deal.

## Why `ysu-cloudy` waits

The worry was that YSU and Emanuel convection carry the same vapour twice. Inside cloud, the cloudy scheme can
let the boundary layer grow far above cloud base, where convection already does the work. In a prescribed
tropical column its depth goes from 0.8 km without cloud to 3.8 km at half cover and 8 km at 0.6.

The test was to take YSU's mixing away above the condensation level and see whether the climate changes. It
changed by exactly nothing, in all four column set-ups. **This does not show that double counting is harmless.
It shows that the case never came up.** In the runs with YSU the boundary layer did not reach the condensation level on
any day, so there was nothing to take away. The distance between the two, in the mean over the last 50 days:

| | YSU | cloudy YSU |
|---|---|---|
| Day side, sea at 290 K | 278 m | 274 m |
| Day side, sea at 300 K | 240 m | 238 m |
| Global mean, 2 m slab | 178 m | 147 m |

In the last row that is less than the 216 m between model levels there: the layer stops just short. The depth that YSU's
formula finds in the states of the *Louis* runs, where nothing acts on it, did pass the condensation level in some step of 29, 7 and 3
days, in the order of the table.

In a small GCM it did come up, rarely (`ysu-cloudy`, 32 × 16 columns, 50 levels). Its daily means over 40 days and
single steps on days 20 and 40 did not show it. Following every step of days 21 and 22 did:

- The layer passed the condensation level in 102 of 64,663 cases (one column at one step) in which it was convective. These were seven columns on the night side,
  near the equator, on and off for up to 16 hours; the largest excess was 370 m and the greatest depth 1.3 km. Never 3 km.
- Cloud had no part in it. `ysu`, and `ysu-cloudy` without its lift in cloud, find the same depth in these states. So the question
  concerns **`ysu` as well**, not only `ysu-cloudy`.
- Above the condensation level YSU then carried up to 14 W m⁻² of vapour where Louis would carry 3, with 70 W m⁻²
  evaporating. Taking that away changes the humidity by at most 0.02 g/kg in one step. What it does over months is not known.

The deep growth inside cloud, the original worry, was not seen. Cloud below the 500 hPa level with more than half cover lay over three quarters of
the day side where the surface was cooler than the air, and over 4% of it where it was warmer. My reading, which is a conjecture, is that the
two exclude each other: where the surface heats the air, convection dries the layer from its top, and where thick cloud
persists the surface is cooler than the air.

Forty days are the beginning of a spin-up, at low resolution. The long run may find more. So Joy decides whether
`ysu-cloudy` starts now or after the other runs. For both `ysu` and `ysu-cloudy`, look every 100 days or so at the last four lines of the script. The first
three compare the depth with the condensation level, which is where the untested case begins; the fourth is the depth itself.

- **A**, the 10-day mean depth, in columns whose surface is warmer than the air in the 10-day mean. **Not zero: stop and report.** The layer
  then stays above cloud base for days, and the run rests on the untested case.
- **B**, the largest depth of any step, in the same columns. It also counts steps in which the layer was not convective and the depth is not that
  of a mixed layer, so for these columns it is an upper bound. Zero means that no step was deeper than the condensation level of the
  ten-day mean state. That is strong evidence that the case did not come up in them, but not proof: at a single step the
  condensation level can be lower than in the mean. A number above zero means look closer.
- **C**, the largest depth of the steps with an upward flux of buoyancy, in all columns. It leaves the other steps out, and includes columns that
  are convective for only part of the time, or through evaporation alone over a slightly cooler sea.
- **D**, the largest `convective_boundary_layer_height` of any column and step, in m.

B and C are alarms, not measurements: they compare the deepest step with the condensation level of the *mean* state, which
itself moves within the day. On days 21 and 22 of the small GCM, with one-day records, A was 0, B 0 on the day side and 0.04 on the night side, and C 0.07 and 0.13,
while step by step it was no column on the day side and seven on the night side. Ten-day records will give somewhat more. D was 1346 and 1302 m.
Report B and C if they grow well beyond such values, and D if it passes 3 km.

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
  just the height at which the air becomes stable enough, and over the cloudy day side it can read 2 km. Lines A and C of
  the script leave most of that out; line B does not.
- **Friction heat** is lost in all runs, 0.2 to 0.4 W m⁻² at 5 m/s of wind and 7 to 9 at 20 m/s, because
  `StableBoundaryLayer` cannot return it.
- **Radiation.** `ysu-cloudy` needs radiation that sees the cloud. With `--radiation cork`, and on Titan, the script
  refuses it.
- No sea ice, an untuned cloud scheme, and a freezing floor under the slab, as in the earlier aquaplanet runs.
