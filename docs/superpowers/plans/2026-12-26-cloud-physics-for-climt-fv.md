# Condensation and rain for any condensible: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to
> implement this plan task-by-task. Steps use checkbox (`- [x]`) syntax for tracking.

**Goal:** climt gives climt-fv's cloudy box its cloud physics: how much vapour condenses, and how fast rain forms, evaporates and falls, for the
condensible of the loaded planet.

**Architecture:** Plain functions of arrays in `climt/_core`, written once for NumPy and JAX. Single raindrops are solved once, when the constants are
gathered, and fitted by power laws; the functions evaluate only the fits. One small module hands them to climt-fv's box. They return amounts and speeds,
never a temperature.

**Tech stack:** NumPy, SciPy (`brentq`, at construction only), JAX optional, climt-fv optional.

**Spec:** climt-fv, `docs/superpowers/specs/2026-12-26-cloud-water-design.md`, sections "Rain" and "What climt's AGENTS.md asks of the climt side";
CliMT/climt#257. Prototypes there under `docs/superpowers/specs/evidence/2026-12-26-cloud-water/` (`cloud.py`, `drops.py`) and in `tests/cloud_physics.py`:
move their code, do not write it anew.

## Global constraints

- Branch `post-v1`, worktree of its own; pull requests go to `post-v1`, not to `develop` (Joy, 2026-12-26). Pushing waits for Joy.
- `AGENTS.md` holds. What it decides here:
  - No second saturation curve. `saturation_params()._replace(is_water=False)` is the Rankine-Kirchhoff curve of any condensible, water included.
  - `thermal_conductivity_of_dry_air` (sympl), `surface_tension_of_liquid_*`, densities and molar masses exist. Use them; no second value.
  - No constant is a keyword or a literal. Tunable numbers are fields of one `NamedTuple` with defaults.
  - No component, no registry entry, no plug-in class. Results of existing components do not move.
- `import climt` imports neither JAX nor climt-fv.
- SI units; contents in kg/m3, masses in kg/m2.

## Review focus

- A condensible or planet without the new gas properties (Mars, TRAPPIST-1e, hot Jupiter): an error that names the missing constant, never Earth's value.
- No rain, no cloud, or a content slightly below 0: rates 0, and finite gradients under JAX.
- A layer with no vapour at all, or one so warm that e_s exceeds p at fixed pressure: a finite amount between minus the cloud and the vapour.
- Rain content far outside the fitted range (1e-9 and 0.1 kg/m3): finite and monotonic fall speed.
- A second planet loaded after the constants were gathered: the old constants stay with the old scheme, and nothing is read at call time.

## Task 1: the gases' transport properties

**Files:** `climt/_core/constants.py`, `climt/_core/condensibles.py` (`_SPECIES_CONSTANTS`), `climt/_data/atmospheric_properties/{earth,titan}.toml`,
`tests/test_condensibles.py`, `HISTORY.rst`.

**Produces:** constants, with the values of `scripts/experiments/rain_evaporation_physics.py`:

| name | water on Earth | methane on Titan | units |
| --- | --- | --- | --- |
| `dynamic_viscosity_of_dry_air` | 1.77e-5 | 6.3e-6 | Pa s |
| `thermal_conductivity_of_dry_air` | sympl's 0.026 | 8.8e-3 | W/m/degK |
| `diffusion_volume_of_dry_air` | 19.7 | 18.5 | cm^3/mol |
| `diffusion_volume_of_water_vapor`, `diffusion_volume_of_methane` | 13.1 | 25.14 | cm^3/mol |

The air's go into the two profiles, since they belong to a planet; the vapours' into `CLIMT_CONSTANTS`, since they are the same everywhere, read as
`condensible_constant("diffusion_volume")`.

- [x] Look for each name in sympl, `CLIMT_CONSTANTS`, the profiles and the CF table first; use what exists.
- [x] Tests, seen to fail: the four values under Earth and under Titan; after Titan and then Mars, reading `dynamic_viscosity_of_dry_air` raises and does
  not return Titan's or Earth's (this shows whether `load_atmospheric_properties` drops what an earlier profile set).
- [x] Add them, see the tests pass, `HISTORY.rst`, commit.

## Task 2: condensation straight to saturation

**Files:** create `climt/_core/cloud_physics.py`, `tests/test_cloud_physics.py`, `tests/test_cloud_physics_jax.py`.

**Produces:**
- `class CondensationConstants(NamedTuple)`: `r_dry, cp_dry, r_vap, cp_vap, cp_cond, latent_heat, t_ref, saturation`. `latent_heat` is that at `t_ref`,
  the curve's reference temperature (`_lv`), and `saturation` a `SaturationParams` with `is_water=False`.
- `condensation_constants() -> CondensationConstants` of the active condensible.
- `condensing_mass(mass, vapour, cloud, rain, T, p, depth, fixed_pressure, constants)`, kg/m2: `condense` of the prototype, seven Newton steps.
  Pressure and enthalpy stay if `fixed_pressure`, else volume and internal energy.
- `_namespace(*arrays)`: `jax.numpy` if any is a JAX array (`is_jax_array`), else NumPy. The curve is `_rk_es_and_dlnes_dT_np` or `rk_es_jax`.

- [x] Tests, seen to fail, on random layers of 220 to 310 K for water and 75 to 95 K for methane, both `fixed_pressure`: vapour pressure is `saturation_es`
  afterwards to 1e-12 where cloud is left; at most saturated where it is gone; the amount lies between minus the cloud and the vapour; saturated air returns
  0 to 1e-14 of its mass; the entropy of the layer does not fall.
- [x] The first and third line of the review focus.
- [x] JAX equals NumPy to 1e-12; `jax.grad` equals a centred difference to 1e-6 and is finite without water.
- [x] Move the prototype, see them pass, commit.

## Task 3: single raindrops in the core

**Files:** create `climt/_core/raindrops.py`, `tests/test_raindrops.py`; modify `scripts/experiments/rain_evaporation_physics.py`.

**Produces:** `class DropConstants(NamedTuple)` (gravity, densities, surface tension, viscosity, conductivity, diffusion volumes, molar masses, latent heat,
curve); `drop_constants()`; `axis_ratio`, `terminal_speed(r, p, T, constants)`, `ventilation`, `diffusivity(p, T, constants)`,
`heat_resistance` and `vapour_resistance` (F_k, F_d; arrays), `spectrum_sums(rain_flux, p, T, number, constants)`.

- [x] Before any edit, save what the script prints and its dictionaries as `tests/golden/rain_evaporation_physics.npz`.
- [x] Move the formulas and let the script call them with its own numbers; the golden values hold to 1e-12.
- [x] Tests against the source, Loftus and Wordsworth (2021): the largest drop and the speed of a drop of 1 mm on Earth and Titan; cite the table.
- [x] A test that reads the source of `scripts/experiments` and fails on a second drag formula (`4.25e4`). Commit.

## Task 4: the fits, and rates

**Files:** `climt/_core/cloud_physics.py`, `climt/_core/raindrops.py`, the two test files of Task 2.

**Produces:**
- `class RainParams(NamedTuple)`: `drops_per_length` (N0, 1/m4; default `None`: 8e6 times (capillary length over water's on Earth)^-4), `merging` 1e-3 1/s,
  `threshold` 1e-3 kg/kg.
- `class RainFit(NamedTuple)`: factor and two exponents for fall speed, evaporation times (F_k + F_d), and swept share; the range of contents fitted.
- `fit_rain(drop_constants, rain_params) -> RainFit`: least squares in the logarithms over the rain fluxes of `drops.py` and five layers between the
  reference state and 30 % of its pressure along a dry adiabat.
- `rain_rates(vapour, cloud, rain, T, p, density, constants, drops, fit, params) -> (cloud to rain, rain to vapour, kg/m3/s; fall speed, m/s)`.

- [x] Read Klemp and Wilhelmson (1978), equations 2.13a, b, and Kessler (1969) for the form and numbers of merging. If neither can be had, say so in the
  docstring and cite the DCMIP 2016 routine, from which the numbers come.
- [x] Tests, seen to fail: the fits against the summed drops within 15 % for both planets; within 10 % of the numbers for Earth in climt-fv's
  `benard.earth_rain`; no evaporation at saturation; the second, fourth and fifth line of the review focus; JAX equals NumPy to 1e-12.
- [x] Implement, see them pass, commit.

## Task 5: what the box takes

**Files:** create `climt/_core/climt_fv_cloud.py`, `tests/test_climt_fv_cloud.py` (skipped without climt-fv).

**Produces:** `box_cloud(rain_params=RainParams(), rain=True) -> (planet, e_ref, cloud, cloud_params)` for the active planet:
- `planet`: climt-fv's `Planet` with climt's constants, `t_ref` the curve's reference temperature and `e_ref` its pressure there, so that the box's own
  saturation curve is climt's.
- `cloud`: a `benard.Cloud` of two module-level functions, so that equal boxes stay one compilation. They take the thermodynamic constants from the
  `BoxParams` they are given, and `cloud_params` holds only the drops' constants, the fit and `RainParams`: no copy that can stay behind.
- climt-fv is imported inside the function, with the message of `sea_ice_itd/transport.py`.

- [x] Tests, seen to fail: the box's saturation curve equals climt's to 1e-12 for water and methane; a cloudy box runs 60 s on Earth and on Titan, with mass
  and water to round-off and saturated wherever there is cloud; changing `BoxParams.e_ref` moves the saturation; on Earth, rain that falls through dry air
  loses within 10 % of what climt-fv's `EARTH` loses.
- [x] Implement, see them pass, commit.

## Task 6: page and review

**Files:** create `docs/user-guide/cloud_physics.qmd` and its entry in the site's index; `docs/user-guide/rain_earth_titan.qmd` ("Reproducing the numbers");
`HISTORY.rst`.

- [x] The page: the idea first (climt says how much, the dycore what it does), the equations, the table of fits, a runnable cloudy box on Titan, and what is a
  guess off Earth: the number of drops and both numbers of merging.
- [x] The whole suite as `AGENTS.md` asks, compared with `develop`. The worktree needs the Fortran extensions first, built in place.
  Result on 6b63f6cd with climt-fortran 2.1.0: 3302 passed. The failure and three errors of `test_pure_wheel_build` (no `build` package here) and the failure of
  `test_signal_between_last_check_and_restore_is_redelivered` are the same on `develop`. The latter passes in the foreground: a job in the background ignores interrupts. climt-fortran 2.0.0 is too old for cloud tracers in Emanuel's convection: rebuild it.
- [x] Every item set aside becomes an issue labelled `post-v1`. Review by another session. Joy decides on the push. Issues 263 to 268.

## Not part of this

A component for column models (it would be a `Stepper` that wraps these functions); ice; another drop spectrum.
