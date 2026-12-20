# Emanuel convection for any condensible: the cold-parcel cut-off

Short design (small change). Branch `fix/emanuel-condensible-threshold`, from `develop` b8066efb.

## Why

Joy wants a single-column Titan run with methane convection, as a precursor to the THAI-style column work (TRAPPIST-1e column examples, 18 Dec). `EmanuelConvectionPython` already reads the condensible's properties from the loaded profile (`climt/_core/condensibles.py`). But it never convects on Titan. Before any lifting, it skips convection when the air at the parcel origin is colder than 250 K (`pure_python_v3.py:455`, `kernel_jax.py:177`). Titan's surface air is about 94 K. The existing Titan smoke test (`tests/test_condensibles.py::test_emanuel_titan_ch4_smoke`) passes only because of this early return.

Emanuel's code describes the test as a check "whether parcel level temperature and specific humidity are reasonable" (`convect43c.f90:540`). For water, air colder than 250 K holds too little vapour for convection to matter. The fix keeps that meaning and states it for any species.

## Goals

- **Earth unchanged.** With water, a parcel origin below 250 K still never convects, and every Earth result stays identical.
- **Titan convects.** With methane (`load_atmospheric_properties("titan")`), a moist-unstable column at about 94 K convects.
- **The cut-off follows from a physical rule,** not from a per-species number someone has to pick.

## Non-goals

- Retuning Emanuel's Earth-tuned parameters for Titan: rain and snow fall speeds (`OMTRAIN`, `OMTSNOW`, in Pa s⁻¹), the rain re-evaporation formula, the cloud-base mass-flux relaxation (`ALPHA`, `DAMP`, `DELT0`), the critical condensate (`ELCRIT`, `TLCRIT`), and the 200–2000 hPa bounds on the condensation level. They stay as they are and can already be passed as keywords.
- Improving the methane saturation curve (it has no solid phase below 90.7 K and ignores N₂ dissolved in the liquid).
- Making the Fortran `EmanuelConvection` work for methane.
- A moist Titan column example. That comes after this fix, as its own task.

## Approaches

1. **A minimum saturation vapour pressure (chosen by Joy).** The cut-off is the saturation vapour pressure water has at 250 K, using the code's own formula (`_sat_vap_pressure(250.0, h2o)`, about 0.76 hPa). A parcel origin converts only if its own species' saturation vapour pressure is at least that. For water this is exactly the old test. For methane it works out to about 61.5 K, below Titan's tropopause. The original meaning, "too little vapour to matter", carries over directly.
2. A fixed fraction of the freezing point, 250/273.15 × T_freeze (83 K for methane). Simple, but the physical reasoning is weaker.
3. A value per species in the planet TOML. Explicit, but each new species needs someone to pick a number.

## Design

- **Where:** in `climt/_core/condensibles.py`, a module constant `MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA = _sat_vap_pressure(250.0, SPECIES_ID["h2o"])`, with a docstring that says where it comes from. It is computed from the formula, not written as a literal, so the two can never drift apart.
- **The test,** in both the NumPy/numba kernel (`pure_python_v3.py`) and the JAX kernel (`kernel_jax.py`): replace `T[NK] < 250.0` with `_sat_vap_pressure(T[NK], cond.species_id) < MINIMUM_CONVECTIVE_VAPOUR_PRESSURE_HPA` (the JAX kernel uses its mirror, `_sat_vap_pressure_jax`). The test is made on the vapour pressure, not on a temperature solved from it. With water, a parcel exactly at 250 K gives the same number on both sides and still convects, as before. The water branch below freezing is monotonic, so the outcome is the same as the old test for every temperature.
- **The Fortran `EmanuelConvection`:** it raises `ValueError` at construction when the active condensible is not water, with a message naming `EmanuelConvectionPython`. Its saturation formulas, Bolton condensation level and 273.15 K reference are all compiled for water.
- **Gravity and the dry-air constants in the Python port** *(my call, for you to confirm)*: today `__init__` fixes `CPD = 1005.7`, `RD = 287.04` and `G = 9.8`. With Titan's profile loaded, gravity would stay at Earth's 9.8 instead of 1.35. They will be read from the loaded constants (`heat_capacity_of_dry_air_at_constant_pressure`, `gas_constant_of_dry_air`, `gravitational_acceleration`), as the Fortran wrapper already does, and a keyword still overrides them. On Earth this moves the Python port's results by about 0.1% (cp 1004.64 against 1005.7), and brings them closer to the Fortran's. If the parity test against V1 (atol and rtol 1e-3) then fails, that test passes V1's constants explicitly.
- **The JAX fill values** at `kernel_jax.py:73` and `:87` (`250.0` used for masked levels) are placeholders, not the cut-off, and stay. The 35 K floor on the lifted-parcel temperature (`pure_python_v3.py:348`) is below methane's cut-off, so its TODO is replaced by a comment saying why it is safe.

## Tests (the builder's to write)

- Water: an origin at 249.9 K gives no convection and one at 250.1 K convects, in NumPy and JAX. Every existing Earth test stays green, apart from the possible V1 parity adjustment above.
- Methane: with the Titan profile loaded, a moist-unstable 94 K column has a non-zero cloud-base mass flux and convective heating. The smoke test becomes this test.
- `EmanuelConvection()` under the Titan profile raises `ValueError`.
- The cut-off for methane is checked against the hand value, about 61.5 K.

## Left to the builder

The exact test column for methane, the wording of the error message, and where the new tests live (`tests/test_condensibles.py` or a new file).
