# SOCRATES Phase 3: CORK on SOCRATES's band edges — design

Date: 2026-12-14. Parent spec: `2026-12-13-socrates-cffi-design.md`
(§ Phase 3). Phases 1–2 are merged on local develop (80983b0b).

## Intent

SOCRATES is in climt to serve as a reference for CORK on planets where
RRTMG does not apply: TRAPPIST-1e Hab1 and Hab2, and sun-lit Mars. The
broadband comparison of Phase 2 (`tests/test_socrates_vs_cork.py`) shows
large differences but cannot say where in the spectrum they come from,
because CORK's bands (LW ≤ 14, SW 3250/8000/14000/30000 cm⁻¹) do not line up
with SOCRATES's (LW 17, SW 42). Phase 3 builds CORK tables on SOCRATES's own
band edges and compares fluxes band by band, so each disagreement can be
pinned to a spectral region and to a cause.

The broadband comparison also exposed two CORK bugs that would swamp any
band comparison. Joy decided (2026-12-14) to **fix them in Phase 3**, without
routing them through the consolidated CORK plan; a note is added there.

## Goals

1. Fix the SW solar-source bug in the linepyline-built tables.
2. Rebuild the shipped Hab1/Hab2 tables with the converged recipe (R below),
   and replace the mislabelled Chaverot Mars tables with linepyline-built
   ones on the same recipe.
3. Measure the accuracy of 2 against 8 g-points (LW against line-by-line,
   SW against a 32-g-point table) before choosing the shipped default.
4. Re-measure and tighten the broadband CORK-vs-SOCRATES tolerances.
5. Build diagnostic CORK tables on SOCRATES's band edges for the three
   planet cases and compare per-band up/down fluxes with SOCRATES.
6. A short report saying, band by band, where CORK and SOCRATES agree and
   why they differ where they do.

## Non-goals

- New default tables on SOCRATES's edges. The diagnostic tables are
  diagnostic only.
- CO₂–CO₂ collision-induced absorption in CORK (left out by Joy's default;
  reported as a known gap, mainly for Hab2).
- UV cross-sections (O₃, CO₂, SO₂) in CORK. Bands where SOCRATES has
  absorbers CORK lacks are reported, not graded.
- Any change to the CORK components or kernels.
- Rebuilding the Titan tables (only their solar source is fixed, in place).
- Venus, Titan and Earth comparisons (Titan only gets the solar-source fix).

## Anti-goals

- Tolerances widened until the per-band test passes. A per-band tolerance
  must come with a stated physical reason, as in Phase 2's `CASES`.
- A diagnostic comparison whose SW differences are mostly differences in the
  incoming stellar flux per band rather than in gas optics (see D3).

## What exists today (checked 2026-12-14)

- **Per-band fluxes already exist on both sides.** CORK LW/SW components
  always emit `upwelling_/downwelling_{longwave,shortwave}_flux_in_air_per_band`
  (`cork/lw/component.py:170`, `cork/sw/component.py:180`); the kernels
  return `up_band`/`down_band`. SOCRATES emits the same names with
  `band_fluxes=True`. No component work is needed.
- **CORK takes a table by path** (`optics/correlated_k.py:200`), so
  diagnostic tables need not be registered in `climt/_data`.
- **SW solar-source bug.** `scripts/cork_table_builder/solar_source.py:38`
  returns `band_flux / ngpt` per g-point; the SW kernel then multiplies by the
  g-point weight (0.5 each), so the TOA flux is halved for ngpt = 2.
  Σ(solar_source × weight) per table:

  | table | source | Σ S·w | TOA |
  |---|---|---|---|
  | earth_low_res_sw, mars_sw, venus_sw | Chaverot | 1361 | 1361 ✓ |
  | trappist1e_hab1_sw, trappist1e_hab2_sw | linepyline | 439 | 878 ✗ |
  | titan_sw | linepyline | 7.5 | 15 ✗ |

  The Chaverot convention (S = band flux per g-point, Σ_g w = 1) is right.
- **Mars tables.** `mars_lw.nc`/`mars_sw.nc` come from Chaverot's
  `CO2-N2_R500_1-30k` table via `regenerate_shipped_cork_tables.py`. Its
  mixing-ratio axis is X_CO2 but is written as `h2o_vmr_grid` with
  `gas_names=h2o`, so CORK reads it from `specific_humidity` (1e-5 on Mars)
  and the atmosphere is almost transparent (OLR = σT_s⁴, SW atm abs 0).
  Relabelling is not enough: the SW component has no CO₂ axis.
- **SOCRATES band edges** (from the spectral files' block 1): LW 17 bands
  1/250/340/400/480/520/570/750/860/1110/1150/1200/1310/1420/1550/1830/2020/3000
  cm⁻¹ (same for TRAPPIST-1e and Mars files). SW 42 bands from 500 to
  50000 cm⁻¹, **numbered from high wavenumber to low** (band 1 =
  33333–50000, band 42 = 500–1111).
- **SOCRATES solar flux per band** is stored as a normalised fraction in
  block 2 of each SW file.
- **SOCRATES continua.** The TRAPPIST-1e and Mars files carry self-continua
  for H₂O, CO₂ (and N₂ for Hab1) and a CIA block (type 19). CORK's
  linepyline tables have the MT_CKD H₂O continuum only.
- **Stellar spectra.** `trappist1.npz` covers 10–30000 cm⁻¹; `sun.npz`
  100–50000 cm⁻¹.
- **Shipped Hab1/Hab2/Titan recipe** (`MANIFEST.md`, build commands):
  `--ngpt 2 --dnu 0.5 --line-shape lorentz --binning` (Hab2 SW `--dnu 1.0`).
  The manifest calls them qualitative until rebuilt without binning;
  dropping binning moves Hab2 OLR by up to 21 W/m². Only Earth LW uses the
  converged recipe.
- **linepyline** in the `linepyline` env now has the race fix and the
  binned edge-weight fix (`heavy_lifting_numba.py` has `lines_by_window`,
  `edge_weight`), so multi-threaded numba builds are usable; the builder's
  single-thread guard is left as is.

## Approaches considered

For getting CORK band fluxes: (a) use the existing per-band diagnostics,
(b) call the kernels from a script, (c) one-band tables per band. (a) needs
no new code; (b) and (c) duplicate component setup. **(a), the only sensible
way once the diagnostics were found.**

For the build recipe (Joy, 2026-12-14): (a) keep the shipped binned
Lorentz recipe — cheap, but tolerances would be tightened around tables the
manifest calls unconverged; (b) converged recipe for diagnostic tables only —
band differences would then mix a recipe change with band placement;
(c) **rebuild the shipped Hab1/Hab2 tables, the new Mars tables and the
diagnostic tables all on the converged recipe. Chosen.** Costs many hours of
background builds.

For the SW bug: under (c) the Hab1/Hab2 SW tables are rebuilt with the fixed
builder, so the bug goes with the rebuild. Titan is not rebuilt; its
`solar_source_per_gpoint` is rescaled by ngpt in place (my call: exact,
leaves every other variable byte-identical).

For deciding why a band differs (Joy, 2026-12-14): (a) tag by which
continua the SOCRATES file lists — fails, every Hab1 band lists continua;
(b) tag by continuum optical depth in the test column — cheap but asserts
causes rather than testing them; (c) **counterfactual runs, chosen**: a cause
is named only when switching it off on one side removes the difference.

For Mars: relabel the Chaverot axis as a CO₂ axis, or add a linepyline Mars
scenario. **Linepyline** — relabelling needs a CO₂ axis in the SW component
(out of scope), and the shipped and diagnostic Mars tables then come from the
same builder.

## Design

### Recipe R (all tables built in this phase)

`--dnu 0.1 --line-shape pseudovoigt`, no `--binning`, continuum settings as
each scenario's default. **Every table is built at ngpt = 2 and ngpt = 8**
(Joy, 2026-12-14: check 2 against 8 before committing a shipped table;
several versions of a table are fine). The SW tables on the shipped edges
are also built at ngpt = 32 as the SW accuracy reference (D7). Builds run in the background in the
`linepyline` env; the 42-band SW builds (500–50000 cm⁻¹, Hab1 with its
5-node H₂O axis) are the long ones and set the critical path.

### D1. SW solar-source fix

- Remove `/ ngpt` in `solar_source.py` so S per g-point = band flux.
- Hab1/Hab2 SW: fixed by the rebuild in D2.
- Titan SW: rescale `solar_source_per_gpoint` by ngpt in place with a
  one-off script (`scripts/experiments/socrates_phase3/fix_solar_source.py`,
  committed for provenance).
- Update SHA-256s in `correlated_k/MANIFEST.md` with a line saying why each
  changed.
- New test (in `tests/test_cork_*`): for every shipped SW table,
  Σ_b,g S·w equals the table's intended TOA irradiance to 1e-4 relative.
  The intended value comes from the scenario (878, 1361, 15). Plus a
  builder unit test on `build_solar_source_per_gpoint`.

### D2. Rebuilt Hab1/Hab2 tables and new Mars tables

Rebuild Hab1 and Hab2 LW and SW on their current band edges with recipe R
and the fixed builder. Versions are shipped side by side as
`<name>_g2.nc` and `<name>_g8.nc` in `climt/_data/cork/correlated_k/`; the
unsuffixed `<name>.nc` that components load by default becomes a copy of
whichever Joy picks after D7 (until then, of `_g2`, matching today's shape).
The `_g32` SW reference tables stay under `scripts/experiments/socrates_phase3/`.
Update MANIFEST rows (recipe, "verified") and drop the "qualitative" caveat
for these tables once D5's numbers are in.

Add `"mars"` to `SCENARIOS` in `scripts/generate_cork_tables_linepyline.py`:

- `background_gas="N2"`, `absorbers={"CO2": 0.9532}`. Why N₂ is right
  enough: the builder passes p_self = 0.9532·p, so 95% of each CO₂ line's
  Lorentz width, γ = γ_air·(p − p_self)/p₀·(296/T)^n_air + γ_self·p_self/p₀,
  is self-broadened. The background only sets the width contribution of the
  remaining 4.7% (really N₂ 2.7% + Ar 1.6%, broadened with γ_air; widths
  ≈ 0.3% too large) and the mean molar mass (43.26 vs 43.34 g/mol). A
  background-free CO₂ = 1.0 table would overstate CO₂ mass by ~3% because
  the effective table fixes the CO₂ fraction.
  `h2o_vmr_grid=[1e-7, 1e-6, 1e-5, 1e-4, 1e-3]` (my call: Mars water is
  ~1e-5 and SOCRATES's file has H₂O, so keep it as a runtime axis);
- `T_grid=linspace(100, 320, 10)`, `p_grid=logspace(-2, 3.5, 15)` Pa
  (covers the test column 1–610 Pa with margin);
- `stellar_spectrum="sun"`, `toa_irradiance_W_m2=1361.0` (distance enters
  through `flux_adjustment_for_earth_sun_distance`, as the test already does),
  `mean_molar_mass_g=43.34`, `rayleigh_refractivity=4.50e-4`, `cia_files=[]`;
- `lw_band_edges=[10, 500, 800, 1800, 3250]`, `sw_band_edges=[3250, 8000,
  14000, 30000]` — the shipped edges, so the swap is like-for-like.

Build Mars LW and SW with recipe R (same `_g2`/`_g8` scheme), replace the
shipped ones,
update MANIFEST (source now linepyline), and remove the Mars entries from
`regenerate_shipped_cork_tables.py`.

### D3. Diagnostic tables on SOCRATES's edges

For each case (Hab1 ↔ `sp_*_trappist1e`, Hab2 ↔ `sp_*_dsa_mars{,_trappist1}`,
Mars ↔ `sp_*_dsa_mars{,_sun}_so2`):

- **Edges** read from the SOCRATES file's block 1 (wavelength in m →
  wavenumber), sorted ascending, with a stored permutation back to SOCRATES's
  band order. LW band 1's lower edge (1 cm⁻¹) is raised to 10 cm⁻¹, the
  builder's usual lower limit; the lost flux is < 0.01 W/m² at these
  temperatures and is noted in the report.
- **Solar flux per band** taken from the SOCRATES file's block 2
  (normalised fraction × TOA irradiance), not from CORK's stellar spectrum
  files. This makes the TOA band fluxes equal by construction, so any SW band
  difference is from absorption and scattering. It also covers 30000–50000
  cm⁻¹, beyond `trappist1.npz`. Implementation: a `solar_band_flux` override
  passed to `build_table` (new keyword, used only by the Phase 3 script).
- **Everything else** (gases, p–T and H₂O grids, continuum settings) from
  the case's scenario, with recipe R — the same recipe as the shipped tables
  after D2, so a band difference reflects band placement, not a changed
  recipe.
- **ngpt = 8 twins** of each diagnostic table, for the quadrature
  counterfactual (D4).
- **Where:** `scripts/experiments/socrates_phase3/tables/`, committed (12
  files; each under ~1 MB). Built by
  `scripts/experiments/socrates_phase3/build_tables.py` in the linepyline env.

### D4. Band-by-band comparison

`scripts/experiments/socrates_phase3/compare_bands.py` (climt-dev env):

- Uses the same column setup as `test_socrates_vs_cork.py`
  (`_populate_case_state`, zenith 45°, albedo 0.25), moved into a small
  shared helper so test and script cannot drift.
- Runs SOCRATES with `band_fluxes=True` and CORK with the diagnostic table,
  maps bands through the permutation, and computes per band: TOA up, surface
  down, net flux at each interface, and the band's heating-rate profile.
- **Causes are decided by counterfactual runs**, each switching one thing
  off on one side and re-measuring the band difference ΔF_b = F_CORK − F_SOC:
  - *quadrature*: CORK with the ngpt = 8 twin table instead of ngpt = 2;
  - *continuum/CIA*: SOCRATES with copies of its spectral files that drop the
    continuum (block 18) and CIA (block 19) data, with the header counts
    set to match. Made by a script in `scripts/experiments/socrates_phase3/`
    into `debug_data/`; first step is a throwaway check that SOCRATES reads
    such a file cleanly and that dropping the blocks changes nothing in a
    band with no continuum;
  - *Rayleigh*: both sides with Rayleigh off (CORK: zero the table's Rayleigh
    term in a copy; SOCRATES: `l_rayleigh` off). Known beforehand: CORK's CO₂
    Rayleigh coefficient in SW band 1 is 3.9e-4 m²/kg against SOCRATES's
    2.35e-4;
  - *absorber missing in CORK*: UV bands above ~30000 cm⁻¹ where SOCRATES
    has absorbers CORK lacks; checked by the SOCRATES-side absorber being
    the only non-zero gas term in that band.
  A band is tagged with a cause when switching that cause off removes most
  of |ΔF_b| (fraction stated in the report); `ok` when |ΔF_b| is small to
  begin with; `unexplained` otherwise. Line shape is named as the leading
  conjecture for unexplained bands, most likely in the 15 µm CO₂ wings
  (500–570 and 750–860 cm⁻¹) for Hab2 and Mars: measured CO₂ far wings are
  sub-Lorentzian, spectral files for CO₂ atmospheres usually apply a
  χ-factor, and the builder's pseudo-Voigt does not. Whether SOCRATES's
  dsa_mars files do is checked from their provenance, not assumed. Thresholds are set from the first
  measurement and written down.
- Writes `debug_data/socrates_phase3/` with a CSV per case, one figure per
  case (per-band ΔF bars, LW and SW), and `REPORT.md` with the causes.

A pytest, `tests/test_socrates_vs_cork_bands.py`, pins a few bands per case
whose tag is `ok` after the counterfactuals (e.g. the LW window and 15 µm bands for Hab1), with
tolerances from the first measurement and a stated reason each. It skips when
the SOCRATES spectral files are unavailable, as Phase 2's test does.

### D5. Broadband tolerances

Rerun `test_socrates_vs_cork.py` after D1–D2, record the new numbers in
`CASES`, tighten tolerances to the measured difference plus a stated margin,
and rewrite each case's `reason` (the solar-halving and Mars-mislabel causes
go; CIA, quadrature and the < 3250 cm⁻¹ stellar flux stay).

### D7. Accuracy of 2 against 8 g-points

The reference is a calculation from the same linepyline absorption
coefficients, so CORK minus reference is the correlated-k error alone (not
continuum, line-wing or solver differences, which the SOCRATES comparison
mixes in).

- **LW:** line-by-line, extending the pattern of
  `scripts/experiments/lbl_olr_tiebreak.py` — linepyline radiative transfer
  at 0.1 cm⁻¹ with diffusivity 1.66 (CORK's), same continuum settings as the
  table, on the D4 test columns of Hab1, Hab2 and Mars; fluxes binned onto
  the table's band edges. Run in the linepyline env, results frozen to `.npz`
  in `debug_data/socrates_phase3/` and compared in the climt env.
- **SW:** the `_g32` table on the shipped edges as a converged stand-in (no
  scattering line-by-line SW reference exists).
- **Measures** for `_g2` and `_g8`, against the reference: OLR, surface
  down LW, absorbed SW (atmosphere and surface), heating-rate profiles
  (max and column-mean |ΔQ|), and per band. Also run on the SOCRATES-edged
  tables, so the report separates band placement from quadrature.
- **Output:** a table in `REPORT.md` per planet with g2 and g8 errors side
  by side, and run times of the two in the components. Joy chooses the
  shipped default from it; the plan stops for that decision before D5
  tightens tolerances.

### D6. Notes and records

- One paragraph in `2026-12-10-cork-consolidated-design.md` saying the SW
  solar-source fix and the Mars rebuild were done in SOCRATES Phase 3 and
  pointing here.
- Update the parent spec's Phase 3 section to point here.

## Order

D1 (builder fix, Titan rescale, solar-source test) → start the D2 and D3
builds (ngpt 2, 8, and 32 for shipped-edge SW) in the background →
continuum-block spike for D4 and the LW line-by-line runs for D7 while they
run → D7 once D2 tables exist → **Joy picks the shipped ngpt** → D5 → D4 →
D6.

## Left to the builder

Figure styling; exact margins on tightened tolerances (stated with reasons);
which bands the pytest pins; the helper module's name and location; numba
thread handling beyond what the builder already enforces.

## Calls I made (for Joy to check)

- Titan SW rescaled in place, not rebuilt.
- File naming `_g2`/`_g8`, unsuffixed name = chosen default (`_g2` until then).
- `_g32` SW reference tables kept out of `climt/_data`.
- Mars: N₂ background, H₂O as a runtime axis on 1e-7–1e-3, p 0.01–3000 Pa.
- SOCRATES's block-2 solar fractions for the diagnostic tables.
- LW lower edge raised from 1 to 10 cm⁻¹.
- Diagnostic tables committed under `scripts/experiments/`, outputs in
  `debug_data/`.
