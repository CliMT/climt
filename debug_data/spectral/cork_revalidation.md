# CORK tables rebuilt from the shared engine: re-validation

Decided by Joy on 2026-12-22: the 20 rebuilt Hab1, Hab2, Mars and Titan tables
replace the shipped ones. **The rebuilt Earth LW table is not shipped**, because it
agrees worse with RRTMG than the table it would replace:

| Earth, CORK against RRTMG | old table | rebuilt | RRTMG |
|---|---|---|---|
| Surface temperature, moist RCE, day 200, K | 284.23 | 285.70 | 283.55 |
| Surface temperature, moist RCE, day 500, K | 279.33 | 281.49 | 278.30 |
| OLR at RRTMG's moist column, W m⁻² | 254.57 | 249.73 | 255.71 |
| Surface downward LW, same column, W m⁻² | 210.14 | 213.52 | 210.79 |
| 2×CO₂ forcing at the top, same column, W m⁻² | 4.83 | 5.61 | 5.12 |

(330 ppm CO₂, no ozone, CH₄ or N₂O in the fixed column.) The RCE columns are not in
equilibrium: at day 500 OLR still exceeds the 240 W m⁻² of prescribed sunlight by
3–4 W m⁻². The gap to RRTMG grew between day 200 and day 500 for both tables.

Why the rebuilt table is worse: line by line on RRTMG's day-200 column (376 ppm CO₂),
the new line list gives an OLR of 253.78 W m⁻² and the old one 258.05 (RRTMG 254.76).
The tables give 248.70 and 253.68. Both therefore carry a k-fit bias of −4 to
−5 W m⁻². The old line list was too transparent by about as much, which hid the bias;
the new one is not. The fix belongs in the fit of the Earth table. (Line-by-line
numbers: `debug_data/spectral/task10/earth_rce_check.md` on `feature/unified-spectral`.)

The follow-ups in section 6 (TRAPPIST LW band layout, CO₂–CO₂ continuum for Hab2,
CORK's fixed dry-air molar mass, the coarse solar spectrum) are not part of the
replacement.

After the replacement, the test columns of `tests/test_socrates_vs_cork.py` give,
CORK minus SOCRATES's reference files, before → after, in W m⁻²:

| Case | OLR | SW absorbed by the atmosphere | SW absorbed in total |
|---|---|---|---|
| Hab1 | 5.39 → 0.85 | 6.50 → 4.54 | 6.74 → 6.10 |
| Hab2 | 42.51 → 20.05 | 45.71 → 18.10 | 17.35 → 8.64 |
| Mars | 1.69 → 0.32 | 4.67 → 6.15 | 1.43 → 2.06 |

(absolute differences). The report of 2026-12-21 follows as written.

```text
PLAN TASK 10, STEP 2 (COMPARE): CORK RE-VALIDATION ON THE SHARED ENGINE
Implementer report, 2026-12-21. Worktree .worktrees/unified-spectral, branch
feature/unified-spectral. Commits: a0ebf075, 084d49f1, e8967b35.
Plain text; the controller turns it into debug_data/spectral/cork_revalidation.md.
Labels: TESTED = decided by a counterfactual run here; SUPPORTED = consistent
with runs here but no single deciding counterfactual; SUSPECTED = a hypothesis
with an untried test; IDENTITY = bookkeeping, true by construction.
STATUS: DONE_WITH_CONCERNS (section 7).

======================================================================
0. THE CORE (read this first)
======================================================================

I think the core is this: the flux moves are moves of the line-by-line truth,
not of the correlated-k fit. The new line list (all isotopologues, CO2 cut
at 100 cm-1, the engine's T-scaled self width) makes CO2-rich and moist
columns more opaque, and each rebuilt table follows its own line-by-line
reference about as well as the old table followed its. As bookkeeping
(IDENTITY):

    NEW - OLD = (NEW - LBL_new) - (OLD - LBL_old) + (LBL_new - LBL_old)

On Hab2 the last term is -25 / +26 W/m2 (TOA up / surface down) of a
-22 / +24 move, 16 / 21 of it from minor CO2 isotopologues (TESTED). The
exceptions, each with its cause: Mars LW and SW heating (the g8 fit
redistributes heating between layers; the lines move it 0.4 and 1-2.5 K/day),
Titan SW (the old table's Lorentz profile, SUPPORTED), the Titan test column
(outside the table's T grid), and half of Hab1 LW's move (k-fit change,
cause SUSPECTED).

Under the rule, 19 of the 21 rebuilt tables are LARGE; only Hab1 SW g8 and
its unsuffixed copy are small. Titan LW counts as large only through CORK's
out-of-range test column; on the Titan column it is small (section 5).

The three Phase 3 questions are closed; none is an error of the new line data:
 - Hab2 bands 12-13: minor CO2 isotopologues (TESTED).
 - Mars band 7 surface: SOCRATES's bottom-level temperature is T_s, CORK's
   and LBL's lowest layer is isothermal (TESTED).
 - Mars ~1 Pa, LW and SW: CORK's 8-point g quadrature has no node in the
   line centres that make the top layer thick; g16/g32 recover the heating
   (TESTED). Not wavenumber sampling (TESTED), not SOCRATES (it matches LBL).

Two findings for Joy that are bigger than the rebuild itself (section 6): the
shipped 4-band TRAPPIST LW layouts cost 18-21 W/m2 of surface down LW on Hab1
(same kappa on SOCRATES's 17 bands: +1.9), and the Hab2 recipe has no
CO2-CO2 continuum (about -33 W/m2 of surface down against SOCRATES).

======================================================================
1. THE LINE-BY-LINE REFERENCE ON THE SHARED ENGINE
======================================================================

Script: scripts/experiments/spectral/lbl_column.py (replaces
scripts/experiments/socrates_phase3/lbl_reference.py, which calls linepyline's
kernels). For a test column and a CORK recipe it builds, at each layer's own
(p, T, composition),

    kappa(nu) = sum_gas q_gas max(k_gas(nu; p, T), 0) + H2O MT_CKD (self + foreign) + CIA

with the calls kappa.kappa_grid makes (lines.load_lines / adjust_lines,
lbl.absorption with the recipe's profile and cut-off, subtract_cutoff for H2O
with MT_CKD, continua.mtckd_*, cork.cia.cia_kappa_on_grid), then the same
non-scattering RT as lbl_reference.py: dnu 0.1 cm-1 over 10-3250 cm-1,
isothermal layers at the mid-layer T, interfaces [0, midpoints of p_mid, p_s],
dtau = kappa dp / g, diffusivity D = 1.66, surface emissivity 1. Output
lbl_<case>[_tag].npz has the old layout (nu, lw_up, lw_dn, p_int_lbl, olr,
dnu, D, tau_col) plus a settings JSON, so accuracy.py's binning works
unchanged. Two deliberate differences from lbl_reference.py:
 - g is the planet's (lbl_reference.py never passed surface_gravity to
   lpl.rtm, so every planet got 9.81; see section 6).
 - q -> X_H2O uses CORK's own conversion (common.py, M_dry = 28.97 g/mol),
   so CORK and its reference see the same H2O amount (section 6).
Options for counterfactuals: --iso1, --cutoff GAS=V, --profile GAS=P,
--self-width linepyline, --h2o-conversion linepyline, --g, --no-cia,
--interfaces climt (the column's own interfaces), --nu, --dnu.

Where the old npz files are: nowhere. debug_data/socrates_phase3/lbl_*.npz,
columns_*.npz and the accuracy csvs are on no disk I can see (searched $HOME,
the main checkout, every worktree). The old numbers survive only in the docs:
Hab1 OLR 257.3 / surface down 310.7 W/m2 (Phase 3 plan, Task 7), Hab2 OLR
266 at cut-off 25 and 258 at 100 (spec, "My calls"). Validation (a) uses those.

Validation (a), old-like settings (isotopologue 1, CO2 and H2O cut 25 cm-1,
g = 9.81, linepyline's q -> X conversion), W/m2:

  column  quantity  linepyline (doc)  shared engine  + linepyline self-width rule  residual
  Hab2    OLR       266               264.07         265.65                        -0.35
  Hab2    OLR cut100 258              256.27         -                             -1.7 (width not applied)
  Hab1    OLR       257.3             256.55         256.55                        -0.75
  Hab1    sfc down  310.7             310.82         310.82                        +0.12

The cause of the Hab2 gap is TESTED: linepyline scales the self-broadened
width without the temperature exponent (gamma_self p_self / 1 atm), the shared
engine scales both widths with (296/T)^n_air. Giving the engine linepyline's
rule moves Hab2 OLR from 264.07 to 265.65, i.e. 1.6 of the 1.9 W/m2 gap. On
Hab1 (400 ppm CO2, little self-broadening) the rule does nothing, as it
should. The Task 6 line check (debug_data/spectral/check_fetched_lines.json)
passes all 21 rows with every line matched and zero differences in
S296, gamma_air, gamma_self, n_air and E'' (the check allows 1e-3 relative in
S296 and 5e-5 to 5e-3 absolute in the others), so the line data contribute
nothing to the residual; what is
left (-0.35 Hab2, -0.75 Hab1 OLR) is engine physics (linepyline's
pseudo-Voigt against the engine's Voigt, SUSPECTED; no pseudo-Voigt profile
exists in the engine and linepyline's kernels are off limits, so not tested).
The residual is below the 1 W/m2 floor of the large-change rule.

Validation (b), isothermal column (T = 255 K everywhere, surface 255 K):
max |F_up(z) - pi B| = 0 at every level; OLR 239.758334 W/m2 against
the integral of pi B over 10-3250 cm-1, 239.758302 (sigma T^4 = 239.763
includes the spectral tails). A grey case gives OLR 216.741433 and surface
down 91.274987 W/m2 from both the code and the closed form.
Per-layer kappa agrees with kappa.kappa_grid on a 1x1 grid exactly (max
|diff| 0.0) for Mars layer 15 and Earth MLS layer 28 (--selftest).

New references (debug_data/spectral/task10/lbl_<case>.npz, NEW recipes'
settings: all isotopologues, Voigt, H2O 25 / others 100 cm-1, planet g, CORK
conversion), and the old-reference counterfactual lbl_<case>_old.npz
(isotopologue 1, every gas cut at 25, linepyline's self-width rule, planet g),
W/m2:

  case        OLR new  sfc new  OLR old  sfc old   columns (columns_<case>.npz)
  Hab1        250.33   317.38   254.11   315.31    Phase 3 D4, p_s 101320 Pa
  Hab2        239.36   224.92   264.64   198.95    Phase 3 D4
  Mars        120.39    16.87   122.59    14.44    Phase 3 D4, g 3.721
  Earth MLS   291.11   344.01   294.08   341.72    SOCRATES mcc mls, CO2 400 ppm, T_s 294
  Titan         2.60     4.01     2.59     4.01    see below
  Titan test  435.65   122.98   437.52   114.42    CORK's test column, see below

Titan columns: CORK's Titan test (tests/test_cork_titan_trappist.py) runs on
climt's default column with Earth constants (no profile is loaded: 290 K
isothermal, Earth p levels, g = 9.81), so it has no physical Titan atmosphere. I made a
physical column for the LBL comparisons ("titan": p_s 146700 Pa, T_s 93.7 K,
T = max(71, 93.7 (p/p_s)^0.106) in the troposphere, 71 K at 100 hPa to 170 K at
1 hPa linear in ln p above) and kept the test's column ("titan_testcol"), with its own LBL reference
lbl_titan_testcol.npz, which section 5 uses to explain the move there.

======================================================================
2. D7 COMPARISONS FOR EVERY REBUILT TABLE
======================================================================

Script: scripts/experiments/spectral/d7_task10.py (Phase 3's accuracy.py
pattern, tables read from directories: OLD = climt/_data/cork/correlated_k/,
NEW = spectral_build/task10/<stem>/<name>.nc). For each table it writes three
comparisons, per band and broadband, of TOA upward and surface downward flux
(W/m2), and of heating (K/day: max |dQ| over all layers, column-mass-weighted
mean |dQ|, max |dQ| over layers with p > 0.1 p_s):
  NEW - OLD        (the rule's "moves");
  OLD - ref_old    LW: OLD against lbl_<case>_old.npz (old line settings on
                   the shared engine); SW: OLD against Phase 3's g32 table
                   (scripts/experiments/socrates_phase3/tables/<p>_sw_g32.nc);
  NEW - ref_new    LW: NEW against lbl_<case>.npz; SW: NEW against the new
                   recipe's g32 table (spectral_build/task10/phase3_tables/
                   <p>_sw_g32.nc; Titan: spectral_build/task10/titan_sw_g32/).
Outputs: debug_data/spectral/task10/d7_rows.csv (every number below and more),
d7_gerr.csv, d7_all.log. The unsuffixed tables are byte-for-byte the g8
tables in both OLD and NEW (identical rows), so they are not repeated.

The SW g32 tables: built by phase3_tables_task10.py (build_tables.py with its
output directories redirected), not by the builder CLI with a temporary
recipe. Reason: one kappa sample yields g2, g8 and g32 at once, and the g2 /
g8 it writes are identical to the CLI's (all 12 shipped-edge tables, every
variable, max |dk| = 0: debug_data/spectral/task10/phase3_check_against.log),
so its g32 is the new recipe's g32. Titan has no Phase 3 entry, so its g32 was
built with the CLI from a temporary recipe copy
(spectral_build/task10/tmp_recipes/titan_sw_g32.toml, ngpt = 32). There is no
OLD Titan g32, so OLD - ref_old is missing for Titan SW.

Broadband, W/m2 (TOA up / surface down) and K/day (max |dQ| below 0.1 p_s):

  table (case)               NEW-OLD                OLD-ref_old            NEW-ref_new
  hab1_lw_g8 (hab1)          -6.23 / +5.22 / 0.07   +6.22 /-21.25 / 0.79   +3.77 /-18.10 / 0.83
  hab1_lw_g2 (hab1)          -8.62 / +8.10 / 0.16   +9.20 /-19.37 / 0.88   +4.36 /-13.34 / 0.90
  hab2_lw_g8 (hab2)         -22.46 /+24.21 / 0.39   +1.92 / -5.86 / 0.51   +4.74 / -7.62 / 0.57
  hab2_lw_g2 (hab2)         -16.97 /+45.10 / 0.92   -1.03 /-34.82 / 0.86   +7.28 /-15.69 / 1.45
  mars_lw_g8 (mars)          -2.01 / +2.20 / 1.49   -0.34 / +0.58 / 1.94   -0.15 / +0.35 / 1.25
  mars_lw_g2 (mars)          -1.72 / +0.12 / 7.30   -3.07 / +4.30 /11.76   -2.59 / +1.99 /13.49
  earth_low_res_lw (MLS)     -3.35 / +2.35 / 0.05   -4.81 / +2.71 / 0.23   -5.19 / +2.76 / 0.23
  titan_lw (titan)           -0.14 / +0.04 / 0.00   +0.21 / -0.03 / 0.00   +0.06 / +0.02 / 0.00
  titan_lw (test column)     -2.72 /+18.73 / 0.57   (no reference: column outside the table, see 5)
  hab1_sw_g8 (hab1)          -0.63 / -1.77 / 0.10   +0.61 / -0.51 / 0.50   +0.58 / -0.41 / 0.47
  hab1_sw_g2 (hab1)          -0.33 / -0.69 / 0.18   +4.55 /+13.10 / 2.98   +4.83 /+14.29 / 2.96
  hab2_sw_g8 (hab2)          -8.71 /-25.18 / 1.15   +0.13 / -1.56 / 0.89   -0.23 / +0.55 / 0.71
  hab2_sw_g2 (hab2)          -1.00 / -1.74 / 5.13   -4.88 /-44.87 / 3.06   +2.47 /-19.31 / 5.33
  mars_sw_g8 (mars)          -0.63 / -1.14 / 7.34   +0.29 / -0.11 / 8.83   +0.42 / +0.93 /10.06
  mars_sw_g2 (mars)          -0.21 / -0.35 / 0.57   +2.74 / +8.81 /11.44   +3.28 /+10.64 /13.86
  titan_sw (titan)           +0.14 / +1.16 / 0.00   (no old g32)           +0.07 / +0.48 / 0.00
  titan_sw (test column)     +0.38 / +1.88 / 0.03   (no old g32)           -

Per-band tables for every table and comparison: section 9 (appendix).

2-vs-8 g-point error (|F(g2) - F(g8)| on the family's test column; the rule's
threshold is max(1 W/m2, OLD's value); W/m2):

  family          case   quantity   OLD g2-g8   NEW g2-g8
  hab1_lw         hab1   TOA up       +2.98       +0.59
                         sfc down     +1.89       +4.76
  hab2_lw         hab2   TOA up       -2.95       +2.54
                         sfc down    -28.96       -8.07
  mars_lw         mars   TOA up       -2.74       -2.44
                         sfc down     +3.72       +1.64
  hab1_sw         hab1   TOA up       +3.95       +4.25
                         sfc down    +13.62      +14.70
  hab2_sw         hab2   TOA up       -5.02       +2.70
                         sfc down    -43.31      -19.86
  mars_sw         mars   TOA up       +2.45       +2.87
                         sfc down     +8.92       +9.71
  earth_low_res_lw, titan_lw, titan_sw: one g-point count only (8, 2, 2);
  threshold 1 W/m2.

What the D7 numbers say, as the identity
    NEW - OLD = (NEW - ref_new) - (OLD - ref_old) + (ref_new - ref_old):
for the g8 tables the k-fit errors of NEW and OLD against their own
references are about the same size (fluxes: within 3.2 W/m2 of each other in
LW, 2.2 in SW), so NEW - OLD in flux is mostly ref_new - ref_old, the change
of the line-by-line truth. The exceptions are heating on Mars (LW and SW),
Titan SW, about half of Hab1 LW, and the g2 tables, whose k-fit errors
change by up to 25 W/m2 (section 5).

======================================================================
3. SOCRATES-EDGED REBUILDS AND compare_bands
======================================================================

Rebuilt with scripts/experiments/socrates_phase3/build_tables.py through
phase3_tables_task10.py (output directories redirected, nothing else
changed) into spectral_build/task10/phase3_tables/: for Hab1, Hab2 and Mars,
LW and SW, _soc_g2, _soc_g8, shipped-edge g2/g8 (and LW g4, SW g32), SW
_soc_g32, LW _soc_g8_nocont (all three planets). The shipped-edge g2/g8 from
this route equal the CLI tables exactly (12/12, all variables).
scripts/experiments/socrates_phase3/tables/ is untouched.

CORK _soc_g8 (NEW recipes) minus SOCRATES, summed over SOCRATES's bands,
W/m2 (TOA up / surface down):

  planet  kind   reference file                 vs reference      vs Task 9 refit
  Hab1    LW     sp_lw_17_trappist1e            -5.66 / +2.68     -2.99 / +4.76
  Hab1    SW     sp_sw_42_trappist1e            -0.65 / -7.22     -0.13 / -5.36
  Hab2    LW     sp_lw_17_dsa_mars             +14.98 /-39.62    +10.05 /-29.80
  Hab2    SW     sp_sw_42_dsa_mars_trappist1    +1.05 / +0.51     (no refit)
  Mars    LW     sp_lw_17_dsa_mars_so2          -0.28 / -1.58     -0.30 / -1.55
  Mars    SW     sp_sw_42_dsa_mars_sun_so2      +0.03 / +0.22     +0.05 / +0.24

Against LBL on the same 17 bands (LW): Hab1 CORK 249.3 / 319.3 against LBL
250.3 / 317.4; Hab2 239.0 / 224.6 against 239.4 / 224.9; Mars 120.3 / 16.9
against 120.4 / 16.9. So on SOCRATES's edges CORK g8 is within 2 W/m2 of its
line-by-line reference everywhere, and what remains against SOCRATES is
SOCRATES-side: Hab2's CO2-CO2 continuum (section 6d), Mars's bottom-level
temperature (Q2), and on Hab1 LW band 7 (-3.1 at TOA, tagged "CORK = LBL")
a SOCRATES 15 um difference that the refit halves (-2.0).
Per-band tables: debug_data/spectral/task10/bands_{reference,refit}/
bands_<planet>[_lw].csv, figures bands_<planet>.png, logs
compare_bands_{reference,refit}.log. The LW csv carries extra columns
dF_*_lbl_{iso1,cut25,old} (LBL variants against SOCRATES) and
dF_*_lbl_nocont (LBL against SOCRATES without its continua).

======================================================================
4. THE THREE OPEN PHASE 3 QUESTIONS (compare_bands on the rebuilt tables)
======================================================================

Setup. scripts/experiments/spectral/compare_bands_task10.py runs Phase 3's
compare_bands.py unchanged except for its directories: CORK = the
SOCRATES-edged _soc_g8 tables rebuilt from the NEW recipes
(phase3_tables_task10.py -> spectral_build/task10/phase3_tables/, the
shipped-edge g2/g8 from the same kappa are identical to the CLI tables,
max |dk| = 0), LBL = the new references above, and SOCRATES either the
reference files Phase 3 used (--soc reference) or the Task 9 refits where
they exist (--soc refit: trappist1e_lw17 for Hab1 LW, mars_lw17 for Hab2 LW
and Mars LW, trappist1e_sw42 for Hab1 SW, mars_sw42 for Mars SW; Hab2 SW has
no refit). Outputs: debug_data/spectral/task10/bands_{reference,refit}/.

Q1. Hab2 LW bands 12-13 (1200-1310, 1310-1420 cm-1). ANSWER: minor CO2
isotopologues. TESTED.
  Surface down LW per band, W/m2:
                                           band 12   band 13
    SOCRATES lines alone (no continuum)      9.88      7.65    (refit 9.84 / 7.64)
    LBL, all isotopologues (new)             9.50      7.36
    LBL, isotopologue 1 only                 0.00      0.00
    CORK _soc_g8 (new)                       9.57      7.44
  The counterfactual is the line list: removing isotopologues 2-n from an
  otherwise identical LBL run takes both bands from 9.5 / 7.4 to zero, and
  with them LBL matches SOCRATES's lines to 0.4 / 0.3 W/m2. The bands hold
  the CO2 nu1 region (about 1260-1400 cm-1), infrared-inactive in the
  symmetric 12C16O2 and active in the asymmetric isotopologues (16O12C18O,
  16O12C17O); in 1 bar of CO2 these weak bands are opaque near the surface.
  Which isotopologue carries most of it is SUSPECTED, not split. (Task 9
  reported "suspected not isotopologues"; this counterfactual supersedes it.)
  What
  CORK still lacks in bands 12-13 against full SOCRATES (-4.2 / -3.7 W/m2) is
  SOCRATES's CO2-CO2 continuum, see "Hab2 CO2-CO2 continuum" in section 6.

Q2. Mars LW band 7 (570-750 cm-1). ANSWER: the remaining surface gap is
SOCRATES's bottom-level temperature, not spectroscopy. TESTED.
  Surface down in band 7, W/m2: LBL new 15.70, CORK _soc_g8 15.95,
  SOCRATES 17.22 (refit 17.16). Line data first: the new line list (all
  isotopologues, 100 cm-1 CO2 cut-off) moves LBL - SOCRATES from -3.65
  (old-reference settings) to -1.52, 58 % of the gap, as Phase 3 found
  (53 %). The rest is not in the lines: climt's SOCRATES wrapper builds level
  temperatures with get_interface_values, which puts the bottom level at
  T_s = 220 K over a lowest layer at 212 K; SOCRATES's source varies across
  the lowest layer up to 220 K at the ground, while CORK and LBL hold the
  layer isothermal at 212 K. At the 15 um band centre the lowest layer is
  opaque, so the surface sees that 8 K. Counterfactual
  (soc_level_temperature_cf.py): SOCRATES with the bottom level set to the
  lowest layer's T and nothing else changed. CORK - SOCRATES in band 7 goes
  from -1.27 to +0.44 W/m2 (refit: -1.21 to +0.50), and the column total
  from -1.58 to +0.16 W/m2; TOA hardly moves (-0.47 to -0.45). The chi factor
  is not it either (TESTED: LBL with the Perrin-Hartmann chi lowers band-7
  surface down by only 0.40 W/m2 and raises TOA by 0.24, lbl_mars_chi.npz). So
  band 7 is closed: CORK agrees with LBL to 0.3 W/m2, and the CORK-SOCRATES
  difference is a convention of the two solvers' lowest-layer source.

Q3. Mars top layer (~1 Pa). ANSWER (LW): CORK's 8-point g quadrature does
not resolve the CO2 line centres that make the top layer thick. TESTED.
  Band-7 heating in the top layer (1-1.24 Pa), K/day:
    LBL on climt's interfaces, dnu 0.1 / 0.01 / 0.002 cm-1   -41.3 / -39.3 / -38.3
    SOCRATES (reference / refit)                              -40.9 / -40.5
    CORK _soc_g8                                              -9.8
    CORK same kappa, ngpt 16 / 32                             -58.1 / -48.2
  First, the reference: LBL converges with wavenumber step (0.1 -> 0.002
  changes it by 3 K/day), so 0.1 cm-1 sampling is not what CORK misses, and
  SOCRATES agrees with LBL; Phase 3's "CORK misses -41 K/day" is CORK's
  error, not SOCRATES's. The top layer is thick only at the centres of the
  strongest 15 um lines, a fraction of the band far below the last
  Gauss-Legendre weight of the 8-point rule (0.051, node at g = 0.98), so
  the highest g-point's k stands for lines the layer sees as thin and the
  layer emits too little. Counterfactual (top_layer_gpoints.py): the same
  kappa sample and writer at ngpt 16 and 32; the top-layer cooling jumps to
  -58 and -48 K/day (Gauss nodes move into the tail; the sequence is not
  monotone but brackets LBL), while CORK g8 spreads the missing cooling over
  the layers below (-10.4 to -10.9 K/day at 1.4-2.6 Pa against LBL's
  -9.8 to -5.1). The flux at stake is small (the layer holds 0.06 kg/m2),
  which is why the fluxes agree. The old Phase 3 table had the same defect
  (old _soc_g8 top layer -2.0 K/day; CORK - SOCRATES +40.4, Phase 3's "-41").
  ANSWER (SW): the same mechanism. TESTED.
  Top-layer SW heating, K/day:
                          all bands   band 38 (1818-2564)  band 34 (3448-3774)  band 29 (4545-5155)
    CORK g8                  12.8         6.1                  6.1                  0.4
    CORK g16                 93.1        37.4                 51.2                  2.6
    CORK g32                107.2        31.6                 41.1                 18.1
    SOCRATES (reference)    128.3        34.2                 50.3                 31.9
    LBL direct beam                      31.6 (dnu 0.002) / 38.1 (dnu 0.1)
  (LBL: top_layer_resolution.py sw, scaled to band 38's TOA flux in
  SOCRATES's solar spectrum, 2.41 W/m2: CORK's sun.npz puts 15.1 W/m2 there,
  see section 6g.) The 4.3 um and 2.7 um CO2 band centres make the top layer
  thick; the 8-point rule has no node there, g16/g32 have, and in band 38
  g32 matches both SOCRATES and LBL to 3 K/day. Band 29 is not converged at
  g32. Wavenumber sampling here does matter more than in LW (0.1 cm-1
  overestimates by 20 %), but in the opposite direction to CORK's gap. Phase
  3 quoted about +50 K/day for the SW gap; summed over bands it is 115 K/day
  now (NEW _soc_g8) and 125 (OLD), the largest single band being band 34
  (44 K/day). The fluxes at stake are again tiny.

======================================================================
5. CLASSIFICATION UNDER THE LARGE-CHANGE RULE
======================================================================

Rule (plan): large if, on any test column, NEW - OLD broadband TOA up or
surface down moves by more than max(1 W/m2, the table's 2-vs-8 g error), or
heating moves by more than 0.1 K/day below 0.1 p_s. The 2-vs-8 error is OLD's
|F(g2) - F(g8)| for that flux on that column (section 2). Script:
scripts/experiments/spectral/classify_task10.py -> classification.csv.

LW causes split by the identity NEW - OLD = (NEW - LBL_new) - (OLD - LBL_old)
+ (LBL_new - LBL_old), and the LBL change by counterfactual LBL runs that
differ from the new reference in one setting:
  cut-off = LBL_new - LBL(non-H2O gases cut at 25)
  iso     = LBL_new - LBL(isotopologue 1 only)
  width   = LBL(iso 1, cut 25, engine widths) - LBL_old (linepyline's self width)
  rest    = interaction (LBL change minus the three)
  k-fit   = the first two terms together.
SW causes: the line-list change by the direct-beam counterfactual
(sw_direct_beam.py: same lines, cut-off, continuum and CIA as the recipe,
direct beam only, mu0 = cos 45 deg), and the g32 tables for the k-fit part.

Broadband LW attribution, W/m2 (TOA up / surface down):

  table        NEW-OLD          LBL change      cut-off        iso             width          k-fit
  hab2_lw_g8   -22.46/+24.21   -25.28/+25.97   -7.02/+4.29   -15.89/+20.91   -1.58/+0.31   +2.82/-1.76
  hab1_lw_g8    -6.23/ +5.22    -3.78/ +2.07   -1.19/+0.47    -2.40/ +1.50   -0.00/+0.01   -2.45/+3.15
  mars_lw_g8    -2.01/ +2.20    -2.20/ +2.43   -0.36/+0.60    -1.11/ +1.12   -0.66/+0.60   +0.19/-0.22
  earth_low_res -3.35/ +2.35    -2.97/ +2.29   -1.13/+0.48    -1.65/ +1.71   -0.00/+0.00   -0.38/+0.05
  titan_lw      -0.14/ +0.04    +0.01/ +0.00    0.00/ 0.00    +0.01/ +0.00    0.00/ 0.00   -0.15/+0.04
  titan_lw testcol -2.72/+18.73 -1.86/ +8.56   -0.02/+0.10    -1.79/ +8.24   -0.00/+0.00   -0.86/+10.17
Heating below 0.1 p_s, LBL change alone (K/day): Hab2 0.32 (iso 0.24,
cut-off 0.10), Mars 0.40 (each part about 0.38; they overlap in the same
layers), Hab1 0.04, Earth 0.05, Titan 0.00.

SW attribution, direct beam, W/m2 reaching the surface (new minus variant;
negative = the new lines absorb more):
  case    new - old     iso     cut-off   rest   | table NEW-OLD sfc (g8)   ref change implied
  hab2    -24.31      -19.18    -3.51    -1.62   | -25.18                    -27.29
  hab1     -1.74       -1.69    -0.02    -0.03   |  -1.77                     -1.87
  mars     -2.19       -1.70    -0.07    -0.42   |  -1.14                     -2.18
  titan    -0.22       -0.19    -0.02    -0.01   |  +1.16                     (no old g32)
("ref change implied" = NEW-OLD - (NEW-ref_new) + (OLD-ref_old), the move of
the g32 reference; it matches the direct beam to 0.0-3 W/m2, so the direct
beam is a fair counterfactual for the SW line-list change.)

Classification (21 rebuilt tables; unsuffixed = g8 in both OLD and NEW):

  table                     large?  trips on                      main cause
  trappist1e_hab2_lw_g8     LARGE   TOA -22.5 > 2.95              lines: minor CO2 isotopologues, CO2 cut-off 100
  trappist1e_hab2_lw        LARGE   (= g8)
  trappist1e_hab2_lw_g2     LARGE   TOA -17.0, sfc +45.1 > 29.0   lines (as g8) + g2 k-fit change (+19 sfc)
  trappist1e_hab2_sw_g8     LARGE   TOA -8.7 > 5.0, dQ 1.15       lines: minor CO2 isotopologues (-19 of -24)
  trappist1e_hab2_sw        LARGE   (= g8)
  trappist1e_hab2_sw_g2     LARGE   dQ 5.13                        lines and g2 k-fit (they cancel in flux)
  trappist1e_hab1_lw_g8     LARGE   TOA -6.2 > 2.98, sfc +5.2 > 1.89  lines (iso, cut-off) and k-fit, half each
  trappist1e_hab1_lw        LARGE   (= g8)
  trappist1e_hab1_lw_g2     LARGE   TOA -8.6, sfc +8.1, dQ 0.16   as g8, larger k-fit change
  trappist1e_hab1_sw_g8     small   -0.6 / -1.8 / 0.096 K/day     (heating 0.004 K/day under the limit)
  trappist1e_hab1_sw        small   (= g8)
  trappist1e_hab1_sw_g2     LARGE   dQ 0.185                       lines (isotopologues, +1.7 W/m2 absorbed)
  mars_lw_g8                LARGE   dQ 1.49 (fluxes under 2.7/3.7) k-fit heating change; lines 0.4 K/day
  mars_lw                   LARGE   (= g8)
  mars_lw_g2                LARGE   dQ 7.30                        k-fit (g2 errors 12-13 K/day either way)
  mars_sw_g8                LARGE   dQ 7.34 (fluxes small)         k-fit heating change; lines 1-2.5 K/day
  mars_sw                   LARGE   (= g8)
  mars_sw_g2                LARGE   dQ 0.57                        k-fit / lines (fluxes -0.2 / -0.3)
  earth_low_res_lw          LARGE   TOA -3.35, sfc +2.35 > 1      lines: isotopologues, CO2 cut-off 100
  titan_lw                  LARGE   only on the CORK test column   column outside the table (290 K vs 70-200 K)
                                    (Titan column: -0.14/+0.04/0.00, small)
  titan_sw                  LARGE   sfc +1.16 > 1 (Titan column)   old table's Lorentz profile (SUPPORTED)

One paragraph per family:

Hab2 LW (1 bar CO2). The line-by-line truth moved, the fit did not. LBL OLR
falls 25 W/m2 and surface down rises 26 W/m2. Isotopologues carry 16 / 21 of
it (TESTED, iso counterfactual): the minor-isotopologue CO2 bands are opaque
in 1 bar of CO2, most visibly in 1200-1420 cm-1 (Q1: -12.5 / +16.9) and
860-1110 cm-1 (-2.2 / +3.0); the CO2 cut-off at 100 instead of 25 cm-1 carries -7 / +4
(TESTED); the T-scaled self width -1.6 / +0.3 (TESTED). The k-fit error moves
by +2.8 / -1.8 only. g2 additionally changes its own k-fit error by +19 W/m2
at the surface (OLD g2 was 35 W/m2 low, NEW g2 16 low).

Hab2 SW. Surface stellar flux falls 25 W/m2 and absorption rises 28 W/m2:
the direct-beam counterfactual puts 19 W/m2 on minor CO2 isotopologues and
3.5 on the cut-off (TESTED); the g8 k-fit error changes by only 2.1 (OLD g8
-1.6, NEW g8 +0.6 against their g32). g2: OLD g2 was 45 W/m2 low at the surface, NEW g2
19 low; the line change and the g2 error change cancel in flux (-1.7) but not
in heating (5.1 K/day).

Hab1 LW (N2, 400 ppm CO2, moist). LBL change -3.8 / +2.1 W/m2: isotopologues
-2.4 / +1.5 (CO2 isotopologue bands at 570-750 cm-1, -1.1 at TOA, and
1150-1420 cm-1, -0.8 / +1.2, HDO or minor CO2, not separated by gas),
cut-off -1.2 / +0.5 (TESTED). The k-fit error falls by 2.5 / 3.2 W/m2 (OLD +6.2 /
-21.3, NEW +3.8 / -18.1 against LBL), why is SUSPECTED only: the new
spectrum's structure within the wide 500-1250 cm-1 band. Both tables remain
18-21 W/m2 low at the surface, which is the 4-band layout (section 6a).
Heating hardly moves (0.07 K/day).

Hab1 SW. g8 and unsuffixed are SMALL: fluxes -0.6 / -1.8 against thresholds
3.9 / 13.6, heating 0.096 K/day against 0.1. The 1.7 W/m2 of extra absorption
is the minor isotopologues (TESTED, direct beam: 1.69 of 1.74 W/m2). g2 is LARGE on heating
(0.185 K/day) for the same reason.

Mars LW. Fluxes move by -2.0 / +2.2, under the g2-g8 thresholds 2.7 / 3.7,
from the line list (iso -1.1 / +1.1, cut-off, width, TESTED). The table is
LARGE on heating: 1.49 K/day below 0.1 p_s, but the LBL truth moves only
0.40 K/day there; the rest is the g8 fit redistributing heating between layers
(OLD's max error 1.94, NEW's 1.25 K/day). For a column whose heating rates
are 5-20 K/day, 0.1 K/day is a tight limit. Phase 3's Mars references used
g = 9.81 (section 6b), so the old D7 numbers for Mars are not comparable
with these.

Mars SW. Fluxes are small (-0.6 / -1.1), heating LARGE: 5.5-7.3 K/day at
65-100 Pa. TESTED by comparing like with like: the two g32 tables (same
quadrature, old against new lines) differ by +1.0 to +2.5 K/day at 65-550 Pa (the
new lines absorb 2.2 W/m2 more, 1.7 of it minor isotopologues, direct
beam), while each g8 table departs from its g32 by up to 10 K/day (NEW g8
21.8 K/day at 99 Pa against g32 11.7; OLD g8 16.3 against 10.1). The move is
the shipped g8 SW table's k-fit error changing shape, not the line list. Both
g8 tables are poor for Mars SW heating; that, and the top-layer value (Q3),
is worth Joy's attention before the shipped default is kept at g8.

Earth LW (earth_low_res_lw on MLS). LARGE: -3.35 / +2.35 W/m2 against a
1 W/m2 threshold. Lines carry -2.97 / +2.29 (TESTED): isotopologues -1.65 /
+1.71 (at 1080-1400 cm-1, 500-630 cm-1 and 1800-3250 cm-1; H2O and CO2 not
separated by gas), CO2 cut-off 100 -1.13 / +0.48 (700-800 and 500-630 cm-1);
the k-fit error is unchanged (-0.38 / +0.05). The M_mix change at X_H2O = 1
(ledger) plays no part on this column, as an identity: MLS reaches X_H2O =
0.018, and CORK interpolates between the 10^-2 and 10^-1.5 nodes only, so the
X = 1 node is never read; at those two nodes M_mix differs from M_dry by 0.4 %
and 1.2 %, which bounds the M_mix effect to that fraction of the H2O line
opacity of the lowest layers (SUPPORTED by the bound, not run: a table
rebuild takes 50 min). So the ledger's expectation holds for the CO2 cut-off
(it trips the rule with the isotopologues) but not for M_mix.

Titan LW. On the physical Titan column nothing moves (-0.14 / +0.04 W/m2,
0.00 K/day): SMALL there. It is LARGE only on CORK's test column
(tests/test_cork_titan_trappist.py), which is climt's default Earth column
(290 K isothermal, g = 9.81, no Titan profile loaded): +18.7 W/m2 surface
down. That column is outside the table's T grid (70-200 K), so CORK reads the
200 K edge, including its Planck fractions: CORK puts 230 W/m2 of OLR in
10-500 cm-1 where LBL has 118, and 4 W/m2 of surface down in 1250-2500 where
LBL has 44, in both OLD and NEW. On that column LBL moves -1.9 / +8.6 W/m2,
all of it isotopologues (-1.8 / +8.2, TESTED; nearly all in 500-1250 cm-1,
where CH3D's 1156 cm-1 band is the SUSPECTED carrier; cut-off +0.1, width 0),
and the k-fit part is +10.2 at the surface: the 200 K edge k moves more than
the 290 K truth (high g-point of 500-1250 cm-1 at 200 K, 158 kPa: x14). I classify it LARGE
by the letter of the rule, with the note that the move is a property of an
out-of-range column, not of Titan.

Titan SW. LARGE on the Titan column, just: +1.16 W/m2 at the surface (threshold
1). The line list pushes the other way (direct beam -0.22 W/m2, TESTED), so
the move is not the lines. SUPPORTED cause: the old table was built with
linepyline's Lorentz profile (recipe comment: was line_shape = "lorentz"),
with no Doppler core. At low pressure the Lorentz peak grows as 1/p while the
Voigt peak stops at the Doppler value; the old table's high-g k does exactly
that (band 3250-8000 cm-1 at 84 K: 0.013 / 0.19 / 2.5 m2/kg at 158 kPa /
7.4 kPa / 349 Pa, NEW 0.0085 / 0.0024 / 0.0003), so OLD absorbed starlight
far too high in the atmosphere. The same holds for Titan LW at low p (band
2500-3250 cm-1, 349 Pa: OLD 37 against NEW 0.005), which does not show in LW
flux because Titan emits almost nothing there. Not TESTED, because the shared
engine has no Lorentz profile.

======================================================================
6. FINDINGS OUTSIDE THE BRIEF (for Joy)
======================================================================

a. The shipped 4-band TRAPPIST LW layouts carry most of CORK's error, not the
   line data (TESTED). Hab1 shipped-edge g8 against LBL: surface down -18.1
   W/m2 (new) / -21.3 (old), almost all in the 500-1250 cm-1 band (-14.0 /
   -14.8). From the same kappa sample and writer, on SOCRATES's 17 edges,
   CORK g8 gives 319.3 against LBL 317.4 (+1.9) and OLR 249.3 against 250.3.
   Hab2: shipped edges +4.7 / -7.6 (TOA / surface) against LBL, 17 edges
   -0.3 / -0.3. Only the band edges differ between the two, so the error is
   the correlated-k assumption across a band that mixes the 10 um window
   (continuum-dominated near the surface) with the 15 um CO2 and H2O
   rotation lines; the planck_fraction per g-point does not repair it.
   Phase 3 already saw it for Hab1 (296.3 against 310.7 after the log-k
   fix). A change of shipped edges is a decision for Joy, not part of Task 10.

b. Phase 3's line-by-line references used g = 9.81 on every planet
   (code-confirmed: lbl_reference.py calls lpl.rtm(...) without
   surface_gravity, and linepyline defaults to 9.81). On Mars that g is 2.6
   times Mars's, so the column held 2.6 times too little mass: LBL with g 9.81
   gives OLR 124.54 / surface 11.96 against 122.59 / 14.44 with g 3.721 (old
   settings otherwise). Phase 3's Mars D7 numbers (mean |dQ| 5.18 / 2.73 /
   0.89 K/day for g2/g4/g8) were measured against that column (SUPPORTED:
   the code path; the npz files are gone, so not re-measured). The TRAPPIST
   columns have g = 9.12 against 9.81, a smaller version of the same thing
   (Hab1 LBL 254.1 / 315.3 here against 257.3 / 310.7 in Phase 3).

c. CORK converts specific humidity to X_H2O with a fixed 28.97 g/mol
   (climt/_components/cork/common.py, MOLAR_MASS_DRY_AIR) on every planet.
   On Mars (M_dry = 43.34 in mars.toml) X_H2O is 1.5x too low (Titan's tables
   have no H2O axis, so it does not matter there). This is an
   Earth constant inside a component (AGENTS.md: "Nothing is Earth's by
   default inside a component"). The new LBL references use CORK's
   conversion on purpose so that the comparisons test the tables, not the
   conversion. Not fixed here (not Task 10's scope); worth an issue.

d. Hab2 CO2-CO2 continuum. The Hab2 recipe has no CO2-CO2 CIA. SOCRATES's
   Hab2 file (sp_lw_17_dsa_mars) has it in bands 1 and 11-14, and it is
   tagged "continuum" by compare_bands with f_continuum 0.93-1.00: CORK
   _soc_g8 - SOCRATES surface down -19.0, -1.0, -4.2, -3.7, -5.5 W/m2 in
   bands 1, 11, 12, 13, 14 (about -33 W/m2 in all), and LBL matches
   SOCRATES-without-continuum in those bands to 0.4 W/m2. In a 1 bar CO2
   column this is the largest remaining CORK-SOCRATES difference. Adding
   CO2-CO2 CIA to the Hab2 recipe is a recipe decision for Joy.

e. Titan's CORK test (tests/test_cork_titan_trappist.py) is a smoke test on
   climt's default column with Earth constants (no profile loaded; 290 K
   isothermal, g = 9.81), outside the Titan tables' 70-200 K grid; see
   sections 1 and 5.

f. Old LBL reference npz files are lost (section 1).

g. CORK's solar spectrum (climt/_data/cork/stellar_spectra/sun.npz, "approximate
   Lean & DeLand 2012", 26 points) is coarse: in 1818-2564 cm-1 it gives
   15.1 W/m2 of direct beam at the top of the Mars column where SOCRATES's
   solar file gives 2.41 (same mu0 and distance). The shipped SW tables start
   at 3250 cm-1, so that band is not in them, but the same 26 points weight
   the g-points inside the shipped bands (Mars, Titan). Worth a finer
   spectrum (SUPPORTED: the one number above; within-band effect not measured).

h. The old Titan tables used a Lorentz profile (section 5): their k at low
   pressure is 10^2-10^4 times the Voigt value. Rebuilding fixes it.

======================================================================
7. WHAT I COULD NOT DO, DEVIATIONS, CONCERNS
======================================================================

- Validation (a) against the old npz files was impossible: they are gone
  (section 1). I validated against the numbers recorded in the plan and spec.
- The old-reference counterfactual (lbl_<case>_old.npz) is the shared
  engine with old settings, not linepyline itself (its kernels are off
  limits). It differs from linepyline by the validation residual (-0.35 /
  -0.75 W/m2 OLR on Hab2 / Hab1), so "OLD - ref_old" carries that much
  engine difference besides OLD's k-fit error.
- SW has no line-by-line reference with scattering. The SW D7 reference is
  the g32 table of each recipe (it shares the correlated-k assumption), and
  the SW line-list attribution uses the direct beam only (no Rayleigh, no
  surface reflection); the two agree to 0.0-3 W/m2 (section 5).
- g32 SW tables come from phase3_tables_task10.py, not the CLI with a
  temporary recipe (deviation, justified in section 2); Titan's g32 is from
  the CLI with a temporary recipe as asked.
- Not run: SOCRATES-edged SW nocont tables for Mars and Hab1 (the
  SW "continuum" counterfactual of compare_bands therefore keeps CORK's
  continuum for those two; 76-100 min of kappa sampling each, and no open
  question depends on it). Hab2 SW has no Task 9 refit, so its "refit" run
  repeats the reference.
- Not run: a pseudo-Voigt or Lorentz engine run (the engine has only Voigt),
  so the linepyline residual and the Titan Lorentz cause are not TESTED.
- Not run: an Earth table rebuild without the M_mix change (50 min); the
  M_mix point rests on the stencil identity and a bound (section 5).
- The large-change rule's 0.1 K/day heating limit trips on Mars for any
  re-fit (Mars heating rates are 5-130 K/day); Joy may want a relative limit
  there. I applied the rule as written.
- Concerns for Step 4 (Joy's decision), not acted on: the shipped 4-band
  TRAPPIST LW layouts (6a), the missing CO2-CO2 continuum on Hab2 (6d),
  CORK's 28.97 g/mol on every planet (6c), g8 top-layer heating on Mars
  LW/SW (Q3), the coarse sun.npz (6g).
- Nothing under scripts/spectral/ was edited and no shipped table was
  replaced. The Step 1 chain finished with 21/21 exit 0 at 14:13.

======================================================================
8. COMMANDS (all from the worktree, env PYTHONPATH=$PWD:$PWD/fortran
   conda run -n climt-dev; SOCRATES_SRC=/Users/joymonteiro/github/other_libs/socrates_2511;
   1 thread + taskpolicy -c background while the chain ran, 6 after)
======================================================================

python scripts/experiments/spectral/task10_columns.py            # columns_<case>.npz
python scripts/experiments/spectral/lbl_column.py --selftest --case mars --recipe mars_lw_g8 --layer 15
python scripts/experiments/spectral/lbl_column.py --sanity
python scripts/experiments/spectral/lbl_column.py --case trappist1e_hab2 --recipe trappist1e_hab2_lw_g8 \
    --iso1 --cutoff CO2=25 H2O=25 --g 9.81 --h2o-conversion linepyline [--self-width linepyline] --tag oldsettings[_lplwidth]
python scripts/experiments/spectral/lbl_column.py --case <case> --recipe <recipe>        # new references
python scripts/experiments/spectral/lbl_column.py --case <case> --recipe <recipe> \
    [--iso1] [--cutoff GAS=25 ...] [--self-width linepyline] --tag {iso1,cut25,iso1_cut25,old}
python scripts/experiments/spectral/lbl_column.py --case mars --recipe mars_lw_g8 --profile CO2=co2_perrin_hartmann_1989 --tag chi
python scripts/experiments/spectral/lbl_column.py --case mars --recipe mars_lw_g8 --interfaces climt --tag climtint
python scripts/experiments/spectral/phase3_tables_task10.py --planet <p> --kind {lw,sw} [--variant {soc_g32,nocont}]
python scripts/experiments/spectral/phase3_tables_task10.py --check-against spectral_build/task10
python -m scripts.spectral build spectral_build/task10/tmp_recipes/titan_sw_g32.toml --out spectral_build/task10/titan_sw_g32
python scripts/experiments/spectral/d7_task10.py                  # d7_rows.csv, d7_gerr.csv
python scripts/experiments/spectral/classify_task10.py debug_data/spectral/task10/d7_rows.csv
python scripts/experiments/spectral/compare_bands_task10.py --soc {reference,refit}
python scripts/experiments/spectral/soc_level_temperature_cf.py --planet mars --soc {reference,refit}
python scripts/experiments/spectral/top_layer_resolution.py lw --case mars --recipe mars_lw_g8 --nu 500 850 --dnu 0.1 0.01 0.002
python scripts/experiments/spectral/top_layer_resolution.py sw --case mars --recipe mars_sw_g8 --nu 1818.18 2564.10 --dnu 0.1 0.01 0.002
python scripts/experiments/spectral/top_layer_gpoints.py --planet mars --kind {lw,sw}
python scripts/experiments/spectral/sw_direct_beam.py --case <case> --recipe <recipe> \
    [--iso1] [--cutoff CO2=25|CH4=25] [--self-width linepyline] --tag {iso1,cut25,old}

Outputs: debug_data/spectral/task10/ (lbl_*.npz, columns_*.npz, d7_*.csv,
classification.csv, bands_{reference,refit}/, swdb_*.json, top_layer_*.npz,
logs); spectral_build/task10/phase3_tables/ (SOCRATES-edged and g32 tables,
kappa caches, gpoints/). Committed: the scripts and classification.csv,
d7_rows.csv, d7_gerr.csv (git add -f).

======================================================================
9. APPENDIX: D7 PER-BAND TABLES (d7_rows.csv; dF = a - b in W/m2, dQ in K/day)
======================================================================

trappist1e_hab1_lw on trappist1e_hab1 (LW; ref = LBL); W/m2, K/day
  table trappist1e_hab1_lw_g2
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |    -8.62     8.10 |     9.20   -19.37 |     4.36   -13.34
        1     10-500    |    -0.71     0.00 |    -5.86     0.31 |    -6.36     0.31
        2    500-1250   |    -3.57     1.21 |     8.12   -10.69 |     7.07   -10.71
        3   1250-2500   |    -4.33     6.88 |     7.03    -9.18 |     3.72    -3.09
        4   2500-3250   |    -0.01     0.01 |    -0.08     0.18 |    -0.07     0.15
         NEW-OLD: max|dQ|   0.16, mean  0.07, max below 0.1ps  0.16
     OLD-ref_old: max|dQ|   0.88, mean  0.38, max below 0.1ps  0.88
     NEW-ref_new: max|dQ|   0.89, mean  0.35, max below 0.1ps  0.89
  table trappist1e_hab1_lw_g8
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |    -6.23     5.22 |     6.22   -21.25 |     3.77   -18.10
        1     10-500    |    -0.61     0.00 |    -6.58     0.29 |    -6.98     0.29
        2    500-1250   |    -2.36     2.10 |     8.35   -14.81 |     8.51   -13.95
        3   1250-2500   |    -3.24     3.09 |     4.52    -6.86 |     2.29    -4.56
        4   2500-3250   |    -0.02     0.03 |    -0.07     0.13 |    -0.06     0.12
         NEW-OLD: max|dQ|   0.13, mean  0.03, max below 0.1ps  0.07
     OLD-ref_old: max|dQ|   0.79, mean  0.27, max below 0.1ps  0.79
     NEW-ref_new: max|dQ|   0.83, mean  0.28, max below 0.1ps  0.83
  table trappist1e_hab1_lw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |    -6.23     5.22 |     6.22   -21.25 |     3.77   -18.10
        1     10-500    |    -0.61     0.00 |    -6.58     0.29 |    -6.98     0.29
        2    500-1250   |    -2.36     2.10 |     8.35   -14.81 |     8.51   -13.95
        3   1250-2500   |    -3.24     3.09 |     4.52    -6.86 |     2.29    -4.56
        4   2500-3250   |    -0.02     0.03 |    -0.07     0.13 |    -0.06     0.12
         NEW-OLD: max|dQ|   0.13, mean  0.03, max below 0.1ps  0.07
     OLD-ref_old: max|dQ|   0.79, mean  0.27, max below 0.1ps  0.79
     NEW-ref_new: max|dQ|   0.83, mean  0.28, max below 0.1ps  0.83

trappist1e_hab2_lw on trappist1e_hab2 (LW; ref = LBL); W/m2, K/day
  table trappist1e_hab2_lw_g2
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |   -16.97    45.10 |    -1.03   -34.82 |     7.28   -15.69
        1     10-500    |    -0.00     0.02 |     0.88    -3.99 |     1.06    -5.10
        2    500-1250   |   -14.40    44.81 |    14.27   -49.22 |    14.08   -15.46
        3   1250-2500   |    -2.46     0.18 |   -16.20    18.39 |    -7.93     4.92
        4   2500-3250   |    -0.10     0.09 |     0.02    -0.00 |     0.08    -0.05
         NEW-OLD: max|dQ|   2.51, mean  0.40, max below 0.1ps  0.91
     OLD-ref_old: max|dQ|   1.48, mean  0.43, max below 0.1ps  0.86
     NEW-ref_new: max|dQ|   2.06, mean  0.42, max below 0.1ps  1.45
  table trappist1e_hab2_lw_g8
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |   -22.46    24.21 |     1.92    -5.86 |     4.74    -7.62
        1     10-500    |    -0.12     0.87 |     0.65    -1.90 |     0.72    -2.17
        2    500-1250   |   -14.05    16.01 |    13.65   -20.30 |    13.81   -15.33
        3   1250-2500   |    -8.21     7.26 |   -12.38    16.32 |    -9.85     9.92
        4   2500-3250   |    -0.08     0.07 |    -0.00     0.02 |     0.07    -0.05
         NEW-OLD: max|dQ|   1.52, mean  0.11, max below 0.1ps  0.39
     OLD-ref_old: max|dQ|   0.51, mean  0.08, max below 0.1ps  0.51
     NEW-ref_new: max|dQ|   0.57, mean  0.07, max below 0.1ps  0.57
  table trappist1e_hab2_lw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |   -22.46    24.21 |     1.92    -5.86 |     4.74    -7.62
        1     10-500    |    -0.12     0.87 |     0.65    -1.90 |     0.72    -2.17
        2    500-1250   |   -14.05    16.01 |    13.65   -20.30 |    13.81   -15.33
        3   1250-2500   |    -8.21     7.26 |   -12.38    16.32 |    -9.85     9.92
        4   2500-3250   |    -0.08     0.07 |    -0.00     0.02 |     0.07    -0.05
         NEW-OLD: max|dQ|   1.52, mean  0.11, max below 0.1ps  0.39
     OLD-ref_old: max|dQ|   0.51, mean  0.08, max below 0.1ps  0.51
     NEW-ref_new: max|dQ|   0.57, mean  0.07, max below 0.1ps  0.57

mars_lw on mars (LW; ref = LBL); W/m2, K/day
  table mars_lw_g2
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |    -1.72     0.12 |    -3.07     4.30 |    -2.59     1.99
        1     10-500    |    -0.00     0.01 |     0.19    -0.43 |     0.19    -0.45
        2    500-800    |    -1.71     0.11 |    -3.37     4.86 |    -2.95     2.63
        3    800-1800   |    -0.00     0.01 |     0.08    -0.12 |     0.14    -0.17
        4   1800-3250   |    -0.01     0.00 |     0.03    -0.01 |     0.03    -0.01
         NEW-OLD: max|dQ|   7.30, mean  3.03, max below 0.1ps  7.30
     OLD-ref_old: max|dQ|  11.76, mean  5.39, max below 0.1ps 11.76
     NEW-ref_new: max|dQ|  13.49, mean  5.63, max below 0.1ps 13.49
  table mars_lw_g8
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |    -2.01     2.20 |    -0.33     0.58 |    -0.15     0.35
        1     10-500    |    -0.00     0.02 |     0.09    -0.04 |     0.09    -0.05
        2    500-800    |    -1.92     2.09 |    -0.49     0.69 |    -0.29     0.44
        3    800-1800   |    -0.06     0.08 |     0.06    -0.08 |     0.06    -0.06
        4   1800-3250   |    -0.03     0.02 |     0.01     0.00 |    -0.01     0.02
         NEW-OLD: max|dQ|   4.86, mean  0.89, max below 0.1ps  1.49
     OLD-ref_old: max|dQ|   3.73, mean  0.86, max below 0.1ps  1.94
     NEW-ref_new: max|dQ|   4.70, mean  0.60, max below 0.1ps  1.25
  table mars_lw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |    -2.01     2.20 |    -0.33     0.58 |    -0.15     0.35
        1     10-500    |    -0.00     0.02 |     0.09    -0.04 |     0.09    -0.05
        2    500-800    |    -1.92     2.09 |    -0.49     0.69 |    -0.29     0.44
        3    800-1800   |    -0.06     0.08 |     0.06    -0.08 |     0.06    -0.06
        4   1800-3250   |    -0.03     0.02 |     0.01     0.00 |    -0.01     0.02
         NEW-OLD: max|dQ|   4.86, mean  0.89, max below 0.1ps  1.49
     OLD-ref_old: max|dQ|   3.73, mean  0.86, max below 0.1ps  1.94
     NEW-ref_new: max|dQ|   4.70, mean  0.60, max below 0.1ps  1.25

earth_low_res_lw on earth_mls (LW; ref = LBL); W/m2, K/day
  table earth_low_res_lw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |    -3.35     2.35 |    -4.81     2.71 |    -5.19     2.76
        1     10-250    |    -0.02     0.00 |     0.35     0.22 |     0.34     0.22
        2    250-350    |    -0.06     0.00 |    -0.17     0.18 |    -0.19     0.18
        3    350-500    |    -0.13     0.00 |    -1.30     0.20 |    -1.32     0.20
        4    500-630    |    -0.96     0.01 |    -1.22     0.03 |    -1.25     0.03
        5    630-700    |     0.24     0.00 |    -0.05    -0.05 |    -0.08    -0.05
        6    700-800    |    -0.94     0.37 |    -1.10     0.58 |    -1.29     0.60
        7    800-980    |    -0.02     0.08 |    -0.52     0.29 |    -0.53     0.33
        8    980-1080   |    -0.01     0.04 |    -0.21     0.15 |    -0.21     0.16
        9   1080-1180   |    -0.06     0.28 |    -0.21     0.17 |    -0.22     0.22
       10   1180-1250   |    -0.18     0.65 |    -0.19     0.22 |    -0.17     0.19
       11   1250-1400   |    -0.46     0.20 |    -1.20     0.97 |    -1.13     0.72
       12   1400-1600   |    -0.05     0.00 |    -0.31    -0.03 |    -0.30    -0.03
       13   1600-1800   |    -0.02     0.00 |    -0.03     0.04 |    -0.03     0.04
       14   1800-3250   |    -0.66     0.71 |     1.33    -0.25 |     1.19    -0.03
         NEW-OLD: max|dQ|   0.93, mean  0.03, max below 0.1ps  0.05
     OLD-ref_old: max|dQ|   0.72, mean  0.11, max below 0.1ps  0.23
     NEW-ref_new: max|dQ|   0.78, mean  0.12, max below 0.1ps  0.23

titan_lw on titan (LW; ref = LBL); W/m2, K/day
  table titan_lw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |    -0.14     0.04 |     0.21    -0.03 |     0.06     0.02
        1     10-500    |    -0.04    -0.00 |     0.16    -0.03 |     0.12    -0.03
        2    500-1250   |    -0.08     0.04 |     0.05     0.01 |    -0.04     0.05
        3   1250-2500   |    -0.02     0.00 |    -0.00    -0.00 |    -0.02    -0.00
        4   2500-3250   |    -0.00     0.00 |     0.00    -0.00 |     0.00     0.00
         NEW-OLD: max|dQ|   0.02, mean  0.00, max below 0.1ps  0.00
     OLD-ref_old: max|dQ|   0.00, mean  0.00, max below 0.1ps  0.00
     NEW-ref_new: max|dQ|   0.00, mean  0.00, max below 0.1ps  0.00

titan_lw on titan_testcol (LW; ref = LBL); W/m2, K/day
  table titan_lw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total     10-3250   |    -2.72    18.73 |      nan      nan |      nan      nan
        1     10-500    |     0.91    -6.28 |      nan      nan |      nan      nan
        2    500-1250   |    -3.60    24.78 |      nan      nan |      nan      nan
        3   1250-2500   |    -0.03     0.23 |      nan      nan |      nan      nan
        4   2500-3250   |    -0.00     0.00 |      nan      nan |      nan      nan
         NEW-OLD: max|dQ|  24.68, mean  0.61, max below 0.1ps  0.57
     OLD-ref_old: max|dQ|    nan, mean   nan, max below 0.1ps   nan
     NEW-ref_new: max|dQ|    nan, mean   nan, max below 0.1ps   nan

trappist1e_hab1_sw on trappist1e_hab1 (SW; ref = g32 table); W/m2, K/day
  table trappist1e_hab1_sw_g2
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |    -0.33    -0.69 |     4.55    13.10 |     4.83    14.29
        1   3250-8000   |    -0.24    -0.40 |     6.41     7.45 |     6.72     8.68
        2   8000-14000  |    -0.10    -0.29 |    -1.93     5.52 |    -1.95     5.47
        3  14000-30000  |    -0.00    -0.00 |     0.06     0.13 |     0.07     0.13
         NEW-OLD: max|dQ|   0.18, mean  0.06, max below 0.1ps  0.18, d(abs atm)   0.85
     OLD-ref_old: max|dQ|   2.98, mean  1.24, max below 0.1ps  2.98, d(abs atm) -14.38
     NEW-ref_new: max|dQ|   2.96, mean  1.24, max below 0.1ps  2.96, d(abs atm) -15.55
  table trappist1e_hab1_sw_g8
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |    -0.63    -1.77 |     0.61    -0.51 |     0.58    -0.41
        1   3250-8000   |    -0.57    -1.57 |     0.57    -0.62 |     0.54    -0.55
        2   8000-14000  |    -0.06    -0.20 |     0.01     0.06 |     0.02     0.09
        3  14000-30000  |    -0.00    -0.00 |     0.02     0.05 |     0.02     0.05
         NEW-OLD: max|dQ|   0.14, mean  0.03, max below 0.1ps  0.10, d(abs atm)   1.96
     OLD-ref_old: max|dQ|   1.03, mean  0.16, max below 0.1ps  0.50, d(abs atm)  -0.22
     NEW-ref_new: max|dQ|   1.09, mean  0.16, max below 0.1ps  0.47, d(abs atm)  -0.28
  table trappist1e_hab1_sw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |    -0.63    -1.77 |     0.61    -0.51 |     0.58    -0.41
        1   3250-8000   |    -0.57    -1.57 |     0.57    -0.62 |     0.54    -0.55
        2   8000-14000  |    -0.06    -0.20 |     0.01     0.06 |     0.02     0.09
        3  14000-30000  |    -0.00    -0.00 |     0.02     0.05 |     0.02     0.05
         NEW-OLD: max|dQ|   0.14, mean  0.03, max below 0.1ps  0.10, d(abs atm)   1.96
     OLD-ref_old: max|dQ|   1.03, mean  0.16, max below 0.1ps  0.50, d(abs atm)  -0.22
     NEW-ref_new: max|dQ|   1.09, mean  0.16, max below 0.1ps  0.47, d(abs atm)  -0.28

trappist1e_hab2_sw on trappist1e_hab2 (SW; ref = g32 table); W/m2, K/day
  table trappist1e_hab2_sw_g2
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |    -1.00    -1.74 |    -4.88   -44.87 |     2.47   -19.31
        1   3250-8000   |    -0.94    -1.64 |    -7.15   -51.33 |     0.00   -26.35
        2   8000-14000  |    -0.06    -0.10 |     2.26     6.47 |     2.47     7.04
        3  14000-30000  |     0.00     0.00 |     0.00     0.00 |     0.00     0.00
         NEW-OLD: max|dQ|   5.20, mean  1.60, max below 0.1ps  5.13, d(abs atm)   2.30
     OLD-ref_old: max|dQ|  24.87, mean  1.53, max below 0.1ps  3.06, d(abs atm)  38.53
     NEW-ref_new: max|dQ|  31.65, mean  1.78, max below 0.1ps  5.33, d(abs atm)  12.01
  table trappist1e_hab2_sw_g8
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |    -8.71   -25.18 |     0.13    -1.56 |    -0.23     0.55
        1   3250-8000   |    -8.60   -24.69 |     0.53    -0.05 |     0.02     1.89
        2   8000-14000  |    -0.12    -0.49 |    -0.39    -1.51 |    -0.24    -1.34
        3  14000-30000  |    -0.00    -0.00 |     0.00     0.00 |     0.00     0.00
         NEW-OLD: max|dQ|   5.56, mean  0.53, max below 0.1ps  1.15, d(abs atm)  27.60
     OLD-ref_old: max|dQ|   9.22, mean  0.41, max below 0.1ps  0.89, d(abs atm)   1.03
     NEW-ref_new: max|dQ|   5.74, mean  0.32, max below 0.1ps  0.71, d(abs atm)  -0.19
  table trappist1e_hab2_sw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |    -8.71   -25.18 |     0.13    -1.56 |    -0.23     0.55
        1   3250-8000   |    -8.60   -24.69 |     0.53    -0.05 |     0.02     1.89
        2   8000-14000  |    -0.12    -0.49 |    -0.39    -1.51 |    -0.24    -1.34
        3  14000-30000  |    -0.00    -0.00 |     0.00     0.00 |     0.00     0.00
         NEW-OLD: max|dQ|   5.56, mean  0.53, max below 0.1ps  1.15, d(abs atm)  27.60
     OLD-ref_old: max|dQ|   9.22, mean  0.41, max below 0.1ps  0.89, d(abs atm)   1.03
     NEW-ref_new: max|dQ|   5.74, mean  0.32, max below 0.1ps  0.71, d(abs atm)  -0.19

mars_sw on mars (SW; ref = g32 table); W/m2, K/day
  table mars_sw_g2
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |    -0.21    -0.35 |     2.74     8.81 |     3.28    10.64
        1   3250-8000   |    -0.21    -0.35 |     2.70     8.74 |     3.24    10.56
        2   8000-14000  |    -0.00    -0.00 |     0.04     0.07 |     0.04     0.08
        3  14000-30000  |     0.00    -0.00 |     0.00     0.00 |     0.00     0.00
         NEW-OLD: max|dQ|   0.57, mean  0.34, max below 0.1ps  0.57, d(abs atm)   0.47
     OLD-ref_old: max|dQ|  32.31, mean  6.71, max below 0.1ps 11.44, d(abs atm)  -9.35
     NEW-ref_new: max|dQ| 117.78, mean  8.09, max below 0.1ps 13.86, d(abs atm) -11.27
  table mars_sw_g8
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |    -0.63    -1.14 |     0.29    -0.11 |     0.42     0.93
        1   3250-8000   |    -0.62    -1.14 |     0.25    -0.17 |     0.38     0.86
        2   8000-14000  |    -0.00    -0.00 |     0.04     0.07 |     0.04     0.07
        3  14000-30000  |    -0.00    -0.00 |     0.00     0.00 |     0.00     0.00
         NEW-OLD: max|dQ|   7.34, mean  2.30, max below 0.1ps  7.34, d(abs atm)   1.48
     OLD-ref_old: max|dQ|  31.27, mean  3.98, max below 0.1ps  8.83, d(abs atm)  -0.21
     NEW-ref_new: max|dQ| 116.21, mean  4.25, max below 0.1ps 10.06, d(abs atm)  -1.12
  table mars_sw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |    -0.63    -1.14 |     0.29    -0.11 |     0.42     0.93
        1   3250-8000   |    -0.62    -1.14 |     0.25    -0.17 |     0.38     0.86
        2   8000-14000  |    -0.00    -0.00 |     0.04     0.07 |     0.04     0.07
        3  14000-30000  |    -0.00    -0.00 |     0.00     0.00 |     0.00     0.00
         NEW-OLD: max|dQ|   7.34, mean  2.30, max below 0.1ps  7.34, d(abs atm)   1.48
     OLD-ref_old: max|dQ|  31.27, mean  3.98, max below 0.1ps  8.83, d(abs atm)  -0.21
     NEW-ref_new: max|dQ| 116.21, mean  4.25, max below 0.1ps 10.06, d(abs atm)  -1.12

titan_sw on titan (SW; ref = g32 table); W/m2, K/day
  table titan_sw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |     0.14     1.16 |      nan      nan |     0.07     0.48
        1   3250-8000   |     0.13     1.16 |      nan      nan |    -0.03     0.27
        2   8000-14000  |     0.00    -0.00 |      nan      nan |     0.10     0.22
        3  14000-30000  |     0.00     0.00 |      nan      nan |     0.00     0.00
         NEW-OLD: max|dQ|   0.73, mean  0.01, max below 0.1ps  0.00, d(abs atm)  -1.00
     OLD-ref_old: max|dQ|    nan, mean   nan, max below 0.1ps   nan, d(abs atm)    nan
     NEW-ref_new: max|dQ|   0.04, mean  0.00, max below 0.1ps  0.00, d(abs atm)  -0.43

titan_sw on titan_testcol (SW; ref = g32 table); W/m2, K/day
  table titan_sw
     band     nu (cm-1) |           NEW-OLD |       OLD-ref_old |       NEW-ref_new
                        |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc |   dF_TOA   dF_sfc
    total   3250-30000  |     0.38     1.88 |      nan      nan |      nan      nan
        1   3250-8000   |     0.38     1.79 |      nan      nan |      nan      nan
        2   8000-14000  |     0.00     0.08 |      nan      nan |      nan      nan
        3  14000-30000  |     0.00     0.00 |      nan      nan |      nan      nan
         NEW-OLD: max|dQ|   7.98, mean  0.07, max below 0.1ps  0.03, d(abs atm)  -1.79
     OLD-ref_old: max|dQ|    nan, mean   nan, max below 0.1ps   nan, d(abs atm)    nan
     NEW-ref_new: max|dQ|    nan, mean   nan, max below 0.1ps   nan, d(abs atm)    nan


```
