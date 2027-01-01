# Experiments section: what we tried on the way to climt 1.0

Design, 30 December 2026. Branch `docs/experiments-posts`. Paths are relative to the repository
root unless they say otherwise.

## Intent

The Experiments section of the docs was meant to record what we tried, what worked and what did
not. It holds one post, on the CORK longwave table. The work that went into 1.0.0 is full of
measured dead ends, and they now sit in plans, commit messages and `HISTORY-1.0-details.rst`,
where no reader will find them.

Joy, 30 December: the section should cover "not just radiation, but also the surface and other
components".

**Readers.** Someone who builds or changes a column or climate model, with climt or without it:
a student starting on a component, a developer choosing a scheme, a user asking why climt does
something in an unusual way.

## Goals

1. Six new posts, two each on the surface, the atmosphere and the radiation.
2. One page of short entries, for lessons that need only a paragraph.
3. The existing post rewritten, in Joy's voice, around what 1.0 has taught us since.
4. An index page that says what the section is, and links to the stories the user guide already
   tells.

## Non-goals

- The Earth AMIP clouds and the damping of the model top. Much of the run data is deleted, the
  frozen cloud setting (0.0655 g/kg) had not been run when it was frozen, and the paper may use it.
- The order of gases in the SOCRATES spectral files. It concerns Giri's files: ask Giri first.
- The ocean ladder and the three-planet runs, which are still to be made.
- New pages for stories the user guide already tells.
- The Modelling Tour's stale numbers.

## Anti-goals

- **A changelog in prose.** A post that lists changes has failed. Each one argues a single idea.
- **Posts that need upkeep.** The existing post had to be rerun several times because the code it
  is hashed against kept changing. No new post may break the docs build when a component changes.
- **A tidy story.** If a fix came from a wrong guess, or a cause was never tested, the post says so.
- **Blame.** Name the scheme, the setting or the test, not the person or the tool that wrote it.

## Constraints

- Every number comes from a source named in this document, or from a run listed under "Runs". No
  number from memory.
- `AGENTS.md`: experiment scripts go in `scripts/experiments/`; vertical profiles have a log-pressure
  axis; column experiments use the real components on a 1 × 1 grid.
- Nothing from a private repository (climt-research, climt-paper-tasks) is quoted or linked.
- No task codes. Describe runs and issues in words, with an issue number as a link.
- Work goes to `develop` through pull requests. Tests run on CI, not locally.

## Approaches

| | What it is | For | Against |
|---|---|---|---|
| A | Every story a full post like the existing one, with figures rebuilt whenever the code changes | Always matches the code | Constant upkeep; most of the failed code no longer exists to be rerun |
| B | One running log of short entries | Quick to write | Shows results without the reasoning, which is the useful part |
| **C** | **Six full posts as dated records, and one page of short entries** | Room for the argument where it is worth it; no upkeep | Numbers can drift from later versions, so each post must name its version |

Joy picked C on 30 December.

## What every new post looks like

- **Folder** `docs/experiments/YYYY-MM-DD-slug/index.qmd`, dated the day it is written, with
  `title`, `description`, `date`, `author`, `categories`, `bibliography` and `toc` as in the
  existing post. Categories: one of `surface`, `atmosphere`, `radiation`, and the component names.
- **Length:** 900 to 1500 words. None may be longer than the rewritten post, about 1900.
- **First lines:** a note with the climt version, the date, and "a dated record: the numbers are not
  updated when the code changes".
- **Opening:** the idea, in two or three sentences a reader could repeat. Then the baseline: what
  should have happened, and why.
- **Body, in this order:** the symptom; what we tried and why it was reasonable; what each attempt
  measured; what settled it.
- **Equations:** few, each beside the number that tests it. Say what every symbol is in words.
- **Voice:** Joy's, as in the 2018 paper on sympl and climt and the docs of that year. "We" throughout.
  Whole sentences joined by their logic (however, thus, since, in this way), the reason before the
  detail, a plain question now and then, and an open "we think" where something was not tested. No
  slogans, no bold openings to paragraphs, no callout boxes, few dashes. British spelling. The
  rewritten post is the sample to follow.
- **Status of each claim:** tested, true by construction, fitted, or a guess.
- **End:** one check the reader can apply to their own model, then links to the component's page,
  the pull request and the scripts.
- **Figures:** one to three, committed in `_artifacts/`, with their data as small `.npz` or `.csv`
  files. One script per post in `scripts/experiments/` draws them from those files. `sources.yml`
  lists each with its command and `manual: true`, which `scripts/build_experiments.py` already
  skips unless asked.

## The existing post

Joy, 30 December: "rewrite the current one as well using my voice and our new explanatory principles".
The first draft is on this branch: `docs/experiments/2026-06-05-cork-co2-bands/`. The address and the
date stay; `date-modified` and a line at the top say that it was rewritten.

**What changed in the argument.** The old post blamed the last 11.5 W m⁻² on a limit of the
correlated-k method. A test made for the rewrite shows that this was wrong. The June table is still in
git. Leaving every number in it as it is, and changing only how k is interpolated between its entries:

| Interpolation of the June table | Error in outgoing longwave, moist column (W m⁻²) |
|---|---|
| As in June | 11.5 (the log of June says +11.5) |
| ln k along water vapour | 7.5 |
| ln k along temperature and pressure as well | 1.3 |

So the idea of the post is now: a table can go wrong inside a band and between its entries, and the
second mattered nearly as much as the first (about 26 against 28 W m⁻², on one fixed column).

**What was dropped**, because it is wrong or beside the point: "the line data is fine", the "answer
key", the remark that a fixed column overstates the error, the tropopause diagnostic, and the speed
comparison, which the performance appendix already has.

**What goes with it.**

- `scripts/experiments/cork_table_ladder.py` makes the two new figures and their data (40 s).
- The companion notebook is rewritten to match and run again. It is linked, not embedded.
- In `sources.yml`, the equilibrium runs and all new artifacts are `manual: true`.
  `build_experiments.py --check` now passes.
- Still to do, once this design is approved: remove `continue-on-error: true` from that step in
  `.github/workflows/docs.yml`. It was there only until the release.

## The six posts

### 1. Who owns the surface flux? (surface)

**Idea.** Heat crossing the surface is one number that two components need. Whoever computes it
must be able to see how it changes within the step, and the other must take exactly that number.

**Baseline.** A skin stepped with the flux at its old temperature. An error δ in the skin
temperature becomes −(∂F/∂T_s)(Δz/k) δ one step later, where F is the upward flux, Δz the thickness
of the top layer and k its conductivity. It grows once that factor exceeds 1 in size.

| Attempt | Why it was reasonable | What happened |
|---|---|---|
| Explicit skin | The column below was already implicit | A Greenland cell failed on day 58 of an AMIP run. ∂F/∂T_s ≈ 56 W m⁻² K⁻¹ in a 24 m/s wind and Δz/k = 0.05/2.2 give −1.27 per step; −1.18 to −1.3 was observed. |
| The boundary layer computes the flux, the surface returns a correction | One place for the flux, following published implicit coupling | The boundary layer had to know the soil's wetness. Before any soil had stepped it assumed a wet surface, and evaporated 0.0096 kg m⁻² into a bone-dry column in its first step (6.7 W m⁻² of latent heat). |
| The surface owns the flux; the air reports its response R | Nothing about the surface leaves the surface | First version: the air temperature it used already held the response to the last flux, so the response was counted twice and the exchange cut by 1/(1 + gR), with gR about 0.06 to 0.2. |
| The same, with the air's own increment removed | It takes out exactly what was counted twice | With and without R the dry TRAPPIST-1e column settles at 277.7752 K, equal to 2×10⁻⁹ K |

**State carefully.** The first coupled design made the column 2.75 K warmer (280.53 against
277.78 K). The review found the added vapour a very likely cause, since the same vapour raises the
downward longwave at the surface from 57.0 to 71.6 W m⁻² when spread through the column. That was
inferred, not tested. Two notes use "bulk" for different runs (277.775 K in the first design's
notes, 282.266 K in the present user guide): check which is meant before quoting either.

**Figures.** (a) Skin temperature in one land-ice column, explicit against implicit [run 1].
(b) Three small diagrams of who passes what to whom.

**The reader's check.** Run to a fixed point with and without the implicit term. A time scheme may
change the way there, never the end.

**Sources.** Commits 98eeaf742, 2e7f2b479, 32d1c0c77; `docs/user-guide/surface_coupling.qmd`; the
decision in `docs/superpowers/plans/2026-12-22-implicit-coupling-surface-owns-flux.md`. The figures
for the first step (6.7 W m⁻², 0.0096 kg m⁻², 57.0 and 71.6 W m⁻²) are from a review note that is not
in git; this document is their record. The user guide page explains the algorithm: link to it, don't
repeat it.

### 2. Convection that would not fire (atmosphere)

**Idea.** What a boundary layer mixes decides whether convection above it can start. Mixing
temperature pulls the layer towards isothermal, which is stable. Mixing dry static energy,
c_p T + g z, pulls it towards the dry adiabat, which is neutral.

**Baseline.** In a moist column in equilibrium, deep convection should do the raining and hold the
air near a moist adiabat.

**Symptom.** Emanuel's scheme gave 0.03 of 2.65 mm/day of rain. The lapse rate between 792 and
500 hPa was 9.48 K/km, close to the dry column's 9.75, although the parcel had about 1700 J/kg of
energy available higher up. The scheme looks only at cloud base, where the parcel arrived 0.27 K
colder than the air on average.

| Attempt | What happened |
|---|---|
| More sunlight, 265 instead of 240 W m⁻² | The column without a convection scheme ran away: 314 K after 1000 days and still rising |
| Remove the grid-scale condensation | Convection fires, but the air at 792 hPa reaches 157% relative humidity |
| Mix dry static energy | Convection does all 2.84 mm/day; 8.82 K/km; from about 700 to 250 hPa within 0.3 K/km of the moist adiabat |

**Second half: the timestep.** The scheme's damping grows with the step but its forcing does not.
Convective rain, mm/day, in a column cooled by 4.5 K/day:

| step | as published | implicit closure |
|---|---|---|
| 5 min | 14.26 | 14.24 |
| 30 min | 11.39 | 13.58 |
| 60 min | 4.76 | 13.30 |

The implicit closure is opt-in and costs 1.7 times as much per call.

**Figures.** (a) The two equilibrium profiles against the moist adiabat, before and after. Both are
in git: `docs/modelling-tour/_data/rce_moist_equilibrium.npz` at 28a4ae74d (285.99 K at the surface)
and at d5adb4674 (279.79 K). No run needed. (b) Rain against timestep, from the table above.

**State carefully.** These columns used the condensation scheme and longwave table of September
2026. The numbers in today's tour differ.

**The reader's check.** Look at the parcel's buoyancy at cloud base, not at the energy available
aloft.

**Sources.** `docs/superpowers/HANDOFF-page12-make-emanuel-fire.md`; commits fe6d20d9a and d5adb4674;
pull request 255.

### 3. Right for the wrong reason (radiation)

**Idea.** The Earth longwave table agreed with line-by-line because two errors of about 4 W m⁻²
cancelled. Correcting one of them made the table look worse.

**Follows the rewritten post,** which explains why a straight line between entries makes the table too
opaque. This post does not explain it again. Its subject is the other error, in the line data, and what
happened when it was corrected first. It can therefore be the shortest of the six.

**Baseline.** The same fit evaluated at each layer's exact state, with no interpolation. It misses
line-by-line by only +0.06 W m⁻² of outgoing longwave, so the fit is good and the error enters
between the entries.

| Suspect | Test | Effect on outgoing longwave (W m⁻²) |
|---|---|---|
| Too few g-points | 64 instead of 8 | at most 0.15 |
| The separated water continuum | Coupled per g-point | +1.0, the wrong sign |
| The CO₂ axis | Exact in CO₂ | −0.03 |
| **Linear k in pressure and temperature** | **ln k at the same nodes** | **error from −5.15 to +0.13** |

**The twist.** The table with the corrected line list was worse (−5.1) than the old one (−0.1).
Read with ln k, the old table is 5.6 too transparent. So the rule cannot be switched for every
table: each file says how it is to be read.

**What stayed.** With the corrected table the moist column is still 0.6 K warmer than RRTMG, and
6 to 7 K warmer in the upper troposphere, where the old table had shared RRTMG's extra cooling.
Line-by-line itself is uncertain by about 2 W m⁻².

**Which table is which.** The tests used a 17-band table. The one that ships as `earth_low_res_lw`
has 14 bands × 3 g-points and came from the same work. Say so.

**Figures.** (a) The two errors and their sum, for the old and the new line data. (b) The three
equilibrium profiles, from the `rce_moist_*_500d.npz` files in `debug_data/spectral/kfit/`.

**The reader's check.** Fix one error at a time and expect the total to get worse. When a table
agrees with its reference, ask whether each band does too.

**Sources.** `debug_data/spectral/kfit/report.md` and `report_small.md`,
`debug_data/spectral/task10/earth_rce_check.md`; pull requests 243 and 250.

### 4. Sea ice that kept collapsing into one thickness (surface)

**Idea.** When a model carries area and volume separately, it matters how much volume goes with each
piece of area that moves. The obvious answer undoes the motion.

**Baseline.** Spreading alone, with a known exact solution, should open 0.0643 of the area.

**Three failures.**

1. **The mechanics removes ice.** The published thickness equation has a term k₁ that destroys about
   6 mm of ice a day wherever there is ice. Melting it would take about 22 W m⁻², and nothing pays.
   This follows from the equation itself. climt sets k₁ = 0. That k₁ stands for all thinning, summer
   melt and export included, is our guess.
2. **Diffusion that did nothing.** Area moving into the next thickness bin carried its old bin's mean
   thickness, which lies outside the new bin, so the bookkeeping sent it straight back. After 4000
   steps, 99% of the area was in one bin.
3. **A test no scheme could pass.** It asked for the steady state at a time when the exact solution is
   itself still 0.108 away. The test was changed, not its threshold.

| Volume carried across an edge | Error, 26 bins | Error, 52 bins | Area opened |
|---|---|---|---|
| The old bin's mean thickness | 0.097 | 0.082 | 0.0026 |
| The diffusion's own volume flux | 0.0016 | 0.0004 | 0.0640 |

**Figure.** The distribution after spreading: exact, and with each rule [run 2].

**The reader's check.** Count how often a safety net acts. One that acts at every step is doing the
physics.

**Sources.** `docs/user-guide/sea_ice_itd.qmd`; the entries of 18 December in the decision log of
`docs/superpowers/plans/2026-12-15-sea-ice-thickness-distribution.md`;
`scripts/experiments/sea_ice_itd_transport_gate.py`; commits f368e4c2b (the old rule) and ebcd1e3a7
(the new one). The derivations are in the user guide: link to them.

### 5. Two errors only a long column run showed (atmosphere)

**Idea.** Neither error made a short run fail. One was a small steady source of heat, the other a swing
that appeared on day 32, after a 20-day trial had passed, and then grew by about 1.4 per step. A long run
of one column is cheap and catches both.

**Ice that never melted.** A column at rest must gain no energy at its top. This one sat at
−9.63 W m⁻² with its surface no longer changing. The new condensation scheme released the heat of
fusion where ice formed and never took it back. Dividing by the latent heat of fusion gives
2.5 mm/day of ice, 80% of the column's 3.13 mm/day of rain, which fits a column that condenses mostly
below freezing. Melting the ice on the way down gives −0.22 W m⁻². Melting it after condensing,
instead of before, left the air at 100.1% relative humidity.

*Worth telling:* the error was first written up as a feature and fixed in place by a test, because the
surface temperature it gave (287.3 K) looked like Earth's. The corrected column is at 282.35 K.

**Extrapolating an implicit step.** The TRAPPIST-1e column (15-minute step) reached −2.25 g/kg of water
vapour on day 32. An implicit boundary layer closes a fraction a of the gap between two levels each
step, with 0 < a < 1 whatever the timestep, so on its own it is always stable. Written as a tendency
and handed to Adams–Bashforth, that change is extrapolated instead of taken. A gap that alternates in
sign then grows when:

| Order | Unstable when | Seen in the column |
|---|---|---|
| 1 | never | 90 days clean |
| 2 | never, but undamped at a = 1 | 90 days, tendencies still jumping |
| 3 | a > 6/11 ≈ 0.55, growing by up to 1.79 per step | failed on day 32, growing by about 1.4 |

Growth of 1.4 corresponds to a ≈ 0.78. The three outcomes were measured on 20 December. The formula was
worked out for this document and checked numerically, but a has not been measured in the column. The
post calls it an explanation that fits, unless run 3 measures it.

The same wrapper is right inside the GFS core, which steps the physics with order 1.

**Figures.** (a) Humidity in the two lowest levels over the last nine steps, from a file saved on
20 December; copy it into `_artifacts/` first, because it is not in git
(`debug_data/aquaplanet/debug/trappist1e_dt15_negq.pkl` in the main checkout). (b) Growth per step
against a, for the three orders.

**The reader's check.** Run one column for a year before running a globe, and look at its energy
balance at the top when the surface has stopped changing.

**Sources.** `docs/superpowers/plans/2026-12-20-huang-condensation-everywhere-review.md`; commits
34568bc11, 46003653 and fdaecf21d; the log of
`docs/superpowers/plans/2026-12-19-three-planet-aquaplanet.md`.

### 6. Several gases in one band (radiation)

**Idea.** A band's few g-points hold one ordering of its absorption lines. A second gas has its own
ordering, and how the two are combined matters more than how well either is fitted. A rule that gives
the right total today can still give the wrong response when a gas is doubled.

**Baseline.** Line-by-line, with ozone, methane and nitrous oxide added to water and CO₂.

| Rule for adding the three gases, longwave | Error in outgoing longwave (W m⁻²), two columns |
|---|---|
| Same g-point for both gases | +3.8 / +2.9 |
| Average over each g-interval | −14.0 / −12.4 |
| Ordered by the added gas | −47.7 / −31.7 |
| Random overlap, sorted again and averaged onto the g-points | +0.8 / +0.05 |

**Then it failed.** The same rule in the shortwave doubled the response to doubled CO₂, though
present-day absorption was right. Extra sunlight absorbed between 3250 and 7700 cm⁻¹, on the first
column:

| | W m⁻² |
|---|---|
| Line by line | 1.18 |
| Random overlap, 32 g-points | 0.90 |
| Random overlap, 6 g-points | 2.37 |
| Water and CO₂ sorted together, 6 g-points | 0.86 |

Our first guess, a band that is too wide, was wrong: 32 g-points in the same band remove the error.
The cause is averaging back onto few g-points. The fix gives CO₂ its own axis in the table, with new
g-points in each band. Over the whole spectrum the built table then gains 1.26 W m⁻² against 1.40 line by
line; before, it gained 2.43 against 1.37 (the two references were computed separately: use each with its
own row).

**And once more, for methane.** Doubled methane added up to 0.23 W m⁻² too much at the ground. More
g-points did not help (0.40 with 3, 0.42 with 8, 0.20 line by line). Moving one band edge from 1250 to
1210 cm⁻¹ did. Two of three columns got slightly worse at the top; the post says so.

**Figures.** (a) The four rules, from `debug_data/spectral/kfit/overlap_rules.json` (rules a, b, c) and
`overlap_rules_rebin.json` (the last). (b) The response to doubled CO₂, from the table above.

**The reader's check.** Test a table with every gas doubled, not only at present-day amounts.

**Sources.** `docs/superpowers/plans/2026-12-23-earth-cork-tables-gases-clouds.md`;
`debug_data/spectral/kfit/report_gases.md`; pull requests 246, 248 and 250.

## The page of short entries

`docs/experiments/YYYY-MM-DD-short-entries/index.qmd`, "Smaller things that went wrong". Each entry has
at most 150 words: what we saw, why, what we changed, how to spot it.

| Entry | Numbers | Source |
|---|---|---|
| The slab ocean's Ekman heating counted itself | It reported its total under the name of its own input, so it was added at every step: 15, 4717, 9418 W m⁻². It also had no return flow, and overstated the cooling by upwelling about 30 times. | `HISTORY-1.0-details.rst` |
| Clouds that absorbed too much sunlight | One average albedo for a band that is clear in one part and absorbing in another: 43 W m⁻² too much for a cloud of 60 g m⁻²; 1 with an average that allows for thickness | Pull request 244 |
| Thick ice in calm air | Emitted longwave is held between radiation calls. Under 1 m of ice and 0.3 m of snow the skin blows up within 3 hours; steady from 1.5 m/s of wind | `docs/user-guide/sea_land_ice.qmd` |
| A gradient that took 12 minutes to compile | Loops over levels unrolled into 180,701 operations: 751 s. Written as array operations: 5,152 and 2.5 s | `tests/test_emanuel_jax_budget.py`, `HISTORY-1.0-details.rst` |

`docs/user-guide/cork_clouds.qmd` still describes the old average and quotes −38.7 W m⁻² for the global
shortwave cloud effect (−40.2 with the new one). The second entry links there, so correct the passages on
thin and thick averages in the same pull request. Change nothing else on that page.

## The index page

`docs/experiments/index.qmd` now promises studies that are "reproducible end to end". Replace that with
two or three sentences: what we tried, what worked and what did not; dated records, each naming its
climt version. Turn on the listing's categories, so a reader can pick surface, atmosphere or radiation.
Below the listing, link the stories the user guide already tells: finding why a model blows up (Titan),
rain on Earth and Titan, the stable boundary layer on a night side, and the two-layer ocean.

## Runs

Three, each a few minutes at most on one core, so none needs the simulation queue. Approving this
document approves them. Anything longer comes back to Joy first.

1. **Land-ice skin.** One land-ice column in strong wind, `LandIceSurface` with `implicit_fluxes`
   `False` and `True`, a few days.
2. **Sea-ice spreading.** The exact-solution test with the old and the new volume rule. The figure
   script holds its own copy of the old rule, labelled as such.
3. **Optional: the fraction a.** The TRAPPIST-1e column to day 32 with the old stepping, saving the
   boundary layer's change per step. If it cannot be reproduced on 1.0.0 within an hour's work, leave it
   out and keep the wording above.

## Checks before a post is merged

- Every number is listed in the pull request with its source.
- `quarto render docs/experiments` succeeds, and the page has been looked at in a browser.
- `python scripts/build_experiments.py --check` passes.
- Links to scripts, commits and pull requests resolve.
- CI is green.

## Order of work

One pull request to `develop` for each line. Joy reads each post before it is merged.

1. The rewritten post, the index page, and the surface-flux post.
2. Convection that would not fire.
3. Right for the wrong reason.
4. Sea ice.
5. Two errors only a long column run showed.
6. Several gases in one band.
7. The page of short entries.

## Left to the builder

Final titles and slugs, figure styling, the exact wind and length of run 1, how the diagrams are drawn,
and which attempts go in the text and which in a table.

## Calls made while writing this, for Joy to check

- Post 3 now follows the rewritten post and is only about the two errors that cancelled.
- Post 6 stays separate: it is about overlap.
- Post 5 pairs two unrelated errors, because the lesson is the same.
- It also says that an error was first written up as a feature. That is the most useful part of the
  story, and nobody is named.
- The author line is "Joy Monteiro", as on the existing post.
- The page on CORK clouds is corrected as part of this work.

## Open question for Joy

**When does the rewritten post reach the public site?** The site's root is built from `master`; merging
to `develop` updates only the preview under `/dev/`. `AGENTS.md` says that `master` takes releases and
nothing else, so by that rule the old post stays public until the next release. I suggest keeping to the
rule. If that is too long to leave a wrong conclusion up, the choice is an early 1.0.1 or an exception.
