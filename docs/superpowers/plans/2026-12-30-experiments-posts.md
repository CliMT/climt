# Experiments posts: implementation plan

> For agentic workers: use superpowers:executing-plans (or superpowers:subagent-driven-development) and work task by task. On the word to start, copy this file to `docs/superpowers/plans/2026-12-30-experiments-posts.md`.

**Goal:** publish the rewritten CORK post, six new posts and a page of short entries in the Experiments section.

**Architecture:** one folder per post with its own small data files and figures, one script per post, one pull request to `develop` per task. Nothing is rebuilt when climt changes.

**Tech stack:** Quarto, matplotlib, `climt-dev` environment, `scripts/build_experiments.py`.

**Spec:** `docs/superpowers/specs/2026-12-30-experiments-posts-design.md`. It holds every number, source and "state carefully" note. Each task below means "as in the spec's section of that name".

## Constraints for every task

- 900–1500 words, Joy's voice, with the rewritten post as the sample. British spelling, no callout boxes.
- Every number comes from the spec, its named source, or one of the three approved runs.
- Nothing from private repositories, no task codes, nobody named or blamed.
- Vertical profiles have a log-pressure axis. Column runs use real components on a 1 × 1 grid.
- Tests run on CI. Joy reads each post before it is merged.
- The public site changes at the next release, as `AGENTS.md` requires. Until then the posts are on `/dev/`.

## What is most likely to go wrong

- A component changes and turns the docs build red: the test in task 1 requires `manual: true`.
- A figure, script or page link is broken: the same test checks that each one exists.
- A figure can't be redrawn from a fresh clone: figures read only `_artifacts/`, never `debug_data/`.
- A plotted value differs from the text: each script asserts the spec's numbers before it draws.
- A reader arrives from a search: each post defines its terms and names its climt version.

## Steps shared by tasks 2 to 7

- [ ] Branch `docs/post-<slug>` from `origin/develop`, after task 1 is merged.
- [ ] Write the script with `--figure NAME --out PATH` (and `--compute` if there is a run), like `cork_table_ladder.py`.
- [ ] Copy or compute the data into `_artifacts/`, draw the figures, and list them in `sources.yml` as `manual: true`.
- [ ] Check each number against its source, then write `docs/experiments/<date>-<slug>/index.qmd`.
- [ ] Run `pytest tests/test_experiment_posts.py`, `build_experiments.py --check` and `quarto render docs/experiments`. All must pass.
- [ ] Look at the rendered page, commit, push, and open the pull request with a list of numbers and sources.

## Task 1: the frame, the rewritten post, and "Who owns the surface flux?"

Branch: the present one, `docs/experiments-posts`.

- [ ] Write `tests/test_experiment_posts.py`, one test per rule, over all `docs/experiments/*/index.qmd`:
  - the header has title, description, date, author and categories, with one of surface, atmosphere or radiation;
  - "A dated record" stands near the top, and the file has at most 2100 words, header included;
  - every image and every linked script or page exists;
  - posts dated from 30 December 2026 have only `manual: true` artifacts;
  - no page mentions climt-research or climt-paper-tasks.
- [ ] Remove `continue-on-error: true` and its comment from the check in `.github/workflows/docs.yml`.
- [ ] Reword `docs/experiments/index.qmd`, turn on categories, and link the four user-guide stories.
- [ ] Run 1, in `scripts/experiments/surface_flux_ownership.py`: one land-ice column, 24 m/s wind, 0.05 m layers, `implicit_fluxes` False and True. It must swing by about −1.27 per step (within 10 %) when explicit; if not, stop and tell Joy.
- [ ] Figures: skin temperature explicit against implicit, and three small diagrams of who passes what to whom.
- [ ] Settle which run "bulk" means (277.775 or 282.266 K) before quoting either. Then the shared steps, slug `surface-flux`.

## Task 2: Convection that would not fire

- [ ] `scripts/experiments/convection_dse_mixing.py`; take both equilibria from git (28a4ae74d and d5adb4674) and assert 285.99 and 279.79 K.
- [ ] Figures: the two profiles against the moist adiabat; rain against timestep. No run.

## Task 3: Right for the wrong reason

- [ ] `scripts/experiments/longwave_error_cancellation.py`; copy the three `rce_moist_*_500d.npz` files from `debug_data/spectral/kfit/`.
- [ ] Figures: the two errors and their sum; the three equilibrium profiles. Link to the rewritten post for the interpolation. The shortest of the six.

## Task 4: Sea ice that kept collapsing into one thickness

- [ ] Run 2, in `scripts/experiments/sea_ice_spreading_rules.py`: today's `spread_thickness` against a labelled copy of the old rule from f368e4c2b.
- [ ] Assert the spec's errors (0.097 and 0.0016 with 26 bins) and area opened (0.0026 and 0.0640). Figure: exact, old and new distributions.

## Task 5: Two errors only a long column run showed

- [ ] `scripts/experiments/long_column_run_errors.py`; copy the humidity of the saved steps into `_artifacts/` first, since that file is not in git.
- [ ] Figures: humidity in the two lowest levels; growth per step against the fraction a, asserting the limit 6/11 for order 3.
- [ ] Run 3, optional: the column to day 32, to measure a. If it takes more than an hour's work, leave it out and write "an explanation that fits".

## Task 6: Several gases in one band

- [ ] `scripts/experiments/gas_overlap_rules.py`; copy the values of the four rules from the two `overlap_rules*.json` files and assert the spec's table.
- [ ] Figures: the four rules; the response to doubled CO₂.

## Task 7: Smaller things that went wrong

- [ ] Four entries of at most 150 words each. No script and no figures.
- [ ] In `docs/user-guide/cork_clouds.qmd`, correct only the thin/thick-average passages and −38.7 to −40.2 W m⁻².

## How to carry it out

I recommend doing all of it in this session, with one fresh reviewer for each pull request. The posts must share one voice, and your comments on the first should shape the rest. The alternative is a fresh subagent per task, which checks more but costs more and may let the voice drift.
