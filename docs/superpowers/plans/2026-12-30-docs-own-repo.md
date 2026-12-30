# Docs in their own repository: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** climt's docs site is built, checked and published from `CliMT/climt-docs`, at its present address.

**Architecture:** climt-docs is a filtered copy of climt's history that keeps the `docs/` folder. `main` is built with the released climt, `next` with climt's `post-v1`. A script pushes the built site to climt's `gh-pages` branch; it stays off until Joy approves the switch.

**Tech stack:** Quarto 1.10.18, quartodoc, pytest, GitHub Actions, git-filter-repo.

**Spec:** `docs/superpowers/specs/2026-12-30-docs-own-repo-design.md`

## Global constraints

- The address stays `https://climt.github.io/climt/`, and every page keeps its own.
- Nothing is published from climt-docs before Joy approves the switch (Task 6).
- Between Task 1 and Task 8 nobody changes the docs in climt.
- Only public history goes in: clone from GitHub, never from a local folder.
- Private repositories are not named in climt-docs.
- Quarto is pinned to 1.10.18; 1.11.9 fails on the embedded notebooks.
- A pull request is checked in under 10 minutes.
- Commits end with the co-author line, pull requests with the Claude Code line.
- `test_modelling_tour.py` and `test_spectrum_table.py` stay skipped; their reason becomes "until the tour is updated to climt 1.0.0".

## Review focus

1. A failed or empty render must not wipe the live site: `test_publish.py::test_refuses_an_incomplete_site` (Task 4).
2. `main` and `next` publish at the same moment: neither is lost: `test_starts_again_when_the_other_branch_was_first` (Task 4).
3. A page deleted on `main` disappears, and `/dev/` survives: `test_main_leaves_dev_alone` (Task 4).
4. A pull request must not reach the key: the environment's branch rule is read back from the API (Task 7).
5. A climt release without a docs change must still rebuild the main site: a line in climt's release steps (Task 8).

---

### Task 1: The repository, on this Mac

**Starts when:** pull request 304 is merged into `develop`.

**Files:** creates `~/github/climt-docs`, branches `main` (from climt's `develop`) and `next` (from `post-v1`).

- [ ] **Step 1:** Install git-filter-repo in a new virtual environment in the scratch folder.
- [ ] **Step 2:** Clone and filter. This rewrites only the fresh clone.

```bash
git clone --no-tags --single-branch --branch develop https://github.com/CliMT/climt.git ~/github/climt-docs
cd ~/github/climt-docs
git fetch --no-tags origin post-v1:next && git branch -m develop main
git filter-repo --force --path docs/ --path references.bib --path LICENSE \
  --path scripts/build_experiments.py --path scripts/generate_tour_equilibria.py \
  --path-glob 'scripts/experiments/tour_*.py' --path scripts/experiments/render_page7_figure.py \
  --path scripts/experiments/cork_table_ladder.py --path scripts/experiments/surface_flux_ownership.py \
  --path scripts/experiments/make_subproject_B_figures.py --path scripts/experiments/bench_cork_vs_rrtmg.py \
  --path scripts/experiments/rce_moist_cork_vs_rrtmg.py --path scripts/experiments/tropopause.py \
  --path scripts/experiments/plot_kg_curves.py \
  --path tests/test_modelling_tour.py --path tests/test_spectrum_table.py \
  --path tests/test_build_experiments.py --path tests/test_experiment_posts.py \
  --message-callback 'return re.sub(rb"(?:[\w-]+/([\w.-]+))?#(\d+)", lambda m: (m[1] or b"climt") + b"-" + m[2], message)'
git filter-repo --force --path docs/superpowers --invert-paths
```

The callback turns `#254` into `climt-254`. Otherwise GitHub would link old messages to unrelated issues of climt-docs, and add a note to every issue they name in climt.

- [ ] **Step 3:** Check, and stop on any difference:
  - every kept file on `main` is byte for byte the one on climt's `develop`, and on `next` the one on `post-v1`;
  - `git log --all --format=%B | grep -cE '#[0-9]+'` prints 0;
  - `git log --all -- docs/superpowers` prints nothing;
  - `git log main -- docs/index.qmd` shows its history;
  - `.git` is under 60 MB (the docs' blobs are 30 MB).
- [ ] **Step 4:** `git checkout next && git merge main`. Expected: no conflict (climt's own branches merge cleanly).

### Task 2: It stands alone

**Files:**
- Create: `README.md`, `AGENTS.md`, `.gitignore`, `requirements.txt`, `tests/test_user_guide.py`
- Modify: `scripts/build_experiments.py`, `scripts/experiments/cork_table_ladder.py`, `tests/test_build_experiments.py`, `tests/test_experiment_posts.py`, the two skipped tests, the two posts

**Interfaces:**
- Produces: the environment variable `CLIMT_SRC`, a checkout of climt at the version installed; default `../climt`.

- [ ] **Step 1: Failing test** in `test_build_experiments.py`: `test_climt_files_are_read_from_the_climt_checkout`. A manifest in `tmp_path/site` names `climt/x.py`; the file exists only in `tmp_path/code`, and `CLIMT_SRC` points there. `--check` passes when the stored hash is that of the path `climt/x.py` and its bytes, and reports `STALE` after the file changes. Run it; expected: `FileNotFoundError: dep pattern matched no files`.
- [ ] **Step 2:** In `build_experiments.py`, resolve a dependency that starts with `climt/` in `CLIMT_SRC`, and hash its path relative to `CLIMT_SRC`. The stored hashes then stay valid. Expected: the test passes, and `python scripts/build_experiments.py --check` passes without a new hash.
- [ ] **Step 3:** `cork_table_ladder.py` reads old tables with `git show`; its working folder for that becomes `CLIMT_SRC`.
- [ ] **Step 4: Failing test** in `test_experiment_posts.py`: a link to `CliMT/climt-docs/blob/main/<path>` must exist here, and one to `CliMT/climt/(blob|tree)/develop/<path>` must exist in `CLIMT_SRC`. Expected: it fails on nothing yet, so break one of each by hand and see both fail, then restore them.
- [ ] **Step 5:** In both posts, point the links to the moved scripts at `climt-docs/blob/main`.
- [ ] **Step 6:** `tests/test_user_guide.py`: `test_user_guide_configurations_run` with `guide_blocks()`, moved from climt's `tests/test_surfaces.py`. It *appends* `CLIMT_SRC` to `sys.path` and imports its helpers from `tests.test_surfaces`; `tests/` here gets no `__init__.py`. Assert that `climt.__file__` is not inside `CLIMT_SRC` when climt is installed from PyPI.
- [ ] **Step 7:** `requirements.txt`: the list in climt's `docs.yml`, plus `pytest`. `README.md`: what the repository is, how to build and preview, the two branches. `AGENTS.md`: which branch a page goes to; where scripts and figures go; the rules for posts from the Experiments design; no private repositories.
- [ ] **Step 8:** Run `python -m pytest -q tests`. Expected: no failure; only the tour and spectrum tests skipped. Commit. Merge into `next`.

### Task 3: A check of links and of pages

**Files:**
- Create: `scripts/check_site.py`, `tests/test_check_site.py`

**Interfaces:**
- Produces: `check_site.py SITE [--same-pages-as OLD]`, exit code 1 with one line per fault.

- [ ] **Step 1: Failing tests** on small sites written to `tmp_path`:
  - `test_a_link_to_a_missing_page_is_reported`, `test_a_link_to_a_missing_image_is_reported`, `test_a_missing_section_is_reported`;
  - `test_links_to_other_sites_are_ignored`;
  - `test_a_page_that_disappeared_is_reported`: a file of OLD that SITE lacks is a fault, `dev/` and `site_libs/` left out.
- [ ] **Step 2:** Write it with `html.parser` from the standard library: every `href` and `src` of every page, resolved within SITE.
- [ ] **Step 3:** Run it on the present site, rendered from climt's `develop`. Faults that exist there already are listed in the report and fixed in climt-docs, or opened as issues.
- [ ] **Step 4:** Commit.

### Task 4: Publishing, tested on a local copy

**Files:**
- Create: `scripts/publish.sh`, `tests/test_publish.py`

**Interfaces:**
- Produces: `publish.sh SITE TARGET REMOTE`, with TARGET `root` or `dev`.

- [ ] **Step 1: Failing tests** against a bare repository in `tmp_path` with a `gh-pages` branch that holds `index.html`, `old.html`, `.nojekyll` and `dev/index.html`:
  - `test_main_leaves_dev_alone`: after `root`, `old.html` is gone, `dev/index.html` and `.nojekyll` are there;
  - `test_next_changes_only_dev`;
  - `test_refuses_an_incomplete_site`: exit code 1 and no new commit when `index.html` is missing, or when SITE has fewer than half the files that it would replace;
  - `test_starts_again_when_the_other_branch_was_first`: a hook makes another commit land first; both changes are on the branch afterwards;
  - `test_no_commit_when_nothing_changed`.
- [ ] **Step 2:** Write it: shallow clone of `gh-pages`, `rsync -a --delete` with `dev/`, `.git` and `.nojekyll` excluded for `root`, commit, push. On a rejected push, clone again and repeat, five times at most. Never force.
- [ ] **Step 3:** Tests pass; commit.

### Task 5: On GitHub, publishing nothing

**Files:**
- Create: `.github/workflows/build.yml`, `.github/workflows/nightly.yml`

- [ ] **Step 1:** `build.yml`, on pull requests, on pushes to `main` and `next`, by hand, and called by the nightly run with a docs branch and a climt branch:
  1. install `requirements.txt` and climt: from PyPI for `main`, from climt's `post-v1` for `next`, from the given branch at night;
  2. check climt out into `climt-src` at that version (tag `v<installed version>` for PyPI) and set `CLIMT_SRC`;
  3. `pytest`, `build_experiments.py --check`, `quartodoc build`, `quarto render docs/`, `check_site.py docs/_site`;
  4. keep the site as an artifact;
  5. a separate job `publish`, only for a push or a run by hand on `main` or `next`, only if the repository variable `PUBLISH` is `true`, in the environment `publish`.
- [ ] **Step 2:** `nightly.yml`: `main` against climt's `develop`, and `next` against `post-v1`. On failure it opens the issue "Nightly build fails", or comments on the open one. Permissions: `issues: write` only.
- [ ] **Step 3:** Create the public repository `CliMT/climt-docs`, push `main` and `next`. `PUBLISH` is not set.
- [ ] **Step 4:** Expected: both builds green in under 10 minutes, `publish` skipped. Start the nightly run by hand once. Test its report with a branch that has a broken link, then close that issue.

### Task 6: Compare, review, and ask Joy

- [ ] **Step 1:** Download the site built from `main`; run `check_site.py --same-pages-as` a checkout of the present `gh-pages`. Expected: no fault, or a list of pages with a reason for each.
- [ ] **Step 2:** Look at the home page, one user guide page, one tour page, the API index and both posts, next to the live ones.
- [ ] **Step 3:** One fresh reviewer reads climt-docs against the spec, the review focus and this plan. Fix what is important; minor findings become issues.
- [ ] **Step 4:** Report to Joy and **stop**. The switch needs Joy's word.

### Task 7: The switch

- [ ] **Step 1:** Note the last commit of `gh-pages`.
- [ ] **Step 2:** Disable climt's workflow: `gh workflow disable docs.yml -R CliMT/climt`.
- [ ] **Step 3:** Create the environment `publish` in climt-docs, open to `main` and `next` only. Read the rule back from the API. Make a new key pair in the scratch folder; the public half becomes a deploy key of climt with write access, the private half the environment's secret. Delete both files.
- [ ] **Step 4:** Set `PUBLISH` to `true`; run `build.yml` on `main`, then on `next`.
- [ ] **Step 5:** Check the live site: home page, the corrected CORK post, a tour page with its data files, `/dev/`, and every page address of the old site (all answer 200).
- [ ] **If it goes wrong:** set `PUBLISH` to `false`, revert the new commits on `gh-pages`, and enable climt's workflow again.

### Task 8: climt without the site

**Files (climt, a branch from `develop`):**
- Delete: the files of Task 1 except `docs/climt_logo.jpg` and `LICENSE`; `.github/workflows/docs.yml`
- Modify: `tests/test_surfaces.py`, `tests/test_quantity_names.py`, `Makefile`, `MANIFEST.in`, `README.rst`, `CONTRIBUTING.rst`, `AGENTS.md`, `climt_release_checks.txt`, `HISTORY.rst`

- [ ] **Step 1:** Delete the files. Remove the guide's test from `test_surfaces.py`, `"docs"` from the search in `test_quantity_names.py`, and the docs targets from the Makefile. Anything still used by a script that stays is kept (`rce_dry_cork_vs_rrtmg.py` and `soundings.py` mention `tropopause`: check).
- [ ] **Step 2:** `docs/README.md` says in three lines where the docs went and what is left in the folder. `AGENTS.md`: a change that alters what a page says links to its docs pull request; the release section no longer says that merging publishes the docs. `climt_release_checks.txt`: after the release, merge climt-docs' `next` into `main`, or run its build by hand.
- [ ] **Step 3:** `git grep -nE "docs/(user-guide|radiative-transfer|modelling-tour|experiments|api)" -- . ':!docs/superpowers' ':!HISTORY.rst'` prints nothing.
- [ ] **Step 4:** Pull request to `develop`; CI green; Joy merges.
- [ ] **Step 5:** Pull request that merges `develop` into `post-v1`; Joy merges. Its docs already live in `next`.
- [ ] **Step 6:** Carry over by hand: the docs file of pull request 249, to `next`. Move issue 305. Open an issue in climt-docs for updating the tour to climt 1.0.0.
- [ ] **Step 7:** The plan for the Experiments posts continues in climt-docs, one pull request per post to `main`.

## Not carried over

climt's automatic Claude review of pull requests needs a secret in the new repository. It can be added later.
