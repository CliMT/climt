# The docs site in its own repository

Design, 30 December 2026. Branch `docs/own-repo`. Approved by Joy the same day; the points marked
*(planning)* changed while the plan was written, and Joy sees them with the plan.

## Intent

Joy, 30 December: "we should move docs to its own repo (if possible). I expect docs to change very
quickly over the next few months". The docs should change, be checked and be published without
waiting for climt's test suite or for its next release.

Today a docs-only pull request runs climt's full suite (about 40 minutes; the docs build takes 3), and
the main site is built from `master`, which takes only releases.

## Goals

1. A docs change is checked in minutes and is public as soon as it is merged.
2. The address stays `https://climt.github.io/climt/`, and every page keeps its own.
3. The history of the docs files is kept.
4. A change in climt that breaks a page is noticed within a day.

## Non-goals

- Rewriting pages, or changing the look of the site.
- Moving the design documents and plans (`docs/superpowers/`). They belong with the code.
- Updating the Modelling Tour from climt 0.31.0 to 1.0.0. It is the first follow-up.

## What would make this a failure

- A dead link into the present site.
- Two repositories publishing over each other.
- Docs for unreleased features on the main site.

## Approaches

| | For | Against |
|---|---|---|
| **1. The whole site moves (Joy's choice)** | Fast checks, publishing without a release, one site | A feature and its page need two pull requests |
| 2. Stay; docs-only changes skip the suite, and the site is published separately | Little work, code and page in one pull request | Docs share climt's branches and history |
| 3. Only the tour, radiative transfer and Experiments move | Follows how the pages change | Two sites to search and style |

Since 1 November, 116 of the 133 commits that touched the site also touched code. That is the price of
approach 1.

## What goes where

**To `CliMT/climt-docs`** (public, same licence):

- the site: everything in `docs/` except `superpowers/`. It stays in a folder `docs/` *(planning)*: every
  path in the manifests, their hashes, the tests and the scripts then stays valid;
- `references.bib`;
- `scripts/build_experiments.py`, `scripts/generate_tour_equilibria.py`, the `tour_*` measurement scripts,
  and the scripts named in the `sources.yml` files with the helpers they import;
- the tests of pages: `test_modelling_tour.py`, `test_spectrum_table.py`, `test_build_experiments.py`,
  `test_experiment_posts.py`, and from `test_surfaces.py` the test that runs the user guide's examples.

**Stays in climt** *(planning)*: `scripts/generate_tour_spectrum_table.py`, a front end of climt's table
builder that climt's own tests read; and `docs/climt_logo.jpg`, which the page of climt 1.0.0 on PyPI
loads from there.

**Also stays:** `docs/superpowers/`, `AGENTS.md`, `HISTORY.rst`, docstrings, and all other
experiment scripts. `test_quantity_names.py` stops searching `docs`. The Makefile's docs targets,
`docs.yml` and the docs lines of `MANIFEST.in` go. `README.rst`, `CONTRIBUTING.rst` and `AGENTS.md` point
to the new repository.

Some files in `docs/` are used by no page (`Implicit_Scheme_Derivation.ipynb`, `objects.json`,
`emanuel_convection_assessment.md`, a notebook checkpoint). They move as they are; deleting them is a
separate decision.

## Branches and versions

| Branch of climt-docs | Describes | Built with | Published at |
|---|---|---|---|
| `main` | the released climt | climt from PyPI | the site's root |
| `next` | what is not released yet | climt's `post-v1`, then `develop` once that is merged | `/dev/` |

- A page about a released feature goes to `main`. A page about an unreleased one goes to `next`.
- `main` is merged into `next` often. `next` is merged into `main` when climt is released.
- `next` starts from the docs of climt's `post-v1`, which already differ in 19 files.

## Checks

- **Every pull request:** the page tests, `build_experiments.py --check`, the API reference and the
  render. Target: under 10 minutes.
- **Every night:** the same against climt's `develop`, without publishing. A failure opens an issue in
  climt-docs, or adds to the open one.
- The tour's 126 tests are switched off today. They stay off until the tour is updated.

## Publishing

climt-docs pushes the built site to climt's `gh-pages` branch, which keeps the address. This needs a
deploy key: the public half on climt with write access, the private half as a secret of climt-docs. The
key can write to all of climt, not only to `gh-pages`, so the workflow uses it only after a merge, never
in a pull request.

A push from `main` replaces everything except `/dev/`; a push from `next` replaces only `/dev/`. If the two
publish at once, the second starts again from the result of the first *(planning)*. The key is kept in a
GitHub environment that only `main` and `next` may use.

*Considered:* publishing at `climt.github.io/climt-docs/`. No key is needed, but every existing link
would need a redirect.

## Order of work

1. Merge pull request 304 (the two Experiments posts), so that it moves with the rest.
2. Build climt-docs from a filtered copy of climt's history. Get its checks green, publishing nothing.
3. Compare its site with the present one: the same pages at the same addresses, no broken link.
4. Joy approves the switch. In one sitting: remove publishing from climt, add the key, publish, and look
   at the live site.
5. One pull request to climt's `develop` removes the moved files. `post-v1` takes the same change, and the
   docs file in pull request 249 is carried over by hand.
6. The plan for the Experiments posts continues in climt-docs.

Between steps 2 and 5 nobody changes the docs in climt. If the switch goes wrong, `gh-pages` is set back
to its last commit and climt's workflow is restored.

## The main site changes at the switch

It is built from `master` today. After the switch it also shows the two Experiments posts of pull request
304, the only docs change since 1.0.0 *(planning)*. Later posts no longer wait for a release, which settles
the open question in their design. `/dev/` changes from the docs of `develop` to those of `post-v1`.

## Follow-ups

- Bring the tour from climt 0.31.0 to 1.0.0 and switch its tests on.
- Issues about pages (305 among them) move to climt-docs.

## Calls made here, for Joy to check

- The name `climt-docs`, public.
- The branch names `main` and `next`.
- The design documents stay in climt.
- The present address is kept, at the price of a key that can write to climt.
- A pull request to climt that changes what a page says links to its docs pull request.
