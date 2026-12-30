"""Command line: ``python -m scripts.spectral <command>``.

- ``build RECIPE.toml [--out DIR] [--bands 1,2]``: build what the recipe's
  ``format`` names (a SOCRATES spectral file and its ``_k`` file, or a CORK
  table). ``DIR`` defaults to ``./spectral_build/<recipe file stem>/``;
  ``--bands`` builds a checking subset (SOCRATES).
- ``optimize RECIPE.toml [--out DIR] [--jobs 4]``: choose the bands and
  g-points of a longwave CORK table from the recipe's ``[optimize]`` section:
  the front of error against run time, as a table, a figure and recipes for
  ``build``. ``DIR`` defaults to ``./spectral_build/<recipe file stem>_front/``.
- ``inspect FILE``: summarise a CORK table (``.nc``) or a SOCRATES spectral
  file (anything else).
- ``compare A B [--fluxes ...]``: two files of the same type side by side;
  ``--fluxes`` and its options apply to SOCRATES files.

Paths in recipes: ``socrates:`` needs ``SOCRATES_SRC`` (or ``SOCRATES_DATA``),
``ref:`` needs ``SPECTRAL_REF_DIR``.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

from .optimize import MAX_JOBS


def _is_cork(path: str) -> bool:
    return path.endswith(".nc")


def _inspect_socrates(path: str) -> str:
    from .socrates.summary import inspect
    return inspect(path)


def _inspect_cork(path: str) -> str:
    from .cork.summary import inspect
    return inspect(path)


def default_out_dir(recipe_path: str) -> str:
    return os.path.join(".", "spectral_build", Path(recipe_path).stem)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m scripts.spectral")
    sub = ap.add_subparsers(dest="cmd", required=True)
    pb = sub.add_parser("build", help="build a CORK table or SOCRATES spectral file")
    pb.add_argument("recipe")
    pb.add_argument("--out", help="output directory (default ./spectral_build/<recipe stem>/)")
    pb.add_argument("--bands", help="comma-separated 1-based bands (a checking subset)")
    po = sub.add_parser("optimize", help="choose the bands and g-points of a CORK table")
    po.add_argument("recipe")
    po.add_argument("--out", help="output directory (default ./spectral_build/<recipe stem>_front/)")
    po.add_argument("--jobs", type=int, choices=range(1, MAX_JOBS + 1), default=MAX_JOBS,
                    help=f"processes for the interval errors, at most {MAX_JOBS} "
                         f"(default {MAX_JOBS})")
    pi = sub.add_parser("inspect", help="summarise a CORK table (.nc) or SOCRATES file")
    pi.add_argument("file")
    pc = sub.add_parser("compare", help="compare two CORK tables or two SOCRATES files")
    pc.add_argument("a")
    pc.add_argument("b")
    pc.add_argument("--fluxes", action="store_true",
                    help="SOCRATES: also compare harness fluxes")
    pc.add_argument("--r-gas", type=float, default=287.05, help="SOCRATES: J kg-1 K-1")
    pc.add_argument("--gas", action="append", default=[], metavar="NAME=MMR",
                    help="SOCRATES: gas mass mixing ratio (repeatable), e.g. co2=6.07e-4")
    pc.add_argument("--overlap", default="k_eqv_scl",
                    choices=["k_eqv_scl", "random", "random_resort_rebin"],
                    help="SOCRATES gas overlap on both files (default k_eqv_scl); "
                         "random_resort_rebin does not rebin here (the harness leaves "
                         "n_esft_red unset), so it is random overlap with resorting only")
    args = ap.parse_args(argv)

    if args.cmd == "build":
        from .recipe import load
        recipe = load(args.recipe)
        out = args.out or default_out_dir(args.recipe)
        bands = [int(x) for x in args.bands.split(",")] if args.bands else None
        from .socrates.recipe import Recipe
        if isinstance(recipe, Recipe):
            from .socrates import build as build_mod
            path = build_mod.build(recipe, out, bands=bands)
            print(_inspect_socrates(path))
        else:      # CorkRecipe
            if bands is not None:
                ap.error("--bands is for SOCRATES recipes")
            from .cork import build as cork_build
            path = cork_build.build(recipe, out)
            print(_inspect_cork(path))
    elif args.cmd == "optimize":
        from .cork.recipe import CorkRecipe
        from .optimize import run
        from .recipe import load
        recipe = load(args.recipe)
        if not isinstance(recipe, CorkRecipe):
            ap.error("optimize is for CORK recipes")
        out = args.out or default_out_dir(args.recipe) + "_front"
        fronts = run.optimize(recipe, out, args.jobs)
        written = (" and recipes/" if any(p.recipe for f in fronts for p in f.points)
                   else "; no recipes (see front.md)")
        print(f"wrote {os.path.join(out, 'front.md')}, front.csv, front.png{written}")
    elif args.cmd == "inspect":
        print(_inspect_cork(args.file) if _is_cork(args.file)
              else _inspect_socrates(args.file))
    else:
        if _is_cork(args.a) != _is_cork(args.b):
            ap.error("compare needs two CORK tables (.nc) or two SOCRATES files")
        if _is_cork(args.a):
            if args.fluxes or args.gas:
                ap.error("--fluxes and --gas are for SOCRATES files")
            from .cork.summary import compare
            print(compare(args.a, args.b))
        else:
            from .socrates.summary import compare
            gases = {k.lower(): float(v) for k, v in (g.split("=") for g in args.gas)}
            print(compare(args.a, args.b, args.fluxes, args.r_gas, gases or None,
                          args.overlap))
    return 0


if __name__ == "__main__":
    sys.exit(main())
