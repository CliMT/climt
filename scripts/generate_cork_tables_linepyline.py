#!/usr/bin/env python
"""Moved: CORK tables are built from recipes by the unified spectral builder.

    python -m scripts.spectral build scripts/spectral/recipes/cork/<recipe>.toml [--out DIR]

Each old ``--scenario``/``--kind`` build of a shipped table is a recipe in
``scripts/spectral/recipes/cork/`` (``earth_hifi_lw.toml`` builds
``earth_low_res_lw.nc``; ``_g2``/``_g8`` recipes build the g-point variants).
The library (``build_table``, ``sample_kappa``, ``write_table_from_kappa``) is
``scripts.spectral.cork.build``, taking a ``CorkRecipe`` from
``scripts.spectral.recipe.load``; ``CorkRecipe.scenario()`` gives the old
``SCENARIOS`` entry. This stub is removed one release after the move.
"""
from __future__ import annotations

import os
import sys

_RECIPES = os.path.join("scripts", "spectral", "recipes", "cork")
_MESSAGE = ("scripts/generate_cork_tables_linepyline.py has moved. Use:\n"
            "    python -m scripts.spectral build " + _RECIPES + "/<recipe>.toml "
            "[--out DIR]\n")


def _suggest(argv: list[str]) -> str:
    def opt(name):
        return argv[argv.index(name) + 1] if name in argv[:-1] else None

    scenario, kind, ngpt = opt("--scenario"), opt("--kind"), opt("--ngpt")
    if not (scenario and kind):
        return ""
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    def recipe(stem):
        path = os.path.join(_RECIPES, f"{stem}.toml")
        return path if os.path.exists(os.path.join(root, path)) else None

    # One recipe per g-point variant (<scenario>_<kind>_g<n>), where they exist.
    found = [recipe(f"{scenario}_{kind}_g{n}") for n in ngpt.split(",")] if ngpt else []
    if not found or None in found:
        found = [recipe(f"{scenario}_{kind}")]
    if None in found:
        return (f"No recipe for --scenario {scenario} --kind {kind}: copy one in {_RECIPES}/ "
                "and edit its [cork] table.\n")
    return "".join(f"For --scenario {scenario} --kind {kind}: python -m scripts.spectral "
                   f"build {path}\n" for path in found)


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    sys.stderr.write(_MESSAGE + _suggest(argv))
    return 2


if __name__ == "__main__":
    sys.exit(main())
else:
    raise ImportError("generate_cork_tables_linepyline has moved to scripts.spectral.cork.build "
                      "(recipes in scripts/spectral/recipes/cork/; "
                      "CorkRecipe.scenario() gives the old SCENARIOS entry)")
