"""Append a recipe's minor gases (O3, CH4, N2O) to an Earth LW table already built (climt-dev).

The recipe is the table's own recipe with ``cork.minor_gases`` and their
``[lines.GAS]`` added (``scripts/spectral/recipes/cork/earth_lw.toml``); its main k is not
rebuilt (``scripts.spectral.cork.build.add_minor_gases``). The line files are
fetched or found in the cache and pinned, and recorded as attributes, as a
full build does.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=6 nice python scripts/experiments/spectral/kfit_add_gases.py \
        scripts/spectral/recipes/cork/earth_lw.toml spectral_build/kfit_small/earth_lw_small42_fine.nc \
        spectral_build/kfit_gases/earth_lw_small42_gases.nc
"""
import argparse
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from scripts.spectral.cork.build import (add_minor_gases, build_provenance,  # noqa: E402
                                         resolve_data, set_numba_threads)
from scripts.spectral.recipe import load  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("recipe")
    ap.add_argument("table", help="the table built from the recipe without minor gases")
    ap.add_argument("out")
    a = ap.parse_args()
    path = a.recipe if os.path.isfile(a.recipe) else str(HERE / a.recipe)
    recipe = load(path)
    threads = set_numba_threads(None)
    recipe, data_attrs = resolve_data(recipe)
    attrs = {**build_provenance(recipe, os.path.dirname(os.path.abspath(a.out)), threads),
             **{k: v for k, v in data_attrs.items() if k.startswith(tuple(
                 f"lines_{g}_" for g in recipe.minor_lines))},
             "minor_gases_added_to": os.path.basename(a.table)}
    add_minor_gases(recipe, a.table, a.out, attrs=attrs)


if __name__ == "__main__":
    main()
