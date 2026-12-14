"""Shipped SOCRATES recipes read linepyline lines until Task 7 moves them to
HITRANonline; a recipe that left source unset would fetch from the network."""
import glob
import os
import tomllib

import pytest

from scripts.spectral.socrates.recipe import Recipe
from tests.spectral.conftest import REPO

RECIPES = sorted(glob.glob(os.path.join(REPO, "scripts", "spectral", "recipes", "socrates",
                                        "*.toml")))


@pytest.mark.parametrize("path", RECIPES, ids=os.path.basename)
def test_shipped_recipe_lines_source_is_linepyline(path):
    with open(path, "rb") as f:
        raw = tomllib.load(f)
    assert raw["lines"]
    for g, sec in raw["lines"].items():
        assert sec.get("source") == "linepyline", (path, g)
    # The parsed recipe too, where its SOCRATES reference files are present.
    try:
        r = Recipe.load(path)
    except (FileNotFoundError, ValueError) as e:
        return  # raw check above stands; parse needs SOCRATES_SRC ({e})
    for g, lg in r.lines.items():
        assert lg.source == "linepyline", (path, g)


def test_seven_recipes():
    assert len(RECIPES) == 7
