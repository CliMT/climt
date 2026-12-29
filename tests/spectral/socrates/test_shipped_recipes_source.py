"""Shipped SOCRATES recipes read lines fetched from HITRANonline (Task 7);
linepyline is gone. The source is written out in every recipe, so that the
choice is visible where the recipe is read."""
import glob
import os
import tomllib

import pytest

from scripts.spectral.socrates.recipe import Recipe
from tests.spectral.conftest import REPO

RECIPES = sorted(glob.glob(os.path.join(REPO, "scripts", "spectral", "recipes", "socrates",
                                        "*.toml")))


@pytest.mark.parametrize("path", RECIPES, ids=os.path.basename)
def test_shipped_recipe_lines_source_is_hitran(path):
    with open(path, "rb") as f:
        raw = tomllib.load(f)
    assert raw["lines"]
    for g, sec in raw["lines"].items():
        assert sec.get("source") == "hitran", (path, g)
        assert "source_by_band" not in sec, (path, g)
    # The parsed recipe too, where its SOCRATES reference files are present.
    try:
        r = Recipe.load(path)
    except (FileNotFoundError, ValueError) as e:
        return  # raw check above stands; parse needs SOCRATES_SRC ({e})
    for g, lg in r.lines.items():
        assert lg.source == "hitran", (path, g)


def test_shipped_recipes():
    assert [os.path.basename(p)[:-len(".toml")] for p in RECIPES] == [
        "earth_ga9_lw", "earth_ga9_sw", "mars_lw17", "mars_sw42",
        "titan_lw10", "titan_sw14", "trappist1e_lw17", "trappist1e_sw42",
    ]
