"""Recipes (optimize/recipes.py), table and text of the front (optimize/report.py),
without line-by-line work."""
import csv
import dataclasses
import json
import tomllib

import numpy as np
import pytest

from scripts.spectral.cork.build import nu_grid
from scripts.spectral.cork.k_distribution import g_quadrature
from scripts.spectral.optimize import report
from scripts.spectral.optimize.intervals import additive_gases
from scripts.spectral.optimize.recipes import tidy_edges, write_recipe
from scripts.spectral.optimize.report import (Front, Point, held_out_warning, pick_spaced,
                                              write_csv)
from scripts.spectral.optimize.settings import OptimizeSettings
from scripts.spectral.recipe import load

from .conftest import EARTH5, recipe_from

GROUPS = ("top", "surface", "forcing", "heating below", "heating above", "clouds")
TWO_GASES = EARTH5[:EARTH5.index("[lines.O3]")] + EARTH5[EARTH5.index("[cork]"):]
EDGES = np.array([10.0, 200.0, 600.0, 800.0, 3250.0])
LAYOUT = ((0, 2, 1), (2, 4, 1))


def write(base, path, axis_set=("H2O", "CO2"), stored=(), layout=LAYOUT, edges=EDGES,
          quadrature=(3, None)):
    n = len(edges) - 1
    everywhere = np.zeros((n, n + 1, len(base.raw["lines"]) - len(axis_set)), bool)
    for band, a in stored:
        everywhere[band[0], band[1], a] = True
    write_recipe(base, layout, edges, quadrature, axis_set, everywhere, path)
    return load(str(path))


def test_written_recipe_has_the_layout_and_no_optimize_section(tmp_path):
    base = recipe_from(tmp_path, 'description = "99 bands"\n' + TWO_GASES)
    r = write(base, tmp_path / "out.toml")
    assert "2 bands x 3 g-points" in r.description and "99" not in r.description
    assert "optimize" not in r.raw and "optimize" in base.raw
    assert r.band_edges.tolist() == [10.0, 600.0, 3250.0]
    assert r.ngpt == 3 and r.g_split is None
    assert set(r.lines) == {"H2O", "CO2"} and r.unplaced_gases == ()
    np.testing.assert_array_equal(r.T_grid, base.T_grid)
    np.testing.assert_array_equal(r.co2_vmr_grid, base.co2_vmr_grid)
    assert r.name == "out"                  # two layouts do not build into one file name


def test_written_recipe_has_the_split_quadrature(tmp_path):
    base = recipe_from(tmp_path, TWO_GASES.replace("ngpt = 4", "ngpt = 4\ng_split = [0.5, 1]"))
    r = write(base, tmp_path / "split.toml", quadrature=(3, (0.9, 2)))
    assert (r.ngpt, r.g_split) == (3, (0.9, 2))
    np.testing.assert_array_equal(g_quadrature(r.ngpt, r.g_split), g_quadrature(3, (0.9, 2)))
    assert write(base, tmp_path / "plain.toml").g_split is None


def test_all_other_settings_survive_the_writing(tmp_path):
    text = TWO_GASES.replace("name =", 'notes = "says \\"why\\" \\\\ caf\u00e9"\nname =').replace(
        "T_grid_K = [200.0, 300.0]", "T_grid_K = {linspace = [150.0, 320.0, 10]}\n"
        "include_mtckd_continuum = true\ndecouple_continuum = true").replace(
        "[cork]\n", '[continua.N2-N2]\nsource = "hitran_cia"\nfile = "cia/N2-N2.cia"\n'
        "[continua.N2-N2.cork]\nvmr = [0.7, 0.8]\n[cork]\n", 1)
    base = recipe_from(tmp_path, text)
    r = write(base, tmp_path / "elsewhere" / "out.toml")
    want, got = dict(base.raw), dict(r.raw)
    assert got["notes"][0] == want["notes"]
    assert got["lines"] == want["lines"]
    assert ({k: v for k, v in got["cork"].items() if k != "ngpt"}
            == {k: v for k, v in want["cork"].items() if k != "ngpt"})
    # the recipe is in another directory now: its file is still found
    assert r.cia[0].file == str(tmp_path / "cia" / "N2-N2.cia") and r.cia[0].vmr == (0.7, 0.8)


FOUR = tuple((i, i + 1, 1) for i in range(4))


def test_separate_gases_are_written_in_the_bands_that_store_them(tmp_path):
    base = recipe_from(tmp_path, EARTH5)        # separate: O3, CH4, N2O
    raw = np.array([10.0, nu_grid(10.0, 3250.0, 0.1)[1901], 600.0, 800.0, 3250.0])
    assert raw[1] != 200.1                      # an edge that cannot be rounded
    r = write(base, tmp_path / "out.toml", layout=FOUR, edges=raw, stored=[
        ((0, 1), 0), ((1, 2), 0), ((3, 4), 0), ((2, 3), 2)])
    assert tomllib.loads((tmp_path / "out.toml").read_text())["cork"]["minor_gases"] == {
        "O3": [[10.0, 600.0], [800.0, 3250.0]], "N2O": [[600.0, 800.0]]}
    assert r.minor_gases == {"O3": [0, 1, 3], "N2O": [2]}
    assert set(r.lines) == {"H2O", "CO2"} and set(r.minor_lines) == {"O3", "N2O"}
    assert r.unplaced_gases == ()
    # no band stores CH4: it is left out, with the reason
    assert "CH4" not in r.raw["lines"] and [n for n in r.notes if n.startswith("CH4 is not")]
    assert not any(n.startswith(("O3", "N2O")) for n in r.notes)
    r = write(base, tmp_path / "one.toml", layout=FOUR, edges=raw, stored=[((1, 2), 1)])
    assert r.raw["cork"]["minor_gases"] == {"CH4": [[raw[1], 600.0]]}


@pytest.mark.parametrize("order", [("O3", "CH4", "N2O"), ("N2O", "O3", "CH4")])
def test_separate_gases_keep_the_order_they_were_scored_in(tmp_path, order):
    def table(g):
        return f"[lines.{g}]\ncutoff_cm1 = 100.0\n"
    old = "".join(map(table, ("O3", "CH4", "N2O")))
    assert old in EARTH5
    base = recipe_from(tmp_path, EARTH5.replace(old, "".join(map(table, order))))
    axes = ("H2O", "CO2")
    assert additive_gases(OptimizeSettings.from_recipe(base), axes) == order
    r = write(base, tmp_path / "out.toml", stored=[((2, 4), 0), ((0, 2), 1), ((0, 2), 2)])
    assert tuple(r.minor_gases) == order


def test_a_base_recipe_with_separate_gases_gets_new_bands(tmp_path):
    """Its own [cork] minor_gases name bands the layout does not have."""
    base = recipe_from(tmp_path, EARTH5.replace(
        "[optimize]", "minor_gases = {O3 = [[600.0, 800.0]]}\n[optimize]"))
    s = OptimizeSettings.from_recipe(base)
    assert s.runtime_gases == ("H2O", "CO2", "O3", "CH4", "N2O")
    assert write(base, tmp_path / "a.toml").minor_gases == {}
    assert write(base, tmp_path / "b.toml", stored=[((2, 4), 1)]).minor_gases == {"CH4": [1]}


def test_a_separate_gas_the_runtime_does_not_take_is_refused(tmp_path):
    base = recipe_from(tmp_path, EARTH5)        # separate: CO2, O3, CH4, N2O
    with pytest.raises(NotImplementedError, match="^CO2 .*takes only O3, CH4, N2O"):
        write(base, tmp_path / "out.toml", axis_set=("H2O",), stored=[((0, 2), 0), ((0, 2), 1)])
    assert not (tmp_path / "out.toml").exists()


def test_separate_gases_without_an_axis_are_written(tmp_path):
    base = recipe_from(tmp_path, EARTH5.replace("[cork]\n",
                                                "[cork]\ninclude_mtckd_continuum = false\n"))
    r = write(base, tmp_path / "out.toml", axis_set=(), stored=[((0, 2), 2), ((2, 4), 3)])
    assert r.minor_gases == {"O3": [0], "CH4": [1]} and r.lines == {} and r.composition == {}
    assert r.h2o_vmr_grid is None and r.co2_vmr_grid is None and r.unplaced_gases == ()
    assert "amount axes: none" in r.description
    assert all(any(n.startswith(f"{g} is not in this table") for n in r.notes)
               for g in ("H2O", "CO2", "N2O"))


@pytest.mark.parametrize("gas, a", [("H2O", 0), ("CO2", 1)])
def test_water_and_carbon_dioxide_cannot_do_without_their_axis(tmp_path, gas, a):
    base = recipe_from(tmp_path, EARTH5.replace("[cork]\n",
                                                "[cork]\ninclude_mtckd_continuum = false\n"))
    with pytest.raises(NotImplementedError, match=f"^{gas} .*\\(none\\).*takes only O3, CH4, N2O"):
        write(base, tmp_path / "out.toml", axis_set=(), stored=[((0, 2), a), ((0, 2), 2)])
    assert not (tmp_path / "out.toml").exists()


def test_a_gas_stored_only_in_bands_the_layout_lacks_is_left_out_with_a_note(tmp_path):
    base = recipe_from(tmp_path, TWO_GASES)
    r = write(base, tmp_path / "out.toml", axis_set=("H2O",), stored=[((0, 1), 0)])
    assert set(r.lines) == {"H2O"} and r.co2_vmr_grid is None and r.h2o_vmr_grid is not None
    assert any("CO2" in n and "0.02" in n for n in r.notes)


def test_a_layout_with_several_quadratures_is_refused(tmp_path):
    base = recipe_from(tmp_path, TWO_GASES)
    with pytest.raises(ValueError, match="one g"):
        write(base, tmp_path / "out.toml", layout=((0, 2, 1), (2, 4, 0)))


@pytest.mark.parametrize("lo, rounded", [(20.0, True), (10.0, False)])
def test_edges_are_rounded_only_if_every_sample_keeps_its_band(tmp_path, lo, rounded):
    """The builder's grid from 20 runs above the round values (600.0000000001), the
    one from 10 below them, where a rounded edge would move its own sample."""
    base = recipe_from(tmp_path, TWO_GASES.replace("[10.0, 600.0", f"[{lo}, 600.0"))
    nu = nu_grid(lo, 3250.0, 0.1)
    raw = np.array([lo, nu[1234], nu[5801], 1000.05, 3250.0])
    want = [round(e, 3) for e in raw] if rounded else raw.tolist()
    assert raw[2] != round(raw[2], 3)
    tidy = tidy_edges(raw, nu)
    assert tidy == want and all(type(e) is float for e in tidy)

    r = write(base, tmp_path / "out.toml", edges=raw, layout=tuple((i, i + 1, 0) for i in range(4)))
    assert tomllib.loads((tmp_path / "out.toml").read_text())["bands"]["edges_cm1"] == want
    np.testing.assert_array_equal(np.searchsorted(nu, r.band_edges), np.searchsorted(nu, raw))


def test_the_outer_edges_are_never_rounded():
    """They set the wavenumber grid itself."""
    lo, hi = 10.12345678, 20.12345678
    assert tidy_edges([lo, 15.0, hi], nu_grid(lo, hi, 0.1)) == [lo, 15.0, hi]


def point(cost, searched, held_out=None, **kw):
    ratios = {g: searched for g in GROUPS}
    held = None if held_out is None else {g: held_out for g in GROUPS}
    return Point(**{**dict(
        layout=((0, 1, 0), (1, 2, 0)), gpoints=8, cost=cost, ms_python=5.0, ms_numba=6.0,
        megabytes=0.5, edges_cm1=[10.0, 600.0, 3250.0], quadratures=[(4, None)] * 2,
        stored=[("O3",), ()], searched=ratios, error_searched=searched, held_out=held,
        error_held_out=held_out), **kw})


def front(points, **kw):
    return Front(**{**dict(axis_set=("H2O", "CO2"), per_band_g=False, points=points,
                           convergence=0.01), **kw})


def test_twelve_recipes_at_most_evenly_spaced_in_log_cost():
    costs = np.geomspace(4.0, 160.0, 100)
    k = pick_spaced(costs)
    assert len(k) == 12 and k[0] == 0 and k[-1] == 99 and sorted(set(k)) == k
    assert np.ptp(np.diff(np.log(costs[k]))) < 2 * np.log(costs[1] / costs[0])
    assert pick_spaced(costs[:5]) == [0, 1, 2, 3, 4]
    uneven = pick_spaced([1.0] + list(np.linspace(99.0, 100.0, 30)))
    assert uneven[0] == 0 and uneven[-1] == 30 and len(uneven) <= 12


def test_warning_when_held_out_is_much_worse():
    f = front([point(10.0, 1.0, 1.4), point(20.0, 0.5, 1.0)])
    assert "more search profiles" in held_out_warning(f) and "2" in held_out_warning(f)
    assert held_out_warning(front([point(10.0, 1.0, 1.4)])) is None
    assert held_out_warning(front([point(10.0, 1.0)])) is None


def test_table_columns(tmp_path):
    ok = point(10.54, 0.9, 1.1, recipe="recipes/a.toml")
    mixed = point(8.54, 0.8, quadratures=[(5, None), (3, (0.9, 2))])
    write_csv([front([ok]), front([mixed], axis_set=(), per_band_g=True)], tmp_path / "front.csv")
    with open(tmp_path / "front.csv", newline="") as f:
        a, b = csv.DictReader(f)
    assert list(a) == [
        "axis set", "one g or per band", "bands", "total g-points", "cost",
        "predicted ms (Python)", "predicted ms (numba)", "MB", "error on searched columns",
        "error on held-out columns", *(f"{g} (held-out)" for g in GROUPS), "within tolerance",
        "edges", "g per band", "gases stored per band", "recipe path"]
    assert (a["axis set"], a["one g or per band"], a["recipe path"]) == (
        "H2O, CO2", "one g", "recipes/a.toml")
    assert float(a["cost"]) == 10.54 and a["within tolerance"] == "no"
    assert json.loads(a["edges"]) == [10.0, 600.0, 3250.0]
    assert json.loads(a["gases stored per band"]) == [["O3"], []]
    assert (b["axis set"], b["one g or per band"], b["recipe path"]) == ("none", "per band", "")
    assert json.loads(b["g per band"]) == [5, [3, 0.9, 2]]
    # nothing held out: blank, and the tolerance is judged on the searched columns
    assert b["error on held-out columns"] == b["top (held-out)"] == ""
    assert b["within tolerance"] == "yes"


def test_a_group_the_columns_cannot_have_is_blank(tmp_path):
    p = point(10.0, 0.5, 0.5)
    p = dataclasses.replace(p, held_out={k: v for k, v in p.held_out.items() if k != "forcing"})
    write_csv([front([p])], tmp_path / "front.csv")
    with open(tmp_path / "front.csv", newline="") as f:
        (row,) = csv.DictReader(f)
    assert row["forcing (held-out)"] == "" and row["within tolerance"] == "yes"


def test_figure_with_zero_errors_and_nothing_held_out(tmp_path):
    fronts = [front([point(5.0, 1.0), point(9.0, 0.0)]),
              front([point(5.0, 0.0)], axis_set=(), per_band_g=True)]
    report.draw(fronts, None, tmp_path / "front.png")
    assert (tmp_path / "front.png").read_bytes()[:4] == b"\x89PNG"


def test_figure_has_no_line_for_a_scheme_without_all_groups(tmp_path, monkeypatch):
    """Its mean is over fewer groups than the layouts', so one axis cannot hold both."""
    from matplotlib.axes import Axes
    lines = []
    monkeypatch.setattr(Axes, "axhline", lambda self, y, **kw: lines.append(y))
    f = [front([point(5.0, 1.0), point(9.0, 0.4)])]
    ratios = {g: 0.7 for g in GROUPS}
    report.draw(f, report.Reference("other", ratios, 0.7, None, None), tmp_path / "a.png")
    assert sorted(lines) == [0.7, 1.0]
    lines.clear()
    del ratios["clouds"]
    report.draw(f, report.Reference("other", ratios, 0.7, None, None), tmp_path / "b.png")
    assert lines == [1.0]
