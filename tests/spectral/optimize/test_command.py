"""``python -m scripts.spectral optimize`` from recipe to front, on synthetic lines."""
import csv
import json
import re

import numpy as np
import pytest
from scipy.io import netcdf_file

from scripts.spectral.__main__ import main
from scripts.spectral.cork import build as cork_build
from scripts.spectral.optimize import absorption, run
from scripts.spectral.optimize.objective import GROUPS
from scripts.spectral.optimize.profiles import GAS_STATE_NAME
from scripts.spectral.recipe import load

from .conftest import write_spectrum

pytestmark = pytest.mark.filterwarnings("ignore:.*more search profiles")

HEAD = """
format = "cork"
kind = "lw"
name = "small"
[bands]
edges_cm1 = [600.0, 700.0]
"""
LINES = "[lines.{}]\ncutoff_cm1 = 25.0\n"
CORK = """
[cork]
ngpt = 4
dnu_cm1 = 0.5
background_gas = "air"
composition = {}
T_grid_K = [200.0, 300.0]
p_grid_Pa = [1e3, 1e5]
"""
WATER = "h2o_vmr_grid = [1e-6, 1e-2]\n"
DIOXIDE = "co2_vmr_grid = [1e-5, 1e-2]\n"
OPTIMIZE = """
[optimize]
profiles_search = ["warm.npz", "cold.npz"]
quadratures = [1, 2, [3, 0.9, 2]]
n_cells = 6
max_gpoints = 12
beam_width = 20
"""
HELD_OUT = 'profiles_held_out = ["moist.npz"]\n'
TWO = HEAD + LINES.format("H2O") + LINES.format("CO2") + CORK + WATER + DIOXIDE + OPTIMIZE
THREE = TWO.replace("[lines.CO2]", LINES.format("O3") + "[lines.CO2]")
CLOUDS = '''
[[optimize.clouds]]
name = "low"
layers = [{spectrum = "drops.npz", p_top_Pa = 7e4, p_bottom_Pa = 1e5, water_path_kg_m2 = 0.01}]
[[optimize.clouds]]
name = "thin"
layers = [{spectrum = "drops.npz", p_top_Pa = 1e4, p_bottom_Pa = 5e4, water_path_kg_m2 = 0.005}]
'''
ONE = HEAD + LINES.format("CH4") + CORK + OPTIMIZE + HELD_OUT


def write_profile(path, T, q, nlay=5, o3=1e-4, gas=1.0):
    """``gas`` multiplies every amount."""
    p_int = np.linspace(0.0, 1e5, nlay + 1)
    amounts = {"H2O": q * np.linspace(0.01, 1.0, nlay) ** 3, "CO2": 4e-4, "O3": o3, "CH4": 2e-5}
    np.savez(path, air_pressure=0.5 * (p_int[1:] + p_int[:-1]),
             air_pressure_on_interface_levels=p_int, air_temperature=T - 80.0 + np.linspace(0, 75, nlay),
             surface_temperature=T, gravity=9.8, heat_capacity=1004.0, dry_air_molar_mass=28.97,
             **{GAS_STATE_NAME[g]: gas * x for g, x in amounts.items()})


@pytest.fixture
def here(tmp_path, monkeypatch, synthetic_absorption):
    """A directory with the profiles, and no shared cache."""
    monkeypatch.setattr(absorption, "CACHE_DIR", tmp_path / "cache")
    write_profile(tmp_path / "warm.npz", 300.0, 0.015)
    write_profile(tmp_path / "cold.npz", 260.0, 0.001)
    write_profile(tmp_path / "moist.npz", 305.0, 0.02, nlay=6)
    write_profile(tmp_path / "dry.npz", 280.0, 1e-5, nlay=4)
    write_spectrum(tmp_path / "drops.npz", [500.0, 640.0, 660.0, 800.0], [30.0, 60.0, 150.0, 90.0])
    return tmp_path


@pytest.fixture
def cloudy_here(here):
    """With so little gas that clouds are seen from the top and the surface, and
    a layer above 100 hPa besides the top one, so that every group is there."""
    write_profile(here / "warm.npz", 300.0, 0.015, 21, gas=1e-3)
    write_profile(here / "cold.npz", 260.0, 0.001, 21, gas=1e-3)
    write_profile(here / "moist.npz", 305.0, 0.02, 25, gas=1e-3)
    return here


def go(here, text, out="front", jobs=1):
    (here / "small.toml").write_text(text)
    assert main(["optimize", str(here / "small.toml"), "--out", str(here / out),
                 "--jobs", str(jobs)]) == 0
    with open(here / out / "front.csv", newline="") as f:
        return list(csv.DictReader(f))


def in_sample(rows):
    """What the held-out columns may not change."""
    return [{k: v for k, v in r.items() if "held-out" not in k and k != "within tolerance"}
            for r in rows]


def fronts(rows):
    out = {}
    for r in rows:
        out.setdefault((r["axis set"], r["one g or per band"]), []).append(r)
    return out


def test_three_gases_with_two_axis_sets(here, capsys):
    rows = go(here, THREE + HELD_OUT)
    assert set(fronts(rows)) == {(a, b) for a in ("H2O", "H2O, CO2") for b in ("one g", "per band")}
    d = here / "front"
    assert {p.name for p in d.iterdir()} == {
        "front.csv", "front.md", "front.png", "interval_table_H2O.npz",
        "interval_table_H2O_CO2.npz", "recipes"}
    # beside H2O alone, CO2 is stored apart too, which CORK cannot hold
    written = {r["axis set"] for r in rows if r["recipe path"]}
    assert written == {"H2O, CO2"}
    assert len(list((d / "recipes").iterdir())) == sum(bool(r["recipe path"]) for r in rows)
    text = (d / "front.md").read_text()
    (line,) = (x for x in text.splitlines() if x.startswith("- Axes") and "layouts picked" in x)
    picked = sum(r["one g or per band"] == "one g" and r["axis set"] == "H2O" for r in rows)
    skipped, of = map(int, re.search(r"for (\d+) of (\d+) layouts picked", line).groups())
    assert skipped == of and 1 < of <= min(picked, 12)
    assert line.startswith("- Axes H2O,") and "CO2" in line and "takes only O3, CH4, N2O" in line
    assert all(r["error on held-out columns"] for r in rows)
    out = capsys.readouterr().out
    assert out.count("cite:") == 1 and "and recipes/" in out
    for stage in ("absorption", "candidate edges", "interval errors", "search"):
        assert stage in out


def test_recipes_with_a_separate_gas_store_it_where_the_front_says(here):
    rows = go(here, THREE + 'axis_sets = [["H2O", "CO2"]]\n')
    rows = [r for r in rows if r["recipe path"]]
    assert len(rows) > 1
    for row in rows:
        r = load(str(here / "front" / row["recipe path"]))
        stored = json.loads(row["gases stored per band"])
        assert r.minor_gases == {"O3": [b for b, gases in enumerate(stored) if gases == ["O3"]]}
        assert r.unplaced_gases == ()


def test_one_gas_and_no_axis(here, capsys):
    rows = go(here, ONE)
    assert set(fronts(rows)) == {("none", "one g"), ("none", "per band")}
    assert (here / "front" / "interval_table_none.npz").exists()
    assert "layouts picked" not in (here / "front" / "front.md").read_text()
    written = [r for r in rows if r["recipe path"]]
    assert written and all(r["one g or per band"] == "one g" for r in written)
    for row in written:
        r = load(str(here / "front" / row["recipe path"]))
        assert r.minor_gases == {"CH4": list(range(r.n_band))} and r.h2o_vmr_grid is None
        assert row["gases stored per band"] == json.dumps([["CH4"]] * r.n_band)
    from climt import CorkLongwaveRadiation     # the table loads, and asks for no humidity
    lw = CorkLongwaveRadiation(optics="correlated_k",
                               table=cork_build.build(r, str(here / "built")))
    assert GAS_STATE_NAME["CH4"] in lw.input_properties
    assert "specific_humidity" not in lw.input_properties


def test_every_recipe_loads_and_drops_the_optimize_section(here, capsys):
    rows = go(here, TWO + HELD_OUT)
    assert "and recipes/" in capsys.readouterr().out
    by_path = {r["recipe path"]: r for r in rows if r["recipe path"]}
    written = list((here / "front" / "recipes").glob("*.toml"))
    assert {f"recipes/{p.name}" for p in written} == set(by_path) and written
    for p in written:
        r, row = load(str(p)), by_path[f"recipes/{p.name}"]
        assert "optimize" not in r.raw
        assert (row["axis set"], row["one g or per band"]) == ("H2O, CO2", "one g")
        assert r.ngpt * r.n_band == int(row["total g-points"])
        assert r.band_edges.tolist() == json.loads(row["edges"])
        assert p.stem.endswith(f"_{float(row['cost']):.2f}")
    table = cork_build.build(r, str(here / "built"))
    with netcdf_file(table, mmap=False) as f:
        assert f.variables["k_coefficients"].shape[1:3] == (r.n_band, r.ngpt)
        limits = f.variables["band_wavenumber_limits"].data
        np.testing.assert_allclose(limits[:, 0], r.band_edges[:-1])


def test_a_second_run_replaces_the_recipes_of_the_first(here):
    go(here, TWO)
    before = set((here / "front" / "recipes").iterdir())
    mine = here / "front" / "recipes" / "mine.toml"
    mine.write_text("kept")
    go(here, TWO.replace("n_cells = 6", "n_cells = 2").replace("max_gpoints = 12",
                                                               "max_gpoints = 2"))
    after = set((here / "front" / "recipes").iterdir())
    assert mine in after and before - after


def test_a_gas_no_band_stores_is_left_out_of_the_recipe(here):
    for name, T in (("warm", 300.0), ("cold", 260.0)):
        write_profile(here / f"{name}.npz", T, 0.01, o3=1e-16)
    rows = go(here, THREE + 'axis_sets = [["H2O", "CO2"]]\n')
    paths = [r["recipe path"] for r in rows if r["recipe path"]]
    assert paths
    r = load(str(here / "front" / paths[0]))
    assert set(r.lines) == {"H2O", "CO2"} and any("O3" in n for n in r.notes)


def test_front_is_non_dominated(here):
    for rows in fronts(go(here, THREE + HELD_OUT)).values():
        cost, error = ([float(r[k]) for r in rows] for k in ("cost", "error on searched columns"))
        assert all(a < b for a, b in zip(cost, cost[1:]))
        # the file has four digits: a gain smaller than that looks like none
        assert all(a >= b for a, b in zip(error, error[1:]))


def test_held_out_columns_do_not_change_the_layouts(here):
    """Nor the candidate edges, nor where a gas is stored."""
    one = go(here, THREE + HELD_OUT, "one")
    two = go(here, THREE + 'profiles_held_out = ["dry.npz", "moist.npz"]\n', "two")
    assert in_sample(one) == in_sample(two)
    assert [r["error on held-out columns"] for r in one] != [
        r["error on held-out columns"] for r in two]


def test_clouds_are_a_group_of_their_own(cloudy_here):
    here = cloudy_here
    plain = go(here, THREE + HELD_OUT)
    rows = go(here, THREE + HELD_OUT + CLOUDS, "cloudy")
    assert {r["clouds (held-out)"] for r in plain} == {""}
    assert min(float(r["clouds (held-out)"]) for r in rows) > 0.005
    a, b = (np.load(here / d / "interval_table_H2O_CO2.npz") for d in ("front", "cloudy"))
    assert [*a["states"], "low", "thin"] == list(b["states"])
    assert a["clouds"].tolist() == [] and b["clouds"].tolist() == ["low", "thin"]
    n = a["states"].size
    # summed over other cells: the clouds had a part in the candidate edges
    np.testing.assert_allclose(b["lbl_search"][:, :n], a["lbl_search"], rtol=1e-13)
    assert np.abs(b["lbl_search"][:, n:] - b["lbl_search"][:, :1])[..., [0, -1]].min() > 0.1
    text = (here / "cloudy" / "front.md").read_text()
    assert "low, thin" in text and "1 W m-2 for the flux under each cloud" in text
    assert "loud" not in (here / "front" / "front.md").read_text()


def test_the_cloud_tolerance_reaches_the_front(cloudy_here):
    """A very large tolerance leaves the group with no error; it still counts in the mean."""
    edges = "candidate_edges_cm1 = [600.0, 620.0, 640.0, 660.0, 680.0, 700.0]\n"
    loose = go(cloudy_here,
               TWO + edges + "tolerances = {cloudy_flux_W_m2 = 1e9}\n" + HELD_OUT + CLOUDS)
    assert max(float(r["clouds (held-out)"]) for r in loose) < 1e-6

    def layout(r):
        return r["axis set"], r["edges"], r["g per band"]

    plain = {layout(r): r for r in go(cloudy_here, TWO + edges + HELD_OUT, "plain")}
    both = [(r, plain[layout(r)]) for r in loose if layout(r) in plain]
    assert both
    for r, p in both:
        a, b = (float(x["error on held-out columns"]) for x in (r, p))
        assert all(r[f"{g} (held-out)"] for g in GROUPS)
        assert a == pytest.approx(5 / 6 * b, rel=1e-3)


@pytest.mark.parametrize("old, new, match", [
    ("p_top_Pa = 7e4, p_bottom_Pa = 1e5", "p_top_Pa = 1.1e5, p_bottom_Pa = 1.2e5",
     "cloud low.*profile warm"),
    ('"drops.npz"', '"narrow.npz"', "narrow.npz.*610 to 800")])
def test_wrong_clouds_are_errors_before_any_work(here, monkeypatch, old, new, match):
    write_spectrum(here / "narrow.npz", [610.0, 800.0], 1.0)
    monkeypatch.setattr(run, "load_absorption", lambda *a: pytest.fail("checked too late"))
    with pytest.raises(ValueError, match=match):
        go(here, THREE + HELD_OUT + CLOUDS.replace(old, new))


def test_nothing_held_out(here):
    rows = go(here, THREE)
    assert in_sample(rows) == in_sample(go(here, THREE + HELD_OUT, "with"))
    assert all(r["error on held-out columns"] == r["top (held-out)"] == "" for r in rows)
    assert {r["within tolerance"] for r in rows} <= {"yes", "no"}
    text = (here / "front" / "front.md").read_text()
    assert "Nothing was held out" in text


def scheme(here, change=lambda flux: flux, drop=None, label="other scheme", without=()):
    """The line-by-line fluxes of the last run as another scheme's, columns and
    states in reverse order."""
    d = np.load(here / "front" / "interval_table_H2O_CO2.npz")
    names = [str(x) for k in ("profiles_search", "profiles_held_out") for x in d[k]]
    longest = max(d[k].shape[-1] for k in ("lbl_search", "lbl_held_out"))
    flux = np.full((len(names), len(d["states"]), longest + 1), np.nan)
    c = 0
    for key in ("lbl_search", "lbl_held_out"):
        for f in d[key]:
            flux[c, :, :f.shape[-1]] = f
            c += 1
    keep = [k for k, name in enumerate(names) if name != drop][::-1]
    states = [k for k, name in enumerate(d["states"]) if name not in without][::-1]
    np.savez(here / "scheme.npz", net_flux=change(flux)[keep][:, states],
             profile=np.array(names)[keep], state=d["states"][states], label=label)
    return 'reference_scheme = "scheme.npz"\n'


def test_reference_scheme(here):
    """One equal to line-by-line scores zero, so no layout is closer; one far
    off is beaten in every group. Neither changes the front."""
    plain = go(here, THREE + HELD_OUT)
    line = scheme(here)
    rows = go(here, THREE + line + HELD_OUT, "exact")
    assert rows == plain
    text = (here / "exact" / "front.md").read_text()
    assert "other scheme: 0.00 on the held-out columns, 0.00 on the searched" in text
    assert "| all groups |" not in text and "| none |" in text

    line = scheme(here, lambda f: f * np.linspace(1.5, 3.0, f.shape[-1]))
    rows = go(here, THREE + line + HELD_OUT, "far")
    assert rows == plain
    assert "| all groups |" in (here / "far" / "front.md").read_text()


@pytest.mark.parametrize("change, match", [
    (dict(drop="moist"), "moist"),
    (dict(change=lambda f: np.where(np.arange(8) < 3, f, np.nan)), "warm|cold|moist"),
    (dict(change=lambda f: np.nan_to_num(f)), "warm|cold|moist")])
def test_reference_scheme_that_does_not_cover_the_columns_is_an_error(here, monkeypatch, change,
                                                                      match):
    go(here, THREE + HELD_OUT)
    line = scheme(here, **change)
    monkeypatch.setattr(run, "load_absorption", lambda *a: pytest.fail("checked too late"))
    with pytest.raises(ValueError, match=match):
        go(here, THREE + line + HELD_OUT, "no")


def table_of(text):
    """Rows of the first table of a front.md."""
    lines = [x for x in text.splitlines() if x.startswith("|")]
    end = next((k for k, x in enumerate(lines[2:], 2) if x.startswith("| bands")), len(lines))
    head, _, *body = [[c.strip() for c in x.strip("|").split("|")] for x in lines[:end]]
    return [dict(zip(head, row)) for row in body]


def test_a_reference_scheme_with_clouds_is_compared_on_all_groups(cloudy_here):
    here = cloudy_here
    plain = go(here, THREE + HELD_OUT + CLOUDS)
    # a large error that differs between the states
    line = scheme(here, lambda f: (f * np.linspace(1.5, 3.0, f.shape[-1])
                                   + 3.0 * np.arange(f.shape[1])[:, None]))
    assert go(here, THREE + line + HELD_OUT + CLOUDS, "far") == plain
    text = (here / "far" / "front.md").read_text()
    assert "| all groups |" in text and "has no fluxes" not in text


def test_a_reference_scheme_without_clouds_is_compared_on_the_groups_it_has(cloudy_here):
    here = cloudy_here
    plain = go(here, THREE + HELD_OUT + CLOUDS)
    line = scheme(here, lambda f: f + 0.5 * np.cos(np.arange(f.shape[-1])), without=("low", "thin"))
    rows = go(here, THREE + line + HELD_OUT + CLOUDS, "with")
    assert rows == plain
    text = (here / "with" / "front.md").read_text()
    assert "other scheme has no fluxes for the clouds" in text
    first = [r for r in rows if (r["axis set"], r["one g or per band"]) == ("H2O", "one g")]
    table = table_of(text)
    assert len(table) == len(first)
    for row, r in zip(table, first):
        mean = np.mean([float(r[f"{g} (held-out)"]) for g in GROUPS if g != "clouds"])
        assert float(row["held-out without clouds"]) == pytest.approx(mean, abs=0.0051)
        assert "clouds" not in row["closer than other scheme in"]
    # what the scheme scores in a run without clouds
    alone = go(here, THREE + line + HELD_OUT, "alone")
    said = (here / "alone" / "front.md").read_text()
    score = re.search(r"other scheme: ([\d.]+) on the held-out columns, ([\d.]+) on the searched", said)
    assert score.group(0) in text and alone != rows


def test_a_reference_scheme_with_some_of_the_clouds_is_an_error(here):
    go(here, THREE + HELD_OUT + CLOUDS)
    line = scheme(here, without=("thin",))
    with pytest.raises(ValueError, match="cloud.*low.*not thin"):
        go(here, THREE + line + HELD_OUT + CLOUDS, "no")


def upside_down(flux):
    """Surface first: each column's own interfaces reversed, the NaN stay last."""
    out = flux.copy()
    for index in np.ndindex(flux.shape[:-1]):
        n = np.isfinite(flux[index]).sum()
        out[index][:n] = flux[index][:n][::-1]
    return out


@pytest.mark.parametrize("change, match", [
    (upside_down, "reversed in the vertical"),
    (lambda f: -f, "opposite sign"),
    (lambda f: -upside_down(f), "reversed in the vertical and has the opposite sign")])
def test_a_reference_scheme_the_wrong_way_round_is_an_error(here, monkeypatch, change, match):
    go(here, THREE + HELD_OUT)
    line = scheme(here, change)
    monkeypatch.setattr(run, "search_front", lambda *a: pytest.fail("checked too late"))
    with pytest.raises(ValueError, match=match):
        go(here, THREE + line + HELD_OUT, "no")


def test_a_reference_scheme_with_a_large_error_is_accepted(here):
    """20 W m-2 too much upward at the top, falling smoothly to none at the surface."""
    go(here, THREE + HELD_OUT)
    line = scheme(here, lambda f: f + 20.0 * np.cos(0.5 * np.pi * np.arange(8) / 7.0) ** 2)
    go(here, THREE + line + HELD_OUT, "wrong")
    assert "other scheme" in (here / "wrong" / "front.md").read_text()


def test_a_run_that_fails_keeps_the_previous_front(here, monkeypatch):
    go(here, TWO)
    d = here / "front"

    def outputs():
        paths = [d / "front.csv", d / "front.md", d / "interval_table_H2O_CO2.npz",
                 *sorted((d / "recipes").iterdir())]
        return {p.name: p.read_bytes() for p in paths}

    before = outputs()
    assert len(before) > 3
    calls, real = [], run.search_front

    def fails_after_the_first_front(*args):
        calls.append(1)
        if len(calls) > 2:          # a front is two searches
            raise RuntimeError("the run died")
        return real(*args)

    monkeypatch.setattr(run, "search_front", fails_after_the_first_front)
    with pytest.raises(RuntimeError, match="died"):
        go(here, TWO.replace("n_cells = 6", "n_cells = 2"))
    assert outputs() == before


def test_reference_scheme_missing_a_state_is_an_error(here):
    go(here, THREE + HELD_OUT)
    line = scheme(here)
    with pytest.raises(ValueError, match="4 x CO2"):
        go(here, THREE + line + HELD_OUT + "perturbations = {CO2 = [4.0]}\n", "no")


def test_warning_when_the_held_out_error_is_much_larger(here):
    """Without a separate gas: its overlap errs alike in all columns here."""
    write_profile(here / "moist.npz", 360.0, 0.3)
    with pytest.warns(UserWarning, match="more search profiles"):
        go(here, TWO + HELD_OUT)
    assert "more search profiles" in (here / "front" / "front.md").read_text()


def test_the_repeat_is_twice_as_wide_for_one_g_and_half_for_g_per_band(here, monkeypatch):
    widths, real = [], run.search_front

    def spy(v, slices, settings, per_band_g, *args):
        widths.append((per_band_g, settings.beam_width))
        return real(v, slices, settings, per_band_g, *args)

    monkeypatch.setattr(run, "search_front", spy)
    go(here, ONE)
    assert sorted(widths) == [(False, 20), (False, 40), (True, 10), (True, 20)]
    text = (here / "front" / "front.md").read_text()
    assert "repeated at twice that width (40)" in text
    assert "repeated at half (10)" in text
    assert "Convergence, against width 40:" in text
    assert "Convergence, against width 10:" in text


@pytest.mark.parametrize("jobs", ["0", "5"])
def test_no_more_than_four_processes(here, jobs, capsys):
    (here / "small.toml").write_text(TWO)
    with pytest.raises(SystemExit):
        main(["optimize", str(here / "small.toml"), "--jobs", jobs])
    assert "jobs" in capsys.readouterr().err
    with pytest.raises(ValueError, match="jobs"):
        run.optimize(load(str(here / "small.toml")), here / "front", int(jobs))


def test_an_axis_without_a_grid_is_an_error_before_any_work(here, monkeypatch):
    monkeypatch.setattr(run, "load_absorption", lambda *a: pytest.fail("checked too late"))
    with pytest.raises(ValueError, match="cork.co2_vmr_grid"):
        go(here, TWO.replace(DIOXIDE, ""))


def test_default_output_directory(here, monkeypatch):
    monkeypatch.chdir(here)
    seen = []
    monkeypatch.setattr(run, "optimize", lambda recipe, out, jobs: seen.append((str(out), jobs)) or [])
    (here / "small.toml").write_text(TWO)
    main(["optimize", "small.toml"])
    assert seen == [("./spectral_build/small_front", 4)]


def test_same_front_on_two_processes(here):
    """Without a continuum: worker processes do not see the synthetic one."""
    text = ONE.replace("[cork]\n", "[cork]\ninclude_mtckd_continuum = false\n")
    assert go(here, text) == go(here, text, "two", jobs=2)


def test_interval_table_file(here):
    """Every interval once, in single precision."""
    go(here, TWO)
    d = np.load(here / "front" / "interval_table_H2O_CO2.npz")
    n = d["edges_cm1"].size - 1
    assert d["error_search"].shape[0] == n * (n + 1) // 2 == d["first_cell"].size
    assert d["error_search"].shape[2:] == d["lbl_search"].shape
    assert np.isfinite(d["error_search"]).all()
