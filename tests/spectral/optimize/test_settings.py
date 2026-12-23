import dataclasses
from pathlib import Path

import numpy as np
import pytest

from scripts.spectral.cork import build as cork_build
from scripts.spectral.optimize.settings import (SUPPORTED_AXIS_SETS, Cloud, CloudLayer,
                                                OptimizeSettings)
from scripts.spectral.recipe import load
from tests.spectral.optimize.conftest import EARTH5, TITAN, recipe_from


def test_roles_come_from_the_recipe(earth5_recipe):
    s = OptimizeSettings.from_recipe(earth5_recipe)
    assert s.runtime_gases == ("H2O", "CO2", "O3", "CH4", "N2O")
    assert s.axis_sets == [("H2O",), ("H2O", "CO2")]


def test_water_with_its_continuum_needs_an_axis(tmp_path):
    asked = EARTH5 + 'axis_sets = [["H2O"], []]\n'
    with pytest.raises(ValueError, match=r"axis_sets: \[\].*square of the amount"):
        OptimizeSettings.from_recipe(recipe_from(tmp_path, asked))
    off = "[cork]\ninclude_mtckd_continuum = false\n"
    s = OptimizeSettings.from_recipe(recipe_from(tmp_path, EARTH5.replace("[cork]\n", off)))
    assert s.axis_sets == [(), ("H2O",), ("H2O", "CO2")]
    s = OptimizeSettings.from_recipe(recipe_from(tmp_path, asked.replace("[cork]\n", off)))
    assert s.axis_sets == [("H2O",), ()]


def test_water_at_a_fixed_amount_needs_no_axis(tmp_path):
    text = TITAN.replace("composition = {}", "composition = {H2O = 0.01}").replace(
        "[lines.CH4]", "[lines.H2O]\ncutoff_cm1 = 25.0\n[lines.CH4]")
    recipe = recipe_from(tmp_path, text)
    assert recipe.include_mtckd_continuum
    assert OptimizeSettings.from_recipe(recipe).axis_sets == [()]


def test_shortwave_is_not_implemented(earth5_recipe):
    with pytest.raises(NotImplementedError, match="longwave only"):
        OptimizeSettings.from_recipe(dataclasses.replace(earth5_recipe, kind="sw"))


def test_no_water_no_axis(titan_recipe):
    s = OptimizeSettings.from_recipe(titan_recipe)
    assert s.runtime_gases == ("CH4",)
    assert s.axis_sets == [()]


def test_composition_gas_is_never_perturbed(titan_recipe_ch4_in_composition):
    s = OptimizeSettings.from_recipe(titan_recipe_ch4_in_composition)
    assert s.runtime_gases == () and s.perturbations == {}


def test_unsupported_axis_set_names_the_supported_ones(earth5_recipe):
    earth5_recipe.raw["optimize"]["axis_sets"] = [["O3"]]
    with pytest.raises(ValueError, match="H2O, CO2"):
        OptimizeSettings.from_recipe(earth5_recipe)


def test_axis_gas_must_be_a_runtime_gas(titan_recipe):
    titan_recipe.raw["optimize"]["axis_sets"] = [["H2O"]]
    with pytest.raises(ValueError, match="H2O.*not a runtime gas"):
        OptimizeSettings.from_recipe(titan_recipe)


def test_defaults(earth5_recipe):
    s = OptimizeSettings.from_recipe(earth5_recipe)
    assert s.quadratures == [(2, None), (3, None), (4, None), (5, None), (6, None), (8, None),
                             (3, (0.9, 2)), (4, (0.9, 3))]
    assert (s.n_cells, s.max_gpoints, s.beam_width) == (60, 160, 500)
    assert (s.cancellation_weight, s.drop_gas_below_W_m2) == (0.25, 0.02)
    assert s.perturbations == {g: (2.0,) for g in s.runtime_gases}
    assert s.tolerances == {"flux_W_m2": 1.0, "forcing_W_m2": 0.1,
                            "forcing_fraction": 0.03, "heating_K_day": 0.1,
                            "cloud_effect_W_m2": 1.0}
    assert s.clouds == ()
    assert s.candidate_edges_cm1 is None and s.fixed_edges_cm1 == ()
    assert s.reference_scheme is None


def test_decoupled_continuum_comes_from_the_recipe(tmp_path):
    assert not OptimizeSettings.from_recipe(recipe_from(tmp_path, EARTH5)).decouple_continuum
    text = EARTH5.replace("[cork]\n", "[cork]\ndecouple_continuum = true\n")
    assert OptimizeSettings.from_recipe(recipe_from(tmp_path, text)).decouple_continuum


def test_paths_resolve_against_the_recipe(earth5_recipe, tmp_path):
    earth5_recipe.raw["optimize"]["reference_scheme"] = "rrtmg.npz"
    s = OptimizeSettings.from_recipe(earth5_recipe)
    assert [str(p) for p in s.profiles_search] == [str(tmp_path / "profiles/a.npz"), "/data/b.npz"]
    assert s.profiles_held_out == [tmp_path / "profiles/c.npz"]
    assert s.reference_scheme == tmp_path / "rrtmg.npz"


def test_given_values_replace_the_defaults(earth5_recipe):
    earth5_recipe.raw["optimize"].update(
        axis_sets=[["H2O"]], quadratures=[2, [3, 0.9, 2]],
        perturbations={"O3": [0.0], "CO2": [2, 4]}, tolerances={"flux_W_m2": 0.5},
        candidate_edges_cm1=[10, 600, 700, 3250], fixed_edges_cm1=[700], n_cells=10)
    s = OptimizeSettings.from_recipe(earth5_recipe)
    assert s.axis_sets == [("H2O",)] and s.quadratures == [(2, None), (3, (0.9, 2))]
    assert s.perturbations["O3"] == (0.0,) and s.perturbations["CO2"] == (2.0, 4.0)
    assert s.perturbations["CH4"] == (2.0,)
    assert s.tolerances["flux_W_m2"] == 0.5 and s.tolerances["heating_K_day"] == 0.1
    np.testing.assert_array_equal(s.candidate_edges_cm1, [10, 600, 700, 3250])
    assert s.fixed_edges_cm1 == (700.0,) and s.n_cells == 10


@pytest.mark.parametrize("change, match", [
    ({"n_cell": 5}, r"optimize\.n_cell"),
    ({"tolerances": {"flux": 1.0}}, r"optimize\.tolerances\.flux"),
    ({"tolerances": {"flux_W_m2": 0.0}}, r"optimize\.tolerances\.flux_W_m2"),
    ({"perturbations": {"SO2": [2.0]}}, "SO2.*not a runtime gas"),
    ({"perturbations": {"CO2": [1.0]}}, r"optimize\.perturbations\.CO2"),
    ({"perturbations": {"CO2": [-1.0]}}, r"optimize\.perturbations\.CO2"),
    ({"perturbations": {"CO2": [2, 2.0]}}, r"optimize\.perturbations\.CO2"),
    ({"perturbations": [2.0]}, r"optimize\.perturbations"),
    ({"quadratures": []}, r"optimize\.quadratures"),
    ({"quadratures": [0]}, r"optimize\.quadratures"),
    ({"quadratures": [[3, 0.9, 3]]}, r"optimize\.quadratures"),
    ({"quadratures": [2, 2]}, r"optimize\.quadratures"),
    ({"axis_sets": []}, r"optimize\.axis_sets"),
    ({"profiles_search": []}, r"optimize\.profiles_search"),
    ({"profiles_search": "a.npz"}, r"optimize\.profiles_search"),
    ({"profiles_held_out": ["profiles/x/../a.npz"]}, "both.*a.npz"),
    ({"profiles_search": ["a.npz", "./a.npz"]}, "twice"),
    ({"candidate_edges_cm1": [10, 700, 600, 3250]}, r"optimize\.candidate_edges_cm1"),
    ({"candidate_edges_cm1": [10, 600]}, r"optimize\.candidate_edges_cm1"),
    ({"fixed_edges_cm1": [5000]}, r"optimize\.fixed_edges_cm1"),
    ({"candidate_edges_cm1": [10, 600, 3250], "fixed_edges_cm1": [700]},
     r"optimize\.fixed_edges_cm1"),
    ({"n_cells": 0}, r"optimize\.n_cells"),
    ({"beam_width": 2.5}, r"optimize\.beam_width"),
    ({"cancellation_weight": -0.1}, r"optimize\.cancellation_weight"),
])
def test_bad_values_are_named(earth5_recipe, change, match):
    earth5_recipe.raw["optimize"].update(change)
    with pytest.raises(ValueError, match=match):
        OptimizeSettings.from_recipe(earth5_recipe)


def test_recipe_without_the_section(titan_recipe):
    del titan_recipe.raw["optimize"]
    with pytest.raises(ValueError, match=r"\[optimize\]"):
        OptimizeSettings.from_recipe(titan_recipe)


def test_socrates_recipe_refuses_the_section(tmp_path):
    text = TITAN.replace('"cork"', '"socrates"', 1).replace("[cork]", "[socrates]")
    with pytest.raises(ValueError, match=r"\[optimize\].*CORK"):
        recipe_from(tmp_path, text)


def test_line_table_without_a_place_needs_the_section(tmp_path):
    with pytest.raises(ValueError, match=r"\[lines\.O3\].*not an absorber"):
        recipe_from(tmp_path, EARTH5.split("[optimize]")[0])


def test_build_ignores_the_section(titan_recipe_ch4_in_composition, tmp_path):
    plain = tmp_path / "plain.toml"
    plain.write_text(TITAN.replace("composition = {}", "composition = {CH4 = 0.05}")
                     .split("[optimize]")[0])
    (a,) = cork_build.kappa_call_args(titan_recipe_ch4_in_composition)
    (b,) = cork_build.kappa_call_args(load(str(plain)))
    assert a.keys() == b.keys()
    for k in a:
        np.testing.assert_equal(a[k], b[k])


def test_build_refuses_a_gas_the_table_would_leave_out(earth5_recipe, tmp_path):
    with pytest.raises(ValueError, match="O3, CH4, N2O"):
        cork_build.build(earth5_recipe, str(tmp_path / "out"))


def test_line_files_resolve_for_every_gas(earth5_recipe, synthetic_hitran, monkeypatch):
    monkeypatch.setattr(cork_build.mtckd, "mtckd_path", lambda: None)
    recipe, _ = cork_build.resolve_data(earth5_recipe)
    assert recipe.unplaced_gases == ("O3", "CH4", "N2O")
    assert all(s.sha256 for s in recipe.lines.values())


def test_supported_axis_sets():
    assert SUPPORTED_AXIS_SETS == ((), ("H2O",), ("H2O", "CO2"))


CLOUDS = """
[[optimize.clouds]]
name = "low"
layers = [{spectrum = "drops.npz", p_top_Pa = 8e4, p_bottom_Pa = 9e4, water_path_kg_m2 = 0.02}]
[[optimize.clouds]]
name = "deep"
layers = [
    {spectrum = "drops.npz", p_top_Pa = 6e4, p_bottom_Pa = 9.5e4, water_path_kg_m2 = 0.2},
    {spectrum = "/data/crystals.npz", p_top_Pa = 0, p_bottom_Pa = 5.5e4, water_path_kg_m2 = 1},
]
"""


def test_clouds_are_read_in_order(tmp_path):
    s = OptimizeSettings.from_recipe(recipe_from(tmp_path, EARTH5 + CLOUDS))
    drops = tmp_path / "drops.npz"
    assert s.clouds == (
        Cloud("low", (CloudLayer(drops, 8e4, 9e4, 0.02),)),
        Cloud("deep", (CloudLayer(drops, 6e4, 9.5e4, 0.2),
                       CloudLayer(Path("/data/crystals.npz"), 0.0, 5.5e4, 1.0))))


@pytest.mark.parametrize("old, new, match", [
    ('name = "low"', 'name = "low"\nfraction = 0.5', "clouds.*fraction"),
    ('name = "low"', "", "name"),
    ('name = "low"', 'name = ""', "name"),
    ('name = "low"', 'name = "deep"', "two clouds.*deep"),
    ('name = "low"', 'name = "base"', "base.*gas state"),
    ('name = "low"', 'name = "2 x CO2"', "2 x CO2.*gas state"),
    ("p_top_Pa = 8e4", "p_top_Pa = 9e4", "low.*p_top_Pa"),
    ("p_top_Pa = 8e4, ", "", "low.*p_top_Pa"),
    ("water_path_kg_m2 = 0.02", "water_path_kg_m2 = 0.0", "low.*water_path_kg_m2"),
    ("water_path_kg_m2 = 0.02", "water_path_kg_m2 = 0.02, fraction = 1.0", "low.*fraction"),
])
def test_wrong_clouds_are_errors(tmp_path, old, new, match):
    assert old in CLOUDS
    with pytest.raises(ValueError, match=match):
        OptimizeSettings.from_recipe(recipe_from(tmp_path, EARTH5 + CLOUDS.replace(old, new, 1)))


def test_a_cloud_without_layers_is_an_error(tmp_path):
    with pytest.raises(ValueError, match="thin.*layers"):
        OptimizeSettings.from_recipe(recipe_from(
            tmp_path, EARTH5 + 'clouds = [{name = "thin", layers = []}]\n'))


def test_the_cloud_tolerance_is_set_like_the_others(tmp_path):
    s = OptimizeSettings.from_recipe(recipe_from(
        tmp_path, EARTH5 + "tolerances = {cloud_effect_W_m2 = 2.5}\n"))
    assert s.tolerances["cloud_effect_W_m2"] == 2.5 and s.tolerances["flux_W_m2"] == 1.0
