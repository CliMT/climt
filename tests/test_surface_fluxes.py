from datetime import timedelta
from pathlib import Path
import re

import numpy as np
import pytest
import sympl
from sympl import get_constant
from sympl._core.backend import DataArrayBackend

from climt import BucketHydrology, get_default_state, get_grid
from climt._core.surface_fluxes import (
    bulk_flux_derivatives,
    bulk_fluxes,
    lowest_level_air_density,
    lowest_level_wind_speed,
)


def _cp():
    return get_constant("heat_capacity_of_dry_air_at_constant_pressure",
                        "J kg^-1 K^-1")


def test_bulk_sensible_heat_matches_reference():
    c = 0.0011
    U = 5.0
    Ts, Ta = 300.0, 295.0
    out = bulk_fluxes(np.array([U]), np.array([Ts]), np.array([Ta]),
                      np.array([0.02]), np.array([0.01]),
                      air_density=np.array([1.2]), bulk_coefficient=c)
    expected_shf = 1.2 * _cp() * c * U * (Ts - Ta)  # rho*cp*c*U*dT
    assert np.isclose(out["sensible_heat_flux"][0], expected_shf)
    assert out["latent_heat_flux"][0] > 0.0
    expected_mass = 1.2 * c * U * (0.02 - 0.01)
    assert np.isclose(out["evaporative_mass_flux"][0], expected_mass)
    rho_w = get_constant("density_of_liquid_water", "kg m^-3")
    assert np.isclose(out["evaporation_rate"][0], expected_mass / rho_w)


def test_sensible_heat_zero_when_no_gradient():
    out = bulk_fluxes(np.array([5.0]), np.array([300.0]), np.array([300.0]),
                      np.array([0.01]), np.array([0.01]),
                      air_density=np.array([1.2]), bulk_coefficient=0.0011)
    assert np.isclose(out["sensible_heat_flux"][0], 0.0)
    assert np.isclose(out["latent_heat_flux"][0], 0.0)
    assert np.isclose(out["evaporation_rate"][0], 0.0)


def _lowest(state, name, dims):
    return np.asarray(state[name].isel(mid_levels=0).transpose(*dims).values)


def test_bulk_fluxes_equal_bucket_on_sea_bit_for_bit():
    # Another test module may leave a non-xarray backend set at import time;
    # conftest restores the backend after this test.
    sympl.set_backend(DataArrayBackend())
    comp = BucketHydrology()
    state = get_default_state([comp], grid_state=get_grid(nx=32, ny=16, nz=10))
    state["area_type"].values[:] = "sea"
    rng = np.random.default_rng(42)
    for name, lo, hi in [("northward_wind", -10, 10), ("eastward_wind", -10, 10),
                         ("air_temperature", 260, 300),
                         ("specific_humidity", 0.0, 0.015)]:
        state[name].values[:] = rng.uniform(lo, hi, state[name].shape)
    state["surface_temperature"].values[:] = rng.uniform(
        260, 305, state["surface_temperature"].shape)
    state["surface_specific_humidity"].values[:] = rng.uniform(
        0.0, 0.02, state["surface_specific_humidity"].shape)
    diags, _ = comp(state, timedelta(minutes=30))

    dims = state["surface_temperature"].dims
    v0 = _lowest(state, "northward_wind", dims)
    u0 = _lowest(state, "eastward_wind", dims)
    t0 = _lowest(state, "air_temperature", dims)
    q0 = _lowest(state, "specific_humidity", dims)
    p0 = _lowest(state, "air_pressure", dims)
    ts = np.asarray(state["surface_temperature"].values)
    qs = np.asarray(state["surface_specific_humidity"].values)
    out = bulk_fluxes(lowest_level_wind_speed(v0, u0), ts, t0, qs, q0,
                      lowest_level_air_density(p0, t0), bulk_coefficient=0.0011)

    def b(name):
        return np.asarray(diags[name].transpose(*dims).values)
    assert np.array_equal(out["sensible_heat_flux"],
                          b("surface_upward_sensible_heat_flux"))
    assert np.array_equal(out["latent_heat_flux"],
                          b("surface_upward_latent_heat_flux"))
    assert np.array_equal(out["evaporation_rate"], b("evaporation_rate"))


def test_latent_heat_and_evaporation_consistent():
    L = get_constant("latent_heat_of_condensation", "J kg^-1")
    rho_w = get_constant("density_of_liquid_water", "kg m^-3")
    rng = np.random.default_rng(0)
    out = bulk_fluxes(rng.uniform(1, 10, 50), 300.0, 295.0,
                      rng.uniform(0.01, 0.02, 50), 0.005, 1.2,
                      bulk_coefficient=0.0011)
    np.testing.assert_allclose(L * out["evaporation_rate"] * rho_w,
                               out["latent_heat_flux"], rtol=1e-15)


def test_default_constants_are_climt_constants():
    L = get_constant("latent_heat_of_condensation", "J kg^-1")
    out = bulk_fluxes(np.array([5.0]), np.array([300.0]), np.array([290.0]),
                      np.array([0.02]), np.array([0.01]), np.array([1.2]),
                      bulk_coefficient=0.0011)
    mass = 1.2 * 0.0011 * 5.0 * (0.02 - 0.01)
    assert out["latent_heat_flux"][0] == L * mass
    assert out["sensible_heat_flux"][0] == 1.2 * _cp() * 0.0011 * 5.0 * 10.0


def test_bulk_fluxes_requires_coefficient():
    with pytest.raises(TypeError):
        bulk_fluxes(
            np.array([5.0]),
            np.array([300.0]),
            np.array([295.0]),
            np.array([0.02]),
            np.array([0.01]),
            np.array([1.2]),
        )
    with pytest.raises(TypeError):
        bulk_flux_derivatives(
            np.array([5.0]),
            np.array([1.2]),
            np.array([1e-3]),
        )


def test_bulk_stress_values():
    from climt._core.surface_fluxes import bulk_conductance, bulk_stress

    wind = np.array([5.0, 10.0])
    u = np.array([3.0, -6.0])
    v = np.array([4.0, 8.0])
    rho = np.array([1.2, 0.9])
    c_m = np.array([0.0011, 0.0020])

    cond = bulk_conductance(rho, c_m, wind)
    np.testing.assert_array_equal(cond, rho * c_m * wind)

    east, north = bulk_stress(wind, u, v, rho, c_m)
    np.testing.assert_array_equal(east, rho * c_m * wind * u)
    np.testing.assert_array_equal(north, rho * c_m * wind * v)


def test_bulk_fluxes_accepts_array_coefficient_and_heat_capacity():
    wind = np.array([5.0, 8.0])
    ts = np.array([300.0, 290.0])
    ta = np.array([295.0, 292.0])
    qs = np.array([0.02, 0.01])
    qa = np.array([0.01, 0.012])
    rho = np.array([1.2, 1.0])
    c_h = np.array([0.0011, 0.0025])
    cp = 1050.0
    lv = 2.4e6

    out = bulk_fluxes(
        wind, ts, ta, qs, qa, rho,
        bulk_coefficient=c_h, latent_heat=lv, heat_capacity=cp,
    )
    np.testing.assert_array_equal(
        out["sensible_heat_flux"], rho * cp * c_h * wind * (ts - ta)
    )
    np.testing.assert_array_equal(
        out["latent_heat_flux"], lv * (rho * c_h * wind * (qs - qa))
    )


def test_no_duplicate_bulk_formula_in_components():
    pattern = re.compile(r"rho.*\* *C.*\* *wind|conductance_h \*")
    components_dir = Path(__file__).resolve().parents[1] / "climt" / "_components"
    hits = []
    for path in sorted(components_dir.rglob("*.py")):
        for lineno, line in enumerate(path.read_text().splitlines(), start=1):
            if pattern.search(line):
                rel = path.relative_to(components_dir.parents[1])
                hits.append(f"{rel}:{lineno}: {line.strip()}")
    assert not hits, "Duplicate bulk formula found:\n" + "\n".join(hits)


def test_bulk_fluxes_with_explicit_constants_skips_registry(monkeypatch):
    def fail(*args, **kwargs):
        pytest.fail("registry lookup called with explicit constants")

    monkeypatch.setattr("climt._core.surface_fluxes.get_constant", fail)
    monkeypatch.setattr("climt._core.surface_fluxes.get_condensible_constants", fail)
    monkeypatch.setattr("sympl.get_constant", fail)

    out = bulk_fluxes(
        np.array([5.0]),
        np.array([300.0]),
        np.array([295.0]),
        np.array([0.02]),
        np.array([0.01]),
        np.array([1.2]),
        bulk_coefficient=0.0011,
        latent_heat=2.5e6,
        heat_capacity=1004.0,
        liquid_density=1000.0,
    )
    expected_mass = 1.2 * 0.0011 * 5.0 * (0.02 - 0.01)
    assert out["sensible_heat_flux"][0] == 1.2 * 1004.0 * 0.0011 * 5.0 * 5.0
    assert out["latent_heat_flux"][0] == 2.5e6 * expected_mass
    assert out["evaporation_rate"][0] == expected_mass / 1000.0


@pytest.mark.parametrize(
    "component_name",
    ["SimplePhysics", "StableBoundaryLayer", "SimpleBoundaryLayer"],
)
def test_components_make_no_registry_lookups_in_array_call(monkeypatch, component_name):
    import climt

    sympl.set_backend(DataArrayBackend())
    comp = getattr(climt, component_name)()
    state = get_default_state([comp], grid_state=get_grid(nx=2, ny=2, nz=10))
    if component_name == "SimpleBoundaryLayer":
        state["surface_roughness_length"].values[:] = 3.21e-5
    raw_state = {
        k: np.asarray(v.values) for k, v in state.items() if k != "time"
    }
    raw_state = {
        k: (v.reshape(v.shape[0], -1) if v.ndim == 3 else v.reshape(-1))
        for k, v in raw_state.items()
    }

    def fail(*args, **kwargs):
        pytest.fail(f"registry lookup called during {component_name}.array_call")

    monkeypatch.setattr("climt._core.surface_fluxes.get_constant", fail)
    monkeypatch.setattr("climt._core.surface_fluxes.get_condensible_constants", fail)
    monkeypatch.setattr("sympl.get_constant", fail)

    comp.array_call(raw_state, timedelta(minutes=10))


_NEW_LIST_COMPONENTS = [
    "SecondBEST", "SurfaceLayerDiagnostics", "SurfaceLayerDrag", "LouisDrag",
    "FriersonDrag", "ReedJablonowskiDrag", "SoilProperties", "BareSoilAlbedo",
]


@pytest.mark.parametrize("component_name", _NEW_LIST_COMPONENTS)
def test_list_components_make_no_registry_lookups_in_array_call(
        monkeypatch, component_name):
    """Every new drag, soil, albedo and surface component reads constants at build."""
    import sys

    import climt
    from climt._components.simple_boundary_layer.drag import FriersonDrag
    from climt._components.simple_physics.drag import ReedJablonowskiDrag
    from climt._components.stable_boundary_layer.drag import LouisDrag
    from climt._components.surface_layer_diagnostics import SurfaceLayerDrag

    sympl.set_backend(DataArrayBackend())
    classes = {
        "FriersonDrag": FriersonDrag, "ReedJablonowskiDrag": ReedJablonowskiDrag,
        "LouisDrag": LouisDrag, "SurfaceLayerDrag": SurfaceLayerDrag,
    }
    cls = classes.get(component_name) or getattr(climt, component_name)
    comp = cls()
    grid = get_grid(nx=2, ny=2, nz=10, n_soil_interface_levels=4)
    # albedo_of_wet_soil has no registry default: SoilProperties writes it.
    donor = comp if component_name != "BareSoilAlbedo" else climt.SecondBEST()
    state = get_default_state([donor], grid_state=grid)
    if component_name == "BareSoilAlbedo":
        ref = state["surface_temperature"]
        for name, value in (("albedo_of_wet_soil", 0.12), ("soil_porosity", 0.6)):
            state[name] = ref.copy(deep=True)
            state[name].values[:] = value
            state[name].attrs["units"] = "dimensionless"
    if "area_type" in state:
        state["area_type"].values[:] = "land"
    if "surface_roughness_length" in state:
        state["surface_roughness_length"].values[:] = 3.21e-5

    def fail(*args, **kwargs):
        pytest.fail(f"registry lookup called during {component_name}.array_call")

    for module in list(sys.modules.values()):
        name = getattr(module, "__name__", "")
        if name.startswith(("climt", "sympl")):
            for attr in ("get_constant", "get_condensible_constants"):
                if attr in getattr(module, "__dict__", {}):
                    monkeypatch.setattr(module, attr, fail)

    if hasattr(comp, "output_properties"):
        comp(state, timedelta(minutes=10))
    else:
        comp(state)
