"""Tests for ``jax_parameters()`` and ``with_jax_parameters(values)`` on the five
differentiable components used by ``JaxColumnModel`` and ``JaxGCM``.
"""
from datetime import timedelta

import numpy as np
import pytest

import climt
from climt import (
    CodronOcean,
    EmanuelConvectionPython,
    HuangCondensation,
    SimCloud,
    StableBoundaryLayer,
)
from climt._components.codron_ocean.kernels import OceanParameters
from climt._components.emanuel.pure_python_v3 import EmanuelParams
from climt._components.simcloud.component import huang_q_sat
from climt._components.simcloud.condensation import CondensationParams
from climt._components.stable_boundary_layer.component import StableBoundaryLayerParams
from tests.jax_cases import emanuel_case, planet, planet_column

ALL_COMPONENTS = (
    EmanuelConvectionPython,
    HuangCondensation,
    SimCloud,
    CodronOcean,
    StableBoundaryLayer,
)


def _demo_component_and_state(cls, as_jax=False):
    """Return ``(component, state, timestep_or_None)`` for an Earth test case."""
    if as_jax:
        import jax.numpy as jnp
        xp = jnp
    else:
        xp = np

    if cls is EmanuelConvectionPython:
        comp, state, dt = emanuel_case(nlev=30, ncol=2, profile="moist", as_jax=False)
        rng = np.random.default_rng(7)
        # Cool the upper troposphere so snow microphysics and deep entrainment are active.
        state["air_temperature"] = (
            state["air_temperature"] - np.linspace(0.0, 80.0, 30)[:, None]
        )
        state["specific_humidity"][:10, :] = 0.02
        state["eastward_wind"] = rng.normal(0.0, 8.0, state["air_temperature"].shape)
        state["northward_wind"] = rng.normal(0.0, 4.0, state["air_temperature"].shape)
        state["cloud_base_mass_flux"] = np.full((2,), 0.02, dtype=np.float64)
        if as_jax:
            state = {k: xp.asarray(v) for k, v in state.items()}
        return comp, state, dt

    if cls is HuangCondensation:
        col = planet_column("earth", nlev=20, ncol=3, seed=1)
        state = {
            "air_temperature": xp.asarray(col["air_temperature"]),
            "specific_humidity": xp.asarray(col["specific_humidity"] * 3.0),
            "air_pressure": xp.asarray(col["air_pressure"]),
            "air_pressure_on_interface_levels": xp.asarray(
                col["air_pressure_on_interface_levels"]
            ),
        }
        return HuangCondensation(), state, timedelta(minutes=15)

    if cls is SimCloud:
        comp = SimCloud()
        rng = np.random.default_rng(0)
        n, nz = 20, 24
        ps = rng.uniform(9.6e4, 1.03e5, n)
        sigma = np.linspace(1.0, 0.002, nz + 1)[:, None]
        p_int = sigma * ps
        p = 0.5 * (p_int[:-1] + p_int[1:])
        t_surface = rng.uniform(240.0, 305.0, n)
        T = np.maximum(t_surface * (p / ps) ** 0.19, rng.uniform(195.0, 215.0, n))
        T = T + rng.normal(0.0, 1.0, T.shape)
        level = np.arange(nz)[:, None]
        k_jump = rng.integers(1, 5, n)
        jump = np.where(rng.random(n) < 0.5, rng.uniform(2.0, 12.0, n), 0.0)
        T = T + np.where(level >= k_jump, jump * np.exp(-(level - k_jump) / 3.0), 0.0)
        q = rng.uniform(0.3, 1.1, T.shape) * huang_q_sat(T, p, comp.params)
        omega = rng.normal(0.0, 0.1, T.shape)
        area_type = np.where(rng.random(n) < 0.7, "sea", "land")
        state = {
            "air_pressure": xp.asarray(p),
            "air_pressure_on_interface_levels": xp.asarray(p_int),
            "air_temperature": xp.asarray(T),
            "specific_humidity": xp.asarray(q),
            "surface_air_pressure": xp.asarray(ps),
            "area_type": area_type,
            "lagrangian_tendency_of_air_pressure": xp.asarray(omega),
        }
        return comp, state, None

    if cls is CodronOcean:
        comp = CodronOcean(minimum_temperature=271.15)
        # ny=16 resolves the equatorial Ekman-Sverdrup transition so ekman_friction
        # has a strong signal without finite-difference cancellation.
        grid = climt.get_grid(nx=16, ny=16)
        lat = np.asarray(grid["latitude"].values, dtype=np.float64)
        lon = np.asarray(grid["longitude"].values, dtype=np.float64)
        area_type = np.full(lat.shape, "sea", dtype=object)
        area_type[2:4, 3:6] = "land"
        lat_r = np.deg2rad(lat)
        lon_r = np.deg2rad(lon)
        ts = 285.0 + 12.0 * np.cos(lat_r) + 0.5 * np.sin(2.0 * lon_r)
        ts[0, :4] = 271.0
        td = ts - 10.0 + np.sin(lon_r + 3.0 * lat_r)
        td[0, :4] = 270.8
        tau_x = 0.08 * (1.2 + np.cos(2.0 * lat_r) * np.cos(lon_r))
        tau_y = 0.03 * np.sign(lat_r) * (1.5 + np.sin(lon_r))
        heat = 40.0 * np.cos(lat_r) - 20.0 + 5.0 * np.cos(lon_r)
        numpy_keys = ("latitude", "longitude", "area_type")
        state = {
            "latitude": lat,
            "longitude": lon,
            "area_type": area_type,
            "surface_temperature": ts,
            "deep_ocean_temperature": td,
            "surface_net_downward_heat_flux": heat,
            "surface_downward_eastward_stress": tau_x,
            "surface_downward_northward_stress": tau_y,
            "surface_air_pressure": 1.0e5 + 500.0 * np.cos(lon_r),
            "surface_specific_humidity": np.full(lat.shape, 0.012),
        }
        if as_jax:
            state = {
                k: (v if k in numpy_keys else xp.asarray(v))
                for k, v in state.items()
            }
        return comp, state, timedelta(hours=3)

    if cls is StableBoundaryLayer:
        col = planet_column("earth", nlev=20, ncol=3, seed=3)
        state = {
            "air_temperature": xp.asarray(col["air_temperature"]),
            "specific_humidity": xp.asarray(col["specific_humidity"]),
            "air_pressure": xp.asarray(col["air_pressure"]),
            "air_pressure_on_interface_levels": xp.asarray(
                col["air_pressure_on_interface_levels"]
            ),
            "northward_wind": xp.asarray(col["northward_wind"]),
            "eastward_wind": xp.asarray(col["eastward_wind"]),
            "surface_air_pressure": xp.asarray(col["surface_air_pressure"]),
            "surface_temperature": xp.asarray(col["surface_temperature"]),
            "surface_specific_humidity": xp.asarray(col["surface_specific_humidity"]),
            "surface_roughness_length": xp.full(
                col["surface_temperature"].shape, 3.21e-5, dtype=np.float64
            ),
        }
        return StableBoundaryLayer(), state, timedelta(minutes=30)

    raise AssertionError(f"Unhandled component class: {cls}")


def _call_outputs(comp, state, dt):
    if dt is None:
        return (comp.array_call(state),)
    return comp.array_call(state, dt)


def _sum_float_outputs_jax(dicts):
    import jax.numpy as jnp

    total = jnp.asarray(0.0, dtype=jnp.float64)
    for d in dicts:
        for val in d.values():
            if jnp.issubdtype(val.dtype, jnp.floating):
                total = total + jnp.sum(val)
    return total


@pytest.mark.parametrize("cls", ALL_COMPONENTS)
def test_jax_parameters_round_trip(cls):
    comp, state, dt = _demo_component_and_state(cls, as_jax=False)
    params = comp.jax_parameters()
    assert params
    assert all(isinstance(v, float) for v in params.values())

    rebuilt = comp.with_jax_parameters(params)
    assert type(rebuilt) is cls
    assert rebuilt is not comp

    ref_dicts = _call_outputs(comp, state, dt)
    got_dicts = _call_outputs(rebuilt, state, dt)
    assert len(got_dicts) == len(ref_dicts)
    for ref, got in zip(ref_dicts, got_dicts):
        assert set(got) == set(ref)
        for key in ref:
            np.testing.assert_allclose(got[key], ref[key], rtol=0.0, atol=0.0)


@pytest.mark.jax
def test_jax_parameters_match_kernel_field_splits():
    pytest.importorskip("jax")
    from climt._components.codron_ocean.kernels_jax import OceanNumbers
    from climt._components.simcloud.kernels_jax import SimCloudNumbers

    def tunable(fields, component):
        return tuple(n for n in fields if n not in component.jax_constant_fields)

    emanuel = EmanuelConvectionPython()
    assert tuple(emanuel.jax_parameters()) == tunable(
        (n for n in EmanuelParams._fields if n not in ("IPBL", "MINORIG")), emanuel
    )
    huang = HuangCondensation()
    assert tuple(huang.jax_parameters()) == tunable(
        (n for n in CondensationParams._fields if n != "is_water"), huang
    )
    assert tuple(SimCloud().jax_parameters()) == SimCloudNumbers._fields
    ocean = CodronOcean()
    assert tuple(ocean.jax_parameters()) == tunable(OceanNumbers._fields, ocean)
    sbl = StableBoundaryLayer()
    assert tuple(sbl.jax_parameters()) == tunable(StableBoundaryLayerParams._fields, sbl)
    assert set(OceanParameters._fields) >= set(OceanNumbers._fields)


#: Physical constants each component reads from the registry when it is built.
#: They stay out of jax_parameters(), so a model's params hold only tunable
#: numbers: a gradient with respect to one component's private copy of R_d or
#: c_p would break "one value per constant". with_jax_parameters still
#: accepts them, since the kernels trace them.
_CONSTANT_FIELDS = {
    EmanuelConvectionPython: {"CPD", "RD", "G"},
    HuangCondensation: {"Cpd", "Lv", "Lf", "g", "epsilon", "sat_T_ref", "sat_p_ref",
                        "sat_a", "sat_b", "T_freeze"},
    StableBoundaryLayer: {"Rd", "Cp", "g", "k", "Lv", "eps_v", "P0"},
    CodronOcean: {"sea_water_density", "sea_water_heat_capacity"},
    SimCloud: set(),
}


@pytest.mark.parametrize("cls", ALL_COMPONENTS)
def test_physical_constants_are_not_jax_parameters(cls):
    component = cls()
    assert set(component.jax_constant_fields) == _CONSTANT_FIELDS[cls]
    assert not set(component.jax_parameters()) & _CONSTANT_FIELDS[cls]


@pytest.mark.parametrize("cls", ALL_COMPONENTS)
def test_with_jax_parameters_still_accepts_constants(cls):
    component = cls()
    for name in component.jax_constant_fields:
        value = float(getattr(getattr(component, "_params", None) or component.params, name))
        component.with_jax_parameters({name: value})


@pytest.mark.jax
@pytest.mark.parametrize("cls", ALL_COMPONENTS)
def test_each_jax_parameter_is_differentiable(cls):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    comp, state, dt = _demo_component_and_state(cls, as_jax=True)
    params = comp.jax_parameters()
    rel_step = 1e-6

    for name, value in params.items():
        def objective(p, _name=name):
            bound = comp.with_jax_parameters({_name: p})
            return _sum_float_outputs_jax(_call_outputs(bound, state, dt))

        grad = float(jax.grad(objective)(jnp.asarray(value, dtype=jnp.float64)))
        assert np.isfinite(grad), f"{cls.__name__}.{name}: non-finite gradient {grad}"

        step = rel_step * abs(value) if value != 0.0 else rel_step
        f_plus = float(objective(jnp.asarray(value + step, dtype=jnp.float64)))
        f_minus = float(objective(jnp.asarray(value - step, dtype=jnp.float64)))
        fd = (f_plus - f_minus) / (2.0 * step)
        if abs(grad) <= 1e-12 and abs(fd) <= 1e-12:
            continue
        np.testing.assert_allclose(
            grad,
            fd,
            rtol=1e-4,
            atol=1e-12,
            err_msg=f"{cls.__name__}.{name}: grad={grad}, fd={fd}",
        )


@pytest.mark.jax
def test_huang_condensation_non_water_sat_parameters_are_differentiable():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    with planet("titan"):
        comp = HuangCondensation()
        col = planet_column("titan", nlev=20, ncol=3, seed=1)
        state = {
            "air_temperature": jnp.asarray(col["air_temperature"]),
            "specific_humidity": jnp.asarray(col["specific_humidity"] * 3.0),
            "air_pressure": jnp.asarray(col["air_pressure"]),
            "air_pressure_on_interface_levels": jnp.asarray(
                col["air_pressure_on_interface_levels"]
            ),
        }
        dt = timedelta(minutes=15)
        params = comp.jax_parameters()
        for name in ("sat_T_ref", "sat_p_ref", "sat_a", "sat_b"):
            value = float(getattr(comp._params, name))

            def objective(p, _name=name):
                bound = comp.with_jax_parameters({_name: p})
                return _sum_float_outputs_jax(_call_outputs(bound, state, dt))

            grad = float(jax.grad(objective)(jnp.asarray(value, dtype=jnp.float64)))
            assert np.isfinite(grad) and abs(grad) > 1e-12, (name, grad)
            step = 1e-6 * abs(value)
            fd = (
                float(objective(jnp.asarray(value + step, dtype=jnp.float64)))
                - float(objective(jnp.asarray(value - step, dtype=jnp.float64)))
            ) / (2.0 * step)
            np.testing.assert_allclose(grad, fd, rtol=1e-4, atol=1e-12, err_msg=name)


@pytest.mark.jax
def test_codron_ocean_default_minimum_temperature_grad_is_zero():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    _, state, dt = _demo_component_and_state(CodronOcean, as_jax=True)
    comp = CodronOcean()
    value = comp.jax_parameters()["minimum_temperature"]
    assert value == float("-inf")

    def objective(p):
        bound = comp.with_jax_parameters({"minimum_temperature": p})
        return _sum_float_outputs_jax(_call_outputs(bound, state, dt))

    grad = float(jax.grad(objective)(jnp.asarray(value, dtype=jnp.float64)))
    assert grad == 0.0


@pytest.mark.jax
def test_with_jax_parameters_does_not_mutate_original_and_updates_simcloud_reff():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    comp, state, _ = _demo_component_and_state(SimCloud, as_jax=True)
    orig_params = comp.jax_parameters()
    updated = comp.with_jax_parameters({"reff_liq": 18.0, "reff_ice": 30.0})
    assert comp.jax_parameters() == orig_params
    assert comp.reff_liq == orig_params["reff_liq"]
    assert comp.reff_ice == orig_params["reff_ice"]
    assert updated.reff_liq == 18.0
    assert updated.reff_ice == 30.0

    def reff_sum(r):
        out = comp.with_jax_parameters({"reff_liq": r}).array_call(state)
        return jnp.sum(out["cloud_water_droplet_radius"])

    expected = float(state["air_pressure"].size)
    assert float(jax.grad(reff_sum)(jnp.asarray(14.0))) == expected


@pytest.mark.parametrize("cls", ALL_COMPONENTS)
def test_unknown_parameter_is_refused(cls):
    comp = cls()
    declared = tuple(comp.jax_parameters())
    with pytest.raises(ValueError) as exc:
        comp.with_jax_parameters({"nonsense": 1.0})
    msg = str(exc.value)
    assert cls.__name__ in msg
    assert "nonsense" in msg
    assert declared[0] in msg


def test_stable_boundary_layer_params_is_attribute():
    comp = StableBoundaryLayer()
    assert isinstance(comp._params, StableBoundaryLayerParams)
    assert not callable(comp._params)
