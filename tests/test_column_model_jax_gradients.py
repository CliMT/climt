"""Short-window gradient parity and parameter-vmap tests for JaxColumnModel."""

from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

import climt
from climt import CoupledSurface, Surface
from tests.column_demo_cases import demo_components, demo_state
from tests.jax_cases import PLANETS, planet as planet_context

jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402

_FLOOR = {
    "earth": 271.2,
    "trappist1e": 271.2,
    "titan": 90.0,
}

# Added to the surface temperature the demo starts from (K). From 290 K Earth's
# column passes so close to a switch of the convection that a parameter moved by
# 1e-7 of its value flips it: a step of 9e-7 K in the mean surface temperature,
# which finite differences take for a slope.
_START_WARMER = {"earth": 0.1}

_RADIATION_LABELS = ("CorkShortwaveRadiation", "CorkLongwaveRadiation")


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def _slab_ocean(planet):
    return climt.CodronOcean(
        ekman=False,
        gent_mcwilliams=False,
        diffusion=False,
        convective_adjustment=False,
        minimum_temperature=_FLOOR[planet],
    )


def _ocean_state(planet, components, start_time=datetime(2000, 1, 1, 0, 0)):
    state = demo_state(planet, components)
    state["time"] = start_time
    ts = float(np.asarray(state["surface_temperature"].values).item())
    backend = sympl.get_backend()
    state["deep_ocean_temperature"] = backend.create_quantity(
        np.full((1, 1), ts - 5.0, dtype=np.float64),
        name="deep_ocean_temperature",
        units="degK",
        dims=("lat", "lon"),
    )
    state["surface_temperature"].values[...] += _START_WARMER.get(planet, 0.0)
    return state


def _make_surface(planet, interval=timedelta(hours=1)):
    return CoupledSurface([
        Surface(_slab_ocean(planet), where="sea", fluxes="state", interval=interval),
    ])


def _build_demo_model(planet):
    components = demo_components(planet, cork=True)
    state = _ocean_state(planet, components)
    return climt.build_column_model(
        state,
        timestep=timedelta(minutes=10),
        surface=_make_surface(planet),
        backend="jax",
        **components,
    )


@pytest.mark.jax
@pytest.mark.slow
@pytest.mark.parametrize("planet", PLANETS)
def test_five_day_gradient_matches_finite_differences(planet):
    with planet_context(planet):
        model = _build_demo_model(planet)
        f = model.run_function(720, outputs=["surface_temperature"], output_every=6)
        carry0 = model.initial_carry()

        def loss(params):
            _, _, rec = f(model.state, params, carry0)
            return jnp.mean(rec["surface_temperature"])

        grad_fn = jax.jit(jax.grad(loss))
        loss0 = float(jax.block_until_ready(loss(model.params)))
        grad_tree = grad_fn(model.params)
        jax.block_until_ready(grad_tree)
        eps = float(np.finfo(np.float64).eps)

        def _central_fd(label, field, v0, rel_step):
            h = rel_step * abs(v0) if v0 != 0.0 else rel_step
            p_plus = {
                lbl: (dict(vals) if lbl == label else vals)
                for lbl, vals in model.params.items()
            }
            p_minus = {
                lbl: (dict(vals) if lbl == label else vals)
                for lbl, vals in model.params.items()
            }
            p_plus[label][field] = v0 + h
            p_minus[label][field] = v0 - h
            l_plus = float(jax.block_until_ready(loss(p_plus)))
            l_minus = float(jax.block_until_ready(loss(p_minus)))
            return h, (l_plus - l_minus) / (2.0 * h)

        def _check_jvp(label, field, g_val):
            tangent = {
                lbl: {k: 0.0 for k in vals}
                for lbl, vals in model.params.items()
            }
            tangent[label][field] = 1.0
            _, jvp_val = jax.jvp(loss, (model.params,), (tangent,))
            jvp_val = float(jax.block_until_ready(jvp_val))
            if abs(g_val) <= 1e-12 and abs(jvp_val) <= 1e-12:
                return True, jvp_val
            return bool(np.isclose(g_val, jvp_val, rtol=1e-8, atol=0.0)), jvp_val

        # Evaluate central differences reusing the single compiled forward function.
        # At rel_step=1e-6, parameters with small sensitivity sit within a few ULPs
        # of the ~290 K mean(surface_temperature) baseline, and a parameter can
        # straddle a discrete convection branch that clears at 1e-7.
        mismatches = []
        checked = 0
        zeros = []
        round_limited = []
        step_refined = []
        for label, fields in model.params.items():
            for field, raw_value in fields.items():
                v0 = float(raw_value)
                h, fd_val = _central_fd(label, field, v0, 1e-6)
                g_val = float(grad_tree[label][field])
                checked += 1

                if not (np.isfinite(g_val) and np.isfinite(fd_val)):
                    mismatches.append((label, field, v0, h, g_val, fd_val, np.nan, "non-finite"))
                    continue
                if abs(g_val) <= 1e-12 and abs(fd_val) <= 1e-12:
                    zeros.append((label, field))
                    continue
                if np.isclose(g_val, fd_val, rtol=1e-4, atol=0.0):
                    continue

                jvp_ok, jvp_val = _check_jvp(label, field, g_val)
                round_atol = 10.0 * eps * abs(loss0) / (2.0 * h)
                if jvp_ok and np.isclose(g_val, fd_val, rtol=1e-4, atol=round_atol):
                    round_limited.append((label, field))
                    continue

                _, fd7 = _central_fd(label, field, v0, 1e-7)
                if (
                    jvp_ok
                    and abs(g_val - fd7) < abs(g_val - fd_val)
                    and np.isclose(g_val, fd7, rtol=1e-4, atol=0.0)
                ):
                    step_refined.append((label, field))
                    continue

                scale = max(abs(g_val), abs(fd_val))
                rel_err = abs(g_val - fd_val) / scale if scale > 0.0 else np.inf
                note = f"jvp={jvp_val:.6e}, fd7={fd7:.6e}"
                mismatches.append((label, field, v0, h, g_val, fd_val, rel_err, note))

        assert checked > 0
        print(
            f"5-day grad [{planet}]: checked={checked}, zeros={len(zeros)}, "
            f"round_limited={len(round_limited)}, step_refined={len(step_refined)}"
        )
        assert len(step_refined) <= 2, (
            f"Too many step-refined fields on {planet}: {step_refined}"
        )
        if mismatches:
            lines = [
                f"5-day gradient mismatches on {planet} "
                f"({len(mismatches)}/{checked} failed, {len(zeros)} zero pairs):"
            ]
            for label, field, v0, h, g_val, fd_val, rel_err, note in mismatches:
                lines.append(
                    f"  {label}.{field}: v0={v0:.6g}, h={h:.3e}, "
                    f"grad={g_val:.6e}, fd={fd_val:.6e}, rel_err={rel_err:.3e} ({note})"
                )
            pytest.fail("\n".join(lines))


@pytest.mark.jax
def test_vmap_over_parameters_equals_separate_runs():
    n_steps = 20
    output_every = 5
    # With dt=10 min and 1 h UpdateFrequencyWrapper (every=6), update steps in [0, 20)
    # are 0, 6, 12, 18 -> 4 calls per ensemble member.
    expected_calls_per_member = len(range(0, n_steps, 6))
    assert expected_calls_per_member == 4

    with planet_context("earth"):
        model = _build_demo_model("earth")
        counts = {label: 0 for label in _RADIATION_LABELS}

        def make_counter(label):
            def _inc(_sample):
                counts[label] += 1
            return _inc

        found = set()
        for entry in model._tendency_components:
            if entry.label in _RADIATION_LABELS:
                orig_call = entry.compiled._array_call
                inc = make_counter(entry.label)

                def wrapped_call(state, *args, _orig=orig_call, _inc=inc):
                    out = _orig(state, *args)
                    # Pass a batched tendency leaf so jax.vmap invokes the callback
                    # once per ensemble member instead of once per unbatched update step.
                    jax.debug.callback(_inc, next(iter(out[0].values())))
                    return out

                entry.compiled._array_call = wrapped_call
                found.add(entry.label)
        assert found == set(_RADIATION_LABELS)

        emanuel_base = model.params["EmanuelConvectionPython"]
        overrides = [
            {"ALPHA": 0.05, "ENTP": 1.0, "ELCRIT": 0.0008},
            {"ALPHA": 0.10, "ENTP": 1.5, "ELCRIT": 0.0011},
            {"ALPHA": 0.25, "ENTP": 2.0, "ELCRIT": 0.0015},
        ]
        param_sets = [
            {
                **model.params,
                "EmanuelConvectionPython": {**emanuel_base, **ov},
            }
            for ov in overrides
        ]
        batched_params = jax.tree_util.tree_map(lambda *xs: jnp.stack(xs), *param_sets)
        carry0 = model.initial_carry()
        outputs = ["surface_temperature", "air_temperature"]
        f = model.run_function(n_steps, outputs=outputs, output_every=output_every)

        singles = []
        for p_i in param_sets:
            for label in _RADIATION_LABELS:
                counts[label] = 0
            out_i = jax.block_until_ready(f(model.state, p_i, carry0))
            assert counts == {label: expected_calls_per_member for label in _RADIATION_LABELS}
            singles.append(out_i)

        for label in _RADIATION_LABELS:
            counts[label] = 0
        s_batched, c_batched, r_batched = jax.block_until_ready(
            jax.vmap(f, in_axes=(None, 0, None))(model.state, batched_params, carry0)
        )
        assert counts == {label: 3 * expected_calls_per_member for label in _RADIATION_LABELS}

        assert np.array_equal(np.asarray(c_batched["step_index"]), np.full((3,), n_steps))
        for name in outputs:
            assert r_batched[name].shape[0] == 3
            assert r_batched[name].shape[1] == n_steps // output_every
        for i, (si, _, ri) in enumerate(singles):
            for name in outputs:
                np.testing.assert_allclose(
                    np.asarray(s_batched[name][i]),
                    np.asarray(si[name]),
                    rtol=1e-12,
                    atol=0.0,
                    err_msg=f"final state {name}[{i}]",
                )
                np.testing.assert_allclose(
                    np.asarray(r_batched[name][i]),
                    np.asarray(ri[name]),
                    rtol=1e-12,
                    atol=0.0,
                    err_msg=f"record {name}[{i}]",
                )

        # Ensure the ensemble members actually diverged in at least one output.
        assert not np.allclose(
            np.asarray(s_batched["air_temperature"][0]),
            np.asarray(s_batched["air_temperature"][2]),
            rtol=0.0,
            atol=1e-12,
        )
