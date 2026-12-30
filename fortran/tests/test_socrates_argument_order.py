"""Each SOCRATES binder routine receives every argument in its C prototype order.

Runs ``climt_fortran._socrates.longwave`` and ``shortwave`` with the C routines
replaced by recording cffi callbacks registered via llvmlite, comparing scalars
by value and arrays by address (following ``test_argument_order.py``).
"""

import importlib
import importlib.util
import itertools
import os
import types

import llvmlite.binding
import numba
import numpy as np
import pytest
from numba import types as numba_types

from climt_fortran import _numba_cffi

REQUIRED = os.environ.get("CLIMT_REQUIRE_FORTRAN") == "1"
_SYMBOLS = itertools.count()
_CALLBACKS = []


def _socrates_module():
    if importlib.util.find_spec("climt_fortran._socrates_cffi") is None:
        if REQUIRED:
            pytest.fail("climt_fortran._socrates_cffi does not exist")
        pytest.skip("climt_fortran._socrates_cffi is not built")
    return importlib.import_module("climt_fortran._socrates")


def _record_socrates_call(monkeypatch, module, kernel_name, signature, global_name, routine):
    ffi, calls = module.ffi, []
    namespace = dict(vars(module))

    def record(*pointers):
        calls.append((routine, [(int(ffi.cast("uintptr_t", p)), p[0]) for p in pointers]))

    callback = ffi.callback(ffi.typeof(getattr(module.lib, routine)), record)
    _CALLBACKS.append(callback)
    symbol = "test_socrates_arg_order_%s_%d" % (routine, next(_SYMBOLS))
    llvmlite.binding.add_symbol(symbol, int(ffi.cast("uintptr_t", callback)))
    namespace[global_name] = numba_types.ExternalFunction(symbol, getattr(module, global_name).sig)

    kernel = getattr(module, kernel_name)
    copy = types.FunctionType(kernel.__code__, namespace, kernel.__name__ + "_recording")
    compiled = numba.njit(signature)(copy)
    monkeypatch.setitem(_numba_cffi._KERNELS, (copy, id(signature)), (signature, compiled))
    monkeypatch.setattr(module, kernel_name, copy)
    return calls


class _MsgPtr:
    """Marker for the internal message buffer (checked non-null, NUL-initialised)."""


_MSG = _MsgPtr()


def _distinct_inputs(module, *, is_sw, with_band_fluxes):
    handle = 7
    n_profile, n_layer, n_band = 3, 5, 4
    layers = (n_layer, n_profile)
    levels = (n_layer + 1, n_profile)
    cols = (n_profile,)
    bands = (n_band, n_profile)
    band_flux = (n_band, n_layer + 1, n_profile)

    kwargs = {
        "p_layer": np.zeros(layers, dtype=np.float64),
        "t_layer": np.zeros(layers, dtype=np.float64),
        "p_level": np.zeros(levels, dtype=np.float64),
        "t_level": np.zeros(levels, dtype=np.float64),
        "mass": np.zeros(layers, dtype=np.float64),
        "density": np.zeros(layers, dtype=np.float64),
        "cp": np.zeros(layers, dtype=np.float64),
        "gas_mmr": np.zeros((module.NUM_GAS_IDS, n_layer, n_profile), dtype=np.float64),
    }
    if is_sw:
        kwargs.update({
            "cos_zenith_angle": np.zeros(cols, dtype=np.float64),
            "solar_irrad": np.zeros(cols, dtype=np.float64),
            "albedo_dir": np.zeros(bands, dtype=np.float64),
            "albedo_diff": np.zeros(bands, dtype=np.float64),
        })
    else:
        kwargs.update({
            "t_ground": np.zeros(cols, dtype=np.float64),
            "surface_albedo": np.zeros(bands, dtype=np.float64),
        })
    kwargs.update({
        "cloud_options": np.array([0, 1, 2, 5, 8], dtype=np.int32),
        "cloud_vertical_decorr": 1234.5,
        "rand_seed": np.array([11, 13, 17], dtype=np.int32),
        "cloud_frac": np.zeros(layers, dtype=np.float64),
        "liq_frac": np.zeros(layers, dtype=np.float64),
        "ice_frac": np.zeros(layers, dtype=np.float64),
        "liq_mmr": np.zeros(layers, dtype=np.float64),
        "ice_mmr": np.zeros(layers, dtype=np.float64),
        "liq_dim": np.zeros(layers, dtype=np.float64),
        "ice_dim": np.zeros(layers, dtype=np.float64),
        "flux_up": np.zeros(levels, dtype=np.float64),
        "flux_down": np.zeros(levels, dtype=np.float64),
    })
    if is_sw:
        kwargs["flux_direct"] = np.zeros(levels, dtype=np.float64)
    kwargs.update({
        "heating_rate": np.zeros(layers, dtype=np.float64),
        "flux_up_clear": np.zeros(levels, dtype=np.float64),
        "flux_down_clear": np.zeros(levels, dtype=np.float64),
        "heating_rate_clear": np.zeros(layers, dtype=np.float64),
    })
    if with_band_fluxes:
        kwargs["flux_up_band"] = np.zeros(band_flux, dtype=np.float64)
        kwargs["flux_down_band"] = np.zeros(band_flux, dtype=np.float64)
        if is_sw:
            kwargs["flux_direct_band"] = np.zeros(band_flux, dtype=np.float64)
    return handle, n_profile, n_layer, n_band, kwargs


def _expected_args(module, handle, n_profile, n_layer, n_band, kwargs, *, is_sw, with_band_fluxes):
    l_band = 1 if with_band_fluxes else 0
    band_placeholder = module._NO_BAND_FLUXES

    args = [
        handle, n_profile, n_layer, n_band, module.NUM_GAS_IDS,
        "p_layer", "t_layer", "p_level", "t_level", "mass", "density", "cp", "gas_mmr",
    ]
    if is_sw:
        args.extend(["cos_zenith_angle", "solar_irrad", "albedo_dir", "albedo_diff"])
    else:
        args.extend(["t_ground", "surface_albedo"])
    args.extend([
        "cloud_options", 1234.5, "rand_seed",
        "cloud_frac", "liq_frac", "ice_frac", "liq_mmr", "ice_mmr", "liq_dim", "ice_dim",
        l_band,
        "flux_up", "flux_down",
    ])
    if is_sw:
        args.append("flux_direct")
    args.extend([
        "heating_rate", "flux_up_clear", "flux_down_clear", "heating_rate_clear",
    ])
    if with_band_fluxes:
        args.extend(["flux_up_band", "flux_down_band"])
        if is_sw:
            args.append("flux_direct_band")
    else:
        args.extend([band_placeholder, band_placeholder])
        if is_sw:
            args.append(band_placeholder)
    args.extend([0, _MSG, module._MESSAGE_BUFFER_BYTES])
    return args


def _assert_recorded_matches(recorded, expected, kwargs):
    assert len(recorded) == len(expected)
    addr_to_name = {v.ctypes.data: k for k, v in kwargs.items() if isinstance(v, np.ndarray)}
    wrong = []
    for idx, (exp, (addr, val)) in enumerate(zip(expected, recorded)):
        if isinstance(exp, str):
            exp_addr = kwargs[exp].ctypes.data
            if addr != exp_addr:
                wrong.append((idx, exp, addr_to_name.get(addr, addr)))
        elif isinstance(exp, np.ndarray):
            if addr != exp.ctypes.data:
                wrong.append((idx, "placeholder", addr_to_name.get(addr, addr)))
        elif exp is _MSG:
            if addr == 0 or addr in addr_to_name or val != b"\x00":
                wrong.append((idx, "_MSG", (addr, val)))
        else:
            if val != exp:
                wrong.append((idx, exp, val))
    assert not wrong, "Mismatched arguments (index, expected, found): %s" % (wrong,)


@pytest.mark.parametrize("with_band_fluxes", [False, True])
def test_longwave_argument_order(monkeypatch, with_band_fluxes):
    module = _socrates_module()
    calls = _record_socrates_call(
        monkeypatch, module, "_longwave_kernel", module._LW_SIGNATURE,
        "_socrates_longwave", "socrates_longwave",
    )
    handle, n_profile, n_layer, n_band, kwargs = _distinct_inputs(
        module, is_sw=False, with_band_fluxes=with_band_fluxes,
    )
    module.longwave(handle, **kwargs)
    assert len(calls) == 1
    routine, recorded = calls[0]
    assert routine == "socrates_longwave"
    expected = _expected_args(
        module, handle, n_profile, n_layer, n_band, kwargs,
        is_sw=False, with_band_fluxes=with_band_fluxes,
    )
    _assert_recorded_matches(recorded, expected, kwargs)


@pytest.mark.parametrize("with_band_fluxes", [False, True])
def test_shortwave_argument_order(monkeypatch, with_band_fluxes):
    module = _socrates_module()
    calls = _record_socrates_call(
        monkeypatch, module, "_shortwave_kernel", module._SW_SIGNATURE,
        "_socrates_shortwave", "socrates_shortwave",
    )
    handle, n_profile, n_layer, n_band, kwargs = _distinct_inputs(
        module, is_sw=True, with_band_fluxes=with_band_fluxes,
    )
    module.shortwave(handle, **kwargs)
    assert len(calls) == 1
    routine, recorded = calls[0]
    assert routine == "socrates_shortwave"
    expected = _expected_args(
        module, handle, n_profile, n_layer, n_band, kwargs,
        is_sw=True, with_band_fluxes=with_band_fluxes,
    )
    _assert_recorded_matches(recorded, expected, kwargs)
