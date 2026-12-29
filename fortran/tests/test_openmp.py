"""OpenMP parallelism and thread-control tests for RRTMG and SOCRATES."""

import importlib
import importlib.util
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from test_parity import REFERENCE, REQUIRED, _arguments, cffi_module, reference_inputs, replay_set_up  # noqa: E402


def _tile_columns(inputs, target_cols):
    """Expand recorded RRTMG inputs to ``target_cols`` distinct columns."""
    orig_cols = inputs["num_cols"]
    tiled = {}
    col_scale = np.linspace(0.95, 1.05, target_cols)
    for name, value in inputs.items():
        if name == "num_cols":
            tiled[name] = target_cols
            continue
        if not isinstance(value, np.ndarray):
            tiled[name] = value
            continue
        # Column axis is the last axis for (C,), (L, C), (L+1, C), (B, C), (B, L, C),
        # and axis 1 for (L, C, B) and (L, C, G).
        if value.ndim == 1:
            arr = np.resize(value, (target_cols,)).copy()
        elif value.ndim == 2:
            reps = (target_cols + orig_cols - 1) // orig_cols
            arr = np.tile(value, (1, reps))[:, :target_cols].copy()
        elif value.ndim == 3 and value.shape[2] == orig_cols:
            reps = (target_cols + orig_cols - 1) // orig_cols
            arr = np.tile(value, (1, 1, reps))[:, :, :target_cols].copy()
        elif value.ndim == 3 and value.shape[1] == orig_cols:
            reps = (target_cols + orig_cols - 1) // orig_cols
            arr = np.tile(value, (1, reps, 1))[:, :target_cols, :].copy()
        else:
            arr = value.copy()
        tiled[name] = np.ascontiguousarray(arr, dtype=np.float64)

    # Perturb columns so every column exercises a distinct atmospheric profile
    # (and distinct kissvec seeds from bottom-4 layer pressures).
    if "layer_temp" in tiled:
        tiled["layer_temp"] = tiled["layer_temp"] * col_scale[np.newaxis, :]
    if "interface_temp" in tiled:
        tiled["interface_temp"] = tiled["interface_temp"] * col_scale[np.newaxis, :]
    if "surface_temp" in tiled:
        tiled["surface_temp"] = tiled["surface_temp"] * col_scale
    if "layer_pressure" in tiled:
        # Small pressure variation preserving monotone decrease with height.
        jitter = np.linspace(0.0, 0.37, target_cols)[np.newaxis, :]
        tiled["layer_pressure"] = tiled["layer_pressure"] + jitter
    if "cos_zenith_angle" in tiled:
        # Mix daylight and near-horizon columns to exercise dynamic scheduling.
        tiled["cos_zenith_angle"] = np.linspace(0.05, 0.95, target_cols)
    return tiled


def _tile_layers(inputs, target_layers):
    """Interpolate recorded RRTMG inputs to ``target_layers`` vertical levels."""
    orig_layers = inputs["num_layers"]
    n_cols = inputs["num_cols"]
    resized = {}
    old_mid = np.linspace(0.0, 1.0, orig_layers)
    new_mid = np.linspace(0.0, 1.0, target_layers)
    old_int = np.linspace(0.0, 1.0, orig_layers + 1)
    new_int = np.linspace(0.0, 1.0, target_layers + 1)

    for name, value in inputs.items():
        if name == "num_layers":
            resized[name] = target_layers
            continue
        if not isinstance(value, np.ndarray):
            resized[name] = value
            continue
        if value.ndim == 2 and value.shape == (orig_layers, n_cols):
            arr = np.column_stack([np.interp(new_mid, old_mid, value[:, c]) for c in range(n_cols)])
        elif value.ndim == 2 and value.shape == (orig_layers + 1, n_cols):
            arr = np.column_stack([np.interp(new_int, old_int, value[:, c]) for c in range(n_cols)])
        elif value.ndim == 3 and value.shape[0] == orig_layers:
            arr = np.zeros((target_layers, value.shape[1], value.shape[2]), dtype=np.float64)
            for k in range(value.shape[2]):
                for c in range(value.shape[1]):
                    arr[:, c, k] = np.interp(new_mid, old_mid, value[:, c, k])
        elif value.ndim == 3 and value.shape[1] == orig_layers:
            arr = np.zeros((value.shape[0], target_layers, value.shape[2]), dtype=np.float64)
            for b in range(value.shape[0]):
                for c in range(value.shape[2]):
                    arr[b, :, c] = np.interp(new_mid, old_mid, value[b, :, c])
        else:
            arr = value.copy()
        resized[name] = np.ascontiguousarray(arr, dtype=np.float64)
    return resized


def _run_with_threads(call, n_threads, inputs, init_overrides=None):
    module = cffi_module(call)
    previous = module.get_max_threads()
    try:
        module.set_num_threads(n_threads)
        replay_set_up(call, module)
        if init_overrides:
            init_name = [f for f in REFERENCE[call + "/init_order"] if f.startswith("initialise_")][-1]
            args = _arguments("%s/init/%s/" % (call, init_name))
            args.update(init_overrides)
            getattr(module, init_name)(**args)
        function = getattr(module, REFERENCE[call + "/function"].item())
        call_inputs = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in inputs.items()}
        function(*call_inputs.values())
        return {k: v for k, v in call_inputs.items() if isinstance(v, np.ndarray)}
    finally:
        module.set_num_threads(previous)
        replay_set_up(call, module)


@pytest.mark.parametrize("call", ["rrtmg_lw", "rrtmg_sw"])
def test_thread_count_getter_setter_and_validation(call):
    module = cffi_module(call)
    previous = module.get_max_threads()
    try:
        assert isinstance(previous, int) and previous >= 1
        module.set_num_threads(1)
        assert module.get_max_threads() == 1
        module.set_num_threads(3)
        assert module.get_max_threads() == 3
        with pytest.raises(ValueError):
            module.set_num_threads(0)
        with pytest.raises(ValueError):
            module.set_num_threads(-2)
        with pytest.raises(TypeError):
            module.set_num_threads(True)
        with pytest.raises(TypeError):
            module.set_num_threads(2.5)
    finally:
        module.set_num_threads(previous)
    assert module.get_max_threads() == previous


@pytest.mark.parametrize("call", ["rrtmg_lw", "rrtmg_lw_mcica", "rrtmg_sw", "rrtmg_sw_mcica"])
def test_multithread_matches_single_thread_bitwise(call):
    # 40 columns > chunk size (16) so both the main radiation loops and the
    # chunked kissvec McICA generator exercise multiple OpenMP threads.
    inputs = _tile_columns(reference_inputs(call), 40)
    serial = _run_with_threads(call, 1, inputs)
    parallel = _run_with_threads(call, 4, inputs)
    for name in serial:
        np.testing.assert_array_equal(parallel[name], serial[name], err_msg=f"{call}:{name}")


@pytest.mark.parametrize("call", ["rrtmg_lw_mcica", "rrtmg_sw_mcica"])
@pytest.mark.parametrize("irng", [0, 1])
def test_mcica_rng_modes_match_serial(call, irng):
    inputs = _tile_columns(reference_inputs(call), 40)
    # kissvec advances its state ``permute_seed`` times in a loop; the recorded
    # fixture uses a large Mersenne Twister seed, so use the default seed for irng=0.
    overrides = {"random_number_generator": irng}
    if irng == 0:
        overrides["permute_seed"] = 112
    serial = _run_with_threads(call, 1, inputs, init_overrides=overrides)
    parallel = _run_with_threads(call, 4, inputs, init_overrides=overrides)
    for name in serial:
        np.testing.assert_array_equal(
            parallel[name], serial[name], err_msg=f"{call}:irng={irng}:{name}")


def test_rrtmg_lw_change_up_flux_parallel_matches_serial():
    inputs = _tile_columns(reference_inputs("rrtmg_lw"), 40)
    n_layers, n_cols = inputs["num_layers"], inputs["num_cols"]
    inputs["duflx_dt"] = np.zeros((n_layers + 1, n_cols), dtype=np.float64)
    inputs["duflxc_dt"] = np.zeros((n_layers + 1, n_cols), dtype=np.float64)
    serial = _run_with_threads("rrtmg_lw", 1, inputs, init_overrides={"calculate_change_up_flux": 1})
    parallel = _run_with_threads("rrtmg_lw", 4, inputs, init_overrides={"calculate_change_up_flux": 1})
    for name in serial:
        np.testing.assert_array_equal(parallel[name], serial[name], err_msg=name)


@pytest.mark.parametrize("call", ["rrtmg_sw", "rrtmg_sw_mcica"])
def test_rrtmg_sw_rescaled_sunspot_amplitudes_thread_safe(call):
    # Non-unit facular_sunspot_ampl (indsolvar) triggers RRTMG's in-place per-column
    # rescaling; the OpenMP IF clause must keep the loop serial and race-free.
    inputs = _tile_columns(reference_inputs(call), 32)
    inputs["solar_cycle_fraction"] = 0.2
    amp_serial = np.array([1.2, 0.8])
    amp_parallel = np.array([1.2, 0.8])
    serial = _run_with_threads(
        call, 1, inputs, init_overrides={"facular_sunspot_ampl": amp_serial, "solar_var_flag": 1})
    parallel = _run_with_threads(
        call, 4, inputs, init_overrides={"facular_sunspot_ampl": amp_parallel, "solar_var_flag": 1})
    np.testing.assert_array_equal(amp_parallel, amp_serial)
    for name in serial:
        np.testing.assert_array_equal(parallel[name], serial[name], err_msg=f"{call}:{name}")


_DEEP_COLUMN_SCRIPT = """
import sys
import numpy as np
from test_openmp import _run_with_threads, _tile_columns, _tile_layers
from test_parity import reference_inputs
call = sys.argv[1]
inputs = _tile_layers(_tile_columns(reference_inputs(call), 32), 400)
serial = _run_with_threads(call, 1, inputs)
parallel = _run_with_threads(call, 4, inputs)
for name in serial:
    np.testing.assert_array_equal(parallel[name], serial[name], err_msg=call + ":" + name)
"""


@pytest.mark.parametrize("call", ["rrtmg_lw", "rrtmg_lw_mcica", "rrtmg_sw", "rrtmg_sw_mcica"])
def test_high_layer_count_parallel_no_stack_overflow(call):
    # 400 layers on 4 threads: each worker holds private copies of the driver's
    # per-column arrays, which overflow macOS's default thread stack from about
    # 160 layers (shortwave McICA) unless climt_fortran sets OMP_STACKSIZE.
    # Run in a subprocess, without the user's OMP_STACKSIZE, so an overflow
    # fails this test instead of killing pytest.
    import subprocess

    # Skip (or fail, if required) here: a skip raised inside the subprocess
    # would only show up as a nonzero exit.
    cffi_module(call)
    env = {k: v for k, v in os.environ.items() if k not in ("OMP_STACKSIZE", "GOMP_STACKSIZE")}
    env["PYTHONPATH"] = os.pathsep.join([HERE] + sys.path)
    result = subprocess.run([sys.executable, "-c", _DEEP_COLUMN_SCRIPT, call],
                            cwd=HERE, env=env, capture_output=True, text=True)
    assert result.returncode == 0, (
        "exit %d\n%s" % (result.returncode, result.stderr[-2000:]))


def _socrates_module():
    if importlib.util.find_spec("climt_fortran._socrates_cffi") is None:
        if REQUIRED:
            pytest.fail("climt_fortran._socrates_cffi does not exist")
        pytest.skip("climt_fortran._socrates_cffi is not built")
    return importlib.import_module("climt_fortran._socrates")


def _socrates_columns(socrates, *, mcica, n_cols=64):
    from test_socrates import runes_driver_column

    base = runes_driver_column()
    col_scale = np.linspace(0.95, 1.05, n_cols)
    cols = {}
    for key, value in base.items():
        if not isinstance(value, np.ndarray) or key == "cloud_options":
            cols[key] = value
        elif value.ndim == 1:
            cols[key] = np.repeat(value, n_cols)
        else:
            cols[key] = np.repeat(value, n_cols, axis=-1)

    cols["t_layer"] = cols["t_layer"] * col_scale[np.newaxis, :]
    cols["t_level"] = cols["t_level"] * col_scale[np.newaxis, :]
    cols["t_ground"] = cols["t_ground"] * col_scale
    cols["density"] = cols["p_layer"] / (287.026 * cols["t_layer"])
    cols["cos_zenith_angle"] = np.linspace(0.1, 0.95, n_cols)

    inhom = socrates.INHOM_MCICA if mcica else socrates.INHOM_HOMOGENEOUS
    cols["cloud_options"] = np.array([
        socrates.CLOUD_COMBINE_ICE_WATER,
        socrates.OVERLAP_MAX_RANDOM,
        inhom,
        5,
        8,
    ], dtype=np.int32)
    # Vary cloud cover across columns (some clear, some cloudy) and seeds per column.
    cf = np.linspace(0.0, 0.8, n_cols)
    cols["cloud_frac"][1, :] = cf
    cols["liq_frac"][1, :] = cf
    cols["liq_mmr"][1, :] = cf * 2e-4
    cols["liq_dim"][1, :] = 1e-5
    cols["rand_seed"] = np.arange(101, 101 + n_cols, dtype=np.int32)
    return cols


# The binder runs SOCRATES on blocks of 32 columns, one block per OpenMP thread at a time.
# fortran/_lib/socrates/VENDORED.md lists what the threads share.
@pytest.mark.parametrize("mcica", [False, True])
def test_socrates_64_columns_identical_with_1_and_4_threads(mcica):
    socrates = _socrates_module()
    from test_socrates import FIXTURES as SOCRATES_FIXTURES, _lw_kwargs, _lw_outputs, _sw_kwargs, _sw_outputs

    previous = socrates.get_max_threads()
    cols = _socrates_columns(socrates, mcica=mcica)
    h_lw = socrates.load_spectrum(str(SOCRATES_FIXTURES / "sp_lw_ga9"))
    h_sw = socrates.load_spectrum(str(SOCRATES_FIXTURES / "sp_sw_ga9"))
    try:
        if mcica:
            socrates.load_mcica(str(SOCRATES_FIXTURES / "mcica_data"), h_lw, is_sw=False)
            socrates.load_mcica(str(SOCRATES_FIXTURES / "mcica_data"), h_sw, is_sw=True)
        nb_lw = socrates.spectrum_info(h_lw).n_band
        nb_sw = socrates.spectrum_info(h_sw).n_band

        socrates.set_num_threads(1)
        assert socrates.get_max_threads() == 1
        lw_1 = _lw_outputs(32, 64)
        sw_1 = _sw_outputs(32, 64)
        socrates.longwave(h_lw, **_lw_kwargs(cols, nb_lw, lw_1))
        socrates.shortwave(h_sw, **_sw_kwargs(cols, nb_sw, sw_1))

        socrates.set_num_threads(4)
        assert socrates.get_max_threads() == 4
        lw_4 = _lw_outputs(32, 64)
        sw_4 = _sw_outputs(32, 64)
        socrates.longwave(h_lw, **_lw_kwargs(cols, nb_lw, lw_4))
        socrates.shortwave(h_sw, **_sw_kwargs(cols, nb_sw, sw_4))

        for k in lw_1:
            np.testing.assert_array_equal(lw_4[k], lw_1[k], err_msg=f"lw:{k}")
        for k in sw_1:
            np.testing.assert_array_equal(sw_4[k], sw_1[k], err_msg=f"sw:{k}")
    finally:
        socrates.set_num_threads(previous)
        socrates.free_spectrum(h_lw)
        socrates.free_spectrum(h_sw)
    assert socrates.get_max_threads() == previous


@pytest.mark.parametrize("mcica", [False, True])
def test_socrates_blocks_match_separate_calls(mcica):
    """70 columns (two full blocks and a part, the second block without cloud) give, bit for bit,
    what three calls with the columns of one block each give, band fluxes included.

    Not compared with 70 calls of one column: in SOCRATES itself the last digits of a column
    depend on the columns that share its call (1e-10 relative for a cloud-free column on Linux)."""
    socrates = _socrates_module()
    from test_socrates import FIXTURES as SOCRATES_FIXTURES, _lw_kwargs, _lw_outputs, _sw_kwargs, _sw_outputs

    n_cols = 70
    blocks = ((0, 32), (32, 64), (64, n_cols))
    cols = _socrates_columns(socrates, mcica=mcica, n_cols=n_cols)
    for name in ("cloud_frac", "liq_frac", "liq_mmr"):
        cols[name][:, 32:64] = 0.0
    previous = socrates.get_max_threads()
    socrates.set_num_threads(4)
    handles = []
    try:
        for file, is_sw, run, kwargs, outputs in (
                ("sp_lw_ga9", False, socrates.longwave, _lw_kwargs, _lw_outputs),
                ("sp_sw_ga9", True, socrates.shortwave, _sw_kwargs, _sw_outputs)):
            handle = socrates.load_spectrum(str(SOCRATES_FIXTURES / file))
            handles.append(handle)
            if mcica:
                socrates.load_mcica(str(SOCRATES_FIXTURES / "mcica_data"), handle, is_sw=is_sw)
            n_band = socrates.spectrum_info(handle).n_band
            together = outputs(32, n_cols, n_band)
            run(handle, **kwargs(cols, n_band, together))
            for first, last in blocks:
                block = {name: value[..., first:last].copy()
                         if isinstance(value, np.ndarray) and name != "cloud_options" else value
                         for name, value in cols.items()}
                separate = outputs(32, last - first, n_band)
                run(handle, **kwargs(block, n_band, separate))
                for name in separate:
                    np.testing.assert_array_equal(
                        together[name][..., first:last], separate[name], err_msg=f"{file}:{name}, from column {first}")
    finally:
        socrates.set_num_threads(previous)
        for handle in handles:
            socrates.free_spectrum(handle)
