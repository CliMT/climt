"""SOCRATES 25.11 radiation scheme through cffi.

Manages opaque spectrum handles (``load_spectrum``, ``load_mcica``,
``free_spectrum``, ``spectrum_info``), longwave and shortwave radiative
transfer calls (``longwave``, ``shortwave``) through cached numba kernels,
OpenMP thread controls, and error reporting via ``SocratesError``.

Array shapes are C order, the reverse of the Fortran declarations: with
``L = n_layer``, ``C = n_profile``, ``B = n_band``, and ``G = NUM_GAS_IDS``,
layer fields are ``(L, C)``, level fields ``(L + 1, C)`` (bottom-up: index 0
is the surface), ``gas_mmr`` is ``(G, L, C)``, column fields (``t_ground``,
``cos_zenith_angle``, ``solar_irrad``, ``rand_seed``) are ``(C,)``, band
albedos are ``(B, C)``, ``cloud_options`` is ``(5,)`` (int32: representation,
overlap, inhomogeneity, liquid droplet type, ice crystal type), and optional
band fluxes are ``(B, L + 1, C)``. Physical inputs are SI: pressure in Pa,
temperature in K, ``mass`` in kg m-2, ``density`` in kg m-3, ``cp`` in
J kg-1 K-1, ``gas_mmr`` and cloud mixing ratios (gridbox mean) in kg kg-1,
particle dimensions in m, fluxes in W m-2, and heating rates in K s-1.
Every floating-point array must be float64 of exactly its shape; any memory
layout is accepted, with read-only/strided inputs copied and non-contiguous
outputs copied back in place.

Each call dispatches to a cached numba kernel with the GIL released; the first
call in a process with a cold numba cache compiles its kernel and announces it
on stderr.

OpenMP and thread safety: ``longwave`` and ``shortwave`` run SOCRATES's
``runes`` subroutine **serially** regardless of ``set_num_threads()``. An audit
of the unmodified vendored SOCRATES 25.11 sources (``_lib/socrates/VENDORED.md``)
found declaration-initialised local variables (``ierr = i_normal`` in
``interface_core`` routines, ``radiance_calc.F90``, and ``quicksort.F90``),
which carry Fortran's implicit ``SAVE`` attribute (shared static storage) and
are read and written across the call chain, alongside shared module state in
``ereport_mod``. Running disjoint column blocks on multiple OpenMP threads
would race on ``ierr`` and error reporting. ``set_num_threads`` and
``get_max_threads`` are retained for API uniformity with RRTMG. This module is
not thread-safe: do not call it from two Python threads at once.
"""

import operator
import os
from typing import NamedTuple

import numba
import numpy as np
from numba import types

from . import _socrates_cffi as _compiled
from ._arrays import as_double_scalar_pointer, check_array
from ._numba_cffi import announce_compiles, external_function, keep_alive, run_kernel

ffi, lib = _compiled.ffi, _compiled.lib
_socrates_longwave = external_function(_compiled, "socrates_longwave")
_socrates_shortwave = external_function(_compiled, "socrates_shortwave")

_MAX_PATH_BYTES = 254
_MESSAGE_BUFFER_BYTES = 512
_FLOAT64 = np.dtype(np.float64)
_INT32 = np.dtype(np.int32)
_NO_BAND_FLUXES = np.zeros((0, 0, 0), dtype=np.float64)

# Cloud, overlap, and inhomogeneity constants copied from rad_pcf.F90.
CLOUD_OFF = 5                   # ip_cloud_off
CLOUD_COMBINE_ICE_WATER = 7     # ip_cloud_combine_ice_water
OVERLAP_MAX_RANDOM = 0          # ip_max_rand
OVERLAP_RANDOM = 1              # ip_rand
OVERLAP_EXPONENTIAL_RANDOM = 3  # ip_exponential_rand
INHOM_HOMOGENEOUS = 0           # ip_homogeneous
INHOM_MCICA = 2                 # ip_mcica


class SocratesError(RuntimeError):
    """Error raised by the SOCRATES radiation library."""


class SocratesFileError(SocratesError, ValueError):
    """A SOCRATES data file failed the structural pre-check before loading."""


class SpectrumInfo(NamedTuple):
    n_band: int
    wavelength_short: np.ndarray
    wavelength_long: np.ndarray
    gas_ids: tuple[int, ...]


def _query_num_gas_ids() -> int:
    n = ffi.new("int32_t *")
    lib.socrates_num_gas_ids(n)
    return int(n[0])


NUM_GAS_IDS: int = _query_num_gas_ids()

# Tracks band counts per active handle so spectrum_info allocates exact-sized arrays.
_handle_bands: dict[int, int] = {}


def _int32(value, name="value") -> int:
    """Validate and convert ``value`` to a Python int fitting in int32_t."""
    if isinstance(value, bool):
        raise TypeError("%s must be an integer, got bool" % name)
    value = operator.index(value)
    if not -2**31 <= value < 2**31:
        raise OverflowError("%d does not fit in an int32_t" % value)
    return value


def _encode_path(path) -> tuple[str, bytes]:
    """Validate a file path for SOCRATES (at most 254 UTF-8 bytes) and encode it."""
    path_str = os.fspath(path)
    if not isinstance(path_str, str):
        raise TypeError("path must be a str or PathLike[str], got %s" % type(path).__name__)
    if "\x00" in path_str:
        raise ValueError("path must not contain NUL bytes")
    encoded = path_str.encode("utf-8")
    if not encoded:
        raise ValueError("path must not be empty")
    if len(encoded) > _MAX_PATH_BYTES:
        raise ValueError(
            "SOCRATES file path must be at most %d bytes, got %d bytes: %r"
            % (_MAX_PATH_BYTES, len(encoded), path_str)
        )
    return path_str, encoded


def _directive_lines(path_str):
    """Return the lines of a text file that start with ``*`` (stripped of trailing space)."""
    try:
        with open(path_str, "r", encoding="latin-1") as fh:
            return [line.rstrip() for line in fh if line.startswith("*")]
    except OSError:
        # Missing/unreadable files are reported cleanly by the binder.
        return None


def _check_spectral_text(path_str):
    """Reject a spectral file (and its ``_k`` file) whose blocks are not closed.

    Upstream ``read_spectrum`` has no IOSTAT on most reads, so a truncated file
    aborts the whole process; this scan catches the reachable cases first.
    """
    lines = _directive_lines(path_str)
    if lines is not None:
        open_block = None
        for line in lines:
            if line.startswith("*BLOCK"):
                if open_block is not None:
                    raise SocratesFileError(
                        "Malformed SOCRATES spectral file %s: %r is not closed by *END"
                        % (path_str, open_block)
                    )
                open_block = line
            elif line.startswith("*END"):
                open_block = None
        if open_block is not None:
            raise SocratesFileError(
                "Malformed SOCRATES spectral file %s: %r is not closed by *END "
                "(file truncated?)" % (path_str, open_block)
            )
    k_path = path_str + "_k"
    k_lines = _directive_lines(k_path)
    if k_lines is not None and not k_lines:
        raise SocratesFileError(
            "Malformed SOCRATES k-term file %s: no line starting with '*'" % k_path
        )


def _check_mcica_text(path_str):
    """Reject a McICA file lacking ``*DATA`` followed later by ``*END``.

    Upstream ``read_mcica_data`` loops forever on such files.
    """
    lines = _directive_lines(path_str)
    if lines is None:
        return
    seen_data = False
    for line in lines:
        if line.startswith("*DATA"):
            seen_data = True
        elif seen_data and line.startswith("*END"):
            return
    raise SocratesFileError(
        "Malformed SOCRATES McICA file %s: missing %s"
        % (path_str, "*END after *DATA" if seen_data else "*DATA line")
    )


def _message_buffer():
    """Allocate output status and error message buffers for a binder call."""
    return (
        ffi.new("char[]", _MESSAGE_BUFFER_BYTES),
        ffi.new("int32_t *", _MESSAGE_BUFFER_BYTES),
        ffi.new("int32_t *"),
    )


def _check_status(status, msg_buf, msg_len) -> None:
    """Raise SocratesError with the binder's message if status is nonzero."""
    code = int(status[0])
    if code != 0:
        length = max(0, min(int(msg_len[0]), _MESSAGE_BUFFER_BYTES))
        msg = ffi.string(msg_buf, length).decode("utf-8", errors="replace")
        raise SocratesError(msg or "SOCRATES call failed with status %d" % code)


def load_spectrum(path: str) -> int:
    """Load a SOCRATES spectral file and return its positive spectrum handle."""
    path_str, encoded = _encode_path(path)
    if os.path.isdir(path_str):
        raise SocratesError("Spectral path is a directory: %s" % path_str)
    _check_spectral_text(path_str)
    handle = ffi.new("int32_t *")
    n_band = ffi.new("int32_t *")
    msg_buf, msg_len, status = _message_buffer()
    lib.socrates_load_spectrum(
        ffi.new("char[]", encoded),
        ffi.new("int32_t *", len(encoded)),
        handle,
        n_band,
        status,
        msg_buf,
        msg_len,
    )
    _check_status(status, msg_buf, msg_len)
    h = int(handle[0])
    _handle_bands[h] = int(n_band[0])
    return h


def load_mcica(path: str, handle: int, is_sw: bool) -> None:
    """Load McICA sampling data into an already-loaded spectrum handle."""
    path_str, encoded = _encode_path(path)
    h = _int32(handle, "handle")
    if isinstance(is_sw, bool):
        sw_flag = int(is_sw)
    else:
        sw_flag = 1 if _int32(is_sw, "is_sw") != 0 else 0
    if os.path.isdir(path_str):
        raise SocratesError("McICA path is a directory: %s" % path_str)
    _check_mcica_text(path_str)
    msg_buf, msg_len, status = _message_buffer()
    lib.socrates_load_mcica(
        ffi.new("char[]", encoded),
        ffi.new("int32_t *", len(encoded)),
        ffi.new("int32_t *", h),
        ffi.new("int32_t *", sw_flag),
        status,
        msg_buf,
        msg_len,
    )
    _check_status(status, msg_buf, msg_len)


def free_spectrum(handle: int) -> None:
    """Release a loaded spectrum handle and its McICA data."""
    h = _int32(handle, "handle")
    _handle_bands.pop(h, None)
    lib.socrates_free_spectrum(ffi.new("int32_t *", h))


def spectrum_info(handle: int) -> SpectrumInfo:
    """Return band edges (m) and RUNES absorber IDs for a loaded spectrum handle."""
    h = _int32(handle, "handle")
    if h not in _handle_bands:
        raise SocratesError("invalid spectrum handle: %d" % h)
    nb_alloc = max(_handle_bands[h], 1)
    wl_short = np.empty(nb_alloc, dtype=np.float64)
    wl_long = np.empty(nb_alloc, dtype=np.float64)
    gas_ids_buf = np.empty(NUM_GAS_IDS, dtype=np.int32)
    n_band = ffi.new("int32_t *", nb_alloc)
    n_gases = ffi.new("int32_t *")
    msg_buf, msg_len, status = _message_buffer()
    lib.socrates_spectrum_info(
        ffi.new("int32_t *", h),
        n_band,
        ffi.from_buffer("double[]", wl_short),
        ffi.from_buffer("double[]", wl_long),
        ffi.new("int32_t *", NUM_GAS_IDS),
        ffi.from_buffer("int32_t[]", gas_ids_buf),
        n_gases,
        status,
        msg_buf,
        msg_len,
    )
    _check_status(status, msg_buf, msg_len)
    nb = int(n_band[0])
    ng = int(n_gases[0])
    return SpectrumInfo(
        n_band=nb,
        wavelength_short=wl_short,
        wavelength_long=wl_long,
        gas_ids=tuple(int(g) for g in gas_ids_buf[:ng]),
    )


def set_num_threads(num_threads: int) -> None:
    """Set the OpenMP thread count (retained for API uniformity; RUNES runs serially)."""
    n = _int32(num_threads, "num_threads")
    if n < 1:
        raise ValueError("num_threads must be >= 1, got %d" % n)
    lib.socrates_set_num_threads(ffi.new("int32_t *", n))


def get_max_threads() -> int:
    """Return the OpenMP maximum thread count used by SOCRATES."""
    out = ffi.new("int32_t *")
    lib.socrates_get_max_threads(out)
    return int(out[0])


_STATE = (
    ("p_layer", "layers", False),
    ("t_layer", "layers", False),
    ("p_level", "levels", False),
    ("t_level", "levels", False),
    ("mass", "layers", False),
    ("density", "layers", False),
    ("cp", "layers", False),
    ("gas_mmr", "gas", False),
)
_LW_FORCING = (
    ("t_ground", "columns", False),
    ("surface_albedo", "bands", False),
)
_SW_FORCING = (
    ("cos_zenith_angle", "columns", False),
    ("solar_irrad", "columns", False),
    ("albedo_dir", "bands", False),
    ("albedo_diff", "bands", False),
)
_CLOUDS = (
    ("cloud_frac", "layers", False),
    ("liq_frac", "layers", False),
    ("ice_frac", "layers", False),
    ("liq_mmr", "layers", False),
    ("ice_mmr", "layers", False),
    ("liq_dim", "layers", False),
    ("ice_dim", "layers", False),
)
_LW_OUTPUTS = (
    ("flux_up", "levels", True),
    ("flux_down", "levels", True),
    ("heating_rate", "layers", True),
    ("flux_up_clear", "levels", True),
    ("flux_down_clear", "levels", True),
    ("heating_rate_clear", "layers", True),
    ("flux_up_band", "band_fluxes", True),
    ("flux_down_band", "band_fluxes", True),
)
_SW_OUTPUTS = (
    ("flux_up", "levels", True),
    ("flux_down", "levels", True),
    ("flux_direct", "levels", True),
    ("heating_rate", "layers", True),
    ("flux_up_clear", "levels", True),
    ("flux_down_clear", "levels", True),
    ("heating_rate_clear", "layers", True),
    ("flux_up_band", "band_fluxes", True),
    ("flux_down_band", "band_fluxes", True),
    ("flux_direct_band", "band_fluxes", True),
)
_LW_ARRAYS = _STATE + _LW_FORCING + _CLOUDS + _LW_OUTPUTS
_SW_ARRAYS = _STATE + _SW_FORCING + _CLOUDS + _SW_OUTPUTS
_lw_call_arrays = operator.itemgetter(*[name for name, _, _ in _LW_ARRAYS[:-2]])
_sw_call_arrays = operator.itemgetter(*[name for name, _, _ in _SW_ARRAYS[:-3]])
_NDIM = {"layers": 2, "levels": 2, "columns": 1, "bands": 2, "gas": 3, "band_fluxes": 3}


def _shapes(n_profile, n_layer, n_band, l_band_fluxes):
    return {
        "layers": (n_layer, n_profile),
        "levels": (n_layer + 1, n_profile),
        "columns": (n_profile,),
        "bands": (n_band, n_profile),
        "gas": (NUM_GAS_IDS, n_layer, n_profile),
        "band_fluxes": (n_band, n_layer + 1, n_profile) if l_band_fluxes else (0, 0, 0),
    }


def _signature(arrays):
    return types.boolean(
        types.int64, types.int64, types.int64, types.int64, types.int64,
        types.float64,
        types.Array(types.int32, 1, "C"),
        types.Array(types.int32, 1, "C"),
        types.Array(types.int32, 1, "C"),
        types.Array(types.int8, 1, "C"),
        *[types.Array(types.float64, _NDIM[kind], "C") for _, kind, _ in arrays],
    )


_LW_SIGNATURE = _signature(_LW_ARRAYS)
_SW_SIGNATURE = _signature(_SW_ARRAYS)


def _double(value, name="value") -> float:
    """Validate and convert ``value`` to a Python float."""
    if value is None or isinstance(value, bool):
        raise TypeError("%s must be a real number, got %s" % (name, type(value).__name__))
    return value if type(value) is float else float(as_double_scalar_pointer(ffi, value)[0])


def _int32_array(name, array, shape):
    """Validate ``array`` as int32 of ``shape`` and return a C-contiguous writeable copy if needed."""
    check_array(name, array, _INT32, shape)
    flags = array.flags
    if type(array) is np.ndarray and flags.c_contiguous and flags.aligned and flags.writeable:
        return array
    return np.array(array, order="C")


def _prepare_call(handle, p_layer, band_probe, cloud_options, cloud_vertical_decorr,
                  rand_seed, band_fluxes):
    """Validate handle/dimensions/int32/scalar/band-flux options shared by LW and SW."""
    h = _int32(handle, "handle")
    check_array("p_layer", p_layer, _FLOAT64)
    if p_layer.ndim != 2:
        raise ValueError("p_layer: expected a 2-D array, got shape %s" % (p_layer.shape,))
    n_layer, n_profile = p_layer.shape
    if n_layer < 1 or n_profile < 1:
        raise ValueError("p_layer: expected positive dimensions, got shape %s" % (p_layer.shape,))

    n_band = _handle_bands.get(h)
    if n_band is None:
        if isinstance(band_probe, np.ndarray) and band_probe.ndim == 2 and band_probe.shape[0] > 0:
            n_band = band_probe.shape[0]
        else:
            n_band = 1

    cloud_options = _int32_array("cloud_options", cloud_options, (5,))
    cloud_vertical_decorr = _double(cloud_vertical_decorr, "cloud_vertical_decorr")
    rand_seed = _int32_array("rand_seed", rand_seed, (n_profile,))

    provided = [arr is not None for arr in band_fluxes]
    if all(provided):
        l_band_fluxes = 1
    elif not any(provided):
        l_band_fluxes = 0
        band_fluxes = (_NO_BAND_FLUXES,) * len(band_fluxes)
    else:
        raise ValueError("All band flux arguments must be provided together or all be None")

    status_and_len = np.array([0, _MESSAGE_BUFFER_BYTES], dtype=np.int32)
    msg_buf = np.zeros(_MESSAGE_BUFFER_BYTES, dtype=np.int8)
    leading = (
        h, n_profile, n_layer, n_band, l_band_fluxes, cloud_vertical_decorr,
        cloud_options, rand_seed, status_and_len, msg_buf,
    )
    return leading, band_fluxes, lambda np_, nl_: _shapes(np_, nl_, n_band, l_band_fluxes)


def _check_kernel_status(status_and_len, msg_buf) -> None:
    """Raise SocratesError if the binder recorded a nonzero status."""
    code = int(status_and_len[0])
    if code != 0:
        length = max(0, min(int(status_and_len[1]), _MESSAGE_BUFFER_BYTES))
        msg = msg_buf[:length].tobytes().decode("utf-8", errors="replace")
        raise SocratesError(msg or "SOCRATES call failed with status %d" % code)


def longwave(
        handle,
        *,
        p_layer,
        t_layer,
        p_level,
        t_level,
        mass,
        density,
        cp,
        gas_mmr,
        t_ground,
        surface_albedo,
        cloud_options,
        cloud_vertical_decorr,
        rand_seed,
        cloud_frac,
        liq_frac,
        ice_frac,
        liq_mmr,
        ice_mmr,
        liq_dim,
        ice_dim,
        flux_up,
        flux_down,
        heating_rate,
        flux_up_clear,
        flux_down_clear,
        heating_rate_clear,
        flux_up_band=None,
        flux_down_band=None) -> None:
    """Compute SOCRATES longwave fluxes and heating rates (K s-1), filling outputs in place."""
    leading, band_fluxes, shapes = _prepare_call(
        handle, p_layer, surface_albedo, cloud_options, cloud_vertical_decorr,
        rand_seed, (flux_up_band, flux_down_band),
    )
    arrays = _lw_call_arrays(locals()) + band_fluxes
    run_kernel(_longwave_kernel, _LW_SIGNATURE, leading, arrays, _LW_ARRAYS,
               shapes, leading[1], leading[2])
    _check_kernel_status(leading[8], leading[9])


def shortwave(
        handle,
        *,
        p_layer,
        t_layer,
        p_level,
        t_level,
        mass,
        density,
        cp,
        gas_mmr,
        cos_zenith_angle,
        solar_irrad,
        albedo_dir,
        albedo_diff,
        cloud_options,
        cloud_vertical_decorr,
        rand_seed,
        cloud_frac,
        liq_frac,
        ice_frac,
        liq_mmr,
        ice_mmr,
        liq_dim,
        ice_dim,
        flux_up,
        flux_down,
        flux_direct,
        heating_rate,
        flux_up_clear,
        flux_down_clear,
        heating_rate_clear,
        flux_up_band=None,
        flux_down_band=None,
        flux_direct_band=None) -> None:
    """Compute SOCRATES shortwave fluxes and heating rates (K s-1), filling outputs in place."""
    leading, band_fluxes, shapes = _prepare_call(
        handle, p_layer, albedo_dir, cloud_options, cloud_vertical_decorr,
        rand_seed, (flux_up_band, flux_down_band, flux_direct_band),
    )
    arrays = _sw_call_arrays(locals()) + band_fluxes
    run_kernel(_shortwave_kernel, _SW_SIGNATURE, leading, arrays, _SW_ARRAYS,
               shapes, leading[1], leading[2])
    _check_kernel_status(leading[8], leading[9])


@numba.njit(cache=True)
def _common_shapes_ok(
        n_profile, n_layer, n_band, l_band_fluxes, cloud_options, rand_seed,
        p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr,
        cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim,
        flux_up, flux_down, heating_rate, flux_up_clear, flux_down_clear,
        heating_rate_clear, flux_up_band, flux_down_band):
    layers = (n_layer, n_profile)
    levels = (n_layer + 1, n_profile)
    band_fluxes = (n_band, n_layer + 1, n_profile) if l_band_fluxes != 0 else (0, 0, 0)
    if cloud_options.shape != (5,) or rand_seed.shape != (n_profile,):
        return False
    for array in (p_layer, t_layer, mass, density, cp, cloud_frac, liq_frac, ice_frac,
                  liq_mmr, ice_mmr, liq_dim, ice_dim, heating_rate, heating_rate_clear):
        if array.shape != layers:
            return False
    for array in (p_level, t_level, flux_up, flux_down, flux_up_clear, flux_down_clear):
        if array.shape != levels:
            return False
    return (gas_mmr.shape == (NUM_GAS_IDS, n_layer, n_profile)
            and flux_up_band.shape == band_fluxes
            and flux_down_band.shape == band_fluxes)


@numba.njit(cache=True)
def _state_pointers(sizes, p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr):
    return (
        ffi.from_buffer(sizes[0:]), ffi.from_buffer(sizes[1:]), ffi.from_buffer(sizes[2:]),
        ffi.from_buffer(sizes[3:]), ffi.from_buffer(sizes[4:]),
        ffi.from_buffer(p_layer), ffi.from_buffer(t_layer),
        ffi.from_buffer(p_level), ffi.from_buffer(t_level),
        ffi.from_buffer(mass), ffi.from_buffer(density), ffi.from_buffer(cp),
        ffi.from_buffer(gas_mmr),
    )


@numba.njit(cache=True)
def _cloud_pointers(cloud_options, decorr, rand_seed, cloud_frac, liq_frac, ice_frac,
                    liq_mmr, ice_mmr, liq_dim, ice_dim, sizes):
    return (
        ffi.from_buffer(cloud_options), ffi.from_buffer(decorr), ffi.from_buffer(rand_seed),
        ffi.from_buffer(cloud_frac), ffi.from_buffer(liq_frac), ffi.from_buffer(ice_frac),
        ffi.from_buffer(liq_mmr), ffi.from_buffer(ice_mmr),
        ffi.from_buffer(liq_dim), ffi.from_buffer(ice_dim),
        ffi.from_buffer(sizes[5:]),
    )


def _longwave_kernel(
        handle, n_profile, n_layer, n_band, l_band_fluxes, cloud_vertical_decorr,
        cloud_options, rand_seed, status_and_len, msg_buf,
        p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr,
        t_ground, surface_albedo,
        cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim,
        flux_up, flux_down, heating_rate, flux_up_clear, flux_down_clear,
        heating_rate_clear, flux_up_band, flux_down_band):
    if not (_common_shapes_ok(
            n_profile, n_layer, n_band, l_band_fluxes, cloud_options, rand_seed,
            p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr,
            cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim,
            flux_up, flux_down, heating_rate, flux_up_clear, flux_down_clear,
            heating_rate_clear, flux_up_band, flux_down_band)
            and status_and_len.shape == (2,)
            and msg_buf.shape == (_MESSAGE_BUFFER_BYTES,)
            and t_ground.shape == (n_profile,)
            and surface_albedo.shape == (n_band, n_profile)):
        return False
    sizes = np.empty(6, np.int32)
    sizes[0] = handle
    sizes[1] = n_profile
    sizes[2] = n_layer
    sizes[3] = n_band
    sizes[4] = NUM_GAS_IDS
    sizes[5] = l_band_fluxes
    decorr = np.empty(1, np.float64)
    decorr[0] = cloud_vertical_decorr
    state = _state_pointers(sizes, p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr)
    clouds = _cloud_pointers(cloud_options, decorr, rand_seed, cloud_frac, liq_frac, ice_frac,
                             liq_mmr, ice_mmr, liq_dim, ice_dim, sizes)
    _socrates_longwave(
        *state,
        ffi.from_buffer(t_ground), ffi.from_buffer(surface_albedo),
        *clouds,
        ffi.from_buffer(flux_up), ffi.from_buffer(flux_down), ffi.from_buffer(heating_rate),
        ffi.from_buffer(flux_up_clear), ffi.from_buffer(flux_down_clear),
        ffi.from_buffer(heating_rate_clear),
        ffi.from_buffer(flux_up_band), ffi.from_buffer(flux_down_band),
        ffi.from_buffer(status_and_len[0:]), ffi.from_buffer(msg_buf),
        ffi.from_buffer(status_and_len[1:]),
    )
    keep_alive(sizes)
    keep_alive(decorr)
    keep_alive(status_and_len)
    keep_alive(msg_buf)
    return True


def _shortwave_kernel(
        handle, n_profile, n_layer, n_band, l_band_fluxes, cloud_vertical_decorr,
        cloud_options, rand_seed, status_and_len, msg_buf,
        p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr,
        cos_zenith_angle, solar_irrad, albedo_dir, albedo_diff,
        cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim,
        flux_up, flux_down, flux_direct, heating_rate, flux_up_clear, flux_down_clear,
        heating_rate_clear, flux_up_band, flux_down_band, flux_direct_band):
    band_fluxes = (n_band, n_layer + 1, n_profile) if l_band_fluxes != 0 else (0, 0, 0)
    if not (_common_shapes_ok(
            n_profile, n_layer, n_band, l_band_fluxes, cloud_options, rand_seed,
            p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr,
            cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim,
            flux_up, flux_down, heating_rate, flux_up_clear, flux_down_clear,
            heating_rate_clear, flux_up_band, flux_down_band)
            and status_and_len.shape == (2,)
            and msg_buf.shape == (_MESSAGE_BUFFER_BYTES,)
            and cos_zenith_angle.shape == (n_profile,)
            and solar_irrad.shape == (n_profile,)
            and albedo_dir.shape == (n_band, n_profile)
            and albedo_diff.shape == (n_band, n_profile)
            and flux_direct.shape == (n_layer + 1, n_profile)
            and flux_direct_band.shape == band_fluxes):
        return False
    sizes = np.empty(6, np.int32)
    sizes[0] = handle
    sizes[1] = n_profile
    sizes[2] = n_layer
    sizes[3] = n_band
    sizes[4] = NUM_GAS_IDS
    sizes[5] = l_band_fluxes
    decorr = np.empty(1, np.float64)
    decorr[0] = cloud_vertical_decorr
    state = _state_pointers(sizes, p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr)
    clouds = _cloud_pointers(cloud_options, decorr, rand_seed, cloud_frac, liq_frac, ice_frac,
                             liq_mmr, ice_mmr, liq_dim, ice_dim, sizes)
    _socrates_shortwave(
        *state,
        ffi.from_buffer(cos_zenith_angle), ffi.from_buffer(solar_irrad),
        ffi.from_buffer(albedo_dir), ffi.from_buffer(albedo_diff),
        *clouds,
        ffi.from_buffer(flux_up), ffi.from_buffer(flux_down), ffi.from_buffer(flux_direct),
        ffi.from_buffer(heating_rate),
        ffi.from_buffer(flux_up_clear), ffi.from_buffer(flux_down_clear),
        ffi.from_buffer(heating_rate_clear),
        ffi.from_buffer(flux_up_band), ffi.from_buffer(flux_down_band),
        ffi.from_buffer(flux_direct_band),
        ffi.from_buffer(status_and_len[0:]), ffi.from_buffer(msg_buf),
        ffi.from_buffer(status_and_len[1:]),
    )
    keep_alive(sizes)
    keep_alive(decorr)
    keep_alive(status_and_len)
    keep_alive(msg_buf)
    return True


announce_compiles(_longwave_kernel, "the SOCRATES longwave wrapper")
announce_compiles(_shortwave_kernel, "the SOCRATES shortwave wrapper")
