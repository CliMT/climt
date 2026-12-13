"""SOCRATES 25.11 radiation scheme through cffi.

Manages opaque spectrum handles (``load_spectrum``, ``load_mcica``,
``free_spectrum``, ``spectrum_info``), OpenMP thread controls, and error
reporting via ``SocratesError``.
"""

import operator
import os
from typing import NamedTuple

import numpy as np

from . import _socrates_cffi as _compiled

ffi, lib = _compiled.ffi, _compiled.lib

_MAX_PATH_BYTES = 254
_MESSAGE_BUFFER_BYTES = 512


class SocratesError(RuntimeError):
    """Error raised by the SOCRATES radiation library."""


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
    nb_alloc = max(_handle_bands.get(h, 0), 1)
    wl_short = np.empty(nb_alloc, dtype=np.float64)
    wl_long = np.empty(nb_alloc, dtype=np.float64)
    gas_ids_buf = np.empty(NUM_GAS_IDS, dtype=np.int32)
    n_band = ffi.new("int32_t *")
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
    if nb != nb_alloc:
        wl_short = wl_short[:nb].copy()
        wl_long = wl_long[:nb].copy()
    return SpectrumInfo(
        n_band=nb,
        wavelength_short=wl_short,
        wavelength_long=wl_long,
        gas_ids=tuple(int(g) for g in gas_ids_buf[:ng]),
    )


def set_num_threads(num_threads: int) -> None:
    """Set the OpenMP thread count used by SOCRATES."""
    n = _int32(num_threads, "num_threads")
    if n < 1:
        raise ValueError("num_threads must be >= 1, got %d" % n)
    lib.socrates_set_num_threads(ffi.new("int32_t *", n))


def get_max_threads() -> int:
    """Return the OpenMP maximum thread count used by SOCRATES."""
    out = ffi.new("int32_t *")
    lib.socrates_get_max_threads(out)
    return int(out[0])
