"""Fetch HITRAN lines from HITRANonline (through ``hapi``) and cache them.

Each cache entry is a HITRAN 160-character ``.par`` file and a sidecar
``<file>.json`` recording what was fetched, when, with which hapi version and
HITRAN edition, and the file's sha256. A cache file serves any request whose
range it covers, for the same gas and isotopologue selection.

Cite: I.E. Gordon et al., The HITRAN2020 molecular spectroscopic database,
JQSRT 277, 107949 (2022), plus the HITRAN2024 edition paper (reference to be
confirmed); and for hapi, R.V. Kochanov et al., JQSRT 177, 15-30 (2016).
"""
from __future__ import annotations

import contextlib
import datetime
import hashlib
import io
import json
import os
import shutil
import socket
import tempfile
from pathlib import Path

from .lines import HITRAN_MOLECULE_ID, import_hapi

CITATIONS = [
    "I.E. Gordon et al., The HITRAN2020 molecular spectroscopic database, "
    "J. Quant. Spectrosc. Radiat. Transfer 277, 107949 (2022)",
    "HITRAN2024 edition paper (reference to be confirmed)",
    "R.V. Kochanov et al., HITRAN Application Programming Interface (HAPI), "
    "J. Quant. Spectrosc. Radiat. Transfer 177, 15-30 (2016)",
]
#: Give up on HITRANonline after this many seconds without any data.
STALLED_AFTER = 60.0
RECORD_LENGTH = 160


def cache_dir() -> Path:
    """``CLIMT_HITRAN_DIR``, else ``~/.cache/climt/hitran``."""
    d = os.environ.get("CLIMT_HITRAN_DIR")
    return Path(d) if d else Path.home() / ".cache" / "climt" / "hitran"


def provenance(path) -> dict:
    """The sidecar of a cached ``.par`` file."""
    with open(str(path) + ".json") as f:
        return json.load(f)


def _sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _mol_id(gas: str) -> int:
    name = gas.upper()
    if name not in HITRAN_MOLECULE_ID:
        raise ValueError(f"unknown HITRAN molecule {gas!r}; known: "
                         f"{', '.join(HITRAN_MOLECULE_ID)}")
    return HITRAN_MOLECULE_ID[name]


def _iso_key(isotopologues):
    return "all" if isotopologues == "all" else sorted(int(i) for i in isotopologues)


def _global_ids(hapi, mol: int, isotopologues) -> list[int]:
    """hapi global isotopologue ids for local ids ``isotopologues`` (or all)."""
    if isotopologues == "all":
        return [v[0] for (m, _), v in sorted(hapi.ISO.items()) if m == mol]
    out = []
    for i in isotopologues:
        if (mol, int(i)) not in hapi.ISO:
            raise ValueError(f"molecule {mol} has no isotopologue {i} in hapi.ISO")
        out.append(hapi.ISO[(mol, int(i))][0])
    return out


def _covering(gas: str, nu_min: float, nu_max: float, iso) -> list[tuple[Path, dict]]:
    """Cache files covering the request, newest fetch first."""
    d = cache_dir()
    if not d.is_dir():
        return []
    out = []
    for side in d.glob("*.par.json"):
        par = side.with_suffix("")
        if not par.exists():
            continue
        try:
            meta = json.loads(side.read_text())
            covers = (meta.get("gas") == gas and meta.get("isotopologues") == iso
                      and meta["nu_min"] <= nu_min and meta["nu_max"] >= nu_max)
        except (OSError, ValueError, KeyError, TypeError):
            continue  # unreadable or incomplete sidecar: not a cache entry
        if covers:
            out.append((par, meta))
    out.sort(key=lambda pm: (pm[1].get("fetched_utc", ""), str(pm[0])), reverse=True)
    return out


def _hitran_edition(hapi) -> str:
    for name in ("HITRAN_VERSION", "HAPI_HITRAN_VERSION", "HITRAN_EDITION"):
        v = getattr(hapi, name, None)
        if v:
            return str(v)
    return "unreported"


def fetch_lines(gas: str, nu_min: float, nu_max: float, *,
                isotopologues: str | list[int] = "all", sha256: str | None = None,
                offline: bool | None = None) -> Path:
    """Path of a cached ``.par`` file holding the lines of ``gas`` over
    [nu_min, nu_max] cm⁻¹, fetched from HITRANonline if no cache file covers it.

    ``isotopologues`` is ``"all"`` or a list of HITRAN local isotopologue
    numbers. With ``sha256``, only a file with that sum is accepted. With
    ``offline`` (default: environment variable ``CLIMT_HITRAN_OFFLINE=1``), a
    missing cache entry is an error, not a fetch.
    """
    if offline is None:
        offline = os.environ.get("CLIMT_HITRAN_OFFLINE", "") not in ("", "0")
    name = gas.upper()
    mol = _mol_id(name)
    iso = _iso_key(isotopologues)
    nu_min, nu_max = float(nu_min), float(nu_max)
    found = _covering(name, nu_min, nu_max, iso)
    if found:
        if sha256 is None:
            return found[0][0]
        for par, meta in found:
            if meta.get("sha256") == sha256 and _sha256(par) == sha256:
                return par
        par = found[0][0]
        raise ValueError(f"{par}: sha256 {_sha256(par)} does not match the pinned "
                         f"sha256 {sha256}")
    d = cache_dir()
    if offline:
        raise FileNotFoundError(f"no cached HITRAN lines for {name} ({iso}) over "
                                f"{nu_min:.8g}-{nu_max:.8g} cm-1 in {d} (offline). "
                                "Unset CLIMT_HITRAN_OFFLINE to fetch them, or set "
                                "CLIMT_HITRAN_DIR to a directory that has them")
    hapi = import_hapi()

    ids = _global_ids(hapi, mol, isotopologues)
    d.mkdir(parents=True, exist_ok=True)
    iso_tag = "all" if iso == "all" else "iso" + "-".join(map(str, iso))
    # repr of the floats keeps distinct ranges apart; a numbered suffix keeps
    # an existing entry (perhaps pinned by a recipe) from being overwritten.
    stem = f"{name}_{nu_min!r}-{nu_max!r}_{iso_tag}"
    dest, n = d / f"{stem}.par", 1
    while dest.exists() or Path(str(dest) + ".json").exists():
        n += 1
        dest = d / f"{stem}_{n}.par"
    with tempfile.TemporaryDirectory(dir=d) as tmp:
        table = f"{name}_{iso_tag}"
        old_db = hapi.VARIABLES.get("BACKEND_DATABASE_NAME")
        hapi.VARIABLES["BACKEND_DATABASE_NAME"] = tmp
        old_timeout = socket.getdefaulttimeout()
        socket.setdefaulttimeout(STALLED_AFTER)     # hapi sets none of its own
        try:
            print(f"fetching {name} lines, {nu_min:.8g}-{nu_max:.8g} cm-1, from HITRANonline "
                  f"into {d}", flush=True)
            with contextlib.redirect_stdout(io.StringIO()):     # a line per 64 kB
                hapi.fetch_by_ids(table, ids, nu_min, nu_max)
        except Exception as e:
            raise RuntimeError(f"fetching HITRAN lines for {name} ({iso}) over "
                               f"{nu_min:g}-{nu_max:g} cm-1 from HITRANonline failed "
                               f"({type(e).__name__}: {e}); nothing cached in {d}. "
                               "Offline, put a covering .par and sidecar in that "
                               "directory or set CLIMT_HITRAN_DIR.") from e
        finally:
            socket.setdefaulttimeout(old_timeout)
            if old_db is not None:
                hapi.VARIABLES["BACKEND_DATABASE_NAME"] = old_db
        data = Path(tmp) / f"{table}.data"
        staged = Path(tmp) / dest.name
        if data.exists():
            with open(data) as f:
                for n, rec in enumerate(f, 1):
                    rec = rec.rstrip("\r\n")
                    if rec and len(rec) != RECORD_LENGTH:
                        raise ValueError(f"HITRANonline returned a {len(rec)}-character "
                                         f"record (line {n}); expected {RECORD_LENGTH}")
            shutil.copyfile(data, staged)
        else:
            staged.write_text("")
        digest = _sha256(staged)
        if sha256 is not None and digest != sha256:
            raise ValueError(f"{dest}: fetched sha256 {digest} does not match the "
                             f"pinned sha256 {sha256}; not cached")
        meta = {
            "gas": name, "nu_min": nu_min, "nu_max": nu_max, "isotopologues": iso,
            "fetched_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(
                timespec="seconds"),
            "hapi_version": str(getattr(hapi, "HAPI_VERSION", "?")),
            "hitran_edition": _hitran_edition(hapi),
            "sha256": digest, "source": "HITRANonline",
        }
        side_tmp = Path(tmp) / (dest.name + ".json")
        side_tmp.write_text(json.dumps(meta, indent=1))
        # The .par goes in first and the sidecar last: a .par without a
        # sidecar is never used.
        os.replace(staged, dest)
        os.replace(side_tmp, str(dest) + ".json")
    return dest
