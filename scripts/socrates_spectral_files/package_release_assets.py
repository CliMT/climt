"""Package SOCRATES planet spectral files as ``.xz`` GitHub release assets.

Reads one or more spectral, ``_k``, or McICA source files (optionally given
as ``SRC=ASSET_NAME`` when the uploaded asset needs a distinct name, such as
``.../mars_dsa/mcica_data=mcica_data_mars_dsa``), writes ``<name>.xz`` files
to ``--output-dir``, and prints a ``RELEASE_FILES`` dictionary mapping each
asset name to the SHA-256 digest of its decompressed bytes.
"""
from __future__ import annotations

import argparse
import hashlib
import lzma
from pathlib import Path
import sys

_CHUNK_BYTES = 65536


def _parse_source_spec(spec: str) -> tuple[Path, str]:
    """Parse ``PATH`` or ``PATH=ASSET_NAME`` into ``(source_path, asset_name)``."""
    if "=" in spec:
        raw_path, asset_name = spec.split("=", 1)
        if not raw_path or not asset_name:
            raise ValueError(f"Invalid source specification {spec!r}")
        if "/" in asset_name or "\\" in asset_name:
            raise ValueError(f"Asset name must be a bare filename, got {asset_name!r}")
        return Path(raw_path).expanduser(), asset_name
    src = Path(spec).expanduser()
    return src, src.name


def package_assets(
    source_specs: list[str],
    output_dir: Path,
    preset: int = lzma.PRESET_DEFAULT,
) -> tuple[dict[str, str], list[tuple[str, int, int]]]:
    """Compress each source file to ``<output_dir>/<name>.xz``.

    Returns ``(checksums, sizes)`` where ``checksums`` maps asset name to the
    decompressed SHA-256 hex digest and ``sizes`` lists ``(name, raw_bytes,
    xz_bytes)`` tuples.
    """
    resolved: list[tuple[Path, str]] = []
    seen_names: set[str] = set()
    for spec in source_specs:
        src, asset_name = _parse_source_spec(spec)
        if not src.is_file():
            raise FileNotFoundError(f"Source file not found: {src}")
        if asset_name in seen_names:
            raise ValueError(f"Duplicate asset name: {asset_name!r}")
        seen_names.add(asset_name)
        resolved.append((src, asset_name))

    output_dir.mkdir(parents=True, exist_ok=True)
    checksums: dict[str, str] = {}
    sizes: list[tuple[str, int, int]] = []

    for src, asset_name in sorted(resolved, key=lambda item: item[1]):
        dest = output_dir / f"{asset_name}.xz"
        hasher = hashlib.sha256()
        raw_bytes = 0
        with src.open("rb") as fin, lzma.open(
            dest, "wb", format=lzma.FORMAT_XZ, preset=preset
        ) as fout:
            while True:
                chunk = fin.read(_CHUNK_BYTES)
                if not chunk:
                    break
                raw_bytes += len(chunk)
                hasher.update(chunk)
                fout.write(chunk)
        checksums[asset_name] = hasher.hexdigest().lower()
        sizes.append((asset_name, raw_bytes, dest.stat().st_size))

    return checksums, sizes


def format_release_files(checksums: dict[str, str]) -> str:
    """Format ``checksums`` as a ``RELEASE_FILES`` literal for ``_manifest.py``."""
    lines = ["RELEASE_FILES: dict[str, str] = {"]
    for name in sorted(checksums):
        lines.append(f'    "{name}": "{checksums[name]}",')
    lines.append("}")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Compress SOCRATES spectral files to .xz release assets and print "
            "the RELEASE_FILES SHA-256 dictionary."
        )
    )
    parser.add_argument(
        "sources",
        nargs="+",
        help="Input file paths (or PATH=ASSET_NAME to rename on output).",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=Path("build_cache/socrates-spectra-v1"),
        help="Directory where <name>.xz files will be written.",
    )
    parser.add_argument(
        "--preset",
        type=int,
        default=lzma.PRESET_DEFAULT,
        choices=range(0, 10),
        help="LZMA compression preset 0..9 (default: 6).",
    )
    args = parser.parse_args(argv)

    checksums, sizes = package_assets(args.sources, args.output_dir, preset=args.preset)
    print(format_release_files(checksums))
    total_raw = sum(r for _, r, _ in sizes)
    total_xz = sum(z for _, _, z in sizes)
    for name, raw, xz in sizes:
        print(
            f"# {name}: {raw / 1e6:.2f} MB -> {xz / 1e6:.2f} MB",
            file=sys.stderr,
        )
    print(
        f"# total ({len(sizes)} files): {total_raw / 1e6:.2f} MB -> {total_xz / 1e6:.2f} MB",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
