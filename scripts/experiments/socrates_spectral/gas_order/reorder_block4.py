"""Rewrite block 4 (gases per band) of a SOCRATES spectral file with a new gas order per band.

Only block 4 changes: block 5 and the _k file identify k-terms by gas index
(read_spectrum.F90, read_block_5_0_1), so the order of block 4 only sets which
gas is index_absorb(1), the 'major' gas for ip_overlap_k_eqv_scl.
"""
import re, shutil, sys

def _block4_span(lines):
    s = next(i for i, l in enumerate(lines) if re.match(r"\*BLOCK: TYPE =\s+4:", l, re.I))
    e = next(i for i in range(s + 1, len(lines)) if lines[i].startswith("*END"))
    return s, e

def read_block4(path):
    with open(path) as f:
        lines = f.read().split("\n")
    s, e = _block4_span(lines)
    version = int(re.search(r"VERSION =\s+(\d+)", lines[s], re.I).group(1))
    body = lines[s + 6:e]          # header line + 5 text lines (read as '(////)' after the header)
    bands, i = [], 0
    while i < len(body):
        f = body[i].split(); i += 1
        n = int(f[1]); ovl = int(f[2]) if version == 1 else None
        idx, zero_line = [], None
        if n == 0:
            if i < len(body) and body[i].startswith(" " * 9) and body[i].split() == ["0"]:
                zero_line = body[i]; i += 1
        while len(idx) < n:
            idx += [int(x) for x in body[i].split()]; i += 1
        bands.append((int(f[0]), n, ovl, idx, zero_line))
    return lines, s, e, version, bands

def write_reordered(src, dst, order_of_band):
    """order_of_band(band, idx) -> new list of gas indices (a permutation of idx)."""
    lines, s, e, version, bands = read_block4(src)
    out = []
    for band, n, ovl, idx, zero_line in bands:
        new = order_of_band(band, idx) if n > 0 else idx
        assert sorted(new) == sorted(idx), (band, idx, new)
        out.append(f"{band:5d}{'':7s}{n:5d}" + (f"{'':7s}{ovl:5d}" if version == 1 else ""))
        if zero_line is not None:
            out.append(zero_line)
        for k in range(0, len(new), 12):
            out.append(" " * 5 + "".join(f"  {g:3d}" for g in new[k:k + 12]))
    lines[s + 6:e] = out
    with open(dst, "w") as f:
        f.write("\n".join(lines))
    shutil.copyfile(src + "_k", dst + "_k")
    return [(b, order_of_band(b, idx) if n > 0 else idx) for b, n, _, idx, _ in bands]

if __name__ == "__main__":
    print(read_block4(sys.argv[1])[3:])
