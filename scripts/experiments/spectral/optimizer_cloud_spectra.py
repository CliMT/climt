"""Cloud spectra and the three overcast cases of kfit_clouds.py for the table optimizer.

Writes to ``--out`` (default spectral_build/cloud_spectra, not in git):

    <particles>.npz     mass absorption coefficient (m2 kg-1) of the droplets and ice
                        particles of kfit_clouds.py, on the wavenumbers (cm-1) of
                        SOCRATES 25.11's monochromatic files
    clouds.toml         the clouds that cover the whole sky (low_liquid, thin_cirrus,
                        deep_overcast) as [[optimize.clouds]] tables, to be put at the
                        end of a recipe with an [optimize] section

A file holds the mean over the size distributions that kfit_clouds.py averages.
Interpolation and band averages are linear in the coefficient, so its band means
are those of kfit_clouds.py.

    SOCRATES_SRC=/path/to/socrates_2511 PYTHONPATH=$PWD python \\
        scripts/experiments/spectral/optimizer_cloud_spectra.py [--out DIR]
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import kfit_clouds as K  # noqa: E402

OUT = HERE.parents[2] / "spectral_build" / "cloud_spectra"
NAMES = {"liquid": f"droplets_{1e6 * K.LIQUID_RADIUS:.0f}um",
         "ice": "ice_{:.0f}-{:.0f}um".format(*(1e6 * x for x in K.ICE_BIN))}


def write(out) -> Path:
    """Write the spectra and clouds.toml; returns the path of the latter."""
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    spectra = K.CloudSpectra()
    for phase, blocks in spectra.groups.items():
        nu = np.unique(np.concatenate([0.01 / b["data"][:, 0] for b in blocks]))
        np.savez(out / f"{NAMES[phase]}.npz", wavenumber_cm1=nu,
                 mass_absorption_coefficient_m2_kg1=spectra.spectrum(phase, nu))
    text = []
    for name, (layers, fraction) in K.CLOUDS.items():
        if fraction != 1.0:
            continue
        text += ["[[optimize.clouds]]", f'name = "{name}"', "layers = ["]
        for phase, top, bottom, path in layers:
            text.append(f'    {{spectrum = "{out / NAMES[phase]}.npz", p_top_Pa = {float(top)}, '
                        f"p_bottom_Pa = {float(bottom)}, water_path_kg_m2 = {path}}},")
        text += ["]", ""]
    (out / "clouds.toml").write_text("\n".join(text), encoding="utf-8")
    return out / "clouds.toml"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    print("wrote", write(ap.parse_args().out))
