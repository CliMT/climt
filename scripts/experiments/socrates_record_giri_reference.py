"""Record reference LW/SW outputs from Giri's SOCRATES wrapper (commit c7ab54d6).

Builds Giridharan Sankar's original SOCRATES wrapper from git commit
``c7ab54d6`` (``c7ab54d6ae9cf04e0e883edb4d27699acc844bde``) in a temporary
scratch directory via ``git archive`` (never mutating the worktree or main
repository), runs ``SocratesLongwave`` and ``SocratesShortwave`` on a
cloud-free 30-layer H2O-only Earth column using the identical ``sp_lw_ga9``
and ``sp_sw_ga9`` spectral files from ``fortran/tests/fixtures/socrates/``,
and writes ``fortran/tests/fixtures/socrates/giri_h2o_column.npz``.

Makefile and build edits applied inside the temporary scratch copy of
``c7ab54d6`` (for macOS without GNU ``gsed`` or Fortran ``netcdf.mod``):

1. Replace ``$(PWD)`` with ``$(CURDIR)`` in ``climt/_lib/socrates/Makefile``
   so ``make -C`` resolves paths in the temporary directory regardless of the
   caller's working directory.
2. Replace GNU ``sed -i '`` with BSD ``sed -i '' '`` and ``\\s*`` with
   ``[[:space:]]*`` on Darwin (``gsed`` is not installed on macOS, and BSD
   basic regex treats ``\\s`` as literal ``s``).
3. Force ``BUILD_TARGET := radlib.a`` in ``climt/_lib/socrates/Makefile``.
   ``climt-dev`` has no ``nf-config`` or ``netcdf.mod``, whereas conda base's
   C-only ``nc-config`` would trigger ``BUILD_TARGET := all``; ``runeswrap``
   and ``runes_driver`` only link ``radlib.a``.
4. Delete the ``make_block_17.f90`` entry from ``socrates_2511/make/Mk_src_gen``
   immediately before ``./build_code`` (``make_block_17`` ``USE netcdf`` for
   spectral-file generation only and is never called by RUNES).
5. Compile ``climt/_components/socrates/runesbuild.py`` from the temporary
   checkout root with ``SDKROOT`` set via ``xcrun --show-sdk-path`` and
   Homebrew GCC's ``libgfortran`` directory on ``LIBRARY_PATH`` / ``LDFLAGS``
   on Darwin so ``clang`` resolves ``-lgfortran``.

Run from the worktree root:
  conda run -n climt-dev python scripts/experiments/socrates_record_giri_reference.py
"""

from __future__ import annotations

import os
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

GIRI_COMMIT = "c7ab54d6"
REPO_ROOT = Path(__file__).resolve().parents[2]
FIXTURES_DIR = REPO_ROOT / "fortran" / "tests" / "fixtures" / "socrates"
OUT_PATH = FIXTURES_DIR / "giri_h2o_column.npz"

_SUBPROCESS_RUNNER = r'''
import json
import os
import sys
import types
from datetime import datetime
import numpy as np
import sympl

tmp_dir = sys.argv[1]
sp_lw_path = sys.argv[2]
sp_sw_path = sys.argv[3]
out_path = sys.argv[4]

# Register lightweight package stubs for climt and climt._components pointing
# into tmp_dir so we do NOT execute climt/__init__.py (which imports unrelated
# Cython extensions not built in the scratch archive) and never import any
# installed climt outside tmp_dir.
climt_pkg = types.ModuleType("climt")
climt_pkg.__path__ = [os.path.join(tmp_dir, "climt")]
climt_pkg.__package__ = "climt"
sys.modules["climt"] = climt_pkg

comp_pkg = types.ModuleType("climt._components")
comp_pkg.__path__ = [os.path.join(tmp_dir, "climt", "_components")]
comp_pkg.__package__ = "climt._components"
sys.modules["climt._components"] = comp_pkg

# Ensure top_of_model_pressure matches climt/__init__.py at c7ab54d6.
try:
    sympl.set_constant("top_of_model_pressure", 20.0, "Pa")
except ValueError:
    pass

from climt._core.initialization import (
    HybridSigmaPressureDiagnosticComponent,
    get_hybrid_sigma_pressure_levels,
)
from climt._core.util import get_interface_values
from climt._components.socrates.lw_component import SocratesLongwave
from climt._components.socrates.sw_component import SocratesShortwave
from climt._components.socrates import utils as socrates_utils
from climt._components.socrates import _runesfile as runesfile_mod
from climt._components.socrates import _runes_driver_mod

# Verify every loaded module came from tmp_dir, not worktree/main repo.
real_tmp = os.path.realpath(tmp_dir)
for mod in (
    HybridSigmaPressureDiagnosticComponent,
    SocratesLongwave,
    SocratesShortwave,
    socrates_utils,
    runesfile_mod,
    _runes_driver_mod,
):
    mod_file = os.path.realpath(getattr(mod, "__file__", None) or sys.modules[mod.__module__].__file__)
    assert mod_file.startswith(real_tmp + os.sep), f"Unexpected import outside scratch dir: {mod_file}"

n_layer = 30
n_profile = 1
p_surf = 101320.0
p_top = 20.0

hybrid = get_hybrid_sigma_pressure_levels(
    num_levels=n_layer + 1,
    reference_pressure=p_surf,
    model_top_pressure=p_top,
)
diag_p = HybridSigmaPressureDiagnosticComponent()(
    {
        "time": datetime(2000, 1, 1),
        "atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels": hybrid[
            "atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels"
        ],
        "atmosphere_hybrid_sigma_pressure_b_coordinate_on_interface_levels": hybrid[
            "atmosphere_hybrid_sigma_pressure_b_coordinate_on_interface_levels"
        ],
        "surface_air_pressure": sympl.DataArray(
            np.array([[p_surf]], dtype=np.float64),
            dims=["lat", "lon"],
            attrs={"units": "Pa"},
        ),
    }
)

p_layer = np.asarray(diag_p["air_pressure"].values, dtype=np.float64).reshape(n_layer, n_profile)
p_level = np.asarray(
    diag_p["air_pressure_on_interface_levels"].values, dtype=np.float64
).reshape(n_layer + 1, n_profile)

# Smooth Earth-like tropospheric temperature profile with 210 K tropopause and
# realistic water vapour profile (bottom-up: index 0 is surface).
t_layer = np.maximum(210.0, 295.0 * (p_layer / p_surf) ** 0.19)
t_ground = np.array([297.0], dtype=np.float64)
h2o = 0.012 * (p_layer / p_surf) ** 3 + 4.0e-6

# Instantiate Giri's components with the identical ga9 spectral files.
lw = SocratesLongwave(spectral_file=sp_lw_path)
sw = SocratesShortwave(spectral_file=sp_sw_path)

t_level = get_interface_values(t_layer, t_ground, p_layer, p_level)

dims_mid = ["mid_levels", "col"]
dims_int = ["interface_levels", "col"]
dims_col = ["col"]

state = {
    "time": datetime(2000, 1, 1),
    "air_pressure": sympl.DataArray(p_layer.copy(), dims=dims_mid, attrs={"units": "Pa"}),
    "air_pressure_on_interface_levels": sympl.DataArray(
        p_level.copy(), dims=dims_int, attrs={"units": "Pa"}
    ),
    "air_temperature": sympl.DataArray(t_layer.copy(), dims=dims_mid, attrs={"units": "degK"}),
    "air_temperature_on_interface_levels": sympl.DataArray(
        np.zeros((n_layer + 1, n_profile), dtype=np.float64),
        dims=dims_int,
        attrs={"units": "degK"},
    ),
    "surface_temperature": sympl.DataArray(t_ground.copy(), dims=dims_col, attrs={"units": "degK"}),
    "solar_zenith_angle": sympl.DataArray(
        np.array([float(lw._zenith_angle)], dtype=np.float64),
        dims=dims_col,
        attrs={"units": "radians"},
    ),
    "cloud_area_fraction_in_atmosphere_layer": sympl.DataArray(
        np.zeros((n_layer, n_profile), dtype=np.float64), dims=dims_mid, attrs={"units": "dimensionless"}
    ),
    "mass_content_of_cloud_liquid_water_in_atmosphere_layer": sympl.DataArray(
        np.zeros((n_layer, n_profile), dtype=np.float64), dims=dims_mid, attrs={"units": "kg m^-2"}
    ),
    "mass_content_of_cloud_ice_in_atmosphere_layer": sympl.DataArray(
        np.zeros((n_layer, n_profile), dtype=np.float64), dims=dims_mid, attrs={"units": "kg m^-2"}
    ),
    "cloud_water_droplet_radius": sympl.DataArray(
        np.zeros((n_layer, n_profile), dtype=np.float64), dims=dims_mid, attrs={"units": "micrometer"}
    ),
    "cloud_ice_particle_size": sympl.DataArray(
        np.zeros((n_layer, n_profile), dtype=np.float64), dims=dims_mid, attrs={"units": "micrometer"}
    ),
}

for gas, prop_name in socrates_utils.gas_name_mapping.items():
    if gas == "h2o":
        state[prop_name] = sympl.DataArray(h2o.copy(), dims=dims_mid, attrs={"units": "kg/kg"})
    else:
        state[prop_name] = sympl.DataArray(
            np.zeros((n_layer, n_profile), dtype=np.float64),
            dims=dims_mid,
            attrs={"units": "dimensionless"},
        )

for aero, prop_name in socrates_utils.aerosol_name_mapping.items():
    state[prop_name] = sympl.DataArray(
        np.zeros((n_layer, n_profile), dtype=np.float64),
        dims=dims_mid,
        attrs={"units": "dimensionless"},
    )

tend_lw, diag_lw = lw(state)
tend_sw, diag_sw = sw(state)

g = float(lw._g)
r_gas_dry = float(lw._R)
cp_air_dry = float(lw._Cpd)
seconds_per_day = float(lw._secs_per_day)
zenith_angle = np.array([float(lw._zenith_angle)], dtype=np.float64)
solar_irrad = np.array([float(sw._solar_constant)], dtype=np.float64)

# Match Giri runes_driver.f90 lines 207-208 verbatim:
mass = np.abs(p_level[1:] - p_level[:-1]) / g
density = p_layer / (r_gas_dry * t_layer)
cp = np.full((n_layer, n_profile), cp_air_dry, dtype=np.float64)

lw_flux_down = np.asarray(diag_lw["downwelling_longwave_flux_in_air"].values, dtype=np.float64).reshape(n_layer + 1, n_profile)
lw_flux_up = np.asarray(diag_lw["upwelling_longwave_flux_in_air"].values, dtype=np.float64).reshape(n_layer + 1, n_profile)
lw_heating_rate = np.asarray(tend_lw["air_temperature"].values, dtype=np.float64).reshape(n_layer, n_profile)

sw_flux_down = np.asarray(diag_sw["downwelling_shortwave_flux_in_air"].values, dtype=np.float64).reshape(n_layer + 1, n_profile)
sw_flux_up = np.asarray(diag_sw["upwelling_shortwave_flux_in_air"].values, dtype=np.float64).reshape(n_layer + 1, n_profile)
sw_heating_rate = np.asarray(tend_sw["air_temperature"].values, dtype=np.float64).reshape(n_layer, n_profile)

np.savez(
    out_path,
    giri_commit=np.array("c7ab54d6"),
    p_layer=p_layer,
    t_layer=t_layer,
    p_level=p_level,
    t_level=t_level,
    mass=mass,
    density=density,
    cp=cp,
    h2o=h2o,
    t_ground=t_ground,
    zenith_angle=zenith_angle,
    cos_zenith_angle=np.cos(zenith_angle),
    solar_irrad=solar_irrad,
    albedo_lw=np.float64(lw.albedo_lw),
    albedo_sw=np.float64(sw.albedo_sw),
    g=np.float64(g),
    r_gas_dry=np.float64(r_gas_dry),
    cp_air_dry=np.float64(cp_air_dry),
    seconds_per_day=np.float64(seconds_per_day),
    lw_l_rayleigh=np.bool_(False),
    sw_l_rayleigh=np.bool_(True),
    lw_flux_down=lw_flux_down,
    lw_flux_up=lw_flux_up,
    lw_heating_rate=lw_heating_rate,
    sw_flux_down=sw_flux_down,
    sw_flux_up=sw_flux_up,
    sw_heating_rate=sw_heating_rate,
)

summary = {
    "lw_flux_down_surf": float(lw_flux_down[0, 0]),
    "lw_flux_up_toa": float(lw_flux_up[-1, 0]),
    "lw_hr_min_max_k_day": [float(lw_heating_rate.min() * 86400.0), float(lw_heating_rate.max() * 86400.0)],
    "sw_flux_down_surf": float(sw_flux_down[0, 0]),
    "sw_flux_up_toa": float(sw_flux_up[-1, 0]),
    "sw_hr_min_max_k_day": [float(sw_heating_rate.min() * 86400.0), float(sw_heating_rate.max() * 86400.0)],
}
print("SUMMARY_JSON:" + json.dumps(summary))
'''


def _patch_giri_makefile(makefile_path: Path) -> None:
    """Patch Giri's c7ab54d6 Makefile for a scratch checkout build on macOS/Linux."""
    text = makefile_path.read_text()
    text = text.replace("$(PWD)", "$(CURDIR)")
    if platform.system() == "Darwin":
        text = text.replace("sed -i '", "sed -i '' '")
    text = text.replace(r"\s*", "[[:space:]]*")
    text = text.replace("BUILD_TARGET := all", "BUILD_TARGET := radlib.a")
    text = text.replace(
        "BUILD_TARGET := radlib.a cklib.a scatlib.a cosplib.a flexchemlib.a",
        "BUILD_TARGET := radlib.a",
    )
    sed_inplace = "sed -i ''" if platform.system() == "Darwin" else "sed -i"
    text = text.replace(
        "\tcd socrates_2511 && ./build_code $(BUILD_TARGET)",
        f"\t{sed_inplace} '/make_block_17\\.f90/d' socrates_2511/make/Mk_src_gen\n"
        "\tcd socrates_2511 && ./build_code $(BUILD_TARGET)",
    )
    makefile_path.write_text(text)


def _build_env() -> dict[str, str]:
    """Build environment with macOS SDKROOT and gfortran library path when on Darwin."""
    env = os.environ.copy()
    if platform.system() == "Darwin":
        if "SDKROOT" not in env:
            sdk = subprocess.check_output(["xcrun", "--show-sdk-path"], text=True).strip()
            env["SDKROOT"] = sdk
        fc = env.get("FC", "gfortran")
        libgfortran = subprocess.check_output([fc, "-print-file-name=libgfortran.dylib"], text=True).strip()
        if libgfortran and os.path.sep in libgfortran:
            lib_dir = os.path.dirname(libgfortran)
            env["LIBRARY_PATH"] = f"{lib_dir}:{env['LIBRARY_PATH']}" if env.get("LIBRARY_PATH") else lib_dir
            extra_ld = f"-L{lib_dir} -Wl,-rpath,{lib_dir}"
            env["LDFLAGS"] = f"{env['LDFLAGS']} {extra_ld}".strip() if env.get("LDFLAGS") else extra_ld
    return env


def _extract_giri_checkout(scratch_dir: Path) -> None:
    """Extract only the files needed from c7ab54d6 into scratch_dir."""
    archive = subprocess.run(
        [
            "git",
            "-C",
            str(REPO_ROOT),
            "archive",
            GIRI_COMMIT,
            "--",
            "climt/_lib/socrates/Makefile",
            "climt/_lib/socrates/patchfiles",
            "climt/_lib/socrates/socrates_2511.tar.xz",
            "climt/_components/socrates",
            "climt/_core",
        ],
        check=True,
        stdout=subprocess.PIPE,
    )
    subprocess.run(
        ["tar", "-x", "-C", str(scratch_dir)],
        input=archive.stdout,
        check=True,
    )


def main() -> None:
    sp_lw = FIXTURES_DIR / "sp_lw_ga9"
    sp_sw = FIXTURES_DIR / "sp_sw_ga9"
    for path in (sp_lw, sp_sw):
        if not path.is_file():
            raise FileNotFoundError(path)

    with tempfile.TemporaryDirectory(prefix="giri_socrates_build_") as tmp:
        scratch = Path(tmp)
        print(f"Extracting {GIRI_COMMIT} into temporary directory {scratch} ...")
        _extract_giri_checkout(scratch)

        socrates_lib_dir = scratch / "climt" / "_lib" / "socrates"
        _patch_giri_makefile(socrates_lib_dir / "Makefile")

        env = _build_env()
        arch = platform.system()
        print(f"Building librunes.a (CLIMT_ARCH={arch}) ...")
        subprocess.run(
            ["make", "-C", str(socrates_lib_dir), f"CLIMT_ARCH={arch}"],
            env=env,
            check=True,
        )

        print("Compiling Giri cffi extension (_runes_driver_mod) ...")
        subprocess.run(
            [sys.executable, "climt/_components/socrates/runesbuild.py"],
            cwd=scratch,
            env=env,
            check=True,
        )

        runner_path = scratch / "run_giri_reference.py"
        runner_path.write_text(_SUBPROCESS_RUNNER)

        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        print("Running Giri SocratesLongwave & SocratesShortwave on 30-layer H2O-only column ...")
        run_env = env.copy()
        run_env["PYTHONPATH"] = str(scratch)
        proc = subprocess.run(
            [sys.executable, str(runner_path), str(scratch), str(sp_lw), str(sp_sw), str(OUT_PATH)],
            cwd=scratch,
            env=run_env,
            text=True,
            stdout=subprocess.PIPE,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"Giri reference runner failed with exit code {proc.returncode}"
            )
        for line in proc.stdout.splitlines():
            print(line)

    print(f"Saved Giri reference fixture to {OUT_PATH}")


if __name__ == "__main__":
    main()
