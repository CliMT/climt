"""Write ``codron_ocean.npz``: a day of the Codron ocean from when climt still moved its heat itself.

    PYTHONPATH=$PWD python -m tests.golden.make_codron_ocean        (at climt d6b46528)

One day of ``ocean_step`` on a 16 x 32 Gaussian grid with 30 % land, far from balanced: with every process, with each
one switched off, and with a prescribed convergence and a floor on the temperature. The file is not overwritten: do not
write it again to make a refactor pass.
"""
from pathlib import Path

import numpy as np

FILE = Path(__file__).resolve().parent / "codron_ocean.npz"
COMMIT = "climt d6b46528"
RADIUS, ROTATION = 6.371e6, 7.292e-5
DAY = 86400.0
CONSTANTS = {"sea_water_density": 1027.0, "sea_water_heat_capacity": 3985.0}
CASES = {
    "all": {},
    "no_ekman": {"ekman": False},
    "no_sverdrup": {"sverdrup": False},
    "no_gent_mcwilliams": {"gent_mcwilliams": False},
    "no_diffusion": {"diffusion": False},
    "no_convection": {"convective_adjustment": False},
    "prescribed_and_floor": {"minimum_temperature": 275.0},
}


def inputs(nlat=16, nlon=32):
    """Temperatures and forcing in ocean order, and the arguments of ``build_ocean_grid``."""
    rng = np.random.default_rng(29)
    lat = np.degrees(np.arcsin(np.polynomial.legendre.leggauss(nlat)[0]))
    lat, lon = np.meshgrid(lat, 360.0 * np.arange(nlon) / nlon, indexing="ij")
    ts = 273.0 + 27.0 * np.cos(np.radians(lat))**2 + rng.uniform(-3.0, 3.0, lat.shape)
    return {
        "lat": lat, "lon": lon, "area_type": np.where(rng.random(lat.shape) < 0.3, "land", "sea"),
        "ts": ts, "td": ts - rng.uniform(-2.0, 12.0, lat.shape),
        "tau_x": rng.uniform(-0.2, 0.2, lat.shape), "tau_y": rng.uniform(-0.2, 0.2, lat.shape),
        "net_downward_heat_flux": rng.uniform(-300.0, 300.0, lat.shape),
        "prescribed_heat_convergence": rng.uniform(-50.0, 50.0, lat.shape)}


def run(x, case, convert=np.asarray):
    """One day of ``case`` from the inputs ``x``: ``{name: array}``."""
    from climt._components.codron_ocean import kernels
    from climt._components.codron_ocean.geometry import build_ocean_grid

    grid = build_ocean_grid(x["lat"], x["lon"], x["area_type"], RADIUS, ROTATION)
    params = kernels.OceanParameters(**CONSTANTS, **CASES[case])
    names = ["tau_x", "tau_y", "net_downward_heat_flux"]
    if case == "prescribed_and_floor":
        names.append("prescribed_heat_convergence")
    ts, td, diagnostics = kernels.ocean_step(
        convert(x["ts"]), convert(x["td"]), {name: convert(x[name]) for name in names}, grid, params, DAY)
    return {"ts": ts, "td": td, **diagnostics}


if __name__ == "__main__":
    if FILE.exists():
        raise SystemExit(f"{FILE} exists and is not written again")
    given = inputs()
    out = {f"{case}.{name}": value for case in CASES for name, value in run(given, case).items()}
    np.savez_compressed(FILE, commit=COMMIT, **{f"in.{k}": v for k, v in given.items()}, **out)
