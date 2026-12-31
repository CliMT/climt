"""How fast do clones of one state part, by the kind of noise?

Usage::

    PYTHONPATH=$PWD conda run -n climt-dev python examples/aquaplanet/clone_spread.py \\
        --checkpoint debug_data/aquaplanet/earth_gcm_cork_jax/checkpoints/<newest>/checkpoint.pkl \\
        --members 16 --days 14 --method {sppt,vorticity,pressure}

The checkpoint is one of a JAX GCM run of ``run.py`` without noise. Every member starts
from its state, and then

- ``sppt``: the physics tendencies are multiplied by ``climt.SPPT``'s random factor;
- ``vorticity``: ``climt.VorticityNoise``'s random wind tendency is added;
- ``pressure``: the logarithm of surface pressure is perturbed once, at the start, and there
  is no noise afterwards.

With the two noises all members have one random pattern at the start and a random key each, as
clones have in a rare-event algorithm (``JaxGCM.reseed``).

``pressure`` is the perturbation that AI+RES gives PlaSim's clones (arXiv:2510.27066,
section S4.5): noise of amplitude eps = 3e-3, which is ``--amplitude``, added to the spherical
harmonics of ln(surface pressure). The paper does not say how they are normalised, so what is
done here is a reading of PlaSim's code, which its authors may have changed. ``subroutine
noise`` (plasim.f90, KICK = 1) adds a number drawn uniformly from +-eps / (2 sqrt 2), of standard
deviation eps / sqrt(24), to the real and to the imaginary part of every coefficient with zonal
wavenumber m > 0, and none to those with m = 0. PlaSim's field is
c_0 + 2 Re sum_m c_m exp(i m lambda) (fftmod.f90), with Legendre functions whose square has the
integral 1 over the sine of latitude (legmod.f90). So at truncation T the standard deviation of
ln(surface pressure) at a grid point is eps sqrt(T (T + 1) / 24), averaged over the
globe: for 3e-3 it is 0.015 or 15 hPa at T24, and 0.026 at PlaSim's T42. (The paper that AI+RES
follows, arXiv:1709.03757, writes of a range of +-eps sqrt 2, which is four times as wide.) The zonal
mean is left alone, and the physics of the first step still sees the unperturbed pressure.

Into ``--out`` go, for each member, ``member_<i>.nc`` with the daily means of the temperature at
2 m and of the height of the 500 hPa surface, and then ``spread.nc``: the standard deviation
between the members, for daily and for running 7-day means (of the 7 days up to and
including ``day``), over 40-50 N in two ways:

- ``grid points``: of the values at a grid point, as the root mean square over the band;
- ``1000 km boxes``: of the means over boxes 10 degrees of latitude high and about 1000 km wide, as
  the root mean square over the boxes of the band.

The members run ``--batch`` at a time, which changes them by round-off only. Repeating a
command runs the members that have no file yet, so a stopped run loses at most the batch it was
in, and a larger ``--members`` adds to an ensemble.
"""
from __future__ import annotations

import argparse
from datetime import timedelta
import json
import os
from pathlib import Path
import pickle
import sys
import time

import numpy as np
from sympl import get_constant
import xarray as xr

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from climt import SPPT, VorticityNoise, get_grid  # noqa: E402
from climt._core.compile import ArraySpec  # noqa: E402
from climt.io import BoxMean, Derived, Every, Mean, Output, OutputPlan  # noqa: E402
from examples.aquaplanet.planets import activate, make_physics, make_surface  # noqa: E402
from examples.aquaplanet.run import DAY, MAIN_REPO_ROOT, _make_jax_model  # noqa: E402

DEFAULT_OUT = str(MAIN_REPO_ROOT / "debug_data" / "clone_spread")
#: Each method's amplitude: SPPT's standard deviation, the wind's energy input in m^2 s^-3,
#: and PlaSim's eps for the coefficients of ln(surface pressure).
AMPLITUDES = {
    "sppt": SPPT.standard_deviation,
    "vorticity": VorticityNoise.energy_input_rate,
    "pressure": 3e-3,
}
FIELDS = {"air_temperature_at_2m": "K", "geopotential_height_at_500hPa": "m"}
BAND = (40.0, 50.0)
BOX_WIDTH_M = 1e6
TIME_MEANS = ("daily", "7-day running")
AVERAGES = ("grid points", "1000 km boxes")


# ------------------------------------------------------------------ the members

def _noise(method: str, amplitude: float, seed: int):
    if method == "sppt":
        return SPPT(standard_deviation=amplitude, seed=seed)
    if method == "vorticity":
        return VorticityNoise(energy_input_rate=amplitude, seed=seed)
    return None


def start_model(checkpoint, method: str, amplitude: float | None = None, seed: int = 0):
    """``(model, state, carry)``: the model for ``method``, and the checkpoint's state in it.

    A model with noise refuses a checkpoint without it. So a model without noise takes the
    checkpoint, and the noise's own fields and its first pattern are added to what it holds.
    """
    checkpoint = Path(checkpoint)
    with open(checkpoint, "rb") as f:
        saved = pickle.load(f)["model"]
    # <run>/checkpoints/ckpt-<time>/checkpoint.pkl
    attrs = json.loads((checkpoint.resolve().parents[2] / "attributes.json").read_text())
    if (attrs["mode"], attrs["backend"]) != ("gcm", "jax"):
        raise ValueError(f"{checkpoint} is of a {attrs['mode']} run with backend "
                         f"{attrs['backend']!r}; clones need one of the JAX GCM")
    nz, ny, nx = np.shape(saved["state"]["air_temperature"])
    planet = activate(attrs["planet"], radiation=attrs["radiation"])
    grid = get_grid(nx=nx, ny=ny, nz=nz, p_surf_in_Pa=planet.surface_pressure)

    def build(stochastic):
        physics = make_physics(planet, radiation=attrs["radiation"],
                               boundary_layer=attrs["boundary_layer"])
        return _make_jax_model("gcm", planet, grid, physics, make_surface(planet),
                               timedelta(minutes=attrs["dt_minutes"]), attrs["seed"],
                               stochastic)[1]

    model = build(None)
    model.restore(saved)
    state, carry = dict(model.state), model.carry
    noise = _noise(method, AMPLITUDES[method] if amplitude is None else amplitude, seed)
    if noise is not None:
        parent, model = model, build(noise)
        model.time, model.step_index = parent.time, parent.step_index
        state = {**model.state, **state}
        carry = {**carry, "stochastic": model.carry["stochastic"]}
    return model, state, carry


def _pressure_noise(key, eps: float, L: int, truncation: int):
    """PlaSim's noise on ln(surface pressure) as the dynamics' coefficients ``(L, 2L - 1)``; see
    the top of this file."""
    import jax
    import jax.numpy as jnp
    from gfs_dynamical_core.jax.transforms import enforce_triangular_truncation

    width = eps / np.sqrt(2.0)
    parts = jax.random.uniform(key, (2, L, 2 * L - 1), jnp.float64, -width / 2, width / 2)
    # The dynamics' harmonics are orthonormal on the sphere: PlaSim's P exp(i m lambda), over
    # sqrt(2 pi). Column L - 1 is m = 0.
    noise = np.sqrt(2.0 * np.pi) * (parts[0] + 1j * parts[1]).at[:, L - 1].set(0.0)
    return enforce_triangular_truncation(noise, L, truncation)


def _perturb_pressure(model, carry, eps: float, seed: int):
    """``carry`` with PlaSim's noise on ln(surface pressure)."""
    import jax

    transforms, spec_state = model._gfs_setup.trans_config, carry["spec_state"]
    noise = _pressure_noise(jax.random.PRNGKey(seed), eps, transforms.L, transforms.truncation)
    return {**carry, "spec_state": spec_state.replace(
        log_surface_pressure=spec_state.log_surface_pressure + noise)}


def start_members(model, state, carry, method: str, members: list[int],
                  amplitude: float | None = None, seed: int = 0):
    """The stacked ``(states, carries)`` of ``members``. What a member gets depends on its
    number and ``seed`` only, not on the others."""
    import jax
    import jax.numpy as jnp

    amplitude = AMPLITUDES[method] if amplitude is None else amplitude
    carries = []
    for member in members:
        its_seed = (seed << 16) + member
        carries.append(_perturb_pressure(model, carry, amplitude, its_seed)
                       if method == "pressure" else model.reseed(carry, its_seed))

    def stack(trees):
        return jax.tree_util.tree_map(lambda *leaves: jnp.stack(leaves), *trees)

    return stack([state] * len(members)), {**stack(carries), "step_index": carry["step_index"]}


def _height_at_500hpa(gas_constant_dry, gas_constant_vapour, gravity):
    """Height above the surface of the 500 hPa level, m: the hydrostatic thickness of the air
    below it, with one virtual temperature in each layer. 0 where the surface is above it."""
    def height(xp, air_temperature, specific_humidity, air_pressure_on_interface_levels):
        pressure = xp.maximum(air_pressure_on_interface_levels, 5e4)
        virtual = air_temperature * (
            1.0 + (gas_constant_vapour / gas_constant_dry - 1.0) * specific_humidity)
        layers = virtual * xp.log(pressure[:-1] / pressure[1:])
        return gas_constant_dry / gravity * xp.sum(layers, axis=0)

    return height


def daily_plan(hours: int = 24) -> OutputPlan:
    """The means over each ``hours`` of the temperature at 2 m and the height of 500 hPa."""
    height = Derived(
        "geopotential_height_at_500hPa", "m", ("lat", "lon"),
        ("air_temperature", "specific_humidity", "air_pressure_on_interface_levels"),
        _height_at_500hpa(get_constant("gas_constant_of_dry_air", "J/kg/K"),
                          get_constant("gas_constant_of_vapor_phase", "J/kg/K"),
                          get_constant("gravitational_acceleration", "m s^-2")))
    return OutputPlan(None, [
        Output("daily", ["air_temperature_at_2m", height], [Mean(Every(hours=hours))])])


def missing_members(out, members: int) -> list[int]:
    """The members that have no file in ``out`` yet."""
    return [i for i in range(members) if not (Path(out) / f"member_{i:03d}.nc").exists()]


def _write(dataset: xr.Dataset, path: Path) -> None:
    tmp = path.with_name(path.name + ".tmp")
    dataset.to_netcdf(tmp)
    os.replace(tmp, path)


# ------------------------------------------------------------------- the spread

def boxes(radius_m: float) -> list[tuple[tuple, tuple]]:
    """``[((south, north), (west, east))]``: the band of ``BAND`` cut into equal boxes about
    1000 km wide."""
    middle = np.radians(np.mean(BAND))
    n = max(1, round(2 * np.pi * radius_m * np.cos(middle) / BOX_WIDTH_M))
    edges = np.linspace(0.0, 360.0, n + 1)
    return [(BAND, (west, east)) for west, east in zip(edges[:-1], edges[1:])]


def spread(values, latitude, longitude, radius_m: float) -> np.ndarray:
    """The spread of ``values`` (member, day, lat, lon) as (``TIME_MEANS``, ``AVERAGES``, day)."""
    fields = {"latitude": np.asarray(latitude), "longitude": np.asarray(longitude)}
    specs = {"latitude": ArraySpec("degrees_north", ("lat",), fields["latitude"].shape),
             "longitude": ArraySpec("degrees_east", ("lon",), fields["longitude"].shape)}

    def mean_over(lat, lon, array):
        dims = ("member", "day", "lat", "lon")[-array.ndim:]
        return BoxMean(lat, lon).transform(
            array, ArraySpec("", dims, array.shape), fields, specs, np)[0]

    daily = np.asarray(values, dtype=float)
    running = np.full_like(daily, np.nan)
    for day in range(6, daily.shape[1]):
        running[:, day] = daily[:, day - 6:day + 1].mean(axis=1)
    out = np.empty((len(TIME_MEANS), len(AVERAGES), daily.shape[1]))
    for i, series in enumerate((daily, running)):
        out[i, 0] = np.sqrt(mean_over(BAND, (0.0, 360.0), series.var(axis=0, ddof=1)))
        means = np.stack([mean_over(lat, lon, series) for lat, lon in boxes(radius_m)])
        out[i, 1] = np.sqrt(means.var(axis=1, ddof=1).mean(axis=0))     # (box, member, day)
    return out


def write_spread(out: Path, members: int, attrs: dict) -> Path:
    """``spread.nc`` from the files of the first ``members`` members."""
    datasets = [xr.load_dataset(out / f"member_{i:03d}.nc") for i in range(members)]
    first = datasets[0]
    radius = get_constant("planetary_radius", "m")
    result = xr.Dataset(
        {f"{name}_spread": (("time_mean", "average", "day"), spread(
            np.stack([ds[name].values for ds in datasets]),
            first["lat"].values, first["lon"].values, radius), {"units": units})
         for name, units in FIELDS.items()},
        coords={"time_mean": list(TIME_MEANS), "average": list(AVERAGES), "day": first["day"]},
        attrs={**attrs, "members": members, "latitudes": list(BAND)})
    _write(result, out / "spread.nc")
    return out / "spread.nc"


# ------------------------------------------------------------------ the driver

def _check_settings(out: Path, settings: dict) -> None:
    """``out`` holds one ensemble: write its settings, or refuse others."""
    path = out / "settings.json"
    if path.exists():
        before = json.loads(path.read_text())
        differ = [f"{name}: {before.get(name)!r} there, {value!r} now"
                  for name, value in settings.items() if before.get(name) != value]
        if differ:
            raise ValueError(f"{out} holds members with other settings ({'; '.join(differ)}); "
                             "give another --out")
        return
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / "settings.json.tmp"
    tmp.write_text(json.dumps(settings, indent=1))
    os.replace(tmp, path)


def clone_spread(checkpoint, method: str, members: int = 16, days: int = 14, batch: int = 4,
                 amplitude: float | None = None, seed: int = 0, out=None) -> str:
    """Run the members that are missing and write the spread; returns ``spread.nc``'s path."""
    if members < 2 or days < 1 or batch < 1:
        raise ValueError(f"needs members >= 2, days >= 1 and batch >= 1, got {members}, {days} "
                         f"and {batch}")
    checkpoint = Path(checkpoint).resolve()
    if checkpoint.is_dir():
        checkpoint /= "checkpoint.pkl"
    if method not in AMPLITUDES:
        raise ValueError(f"unknown method {method!r}; expected one of {tuple(AMPLITUDES)}")
    amplitude = float(AMPLITUDES[method] if amplitude is None else amplitude)
    settings = dict(checkpoint=str(checkpoint), method=method, amplitude=amplitude, seed=seed,
                    days=days)
    if out is None:
        out = Path(DEFAULT_OUT) / (f"{checkpoint.parents[2].name}_{checkpoint.parent.name}_"
                                   f"{method}{amplitude:g}_n{seed}_{days}d")
    out = Path(out)
    model, state, carry = start_model(checkpoint, method, amplitude, seed)
    _check_settings(out, settings)

    steps = DAY // model._timestep
    day_of = model.ensemble_run_function(steps, daily_plan())
    grid = model.to_state()
    coords = {
        "day": ("day", np.arange(1, days + 1), {"long_name": "days since the start, at the end "
                                                             "of the daily mean"}),
        "lat": ("lat", _along(grid["latitude"], "lat"), {"units": "degrees_north"}),
        "lon": ("lon", _along(grid["longitude"], "lon"), {"units": "degrees_east"})}
    todo = missing_members(out, members)
    for first in range(0, len(todo), batch):
        numbers = todo[first:first + batch]
        states, carries = start_members(model, state, carry, method, numbers, amplitude, seed)
        t0, daily = time.time(), []
        for day in range(1, days + 1):
            states, carries, emitted = day_of(states, model.params, carries)
            daily.append({name: np.asarray(emitted["daily"][name])[:, 0] for name in FIELDS})
            for name, values in daily[-1].items():
                if not np.all(np.isfinite(values)):
                    raise FloatingPointError(f"{name} went non-finite on day {day} in one of "
                                             f"the members {numbers}")
            print(f"[{method}] members {numbers[0]}-{numbers[-1]} day {day}/{days} "
                  f"[{time.time() - t0:.1f} s]", flush=True)
        for i, number in enumerate(numbers):
            _write(xr.Dataset(
                {name: (("day", "lat", "lon"), np.stack([one[name][i] for one in daily]),
                        {"units": units}) for name, units in FIELDS.items()},
                coords=coords, attrs={**settings, "member": number}),
                out / f"member_{number:03d}.nc")
    path = write_spread(out, members, settings)
    print(f"wrote {path}", flush=True)
    return str(path)


def _along(quantity, dim: str) -> np.ndarray:
    """A coordinate of ``get_grid`` along ``dim`` alone."""
    if quantity.ndim == 1:
        return np.asarray(quantity.values)
    return np.asarray(quantity.transpose(dim, ...).values)[:, 0]


def main(argv: list[str] | None = None) -> str:
    parser = argparse.ArgumentParser(
        description="How fast clones of one state part, by the kind of noise.")
    parser.add_argument("--checkpoint", required=True,
                        help="checkpoint.pkl, or its directory, of a JAX GCM run without noise")
    parser.add_argument("--method", required=True, choices=tuple(AMPLITUDES))
    parser.add_argument("--members", type=int, default=16)
    parser.add_argument("--days", type=int, default=14)
    parser.add_argument("--batch", type=int, default=4, help="members in memory at a time")
    parser.add_argument("--amplitude", type=float, default=None,
                        help="of the method; defaults: " + ", ".join(
                            f"{name} {value:g}" for name, value in AMPLITUDES.items()))
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--out", default=None, help=f"default: a directory in {DEFAULT_OUT}")
    args = parser.parse_args(argv)
    return clone_spread(args.checkpoint, args.method, args.members, args.days, args.batch,
                        args.amplitude, args.seed, args.out)


if __name__ == "__main__":
    main()
