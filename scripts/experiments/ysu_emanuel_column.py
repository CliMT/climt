"""Do the YSU boundary layer and Emanuel convection move the same vapour twice?

A TRAPPIST-1e ocean column with the components of ``examples/aquaplanet`` (SOCRATES once an
hour, Huang condensation, Emanuel convection, SimCloud), stepped as that example steps its column,
with five boundary layers:

    louis               ``StableBoundaryLayer``, the baseline
    ysu                 the published YSU scheme
    ysu-cloudy          YSU with the buoyancy of cloud and radiation inside the layer
    ysu-cloudy-capped   the same, but above the lifting condensation level of the lowest layer
                        K is Louis's and there is no nonlocal flux
    ysu-cloudy-no-lift  ysu-cloudy, but the parcel that finds the depth h gains nothing by
                        condensing, so that the layer cannot grow into deep cloud that way

At equilibrium the water that the boundary layer, the convection and the large-scale condensation take
up from the air below a level adds up to the evaporation, whatever the schemes do. That sum is
therefore no test. The test is whether the capped run has another state than ``ysu-cloudy``: humidity
at 925 hPa by more than 0.3 g/kg, or outgoing longwave by more than 5 W m^-2.

Two set-ups:

    mean      the example's column as it is: global-mean sunlight, calm air with 1 m/s of gusts,
              a slab ocean that starts at 280 K. ``--slab-depth`` changes the example's 50 m; a
              shallow slab has the same equilibrium and reaches it sooner.
    day       a day side: twice the global-mean sunlight, 5 m/s of wind, a sea held at
              ``--sst`` (290 K), and ``--cooling`` (1.5 K/day) below 150 hPa for the heat that the
              circulation takes to the night side. The sea is an infinite source of heat here, so
              the net flux at the top is not zero, and is no measure of drift.

What came out (26 December 2026, 50 levels, 15 minutes): in no run with YSU did the layer reach the
condensation level, on any day. In the mean over the last 50 days its top was below that level by, for ysu and
ysu-cloudy: 278 and 274 m (day, 290 K), 240 and 238 m (day, 300 K), and 178 and 147 m (mean, 2 m slab,
settled), which there is less than one model layer. The cap and the lift then have nothing to act on, and
the last three schemes give the same column bit for bit. This does not show that the two schemes may
overlap without harm: in these columns the case never came up. In a small GCM it did, for some hours in
a few columns (see the note). (The depth found in Louis's states, where nothing
acts on it, did pass the level in some step of 29, 7 and 3 days.)
The hand-over note, ``docs/superpowers/plans/2026-12-26-ysu-gcm-handover.md``, has the numbers.

Run (from the repository's root, with climt-fv on the path)::

    python scripts/experiments/ysu_emanuel_column.py --check
    python scripts/experiments/ysu_emanuel_column.py --setup day --scheme ysu --days 200
    python scripts/experiments/ysu_emanuel_column.py --setup day --report

A run writes the daily means so far to ``<out>/<setup>_<scheme>.npz`` every ten days, with its state
beside them, and goes on from there if it is started again (Adams-Bashforth then restarts at first
order). ``--report`` prints the table and draws the figure from what is there.
"""
import argparse
from datetime import timedelta
import os
from pathlib import Path
import pickle
import sys
import time
from unittest import mock

import numpy as np
from sympl import TimeDifferencingWrapper, get_constant
import xarray as xr

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from climt import (  # noqa: E402
    CodronOcean, CoupledSurface, DataOcean, StableBoundaryLayer, Surface, YSUBoundaryLayer, get_grid)
from climt._components.ysu_boundary_layer import component as ysu_component  # noqa: E402
from climt._components.ysu_boundary_layer.interface import VAPOUR_FLUX  # noqa: E402
from climt._core.saturation import huang_q_sat, saturation_params  # noqa: E402
from examples.aquaplanet.planets import (  # noqa: E402
    OCEAN_INTERVAL, activate, make_physics, make_state, radiative_methane)
from examples.aquaplanet.run import make_column_stepper  # noqa: E402

SCHEMES = ("louis", "ysu", "ysu-cloudy", "ysu-cloudy-capped", "ysu-cloudy-no-lift")
SETUPS = ("mean", "day")
CLOUD = "cloud_area_fraction_in_atmosphere_layer"
LATENT = "surface_upward_latent_heat_flux"
SENSIBLE = "surface_upward_sensible_heat_flux"

DAY_WIND = 5.0                      # m s^-1
DAY_TOP = 150e2                     # Pa, of the cooling
DEEP = 3000.0                       # m, a boundary layer above this has grown into the free troposphere
LOW_CLOUD = 800e2                   # Pa
SAVE_EVERY = 10                     # days


# ------------------------------------------------------------------ boundary layers

class Recorded(YSUBoundaryLayer):
    """``YSUBoundaryLayer`` that keeps the closure of its last step."""

    def _closure(self, field, column, surface, dt, xp):
        closure = super()._closure(field, column, surface, dt, xp)
        self.last = closure
        self.last_column = column
        return closure


def saturated_when_lifted(T, q, p, p_interior, ps, kappa):
    """Whether air of the lowest layer is saturated when lifted to each interior interface,
    ``(nlev - 1, ncol)``: the interface lies above its lifting condensation level."""
    parcel = T[0] * (p_interior / p[0]) ** kappa
    return q[0] > huang_q_sat(parcel, p_interior, saturation_params())


class Capped(Recorded):
    """YSU below the lifting condensation level of the lowest layer, Louis above it."""

    def _closure(self, field, column, surface, dt, xp):
        closure = super()._closure(field, column, surface, dt, xp)
        above = saturated_when_lifted(
            field("air_temperature"), field("specific_humidity"), field("air_pressure"),
            field("air_pressure_on_interface_levels")[1:-1], field("surface_air_pressure"),
            self._constants.Rd / self._constants.Cp)
        self.last_above = above
        self.last = closure._replace(
            K_heat=np.where(above, column.K_h, closure.K_heat),
            K_scalar=np.where(above, column.K_h, closure.K_scalar),
            K_momentum=np.where(above, column.K_m, closure.K_momentum),
            **{name: np.where(above, 0.0, getattr(closure, name))
               for name in ("heat", "vapour", "momentum_u", "momentum_v")})
        return self.last


class WithoutLift(Recorded):
    """Cloudy YSU whose parcel stays unsaturated in the search for the depth."""

    def _closure(self, field, column, surface, dt, xp):
        with mock.patch.object(ysu_component, "parcel_lift",
                               lambda theta1, q1, exner, *rest: np.zeros_like(exner)):
            return super()._closure(field, column, surface, dt, xp)


def make_boundary_layer(scheme):
    if scheme == "louis":
        return StableBoundaryLayer()
    kind = {"ysu-cloudy-capped": Capped, "ysu-cloudy-no-lift": WithoutLift}.get(scheme, Recorded)
    return kind(friction_heating=False, cloud_buoyancy=scheme != "ysu")


# ------------------------------------------------------------------ the column

def fixed_sea(sst):
    """An ocean at one temperature all year."""
    lat, lon = np.array([-90.0, 0.0, 90.0]), np.array([0.0, 120.0, 240.0, 360.0])
    data = xr.Dataset({"tos": (("time", "lat", "lon"), np.full((12, 3, 4), sst), {"units": "K"})},
                      coords={"time": np.arange(12), "lat": lat, "lon": lon})
    return CoupledSurface([Surface(DataOcean(data, compute_fluxes=False), where="sea")])


def slab(planet, depth):
    """The example's ocean, with another depth."""
    ocean = CodronOcean(mixed_layer_depth=depth, ekman=False, gent_mcwilliams=False, diffusion=False,
                        convective_adjustment=False, minimum_temperature=planet.floor)
    return CoupledSurface([Surface(ocean, where="sea", fluxes="state", interval=OCEAN_INTERVAL)])


class Column:
    """The column and what is recorded of it."""

    def __init__(self, setup, scheme, args):
        self.setup, self.scheme = setup, scheme
        self.dt = timedelta(minutes=args.dt)
        planet = activate("trappist1e")
        physics = make_physics(planet)
        self.layer = make_boundary_layer(scheme)
        physics[-1] = TimeDifferencingWrapper(self.layer)
        self.cooling = args.cooling / 86400.0           # K s^-1
        self.surface = fixed_sea(args.sst) if setup == "day" else slab(planet, args.slab_depth)
        # Louis has no depth of its own. What the published scheme would find is recorded beside it.
        self.passive = Recorded(friction_heating=False) if scheme == "louis" else None
        self._watch_convection(physics)

        self.stepper, self.steppers = make_column_stepper(physics)
        grid = get_grid(nx=1, ny=1, nz=args.nz, p_surf_in_Pa=planet.surface_pressure)
        # The state for every scheme holds the inputs of the cloudy one, so all start alike.
        self.state = make_state(planet, grid, make_physics(planet, boundary_layer="ysu-cloudy"), self.surface)
        if setup == "day":
            self.state["surface_temperature"].values[...] = args.sst
            self.state["air_temperature"].values[...] += args.sst - planet.initial_surface_temperature
            # Overhead factor of the example's column is 1/2: the mean over the planet.
            self.state["flux_adjustment_for_earth_sun_distance"].values[...] = 1.0
            self._hold_wind()
        self.state.update(self.surface.prime(self.state, recompute=True))
        self.g = get_constant("gravitational_acceleration", "m/s^2")
        self.latent_heat = get_constant("latent_heat_of_condensation", "J/kg")
        self.cp = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")

    def _watch_convection(self, physics):
        convection = next(c for c in physics if "Emanuel" in type(c).__name__)
        original = convection.array_call

        def array_call(state, timestep):
            tendencies, diagnostics = original(state, timestep)
            self.convective_drying = -np.array(tendencies["specific_humidity"]).ravel()   # kg/kg s^-1
            return tendencies, diagnostics

        convection.array_call = array_call

    def _hold_wind(self):
        self.state["eastward_wind"].values[...] = DAY_WIND
        self.state["northward_wind"].values[...] = 0.0

    def value(self, name):
        return np.ravel(self.state[name].values).astype(float)

    def step(self):
        """One step of the example's column loop; returns what is recorded of it."""
        state, dt = self.state, self.dt
        radiative_methane(state)
        diagnostics, new_state = self.stepper(state, dt)
        state.update(new_state)
        state.update(diagnostics)
        p_int = self.value("air_pressure_on_interface_levels")
        mass = (p_int[:-1] - p_int[1:]) / self.g
        drying = {}
        for component in self.steppers:
            before = self.value("specific_humidity")
            if component is self.layer:
                record = self._mixing()
            diagnostics, new_state = component(state, dt)
            state.update(new_state)
            state.update(diagnostics)
            drying[component is self.layer] = (before - self.value("specific_humidity")) / dt.total_seconds()
        if self.passive is None:
            record = self._closure(self.layer)
        if self.setup == "day":
            troposphere = state["air_pressure"].values > DAY_TOP
            state["air_temperature"].values[troposphere] -= self.cooling * dt.total_seconds()
            self._hold_wind()
        state["time"] += dt
        evaporation = self.value(LATENT)[0] / self.latent_heat
        state.update(self.surface(state))

        def from_below(drying):
            """W m^-2: water a process takes from the air below each interface."""
            return self.latent_heat * np.concatenate([[0.0], np.cumsum(mass * drying)])

        mixed = self.latent_heat * evaporation + from_below(drying[True])
        cloud = self.value(CLOUD)
        p, q = self.value("air_pressure"), self.value("specific_humidity")
        top = {name: self.value(f"{name}_flux_in_air")[-1] for name in (
            "downwelling_shortwave", "upwelling_shortwave", "downwelling_longwave", "upwelling_longwave")}
        record.update(
            Ts=self.value("surface_temperature")[0],
            q925=1e3 * np.interp(-np.log(925e2), -np.log(p), q),
            olr=top["upwelling_longwave"],
            toa=(top["downwelling_shortwave"] - top["upwelling_shortwave"]
                 + top["downwelling_longwave"] - top["upwelling_longwave"]),
            latent=self.latent_heat * evaporation,
            sensible=self.value(SENSIBLE)[0],
            rain_convective=self.value("convective_precipitation_rate")[0],
            rain_large_scale=self.value("stratiform_precipitation_rate")[0] * 8.64e7,
            cloud_max=cloud.max(),
            cloud_low=cloud[p > LOW_CLOUD].max(),
            mass_flux=self.value("cloud_base_mass_flux")[0],
            vapour=(mass * q).sum(),
            T=self.value("air_temperature"), q=1e3 * q, cloud=cloud, p=p, p_int=p_int,
            flux_mixing=mixed,
            flux_convection=from_below(self.convective_drying),
            flux_condensation=from_below(drying[False]),
        )
        return record

    def _mixing(self):
        """K, and for Louis the depth that the published YSU would find in this state."""
        if self.passive is None:
            return {}
        self.passive(self.state, self.dt)
        record = self._closure(self.passive)
        K = self.passive.last_column.K_h[:, 0]
        record.update(K=K, K_max=K.max(), entrainment=0.0)
        return record

    @staticmethod
    def _closure(layer):
        closure, column = layer.last, layer.last_column
        convective, h = bool(closure.convective[0]), float(closure.height[0])
        return dict(
            h=h if convective else np.nan, convective=float(convective), deep=float(convective and h > DEEP),
            entrainment=1e3 * float(closure.entrainment_rate[0]),
            K=closure.K_heat[:, 0], K_max=float(closure.K_heat.max()), z=column.z[:, 0])


# ------------------------------------------------------------------ a run

def _paths(args, setup, scheme):
    stem = Path(args.out) / f"{setup}{args.tag}_{scheme}"
    return stem.with_name(stem.name + ".npz"), stem.with_name(stem.name + ".pkl")


def _write(path, writer):
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as f:
        writer(f)
    os.replace(tmp, path)


def run(args):
    os.makedirs(args.out, exist_ok=True)
    column = Column(args.setup, args.scheme, args)
    table, checkpoint = _paths(args, args.setup, args.scheme)
    config = {name: getattr(args, name) for name in (
        "setup", "scheme", "dt", "nz", "sst", "cooling", "slab_depth")}
    days = []
    if checkpoint.exists():
        with open(checkpoint, "rb") as f:
            saved = pickle.load(f)
        if saved["config"] != config:
            raise ValueError(f"{checkpoint} was written with other settings: {saved['config']}")
        days = saved["days"]
        column.state = saved["state"]
        column.state.update(column.surface.prime(column.state))
        print(f"{table.stem}: continuing from day {len(days)}", flush=True)
    per_day = timedelta(days=1) // column.dt
    started, first = time.time(), len(days)
    while len(days) < args.days:
        records = [column.step() for _ in range(per_day)]
        with np.errstate(invalid="ignore"):
            day = {name: np.nanmean([r[name] for r in records], axis=0)
                   if any(np.isfinite(r[name]).any() for r in records) else np.nan for name in records[0]}
        day["K_largest"] = max(r["K_max"] for r in records)
        day["h_largest"] = max(np.nan_to_num(r["h"]) for r in records)
        day["q_min"] = min(r["q"].min() for r in records)
        if not np.isfinite(day["T"]).all():
            raise FloatingPointError(f"{table.stem}: not finite on day {len(days) + 1}")
        days.append(day)
        if len(days) % SAVE_EVERY == 0 or len(days) == args.days:
            _write(table, lambda f: np.savez(f, **{k: np.array([d[k] for d in days]) for k in days[0]}))
            _write(checkpoint, lambda f: pickle.dump(dict(config=config, days=days, state=dict(column.state)), f))
            print("{} day {:4d}  Ts {:.2f}  q925 {:.2f}  OLR {:.1f}  TOA {:+.1f}  LH {:.1f}  h {:.0f}  deep {:.2f}  "
                  "low cloud {:.2f}  [{:.2f} s/day]".format(
                      table.stem, len(days), *(day[k] for k in (
                          "Ts", "q925", "olr", "toa", "latent", "h", "deep", "cloud_low")),
                      (time.time() - started) / (len(days) - first)), flush=True)


# ------------------------------------------------------------------ the table and the figure

ROWS = (
    ("Ts", "surface temperature, K", 2),
    ("q925", "humidity at 925 hPa, g/kg", 2),
    ("olr", "outgoing longwave, W m^-2", 1),
    ("toa", "net flux at the top, W m^-2", 1),
    ("latent", "evaporation, W m^-2", 1),
    ("sensible", "sensible heat flux, W m^-2", 1),
    ("rain_convective", "convective rain, mm/day", 2),
    ("rain_large_scale", "large-scale rain, mm/day", 2),
    ("convective", "share of steps with a layer", 2),
    ("h", "depth of the layer, m", 0),
    ("lcl", "condensation level of the lowest layer, m", 0),
    ("deep", "share of steps with h > 3 km", 3),
    ("K_max", "largest K, m^2/s, mean", 0),
    ("entrainment", "entrainment rate, mm/s", 2),
    ("cloud_max", "largest cloud cover", 2),
    ("cloud_low", "largest cloud cover below 800 hPa", 2),
    ("vapour", "column vapour, kg m^-2", 1),
)
WIDTHS = dict(zip(SCHEMES, (2.0, 2.0, 5.0, 2.8, 1.0)))
COLOURS = {"louis": "0.45", "ysu": "#0072B2", "ysu-cloudy": "#D55E00",
           "ysu-cloudy-capped": "#009E73", "ysu-cloudy-no-lift": "#CC79A7"}


def condensation_level(data, kappa):
    """Height (m) at which the lowest layer's air becomes saturated, from daily means, ``(day,)``."""
    levels = np.linspace(1.0, 0.3, 1401)
    heights = []
    for T, q, p, z in zip(data["T"], 1e-3 * data["q"], data["p"], data["z"]):
        above = q[0] > huang_q_sat(T[0] * levels ** kappa, p[0] * levels, saturation_params())
        level = p[0] * levels[np.argmax(above)]
        heights.append(np.interp(-np.log(level), -np.log(p), z))
    return np.array(heights)


def _load(args):
    found = {}
    for scheme in SCHEMES:
        table, _ = _paths(args, args.setup, scheme)
        if table.exists():
            with np.load(table) as data:
                found[scheme] = {name: data[name] for name in data.files}
    return found


def report(args):
    n = args.average
    runs = _load(args)
    short = {scheme for scheme, data in runs.items() if len(data["Ts"]) < n}
    if short:
        print(f"left out, fewer than {n} days so far: {', '.join(sorted(short))}")
        runs = {scheme: data for scheme, data in runs.items() if scheme not in short}
    activate("trappist1e")
    kappa = (get_constant("gas_constant_of_dry_air", "J/kg/K")
             / get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K"))
    for data in runs.values():
        data["lcl"] = condensation_level(data, kappa)
    print(f"{args.setup}{args.tag}: mean over the last {n} days (first half | second half; standard deviation of "
          "the daily means)")
    print("days run: " + ", ".join(f"{s} {len(d['Ts'])}" for s, d in runs.items()))
    for name, label, digits in ROWS:
        print(f"  {label}")
        for scheme, data in runs.items():
            x = data[name][-n:]
            print("    {:20s} {:>9.{d}f}   ({:.{d}f} | {:.{d}f}; {:.{d}f})".format(
                scheme, np.nanmean(x), np.nanmean(x[:n // 2]), np.nanmean(x[n // 2:]), np.nanstd(x),
                d=digits + 1))
    print("  largest K in any step, m^2/s; largest h, m; smallest humidity, g/kg; days with any deep step")
    for scheme, data in runs.items():
        print("    {:20s} {:7.0f} {:7.0f} {:9.1e} {:4d} of {}".format(
            scheme, data["K_largest"][-n:].max(), data["h_largest"][-n:].max(), data["q_min"].min(),
            int((data["deep"][-n:] > 0).sum()), n))
    print("  condensation level less depth, m: smallest daily mean of the whole run; days with the layer above it")
    for scheme, data in runs.items():
        gap = data["lcl"] - data["h"]
        print("    {:20s} {:6.0f}   {} of {}".format(scheme, np.nanmin(gap), int((gap < 0).sum()), len(gap)))
    print("  settled? slope over the last {} days times {}: Ts (K), q925 (g/kg), OLR (W m^-2)".format(n, n))
    for scheme, data in runs.items():
        slopes = [n * np.polyfit(np.arange(n), data[k][-n:], 1)[0] for k in ("Ts", "q925", "olr")]
        print("    {:20s} {:+.3f} {:+.3f} {:+.2f}".format(scheme, *slopes))
    if {"ysu-cloudy", "ysu-cloudy-capped"} <= set(runs):
        change = {k: np.mean(runs["ysu-cloudy-capped"][k][-n:]) - np.mean(runs["ysu-cloudy"][k][-n:])
                  for k in ("q925", "olr")}
        print("  capped less ysu-cloudy: humidity at 925 hPa {:+.3f} g/kg (limit 0.3), outgoing longwave "
              "{:+.2f} W m^-2 (limit 5): {}".format(
                  change["q925"], change["olr"],
                  "PASSED A LIMIT" if abs(change["q925"]) > 0.3 or abs(change["olr"]) > 5 else "within both"))
    for scheme in ("ysu-cloudy-capped", "ysu-cloudy-no-lift"):
        if {scheme, "ysu-cloudy"} <= set(runs):
            a, b = runs[scheme], runs["ysu-cloudy"]
            days = min(len(a["Ts"]), len(b["Ts"]))
            same = (a["T"][:days] == b["T"][:days]).all(axis=1) & (a["q"][:days] == b["q"][:days]).all(axis=1)
            print(f"  {scheme}: temperature and humidity equal those of ysu-cloudy bit for bit on "
                  f"{same.sum()} of {days} days")
    figure(args, runs)


def figure(args, runs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 4, figsize=(15, 9), constrained_layout=True)
    panels = (
        ("q", "specific humidity (g/kg)", "p"),
        ("T", "temperature less that with louis (K)", "p"),
        ("cloud", "cloud cover", "p"),
        ("K", "K of heat (m$^2$ s$^{-1}$)", "interior"),
        ("flux_mixing", "boundary-layer mixing (W m$^{-2}$)", "p_int"),
        ("flux_convection", "Emanuel convection (W m$^{-2}$)", "p_int"),
        ("flux_condensation", "large-scale condensation (W m$^{-2}$)", "p_int"),
    )
    n = args.average
    for ax, (name, label, level) in zip(axes.flat, panels):
        for scheme, data in runs.items():       # thinner on top, so that lines on one another are all seen
            p_int = data["p_int"][-1] / 100.0
            pressure = {"p": data["p"][-1] / 100.0, "p_int": p_int, "interior": p_int[1:-1]}[level]
            x = data[name][-n:].mean(axis=0)
            if name == "T":
                if "louis" not in runs or scheme == "louis":
                    continue
                x = x - runs["louis"]["T"][-n:].mean(axis=0)
            shown = pressure > 1.0      # the model top is at 0 hPa or near it
            ax.plot(x[shown], pressure[shown], color=COLOURS[scheme], label=scheme,
                    lw=WIDTHS[scheme])
        ax.set_yscale("log")
        ax.set_ylim(1000.0, 10.0 if name in ("T", "cloud") else 100.0)      # inverted: the ground below
        ax.set_yticks([1000, 850, 700, 500, 300, 200, 100] + ([50, 20, 10] if name in ("T", "cloud") else []))
        ax.yaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xlabel(label)
        ax.grid(alpha=0.25)
    axes[0, 3].set_xscale("symlog", linthresh=1.0)
    axes[0, 3].set_xlim(left=0.0)
    axes[1, 0].set_title("water taken from the air below each level by", loc="left", fontsize=10)
    for ax in axes[:, 0]:
        ax.set_ylabel("pressure (hPa)")
    axes[0, 0].legend(frameon=False, fontsize=9)
    ax = axes[1, 3]
    for scheme, data in runs.items():
        ax.plot(np.arange(1, len(data["q925"]) + 1), data["q925"], color=COLOURS[scheme], lw=0.5 * WIDTHS[scheme])
    ax.set_xlabel("day")
    ax.set_title("humidity at 925 hPa (g/kg), daily means", loc="left", fontsize=10)
    ax.grid(alpha=0.25)
    path = Path(args.out) / f"{args.setup}{args.tag}_profiles.png"
    fig.savefig(path, dpi=130)
    print("wrote", path)


# ------------------------------------------------------------------ the check of the wrappers

def tropical_column(state, cover, warmer):
    """Set a moist, conditionally unstable troposphere with cloud from 550 m to 10 km: a
    column whose cloudy boundary layer grows far above its condensation level."""
    p = state["air_pressure"].values
    R, g = (get_constant(*c) for c in (
        ("gas_constant_of_dry_air", "J/kg/K"), ("gravitational_acceleration", "m/s^2")))
    z = -R * 270.0 / g * np.log(p / 1e5)
    T = np.where(z < 550.0, 300.0 + warmer - 9.8e-3 * z, 300.0 - 9.8e-3 * 550.0 - 6.2e-3 * (z - 550.0))
    state["air_temperature"].values[...] = np.maximum(T, 200.0)
    state["specific_humidity"].values[...] = np.where(
        z < 550.0, 0.0165, 0.85 * huang_q_sat(np.maximum(T, 200.0), p, saturation_params()))
    state["surface_temperature"].values[...] = 301.0 + warmer
    state["surface_specific_humidity"].values[...] = 0.0228
    state[CLOUD].values[...] = np.where((z > 550.0) & (z < 1e4), cover, 0.0)


def check(args):
    """Above the condensation level the capped layer has Louis's K and no nonlocal flux, below it
    ``ysu-cloudy``'s, and it still closes its budgets. In columns whose layer reaches far above
    that level."""
    column = Column("day", "ysu-cloudy", args)
    layers = {scheme: make_boundary_layer(scheme) for scheme in SCHEMES[2:]}
    capped = layers["ysu-cloudy-capped"]
    dt = timedelta(minutes=args.dt)
    worst = dict(vapour=0.0, heat=0.0, gradient=0.0)
    print("cover   warmer (K)   depth (m): " + ", ".join(layers) + "   interfaces changed by the cap")
    for cover in (0.0, 0.3, 0.5, 0.6, 0.9):
        for warmer in (0.0, 0.5):
            state = {name: value if name == "time" else value.copy(deep=True)
                     for name, value in column.state.items()}
            tropical_column(state, cover, warmer)
            out = {scheme: layer(state, dt) for scheme, layer in layers.items()}
            plain, louis = layers["ysu-cloudy"].last, layers["ysu-cloudy"].last_column
            above = capped.last_above
            assert above.any() and not above.all()
            for name, free in (("K_heat", louis.K_h), ("K_scalar", louis.K_h), ("K_momentum", louis.K_m)):
                np.testing.assert_array_equal(getattr(capped.last, name)[above], free[above])
                np.testing.assert_array_equal(getattr(capped.last, name)[~above], getattr(plain, name)[~above])
            for name in ("heat", "vapour", "momentum_u", "momentum_v"):
                assert (getattr(capped.last, name)[above] == 0.0).all()
                np.testing.assert_array_equal(getattr(capped.last, name)[~above], getattr(plain, name)[~above])
            # One condensation level: saturated from there on up.
            assert (np.diff(above[:, 0].astype(int)) >= 0).all()
            changed = int((plain.K_heat[above] != louis.K_h[above]).sum())
            print("{:4.1f} {:8.1f}         {}   {}".format(cover, warmer, "  ".join(
                f"{float(layer.last.height[0]):7.0f}" for layer in layers.values()), changed))

            p_int = state["air_pressure_on_interface_levels"].values.ravel()
            per_second = (p_int[:-1] - p_int[1:]) / column.g / dt.total_seconds()
            for scheme, (diagnostics, new) in out.items():
                dT, dq = (new[n].values.ravel() - state[n].values.ravel()
                          for n in ("air_temperature", "specific_humidity"))
                latent, sensible = (float(np.ravel(diagnostics[n].values)[0]) for n in (LATENT, SENSIBLE))
                # At held heights, c_p T + g z changes by c_p dT.
                worst["vapour"] = max(worst["vapour"], abs(column.latent_heat * (per_second * dq).sum() - latent))
                worst["heat"] = max(worst["heat"], abs(column.cp * (per_second * dT).sum() - sensible))
            # The flux it reports above the level is down the gradient, with Louis's K.
            diagnostics, new = out["ysu-cloudy-capped"]
            p, q = state["air_pressure"].values.ravel(), new["specific_humidity"].values.ravel()
            gradient = (column.g * louis.rho[:, 0] ** 2 * louis.K_h[:, 0]
                        * (q[:-1] - q[1:]) / (p[:-1] - p[1:]))
            flux = diagnostics[VAPOUR_FLUX].values.ravel()[1:-1]
            worst["gradient"] = max(
                worst["gradient"], column.latent_heat * np.abs(flux - gradient)[above[:, 0]].max())
    print("largest residual, W m^-2: vapour {vapour:.1e}, heat {heat:.1e}, flux above the level less Louis's "
          "gradient flux {gradient:.1e}".format(**worst))
    assert worst["vapour"] < 1e-8 and worst["heat"] < 1e-7 and worst["gradient"] < 1e-8


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--setup", choices=SETUPS, default="mean")
    parser.add_argument("--scheme", choices=SCHEMES)
    parser.add_argument("--days", type=int, default=200)
    parser.add_argument("--average", type=int, default=50, help="days averaged, the last ones")
    parser.add_argument("--dt", type=float, default=15.0, help="minutes")
    parser.add_argument("--nz", type=int, default=50)
    parser.add_argument("--sst", type=float, default=290.0)
    parser.add_argument("--cooling", type=float, default=1.5, help="K/day that the circulation takes")
    parser.add_argument("--slab-depth", type=float, default=50.0)
    parser.add_argument("--tag", default="", help="added to the set-up's name in the output")
    parser.add_argument("--out", default=str(REPO_ROOT / "debug_data" / "ysu_emanuel"))
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    if args.check:
        check(args)
    elif args.report:
        report(args)
    elif args.scheme is None:
        parser.error("--scheme is needed for a run")
    else:
        run(args)


if __name__ == "__main__":
    main()
