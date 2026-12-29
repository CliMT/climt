"""The Codron (2012) two-layer ocean: its mass fluxes and its step.

The physics is here: what mass the wind and the eddies move through each face,
the mixing of unstable layers, and the order of the processes. climt-fv moves the
heat with these fluxes (``layered_transport``) and diffuses it
(``horizontal_diffusion``).

One source serves NumPy and JAX; importing it does not load JAX. All arrays are
in ocean (south-to-north) order, shape (nlat, nlon) for cells, (nlat+1, nlon)
for meridional faces and (nlat, nlon) for zonal faces (face i between columns
i-1 and i). A coast is a closed face, where the masks ``open_m`` and ``open_z``
set the fluxes to 0.
"""
import functools
import math
from typing import NamedTuple, Optional

import numpy as np
from climt_fv import horizontal_diffusion, layered_transport
from sympl import get_constant

from ..._core.atmospheric_properties import get_active_condensible
from ..._core.jax_support import array_namespace
from .currents import _pad_poles, face_stress, step_currents

#: Fields that default (None) to climt's constant registry: {field: (name, units)}.
REGISTRY_DEFAULTS = {
    "sea_water_density": ("density_of_sea_water", "kg m^-3"),
    "sea_water_heat_capacity": ("heat_capacity_of_sea_water", "J kg^-1 K^-1"),
    "thermal_expansion": ("thermal_expansion_coefficient_of_sea_water", "K^-1"),
    "gravity": ("gravitational_acceleration", "m s^-2"),
}

#: Registry defaults for non-water oceans (e.g. Titan's liquid methane seas).
CONDENSIBLE_REGISTRY_DEFAULTS = {
    "sea_water_density": ("density_of_liquid_phase", "kg m^-3"),
    "sea_water_heat_capacity": ("heat_capacity_of_liquid_phase", "J kg^-1 K^-1"),
    "gravity": ("gravitational_acceleration", "m s^-2"),
}


class _OceanParameterFields(NamedTuple):
    mixed_layer_depth: float = 50.0
    deep_layer_depth: float = 150.0
    sea_water_density: Optional[float] = None
    sea_water_heat_capacity: Optional[float] = None
    ekman_friction: float = 1e-5
    ekman: bool = True
    sverdrup: bool = True
    gent_mcwilliams: bool = True
    substep_seconds: float = 3600.0
    gm_diffusivity: float = 2000.0
    gm_max_slope: float = 2e-3
    gm_vertical_scale: float = 500.0
    gm_minimum_stratification: float = 0.25
    horizontal_diffusivity: float = 8000.0
    diffusivity_reference_depth: float = 50.0
    diffusion: bool = True
    convective_adjustment: bool = True
    minimum_temperature: float = float("-inf")
    shallow_water: bool = False
    current_friction: float = 1e-6
    thermal_expansion: Optional[float] = None
    gravity: Optional[float] = None
    momentum_advection: bool = True
    current_viscosity: float = 2000.0


class OceanParameters(_OceanParameterFields):
    """The ocean's parameters. Those of ``REGISTRY_DEFAULTS`` given as None (the default)
    take the registry's values when the instance is created. For a condensible other than
    water ``thermal_expansion`` is then 0, and ``shallow_water`` is refused."""
    __slots__ = ()

    def __new__(cls, *args, **kwargs):
        self = super().__new__(cls, *args, **kwargs)
        water = get_active_condensible() == "water"
        defaults = REGISTRY_DEFAULTS if water else CONDENSIBLE_REGISTRY_DEFAULTS
        # Checked while the switches are still plain bools: ``per_column`` rebuilds a complete instance from arrays.
        if self.thermal_expansion is None:
            if self.shallow_water and not self.ekman:
                raise ValueError("shallow_water=True needs ekman=True: the wind drives the currents")
            if self.shallow_water and not water:
                raise ValueError("shallow_water=True has a thermal expansion coefficient for sea water only; "
                                 "the condensible is {!r}".format(get_active_condensible()))
            if not water:
                self = self._replace(thermal_expansion=0.0)
        missing = {name: get_constant(*defaults[name])
                   for name in defaults if getattr(self, name) is None}
        return self._replace(**missing) if missing else self


class OceanSwitches(NamedTuple):
    """Static (hashable) part of ``OceanParameters``: Python control flow only."""
    ekman: bool
    sverdrup: bool
    gent_mcwilliams: bool
    diffusion: bool
    convective_adjustment: bool
    substep_seconds: float
    shallow_water: bool
    momentum_advection: bool


OceanNumbers = NamedTuple("OceanNumbers", [
    (name, float) for name in OceanParameters._fields if name not in OceanSwitches._fields])
OceanNumbers.__doc__ = ("Traced part of ``OceanParameters``: floats or JAX scalars, "
                        "so gradients with respect to them exist.")


def split_parameters(params):
    """Split ``OceanParameters`` into (static ``OceanSwitches``, traced ``OceanNumbers``)."""
    return tuple(part(*(getattr(params, name) for name in part._fields))
                 for part in (OceanSwitches, OceanNumbers))


def join_parameters(switches, numbers):
    """The ``OceanParameters`` that ``split_parameters`` split."""
    return OceanParameters(**switches._asdict(), **numbers._asdict())


# --- mass fluxes ------------------------------------------------------------

def _safe_f(f, eps, xp):
    sign = xp.where(f >= 0, 1.0, -1.0)
    return sign * xp.maximum(xp.abs(f), eps / 100.0)


def _weight(f, eps, sverdrup, xp):
    if sverdrup:
        return xp.exp(-(f / eps) ** 2)
    return eps**2 / (f**2 + eps**2)


def wind_mass_fluxes(tau_x, tau_y, grid, params):
    """Ekman (+ Sverdrup) surface-layer mass fluxes, kg m^-1 s^-1: (northward, eastward)."""
    xp = array_namespace(tau_x, tau_y)
    eps = params.ekman_friction
    sv = bool(params.sverdrup)

    # meridional (interior faces 1..nlat-1)
    a_s, a_n = grid.area[:-1], grid.area[1:]
    tx_s, tx_n = tau_x[:-1], tau_x[1:]
    tx = (a_s * tx_s + a_n * tx_n) / (a_s + a_n)
    ty = (a_s * tau_y[:-1] + a_n * tau_y[1:]) / (a_s + a_n)
    f = grid.f_m[1:-1, None]
    w = _weight(f, eps, sv, xp)
    m = (1 - w) * (-tx / _safe_f(f, eps, xp)) + w * ty / eps
    if sv:
        dtx_dy = (tx_n - tx_s) / grid.dy_m[1:-1, None]
        m = m - w * dtx_dy / grid.beta_m[1:-1, None]
    m_merid = _pad_poles(m, xp) * grid.open_m

    # zonal, f at the row latitude
    txz = 0.5 * (tau_x + xp.roll(tau_x, 1, axis=1))
    tyz = 0.5 * (tau_y + xp.roll(tau_y, 1, axis=1))
    fc = grid.f_c[:, None]
    wz = _weight(fc, eps, sv, xp)
    m_zonal = ((1 - wz) * tyz / _safe_f(fc, eps, xp) + wz * txz / eps) * grid.open_z
    return m_merid, m_zonal


def gm_mass_flux(ts, td, grid, params):
    """Gent-McWilliams surface-layer meridional mass flux, kg m^-1 s^-1."""
    xp = array_namespace(ts, td)
    tbar = 0.5 * (ts + td)
    dz = ts - td
    dzt = xp.maximum(0.5 * (dz[:-1] + dz[1:]), params.gm_minimum_stratification)
    slope = ((tbar[1:] - tbar[:-1]) / grid.dy_m[1:-1, None]
             * params.gm_vertical_scale / dzt)
    slope = xp.clip(slope, -params.gm_max_slope, params.gm_max_slope)
    m = -params.sea_water_density * params.gm_diffusivity * slope
    return _pad_poles(m, xp) * grid.open_m


def mass_fluxes(ts, td, wind, grid, params):
    """The mass through whole faces, kg s^-1: ``(flux_x, flux_y)``, both (process, layer, ...).

    Process 0 is the wind's and process 1 Gent-McWilliams'; one that is switched
    off is zero. ``wind`` is what ``wind_mass_fluxes`` returns, or None without
    ``params.ekman``. The deep layer returns what the mixed layer moves.
    """
    xp = array_namespace(ts, td)
    east, north = xp.zeros_like(ts), xp.zeros((ts.shape[0] + 1, ts.shape[1]))
    wind_north, wind_east = (north, east) if wind is None else wind
    eddies_north = gm_mass_flux(ts, td, grid, params) if params.gent_mcwilliams else north
    flux_x = xp.stack([wind_east, east])[:, None] * grid.len_z[:, None]
    flux_y = xp.stack([wind_north, eddies_north])[:, None] * grid.len_m[:, None]
    return xp.concatenate([flux_x, -flux_x], axis=1), xp.concatenate([flux_y, -flux_y], axis=1)


# --- what climt-fv makes of them ----------------------------------------------

def _depths(params, xp):
    return xp.asarray([params.mixed_layer_depth, params.deep_layer_depth])[:, None, None]


def transport_rates(q, wind, grid, params):
    """Tendencies (K s^-1) of the layers' temperatures ``q`` and the upward mass flux (kg m^-2 s^-1).

    ``q`` is (layer, nlat, nlon), the mixed layer first. The tendencies are
    (process, layer, nlat, nlon), with the processes of ``mass_fluxes``.
    """
    xp = array_namespace(q)
    moved = layered_transport(q, *mass_fluxes(q[0], q[1], wind, grid, params))
    per_mass = grid.sea / (grid.area * params.sea_water_density * _depths(params, xp))
    return moved.inflow * per_mass, moved.upward[:, 0].sum(axis=0) / grid.area * grid.sea


def conductances(grid, params):
    """Diffusivity times length over distance (m^2 s^-1) of the zonal and the meridional faces, 0 at coasts."""
    diffusivity = (params.horizontal_diffusivity * params.diffusivity_reference_depth
                   / (params.mixed_layer_depth + params.deep_layer_depth))
    # The polar faces are closed. With a row on the pole their length and distance are both 0.
    meridional = (diffusivity * grid.len_m[1:-1] / grid.dy_m[1:-1])[:, None] * grid.open_m[1:-1]
    return ((diffusivity * grid.len_z / grid.dx_z)[:, None] * grid.open_z,
            _pad_poles(meridional, array_namespace(meridional)))


def diffusion_rates(q, faces, grid):
    """Tendencies (K s^-1) of the layers' temperatures ``q`` from horizontal diffusion.

    ``faces`` is what ``conductances`` returns.
    """
    return horizontal_diffusion(q, *faces) / grid.area * grid.sea


# --- convection and the full step ---------------------------------------------

def convective_adjustment(ts, td, sea, params):
    """Mix the two layers wherever Td > Ts on sea cells, conserving heat."""
    xp = array_namespace(ts, td)
    hs, hd = params.mixed_layer_depth, params.deep_layer_depth
    unstable = (td > ts) & (sea > 0)
    mix = (hs * ts + hd * td) / (hs + hd)
    return xp.where(unstable, mix, ts), xp.where(unstable, mix, td)


def ocean_step(ts, td, forcing, grid, params, dt, currents=None):
    """Advance (Ts, Td) by one coupling interval ``dt``; returns (ts, td, diagnostics).

    With ``params.shallow_water`` the mixed layer's mass fluxes are state: ``currents``
    is their ``(m_x, m_y)`` before the step, as in ``currents.py``, and
    ``diagnostics["currents"]`` the pair after it.

    With a JAX array among the arguments the step is compiled: the switches of
    ``params`` and ``dt`` are static (each new pair compiles once), its numbers
    are traced.
    """
    xp = array_namespace(ts, td, *forcing.values(), *params)
    ts, td = xp.asarray(ts, dtype=float), xp.asarray(td, dtype=float)
    forcing = {name: xp.asarray(value, dtype=float) for name, value in forcing.items()}
    if params.shallow_water:
        if currents is None:
            raise ValueError("shallow_water=True needs currents=(m_x, m_y)")
        currents = tuple(xp.asarray(m, dtype=float) for m in currents)
    else:
        currents = None
    if xp is np:
        return _step(ts, td, forcing, grid, params, dt, currents)
    switches, numbers = split_parameters(params)
    # ``flipped`` is for the host; None keeps it out of the trace.
    return compiled_step()(ts, td, forcing, grid._replace(flipped=None), numbers, switches, float(dt), currents)


@functools.lru_cache(maxsize=None)
def compiled_step():
    """The jitted step. It is built on first use, so that importing this module does not load JAX."""
    import jax

    def step(ts, td, forcing, grid, numbers, switches, dt, currents):
        return _step(ts, td, forcing, grid, join_parameters(switches, numbers), dt, currents)

    return jax.jit(step, static_argnames=("switches", "dt"))


def _repeat(n, body, carry, xp):
    """``body`` applied ``n`` times to ``carry``."""
    if xp is np:
        for _ in range(n):
            carry = body(carry)
        return carry
    import jax
    return jax.lax.fori_loop(0, n, lambda _, carry: body(carry), carry)


def _step(ts0, td0, forcing, grid, params, dt, currents=None):
    xp = array_namespace(ts0, td0, *forcing.values(), *params)
    # Closed faces are masked by multiplying with 0, and 0 * NaN = NaN: zero
    # every input on non-sea cells so non-finite land values cannot leak.
    sea_cell = grid.sea > 0

    def on_sea(x):
        return xp.where(sea_cell, x, 0.0)

    start = on_sea(xp.stack([ts0, td0]))
    heat_flux = on_sea(forcing["net_downward_heat_flux"])
    rho, c = params.sea_water_density, params.sea_water_heat_capacity
    hs, hd = params.mixed_layer_depth, params.deep_layer_depth

    n = max(int(math.ceil(dt / params.substep_seconds)), 1)
    sub = dt / n
    # Neither the stress nor the diffusivity changes within the step.
    wind = stress = None
    if params.shallow_water:
        stress = face_stress(on_sea(forcing["tau_x"]), on_sea(forcing["tau_y"]), grid)
        currents = (xp.where(grid.open_z > 0, currents[0], 0.0), xp.where(grid.open_m > 0, currents[1], 0.0))
    elif params.ekman:
        wind = wind_mass_fluxes(on_sea(forcing["tau_x"]), on_sea(forcing["tau_y"]), grid, params)
    faces = conductances(grid, params)

    def substep(carry):
        q, ekman, eddies, diffusion, upward, currents = carry

        def apply(q, rates, total):
            return q + sub * rates, total + (hs * rates[0] + hd * rates[1])

        if params.ekman or params.gent_mcwilliams:
            moved = wind
            if params.shallow_water:
                currents = step_currents(*currents, q, stress, grid, params, sub)
                moved = currents[::-1]
            rates, rising = transport_rates(q, moved, grid, params)
            q, ekman = apply(q, rates[0], ekman)
            q, eddies = apply(q, rates[1], eddies)
            upward = upward + rising
        if params.diffusion:
            q, diffusion = apply(q, diffusion_rates(q, faces, grid), diffusion)
        return q, ekman, eddies, diffusion, upward, currents

    zeros = xp.zeros_like(heat_flux)
    (ts, td), ekman, eddies, diffusion, upward, currents = _repeat(
        n, substep, (start, zeros, zeros, zeros, zeros, currents), xp)

    surface = heat_flux
    if "prescribed_heat_convergence" in forcing:
        surface = surface + on_sea(forcing["prescribed_heat_convergence"])
    ts = ts + grid.sea * dt * surface / (rho * c * hs)
    if params.convective_adjustment:
        ts, td = convective_adjustment(ts, td, grid.sea, params)

    # Everything that changed the mixed layer except the surface flux.
    mixed_layer = on_sea(rho * c * hs * (ts - start[0]) / dt - heat_flux)
    deficit_s = on_sea(xp.maximum(params.minimum_temperature - ts, 0.0))
    deficit_d = on_sea(xp.maximum(params.minimum_temperature - td, 0.0))
    floor = rho * c * (hs * deficit_s + hd * deficit_d) / dt

    diagnostics = {"ekman": rho * c * ekman / n,
                   "gent_mcwilliams": rho * c * eddies / n,
                   "diffusion": rho * c * diffusion / n,
                   "upward_mass_flux": upward / n,
                   "mixed_layer": mixed_layer,
                   "floor": floor}
    if params.shallow_water:
        diagnostics["currents"] = currents
    return xp.where(sea_cell, ts + deficit_s, ts0), xp.where(sea_cell, td + deficit_d, td0), diagnostics
