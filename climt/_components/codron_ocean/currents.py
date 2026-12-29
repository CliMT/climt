"""The mixed layer's own currents: a shallow-water momentum equation on the faces of ``OceanGrid``.

M is the mixed layer's mass flux (kg m^-1 s^-1), positive east and north:

    dM/dt = -f k x M + tau - r M - rho H1 grad P + rho H1 N(u),    u = M / (rho H1)
    P = g alpha (H1 T1 + H2 T2) / 2
    N(u) = -zeta k x u - grad(|u|^2 / 2) - max(div u, 0) u + A lap(u)

P is the mixed layer's pressure over density, relative to a deep layer at rest: a
warm column is taller and pushes surface water outwards. The first two terms of N are
-u . grad u. The third is water that rises from the deep layer, which is at rest: it
brings no momentum, while water that sinks leaves with the layer's own (the R term of
Showman & Polvani 2011, ApJ 738, 71). Without dM/dt, P and N, and with r = epsilon, this
is Codron's (2012) Eq. 3.

``m_x`` is on zonal faces, (nlat, nlon), and ``m_y`` on meridional faces,
(nlat+1, nlon), both 0 on closed faces, in ocean (south-to-north) order.
"""
import numpy as np
from climt_fv.layers import max_stable_dt

from ..._core.jax_support import array_namespace


def _pad_poles(interior, xp):
    """Put interior meridional-face values (nlat-1, nlon) between zero polar faces."""
    zero = xp.zeros((1, interior.shape[1]))
    return xp.concatenate([zero, interior, zero], axis=0)


def face_stress(tau_x, tau_y, grid):
    """The wind stress (N m^-2) along zonal and across meridional faces: ``(stress_x, stress_y)``."""
    xp = array_namespace(tau_x, tau_y)
    a_s, a_n = grid.area[:-1], grid.area[1:]
    stress_x = 0.5 * (tau_x + xp.roll(tau_x, 1, axis=1)) * grid.open_z
    stress_y = (a_s * tau_y[:-1] + a_n * tau_y[1:]) / (a_s + a_n)
    return stress_x, _pad_poles(stress_y, xp) * grid.open_m


def pressure(q, params):
    """P (m^2 s^-2) from the layers' temperatures ``q`` (layer, nlat, nlon)."""
    return (0.5 * params.gravity * params.thermal_expansion
            * (params.mixed_layer_depth * q[0] + params.deep_layer_depth * q[1]))


# Each meridional face exchanges momentum with its four neighbouring zonal faces, with the
# weight f times the face's area over 4 in both directions. So rotation does no work.

def rotate_zonal(m_y, grid):
    """f M_y on zonal faces."""
    xp = array_namespace(m_y)
    turned = (grid.f_m * grid.len_m * grid.dy_m / 4)[:, None] * m_y
    turned = turned + xp.roll(turned, 1, axis=1)
    return (turned[:-1] + turned[1:]) / grid.area * grid.open_z


def rotate_meridional(m_x, grid):
    """f M_x on meridional faces."""
    xp = array_namespace(m_x)
    both = m_x + xp.roll(m_x, -1, axis=1)
    return _pad_poles(grid.f_m[1:-1, None] / 4 * (both[:-1] + both[1:]), xp) * grid.open_m


def _per_zonal_spacing(grid, xp):
    """1/dx (m^-1) of the rows; 0 for a row that lies on a pole, where dx is 0 but for round-off."""
    on_pole = grid.dx_z < 1e-6 * grid.dy_m[1]
    return xp.where(on_pole, 0.0, 1.0 / xp.where(on_pole, 1.0, grid.dx_z))


def _pressure_force(q, grid, params):
    """rho H1 grad P (N m^-2) on zonal and on meridional faces."""
    xp = array_namespace(q)
    p = pressure(q, params)
    mass = params.sea_water_density * params.mixed_layer_depth
    zonal = mass * (p - xp.roll(p, 1, axis=1)) * _per_zonal_spacing(grid, xp)[:, None] * grid.open_z
    meridional = mass * (p[1:] - p[:-1]) / grid.dy_m[1:-1, None]
    return zonal, _pad_poles(meridional, xp) * grid.open_m


# Advection and viscosity. Corner (j, i) is the south-western corner of cell (j, i). The
# vorticity is 0 at a corner that touches land (free slip) or a pole.

def _west(x, xp):
    return xp.roll(x, 1, axis=1)


def _east(x, xp):
    return xp.roll(x, -1, axis=1)


def _per_meridional_spacing(grid, xp):
    """1/dy (m^-1) of the meridional faces; 0 at the poles."""
    return xp.concatenate([xp.zeros(1), 1.0 / grid.dy_m[1:-1], xp.zeros(1)])


def corner_vorticity(u, v, grid):
    """k . curl(u, v) (s^-1) at corners, (nlat+1, nlon): the circulation around the corner over its area."""
    xp = array_namespace(u, v)
    dx, dy = grid.dx_z[:, None], grid.dy_m[1:-1, None]
    along_y = v[1:-1] * dy
    circulation = along_y - _west(along_y, xp) - (u * dx)[1:] + (u * dx)[:-1]
    open_sea = grid.open_m[1:-1] * _west(grid.open_m, xp)[1:-1]
    return _pad_poles(circulation / (0.5 * (dx[1:] + dx[:-1]) * dy) * open_sea, xp)


def divergence(u, v, grid):
    """div(u, v) (s^-1) of the cells."""
    xp = array_namespace(u, v)
    through_x, through_y = u * grid.len_z[:, None], v * grid.len_m[:, None]
    return (_east(through_x, xp) - through_x + through_y[1:] - through_y[:-1]) / grid.area


def vorticity_flux(u, v, vorticity, grid):
    """-zeta k x (u, v) (m s^-2) on zonal and on meridional faces, in Sadourny's (1975) form that does no work."""
    xp = array_namespace(u, v)
    through_y = v * grid.len_m[:, None]
    northward = vorticity * 0.5 * (through_y + _west(through_y, xp))
    zonal = 0.5 * (northward[1:] + northward[:-1]) * _per_zonal_spacing(grid, xp)[:, None]
    through_x = u * grid.len_z[:, None]
    eastward = vorticity * _pad_poles(0.5 * (through_x[1:] + through_x[:-1]), xp)
    meridional = -0.5 * (eastward + _east(eastward, xp)) * _per_meridional_spacing(grid, xp)[:, None]
    return zonal * grid.open_z, meridional * grid.open_m


def _kinetic_energy(u, v, grid):
    """|u|^2 / 2 (m^2 s^-2) of the cells, from their four faces by area."""
    xp = array_namespace(u, v)
    zonal = u**2 * (grid.dx_z * grid.len_z)[:, None]
    meridional = v**2 * (grid.dy_m * grid.len_m)[:, None]
    return (zonal + _east(zonal, xp) + meridional[1:] + meridional[:-1]) / (4 * grid.area)


def advection(u, v, grid, params):
    """N(u) (m s^-2) on zonal and on meridional faces, without its first three terms if not ``momentum_advection``."""
    xp = array_namespace(u, v)
    vorticity, spreading = corner_vorticity(u, v, grid), divergence(u, v, grid)
    per_dx, per_dy = _per_zonal_spacing(grid, xp)[:, None], _per_meridional_spacing(grid, xp)[:, None]
    viscosity = params.current_viscosity

    # viscosity: A (grad(div u) - curl(zeta))
    along = xp.where(grid.len_m > 0, grid.len_m, 1.0)[:, None]
    du = -viscosity * (vorticity[1:] - vorticity[:-1]) / grid.len_z[:, None]
    dv = viscosity * (_east(vorticity, xp) - vorticity) / along
    head = -viscosity * spreading  # what is pushed down its gradient

    if params.momentum_advection:
        turned_x, turned_y = vorticity_flux(u, v, vorticity, grid)
        rising = xp.maximum(spreading, 0.0)
        du = du + turned_x - 0.5 * (rising + _west(rising, xp)) * u
        dv = dv + turned_y - _pad_poles(0.5 * (rising[1:] + rising[:-1]), xp) * v
        head = head + _kinetic_energy(u, v, grid)

    du = du - (head - _west(head, xp)) * per_dx
    dv = dv - _pad_poles(head[1:] - head[:-1], xp) * per_dy
    return du * grid.open_z, dv * grid.open_m


def step_currents(m_x, m_y, q, stress, grid, params, dt):
    """The mass fluxes after ``dt`` seconds, with temperatures ``q`` and ``stress`` from ``face_stress``.

    M_x moves first, with the old M_y, and M_y then with the new M_x. That is stable for
    rotation, and the order is fixed because an alternating one would be state that a
    restart loses. Friction is implicit. The advection is that of the midpoint: forward
    Euler alone lets waves grow slowly.
    """
    push_x, push_y = _pressure_force(q, grid, params)
    mass = params.sea_water_density * params.mixed_layer_depth
    u, v = m_x / mass, m_y / mass
    carried_x, carried_y = advection(u, v, grid, params)
    if params.momentum_advection:
        carried_x, carried_y = advection(u + 0.5 * dt * carried_x, v + 0.5 * dt * carried_y, grid, params)
    push_x, push_y = push_x - mass * carried_x, push_y - mass * carried_y
    slowed = 1 + params.current_friction * dt
    m_x = (m_x + dt * (rotate_zonal(m_y, grid) + stress[0] - push_x)) / slowed
    m_y = (m_y + dt * (-rotate_meridional(m_x, grid) + stress[1] - push_y)) / slowed
    return m_x, m_y


def max_stable_substep(grid, params, temperature_difference=40.0, largest_current=3.0):
    """The longest sub-step (s) of ``step_currents`` that is stable, with a tenth to spare. NumPy only.

    The fastest motion is a gravity wave of two cells' length, turned by rotation. Its speed
    follows from T1 - T2, for which ``temperature_difference`` (K) is an upper bound. With
    ``momentum_advection`` a current of ``largest_current`` (m s^-1) carries it along.
    """
    speed_squared = (0.5 * params.gravity * params.thermal_expansion * temperature_difference
                     * params.mixed_layer_depth)
    # The Laplacian of the grid's own faces: next to a pole a cell's area is well below dx dy.
    per_dy = 1.0 / np.where(grid.dy_m > 0, grid.dy_m, np.inf)
    faces = ((grid.len_z * _per_zonal_spacing(grid, np))[:, None] * grid.open_z,
             (grid.len_m * per_dy)[:, None] * grid.open_m)
    per_length_squared = 2 / max_stable_dt(grid.area, *faces)
    fastest = (np.sqrt(np.max(grid.f_m**2) + speed_squared * per_length_squared)
               + params.current_viscosity * per_length_squared)
    if params.momentum_advection:
        fastest += 0.5 * largest_current * np.sqrt(per_length_squared)
    return float(0.9 * 2 / fastest) if fastest > 0 else float("inf")
