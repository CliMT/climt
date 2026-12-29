"""The mixed layer's own currents: a shallow-water momentum equation on the faces of ``OceanGrid``.

M is the mixed layer's mass flux (kg m^-1 s^-1), positive east and north:

    dM/dt = -f k x M + tau - r M - rho H1 grad P,    P = g alpha (H1 T1 + H2 T2) / 2

P is the mixed layer's pressure over density, relative to a deep layer at rest: a
warm column is taller and pushes surface water outwards. Without dM/dt and P,
and with r = epsilon, this is Codron's (2012) Eq. 3.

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


def step_currents(m_x, m_y, q, stress, grid, params, dt):
    """The mass fluxes after ``dt`` seconds, with temperatures ``q`` and ``stress`` from ``face_stress``.

    M_x moves first, with the old M_y, and M_y then with the new M_x. That is stable for
    rotation, and the order is fixed because an alternating one would be state that a
    restart loses. Friction is implicit.
    """
    push_x, push_y = _pressure_force(q, grid, params)
    slowed = 1 + params.current_friction * dt
    m_x = (m_x + dt * (rotate_zonal(m_y, grid) + stress[0] - push_x)) / slowed
    m_y = (m_y + dt * (-rotate_meridional(m_x, grid) + stress[1] - push_y)) / slowed
    return m_x, m_y


def max_stable_substep(grid, params, temperature_difference=40.0):
    """The longest sub-step (s) of ``step_currents`` that is stable, with a tenth to spare. NumPy only.

    The fastest motion is a gravity wave of two cells' length, turned by rotation. Its speed
    follows from T1 - T2, for which ``temperature_difference`` (K) is an upper bound.
    """
    speed_squared = (0.5 * params.gravity * params.thermal_expansion * temperature_difference
                     * params.mixed_layer_depth)
    # The Laplacian of the grid's own faces: next to a pole a cell's area is well below dx dy.
    per_dy = 1.0 / np.where(grid.dy_m > 0, grid.dy_m, np.inf)
    faces = ((grid.len_z * _per_zonal_spacing(grid, np))[:, None] * grid.open_z,
             (grid.len_m * per_dy)[:, None] * grid.open_m)
    fastest = np.sqrt(np.max(grid.f_m**2) + 2 * speed_squared / max_stable_dt(grid.area, *faces))
    return float(0.9 * 2 / fastest) if fastest > 0 else float("inf")
