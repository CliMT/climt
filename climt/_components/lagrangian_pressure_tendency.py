import numpy as np
from sympl import DiagnosticComponent, get_constant

from .._core.jax_support import is_jax_array, require_x64


class LagrangianPressureTendency(DiagnosticComponent):
    """
    Diagnoses pressure-coordinate vertical velocity (omega = Dp/Dt) from the
    horizontal wind field by integrating the mass continuity equation
    (model-level index as the vertical coordinate, d(eta)=1 per layer) downward
    from the top of the model, plus the u.grad(p)/v.grad(p) correction term.

    Positive values mean sinking air, negative values rising air.

    Horizontal gradients need the true (lat, lon) grid shape, but components
    used with GFSDynamicalCore declare their fields with the '*' wildcard, and
    sympl requires matching dims for shared field names within one composite,
    so this uses '*' too and reshapes to (ny, nx) itself. The grid must be a
    regular longitude grid (any latitudes); longitude is treated as periodic.

    Dispatches to ``jax.numpy`` (requiring 64-bit precision) when any input is
    a JAX array.
    """

    has_jax_kernel = True

    input_properties = {
        'eastward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
        'northward_wind': {'dims': ['mid_levels', '*'], 'units': 'm s^-1'},
        'air_pressure': {'dims': ['mid_levels', '*'], 'units': 'Pa'},
        'air_pressure_on_interface_levels': {'dims': ['interface_levels', '*'], 'units': 'Pa'},
        'latitude': {'dims': ['*'], 'units': 'degrees_north'},
        'longitude': {'dims': ['*'], 'units': 'degrees_east'},
    }

    diagnostic_properties = {
        'lagrangian_tendency_of_air_pressure': {'dims': ['mid_levels', '*'], 'units': 'Pa s^-1'},
    }

    def __init__(self, ny, nx, **kwargs):
        """
        Args:
            ny: number of latitudes.
            nx: number of longitudes.
        """
        self._ny = ny
        self._nx = nx
        self._radius = get_constant('planetary_radius', 'm')
        super(LagrangianPressureTendency, self).__init__(**kwargs)

    def array_call(self, state):
        """
        Computes omega = Dp/Dt (Pa/s) at every model level from the
        instantaneous wind and pressure fields.

        Args:
            state: model state dict; must contain this class's
                input_properties, each flattened over the horizontal dims per
                sympl's '*' wildcard convention -- reshaped back to
                (level, ny, nx) here since the horizontal derivatives need
                the true grid layout.

        Returns:
            {'lagrangian_tendency_of_air_pressure': array}, flattened back to
            (level, ny*nx) to match the rest of the state.
        """
        ny, nx = self._ny, self._nx
        arrays = [state[name] for name in self.input_properties]
        if any(is_jax_array(array) for array in arrays):
            require_x64(*arrays)
            import jax.numpy as jnp

            xp = jnp
        else:
            xp = np
        u = xp.asarray(state['eastward_wind']).reshape(-1, ny, nx)                         # m/s, (level, lat, lon)
        v = xp.asarray(state['northward_wind']).reshape(-1, ny, nx)                        # m/s
        p = xp.asarray(state['air_pressure']).reshape(-1, ny, nx)                          # Pa, layer centers
        p_int = xp.asarray(state['air_pressure_on_interface_levels']).reshape(-1, ny, nx)  # Pa, layer interfaces
        lat = xp.deg2rad(xp.asarray(state['latitude']).reshape(ny, nx))
        lon = xp.deg2rad(xp.asarray(state['longitude']).reshape(ny, nx))

        dp = p_int[:-1] - p_int[1:]          # layer thickness in pressure, Pa (positive)
        U, V = u * dp, v * dp                # horizontal mass flux per layer, Pa m/s
        coslat = xp.cos(lat)[xp.newaxis]

        # Horizontal divergence of the mass flux (spherical coordinates).
        # Model level index is used as the vertical coordinate (d(eta) = 1 per
        # layer), so no extra coordinate-Jacobian factor is needed here.
        if nx > 1:
            dlon = lon[0, 1] - lon[0, 0]     # grid spacing, radians (assumed uniform)
            dUdx = (xp.roll(U, -1, axis=2) - xp.roll(U, 1, axis=2)) / (2 * dlon * self._radius * coslat)
            dpdx = (xp.roll(p, -1, axis=2) - xp.roll(p, 1, axis=2)) / (2 * dlon * self._radius * coslat)
        else:
            dUdx = xp.zeros_like(U)
            dpdx = xp.zeros_like(p)

        if ny > 1:
            lat_1d = lat[:, 0]
            dVdy = xp.gradient(V * coslat, lat_1d, axis=1) / (self._radius * coslat)
            dpdy = xp.gradient(p, lat_1d, axis=1) / self._radius
        else:
            dVdy = xp.zeros_like(V)
            dpdy = xp.zeros_like(p)

        # Continuity equation, integrated downward from the model top (where
        # the coordinate-following vertical mass flux is zero -- no mass
        # crosses the top of the model). The cumulative sum down to and
        # including layer k gives the flux on the lower interface of layer k;
        # removing half of layer k's own divergence puts it at the layer's
        # mid-level, where u, v and p live (Simmons & Burridge 1981).
        divergence = dUdx + dVdy
        vertical_flux = -(xp.cumsum(divergence[::-1], axis=0)[::-1] - 0.5 * divergence)

        # Pressure-advection correction (u.grad(p) + v.grad(p)) that converts
        # the coordinate-following flux above into the true pressure-
        # coordinate vertical velocity via the chain rule.
        omega = vertical_flux + u * dpdx + v * dpdy  # Pa/s
        return {'lagrangian_tendency_of_air_pressure': omega.reshape(-1, ny * nx)}
