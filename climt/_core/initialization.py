import sys
from contextlib import contextmanager
from datetime import datetime

import numpy as np
from sympl import (
    DiagnosticComponent,
    combine_component_properties,
    get_backend,
    get_constant,
    get_tracer_unit_dict,
)

if sys.version_info < (3, 9):
    import importlib_resources
else:
    import importlib.resources as importlib_resources

from .interpolate import cubic_spline_interpolate


def get_atmosphere_grid(grid_state, interface=False, horizontal=False):
    y, x = grid_state["latitude"].shape
    y_dim, x_dim = grid_state["latitude"].dims
    z = grid_state[
        "atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels"
    ].shape[0]

    if horizontal:
        return (y, x), (y_dim, x_dim)
    if interface:
        return (z, y, x), ("interface_levels", y_dim, x_dim)
    else:
        return (z - 1, y, x), ("mid_levels", y_dim, x_dim)


def get_surface_grid(grid_state, interface=False, horizontal=False):
    return tuple(grid_state["latitude"].shape), tuple(grid_state["latitude"].dims)


def get_land_grid(grid_state, interface=False, horizontal=False):
    y, x = grid_state["latitude"].shape
    y_dim, x_dim = grid_state["latitude"].dims

    if horizontal:
        return (y, x), (y_dim, x_dim)
    else:
        raise NotImplementedError("3D land grids are not yet supported")


def get_ocean_grid(grid_state, interface=False, horizontal=False):
    y, x = grid_state["latitude"].shape
    y_dim, x_dim = grid_state["latitude"].dims

    if horizontal:
        return (y, x), (y_dim, x_dim)
    else:
        raise NotImplementedError("3D ocean grids are not yet supported")


def get_ice_grid(grid_state, interface=False, horizontal=False):
    y, x = grid_state["latitude"].shape
    y_dim, x_dim = grid_state["latitude"].dims
    z = grid_state["height_on_ice_interface_levels"].shape[0]

    if horizontal:
        return (y, x), (y_dim, x_dim)
    if interface:
        return (z, y, x), ("ice_interface_levels", y_dim, x_dim)
    else:
        return (z - 1, y, x), ("ice_mid_levels", y_dim, x_dim)


def get_soil_grid(grid_state, interface=False, horizontal=False):
    y, x = grid_state["latitude"].shape
    y_dim, x_dim = grid_state["latitude"].dims
    z = grid_state["height_on_soil_interface_levels"].shape[0]

    if horizontal:
        return (y, x), (y_dim, x_dim)
    if interface:
        return (z, y, x), ("soil_interface_levels", y_dim, x_dim)
    else:
        return (z - 1, y, x), ("soil_mid_levels", y_dim, x_dim)


def get_scalar_grid(grid_state, interface=False, horizontal=False):
    return (), ()


domain_shape_descriptor = {
    "atmosphere": get_atmosphere_grid,
    "surface": get_surface_grid,
    "land": get_land_grid,
    "ocean": get_ocean_grid,
    "ice": get_ice_grid,
    "soil": get_soil_grid,
    "scalar": get_scalar_grid,
}


# Configurable band counts for default-state generation.  Radiation schemes set
# these at initialization so that get_default_state() creates arrays with the
# right band dimension regardless of which scheme is active.
_num_longwave_bands = None   # None → use RRTMGLongwave.num_longwave_bands (16)
_num_shortwave_bands = None  # None → use RRTMGShortwave.num_shortwave_bands (14)
# (nband, 2) longwave band edges (cm^-1) declared by a component of the list
# get_default_state was given, or None.
_longwave_band_limits = None


def set_num_longwave_bands(n):
    """Configure the longwave band count used by get_default_state().

    Call this at scheme initialization so that default arrays (e.g.
    ``longwave_optical_thickness_due_to_cloud``) are created with the
    correct number of bands for the active scheme.
    """
    global _num_longwave_bands
    _num_longwave_bands = int(n)


def set_num_shortwave_bands(n):
    """Configure the shortwave band count used by get_default_state()."""
    global _num_shortwave_bands
    _num_shortwave_bands = int(n)


def _get_num_longwave_bands():
    if _num_longwave_bands is not None:
        return _num_longwave_bands
    from .._components import RRTMGLongwave
    return RRTMGLongwave.num_longwave_bands


def _get_num_shortwave_bands():
    if _num_shortwave_bands is not None:
        return _num_shortwave_bands
    from .._components import RRTMGShortwave
    return RRTMGShortwave.num_shortwave_bands


class RRTMGLongwaveDefaultValues(DiagnosticComponent):
    input_properties = {
        "air_pressure": {
            "dims": ["*", "mid_levels"],
            "units": "Pa",
        },
    }

    diagnostic_properties = {
        "surface_longwave_emissivity": {
            "dims": ["num_longwave_bands", "*"],
            "units": "dimensionless",
        },
        "longwave_optical_thickness_due_to_cloud": {
            "dims": ["mid_levels", "*", "num_longwave_bands"],
            "units": "dimensionless",
        },
        "longwave_optical_thickness_due_to_aerosol": {
            "dims": ["num_longwave_bands", "mid_levels", "*"],
            "units": "dimensionless",
        },
    }

    def array_call(self, state):
        nband = _get_num_longwave_bands()
        ncol, nz = state["air_pressure"].shape
        diagnostics = {
            "surface_longwave_emissivity": np.ones([nband, ncol]),
            "longwave_optical_thickness_due_to_cloud": np.zeros([nz, ncol, nband]),
            "longwave_optical_thickness_due_to_aerosol": np.zeros([nband, nz, ncol]),
        }
        return diagnostics


class LongwaveBandEdgesDefaultValues(DiagnosticComponent):
    """The longwave radiation's band edges, which it reports and cloud optics
    check theirs against. Filled from a component's
    ``longwave_band_wavenumber_limits`` in the list given to
    ``get_default_state``; NaN (unknown, not checked) when none declares them.
    Its own component, so that only a state whose components read the edges
    gets them."""

    input_properties = {
        "air_pressure": {
            "dims": ["*", "mid_levels"],
            "units": "Pa",
        },
    }

    diagnostic_properties = {
        "longwave_band_lower_wavenumber": {
            "dims": ["num_longwave_bands", "*"],
            "units": "cm^-1",
        },
        "longwave_band_upper_wavenumber": {
            "dims": ["num_longwave_bands", "*"],
            "units": "cm^-1",
        },
    }

    def array_call(self, state):
        nband = _get_num_longwave_bands()
        ncol = state["air_pressure"].shape[0]
        lower = np.full([nband, ncol], np.nan)
        upper = np.full([nband, ncol], np.nan)
        if _longwave_band_limits is not None and len(_longwave_band_limits) == nband:
            lower[:] = _longwave_band_limits[:, :1]
            upper[:] = _longwave_band_limits[:, 1:]
        return {
            "longwave_band_lower_wavenumber": lower,
            "longwave_band_upper_wavenumber": upper,
        }


class RRTMGShortwaveDefaultValues(DiagnosticComponent):
    input_properties = {
        "air_pressure": {
            "dims": ["mid_levels", "*"],
            "units": "Pa",
        },
    }

    diagnostic_properties = {
        "shortwave_optical_thickness_due_to_cloud": {
            "dims": ["mid_levels", "*", "num_shortwave_bands"],
            "units": "dimensionless",
        },
        "cloud_asymmetry_parameter": {
            "dims": ["mid_levels", "*", "num_shortwave_bands"],
            "units": "dimensionless",
        },
        "cloud_forward_scattering_fraction": {
            "dims": ["mid_levels", "*", "num_shortwave_bands"],
            "units": "dimensionless",
        },
        "single_scattering_albedo_due_to_cloud": {
            "dims": ["mid_levels", "*", "num_shortwave_bands"],
            "units": "dimensionless",
        },
        "shortwave_optical_thickness_due_to_aerosol": {
            "dims": ["num_shortwave_bands", "mid_levels", "*"],
            "units": "dimensionless",
        },
        "aerosol_asymmetry_parameter": {
            "dims": ["num_shortwave_bands", "mid_levels", "*"],
            "units": "dimensionless",
        },
        "single_scattering_albedo_due_to_aerosol": {
            "dims": ["num_shortwave_bands", "mid_levels", "*"],
            "units": "dimensionless",
        },
        "aerosol_optical_depth_at_55_micron": {
            "dims": ["num_ecmwf_aerosols", "mid_levels", "*"],
            "units": "dimensionless",
        },
    }

    def array_call(self, state):
        from .._components import RRTMGShortwave

        nband = _get_num_shortwave_bands()
        nz, ncol = state["air_pressure"].shape
        diagnostics = {
            "shortwave_optical_thickness_due_to_cloud": np.zeros([nz, ncol, nband]),
            "cloud_asymmetry_parameter": 0.85 * np.ones([nz, ncol, nband]),
            "cloud_forward_scattering_fraction": 0.8 * np.ones([nz, ncol, nband]),
            "single_scattering_albedo_due_to_cloud": 0.9 * np.ones([nz, ncol, nband]),
            "shortwave_optical_thickness_due_to_aerosol": np.zeros([nband, nz, ncol]),
            "aerosol_asymmetry_parameter": np.zeros([nband, nz, ncol]),
            "single_scattering_albedo_due_to_aerosol": 0.5 * np.ones([nband, nz, ncol]),
            "aerosol_optical_depth_at_55_micron": np.zeros(
                [RRTMGShortwave.num_ecmwf_aerosols, nz, ncol]
            ),
        }
        return diagnostics


class ConstantDefaultValue(DiagnosticComponent):
    input_properties = {}
    diagnostic_properties = {}

    def __init__(
        self, output_name, output_value, output_units, dtype=None, domain=None, **kwargs
    ):
        if dtype is None:
            self._dtype = np.float64
        else:
            self._dtype = dtype
        self._output_name = output_name
        self._output_value = output_value
        self._output_units = output_units
        self.store_domain_properties(domain)

        self.diagnostic_properties = {
            output_name: {
                "dims": ["*"],
                "units": output_units,
            },
        }
        super(ConstantDefaultValue, self).__init__(**kwargs)

    def store_domain_properties(self, domain):
        self._interface = False
        self._horizontal = False
        if domain is None:
            self._domain = "scalar"
            return

        domain_and_type = domain.split("_")
        self._domain = domain_and_type[0]

        if len(domain_and_type) > 1:
            if domain_and_type[1] == "horizontal":
                self._horizontal = True
            elif domain_and_type[1] == "interface":
                self._interface = True
            else:
                NotImplementedError("Unknown domain descriptor {}".format(domain))

    def __call__(self, grid_state):
        shape, dims = domain_shape_descriptor[self._domain](
            grid_state, self._interface, self._horizontal
        )

        quantity_np_array = np.broadcast_to(
            np.array(self._output_value, dtype=self._dtype), shape
        ).copy()

        quantity_array = get_backend().create_quantity(
            quantity_np_array,
            self._output_name,
            self._output_units,
            dims,
        )

        return {self._output_name: quantity_array}

    def array_call(self, state):
        return


class PressureFunctionDiagnosticComponent(DiagnosticComponent):
    """Defines a quantity as a function of pressure."""

    input_properties = {
        "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa", "alias": "p"},
        "surface_air_pressure": {"dims": ["*"], "units": "Pa", "alias": "ps"},
    }

    diagnostic_properties = {}

    def __init__(
        self, output_name, output_function, output_units, mid_or_interface_levels="mid"
    ):
        """

        Args:
            output_name : string
                Name of the output. If outputting on interface levels, do *not*
                include '_on_interface_levels' at the end of the name.
            output_function : func
                A function which takes a numpy array of pressure as its only
                argument and returns a numpy array of the output quantity with
                the same dimensions.
            output_units: string
                The units of the output quantity
            mid_or_interface_levels: 'mid' or 'interface'
                Whether this diagnostic should perform the calculation on
                mid levels or interface levels.
        """
        vertical_dimension = "mid_levels"
        if mid_or_interface_levels == "interface":
            vertical_dimension = "interface_levels"
            output_name += "_on_interface_levels"
            self.input_properties = {
                "air_pressure_on_interface_levels": {
                    "dims": ["interface_levels", "*"],
                    "units": "Pa",
                    "alias": "p",
                },
                "surface_air_pressure": {"dims": ["*"], "units": "Pa", "alias": "ps"},
            }
        elif mid_or_interface_levels == "mid":
            pass
        else:
            raise ValueError(
                "Argument mid_or_interface_levels must be 'mid' or 'interface'"
            )
        self.diagnostic_properties = {
            output_name: {"dims": [vertical_dimension, "*"], "units": output_units}
        }
        self._output_function = output_function
        self._output_name = output_name
        super(PressureFunctionDiagnosticComponent, self).__init__()

    def array_call(self, raw_state):
        return {
            self._output_name: self._output_function(raw_state["p"], raw_state["ps"])
        }


'''
def horizontal_broadcast_if_needed(output, nx=None, ny=None):
    """
    Take a tuple of numpy arrays output. If nx and ny are not None, broadcast
    each of those numpy arrays along new dimensions of the correct length
    before returning them.
    """
    output_list = list(output)
    if ny is not None:
        for i in range(len(output_list)):
            output_list[i] = expand_new_last_dim(output_list[i], ny)
    if nx is not None:
        for i in range(len(output_list)):
            output_list[i] = expand_new_last_dim(output_list[i], nx)
    return tuple(output_list)


def expand_new_last_dim(var, length):
    indexer = tuple(slice(0, n) for n in var.shape) + (None,)
    return np.repeat(var[indexer], length, axis=-1)
'''


def leggauss(deg):
    """
    Gauss-Legendre quadrature.
    Computes the sample points and weights for Gauss-Legendre quadrature.
    These sample points and weights will correctly integrate polynomials of
    degree :math:`2*deg - 1` or less over the interval :math:`[-1, 1]` with
    the weight function :math:`f(x) = 1`.
    Parameters
    ----------
    deg : int
        Number of sample points and weights. It must be >= 1.
    Returns
    -------
    x : ndarray
        1-D ndarray containing the sample points.
    y : ndarray
        1-D ndarray containing the weights.
    Notes
    -----
    .. versionadded:: 1.7.0
    The results have only been tested up to degree 100, higher degrees may
    be problematic. The weights are determined by using the fact that
    .. math:: w_k = c / (L'_n(x_k) * L_{n-1}(x_k))
    where :math:`c` is a constant independent of :math:`k` and :math:`x_k`
    is the k'th root of :math:`L_n`, and then scaling the results to get
    the right value when integrating 1.
    """
    ideg = int(deg)
    if ideg != deg or ideg < 1:
        raise ValueError("deg must be a non-negative integer")

    # first approximation of roots. We use the fact that the companion
    # matrix is symmetric in this case in order to obtain better zeros.
    c = np.array([0] * deg + [1])
    m = np.polynomial.legendre.legcompanion(c)
    x = np.linalg.eigvalsh(m)

    # improve roots by one application of Newton
    dy = np.polynomial.legendre.legval(x, c)
    df = np.polynomial.legendre.legval(x, np.polynomial.legendre.legder(c))
    x -= dy / df

    # compute the weights. We scale the factor to avoid possible numerical
    # overflow.
    fm = np.polynomial.legendre.legval(x, c[1:])
    fm /= np.abs(fm).max()
    df /= np.abs(df).max()
    w = 1 / (fm * df)

    # for Legendre we can also symmetrize
    w = (w + w[::-1]) / 2
    x = (x - x[::-1]) / 2

    # scale w to get the right value
    w *= 2.0 / w.sum()

    return x, w


def gaussian_latitudes(n):
    x, weights = leggauss(n)
    edges = np.empty([n + 1])
    edges[0] = -1
    edges[1:-1] = -1 + weights[:-1].cumsum()
    edges[-1] = 1
    return -np.rad2deg(np.arcsin(x)), -np.rad2deg(np.arcsin(edges))


def get_grid(
    nx=None,
    ny=None,
    nz=28,
    n_ice_interface_levels=10,
    n_soil_interface_levels=4,
    p_surf_in_Pa=None,
    p_toa_in_Pa=20.0,
    proportion_sigma_levels=0.1,
    proportion_isobaric_levels=0.25,
    x_name="lon",
    y_name="lat",
    latitude_grid="gaussian",
):
    """
    Args:
        nx : int, optional
            Number of longitudinal points.
        ny : int, optional
            Number of latitudinal points.
        nz : int, optional
            Number of vertical mid levels.
        n_ice_interface_levels (int, optional): Number of vertical
            interface levels to use for ice. Use None to disable the ice
            vertical grid.
        n_soil_interface_levels (int, optional): Number of vertical
            interface levels to use for soil. Use None to disable the soil
            vertical grid.
        p_surf_in_Pa : float, optional
            Surface pressure in Pa.
        p_toa_in_Pa : float, optional
            Pressure of the model top in Pa (default 20). It is part of the
            grid: the top interface's a coordinate, where b is zero.
            Components read it from there (``top_of_model_pressure``).
        x_name : str, optional
            Name of latitudinal dimension
        y_name : str, optional
            Name of longitudinal dimension
        latitude_grid : 'gaussian' or 'regular'
            Type of spacing to use for the latitudinal grid.

    Returns:
        grid_state: dict
            A model state containing grid quantities.
    """
    if p_surf_in_Pa is None:
        p_surf_in_Pa = get_constant("reference_air_pressure", "Pa")

    if nx is None:
        nx = 1
    if ny is None:
        ny = 1

    return_state = get_hybrid_sigma_pressure_levels(
        nz + 1,
        p_surf_in_Pa,
        p_toa_in_Pa,
        proportion_isobaric_levels,
        proportion_sigma_levels,
    )
    return_state["surface_air_pressure"] = get_backend().create_quantity(
        np.ones((ny, nx)) * p_surf_in_Pa,
        "surface_air_pressure",
        "Pa",
        (y_name, x_name),
    )
    return_state["time"] = datetime(2000, 1, 1)
    return_state.update(HybridSigmaPressureDiagnosticComponent()(return_state))
    if nx is not None:
        two_dim_lons = np.ones((ny, nx))
        two_dim_lons[:] = np.linspace(0.0, 360.0, nx * 2, endpoint=False)[:-1:2][
            np.newaxis, :
        ]
        return_state["longitude"] = get_backend().create_quantity(
            two_dim_lons,
            "longitude",
            "degrees_east",
            (y_name, x_name),
        )
    if ny is not None:
        two_dim_lats = np.ones((ny, nx))
        if latitude_grid.lower() == "regular":
            two_dim_lats[:] = np.linspace(-90.0, 90.0, ny * 2 + 1, endpoint=True)[
                1:-1:2
            ][:, np.newaxis]
            return_state["latitude"] = get_backend().create_quantity(
                two_dim_lats,
                "latitude",
                "degrees_north",
                (y_name, x_name),
            )
        elif latitude_grid.lower() == "gaussian":
            lat, lat_interface = gaussian_latitudes(ny)
            two_dim_lats[:] = lat[:, np.newaxis]
            return_state["latitude"] = get_backend().create_quantity(
                two_dim_lats,
                "latitude",
                "degrees_north",
                (y_name, x_name),
            )
        else:
            raise ValueError(
                "latitude_grid can be either regular or gaussian. "
                + "Other grid types are currently not supported."
            )
    if n_ice_interface_levels is not None:
        return_state["height_on_ice_interface_levels"] = get_backend().create_quantity(
            np.zeros(n_ice_interface_levels),
            "height_on_ice_interface_levels",
            "m",
            ("ice_interface_levels",),
        )
    if n_soil_interface_levels is not None:
        return_state["height_on_soil_interface_levels"] = get_backend().create_quantity(
            np.linspace(0.0, 2.0, n_soil_interface_levels),
            "height_on_soil_interface_levels",
            "m",
            ("soil_interface_levels",),
        )
    return return_state


def top_of_model_pressure(a_coord, b_coord):
    """The model top's pressure, read from the vertical grid.

    The top interface (the last one: climt's levels run upward) has
    ``b = 0``, so its pressure is its ``a`` coordinate, whatever the
    surface pressure. That is the value ``get_grid(p_toa_in_Pa=...)``
    built the grid with.

    Args:
        a_coord, b_coord: the hybrid sigma-pressure coordinates on
            interface levels, interface levels first.
    """
    a_top = np.asarray(a_coord)[-1]
    b_top = np.asarray(b_coord)[-1]
    if np.any(b_top != 0):
        raise ValueError(
            "The top interface's b coordinate is {}, not 0: the grid has no "
            "fixed model-top pressure".format(b_top))
    a_top = np.unique(a_top)
    if a_top.size != 1:
        raise ValueError("The model top's pressure varies across columns: {}".format(a_top))
    return float(a_top[0])


class HybridSigmaPressureDiagnosticComponent(DiagnosticComponent):
    input_properties = {
        "atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels": {
            "units": "dimensionless",
            "dims": ["interface_levels", "*"],
            "alias": "a_coord",
        },
        "atmosphere_hybrid_sigma_pressure_b_coordinate_on_interface_levels": {
            "units": "dimensionless",
            "dims": ["interface_levels", "*"],
            "alias": "b_coord",
        },
        "surface_air_pressure": {
            "units": "Pa",
            "dims": ["*"],
        },
    }

    diagnostic_properties = {
        "air_pressure": {
            "units": "Pa",
            "dims": ["mid_levels", "*"],
        },
        "air_pressure_on_interface_levels": {
            "units": "Pa",
            "dims": ["interface_levels", "*"],
        },
    }

    def array_call(self, state):
        model_top_pressure = top_of_model_pressure(state["a_coord"], state["b_coord"])
        p_interface = state["a_coord"] + state["b_coord"] * (
            state["surface_air_pressure"][None, :] - model_top_pressure
        )
        delta_p = p_interface[1:, :] - p_interface[:-1, :]
        Rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
        Cpd = get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1"
        )
        rk = Rd / Cpd
        p = (
            (p_interface[1:, :] ** (rk + 1) - p_interface[:-1, :] ** (rk + 1))
            / ((rk + 1) * delta_p)
        ) ** (1.0 / rk)
        assert not np.any(np.isnan(p))
        return {
            "air_pressure": p,
            "air_pressure_on_interface_levels": p_interface,
        }


def get_hybrid_sigma_pressure_levels(
    num_levels=28,
    reference_pressure=1e5,
    model_top_pressure=20,
    proportion_isobaric_levels=0.25,
    proportion_sigma_levels=0.1,
):
    """
    Calculate the values of ak and bk using the algorithm from
    `[Eckermann]`_ (2008) for their NEWHYB2 coordinate system.

    The pressure thickness distribution is given by a sine shaped
    curve with a maximum at the middle of the pressure range. The
    nominal lower surface pressure of 1000 mb is used to calculate
    the coordinates, but this does not put any restriction on the
    actual surface pressure.

    Args:
        num_levels: int, optional
            The number of vertical levels
        reference_pressure: float, optional
            The reference surface pressure
        model_top_pressure: float, optional
            The pressure at the top of the model
        proportion_isobaric_levels: float, optional
            The proportion of levels where bk = 0
        proportion_sigma_levels: float, optional
            The proportion of levels where ak = 0

    Returns:
        hybrid_coords: dict
            dictionary containing ak, bk, and sigma levels

    Reference:
        Eckermann, S: Hybrid \\sigma-p Coordinate Choices for a Global Model,
        Monthly Weather Review Jan 2009.

    .. _[Eckermann]:
        https://journals.ametsoc.org/doi/pdf/10.1175/2008MWR2537.1

    """

    thickness_dist = np.sin(np.linspace(0.1, np.pi - 0.1, num_levels - 1))

    thickness_dist /= np.sum(thickness_dist)
    thickness_dist *= reference_pressure - model_top_pressure

    pressure_levels = np.zeros(num_levels)
    pressure_levels[0] = model_top_pressure
    pressure_levels[1:] = model_top_pressure + np.cumsum(thickness_dist)

    sigma_interface = (pressure_levels - model_top_pressure) / (
        reference_pressure - model_top_pressure
    )

    ak = np.zeros(num_levels)
    bk = np.zeros(num_levels)

    num_isobaric_levels = int(proportion_isobaric_levels * num_levels)
    num_sigma_levels = int(proportion_sigma_levels * num_levels)

    ak[0:num_isobaric_levels] = pressure_levels[0:num_isobaric_levels]

    isobaric_sigma_level = sigma_interface[num_isobaric_levels - 1]

    for level in range(num_isobaric_levels, num_levels - num_sigma_levels):
        sigma_value = sigma_interface[level]
        b_level = (sigma_value - isobaric_sigma_level) / (1 - isobaric_sigma_level)

        r_level = get_exponent_for_sigma(b_level, num_sigma_levels)

        bk[level] = b_level**r_level

        ak[level] = model_top_pressure + (sigma_value - bk[level]) * (
            reference_pressure - model_top_pressure
        )

    for level in range(num_levels - num_sigma_levels, num_levels):
        sigma_value = sigma_interface[level]
        bk[level] = (sigma_interface[level] - isobaric_sigma_level) / (
            1 - isobaric_sigma_level
        )
        ak[level] = model_top_pressure + (sigma_value - bk[level]) * (
            reference_pressure - model_top_pressure
        )

    ak = ak[::-1]
    bk = bk[::-1]

    return {
        "atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels": get_backend().create_quantity(
            ak,
            "atmosphere_hybrid_sigma_pressure_a_coordinate_on_interface_levels",
            "dimensionless",
            ("interface_levels",),
        ),
        "atmosphere_hybrid_sigma_pressure_b_coordinate_on_interface_levels": get_backend().create_quantity(
            bk,
            "atmosphere_hybrid_sigma_pressure_b_coordinate_on_interface_levels",
            "dimensionless",
            ("interface_levels",),
        ),
    }


def get_exponent_for_sigma(b_half, num_sigma_levels):

    # These values correspond to the NEWHYB2 coordinate
    r_p = 2.2
    r_sigma = 1.0
    S = 5

    if num_sigma_levels > 0:
        r_sigma = 1
    else:
        r_sigma = 1.35

    return r_p + (r_sigma - r_p) * np.arctan(S * b_half) / np.arctan(S)


default_values = {
    "air_temperature": {"value": 290.0, "units": "degK", "domain": "atmosphere"},
    "northward_wind": {"value": 0.0, "units": "m/s", "domain": "atmosphere"},
    "eastward_wind": {"value": 0.0, "units": "m/s", "domain": "atmosphere"},
    "divergence_of_wind": {"value": 0.0, "units": "s^-1", "domain": "atmosphere"},
    "atmosphere_relative_vorticity": {
        "value": 0.0,
        "units": "s^-1",
        "domain": "atmosphere",
    },
    "specific_humidity": {"value": 0.0, "units": "kg/kg", "domain": "atmosphere"},
    "mole_fraction_of_carbon_dioxide_in_air": {
        "value": 330e-6,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mole_fraction_of_methane_in_air": {
        "value": 0.0,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mole_fraction_of_nitrous_oxide_in_air": {
        "value": 0.0,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mole_fraction_of_oxygen_in_air": {
        "value": 0.21,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mole_fraction_of_nitrogen_in_air": {
        "value": 0.78084,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mole_fraction_of_argon_in_air": {
        "value": 0.00934,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mole_fraction_of_hydrogen_in_air": {
        "value": 500e-9,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mole_fraction_of_cfc11_in_air": {
        "value": 0.0,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mole_fraction_of_cfc12_in_air": {
        "value": 0.0,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mole_fraction_of_cfc22_in_air": {
        "value": 0.0,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mole_fraction_of_carbon_tetrachloride_in_air": {
        "value": 0.0,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "cloud_area_fraction_in_atmosphere_layer": {
        "value": 0.0,
        "units": "dimensionless",
        "domain": "atmosphere",
    },
    "mass_content_of_cloud_ice_in_atmosphere_layer": {
        "value": 0.0,
        "units": "kg m^-2",
        "domain": "atmosphere",
    },
    "mass_content_of_cloud_liquid_water_in_atmosphere_layer": {
        "value": 0.0,
        "units": "kg m^-2",
        "domain": "atmosphere",
    },
    "cloud_liquid_water_mixing_ratio": {
        "value": 0.0,
        "units": "kg/kg",
        "domain": "atmosphere",
    },
    "mass_fraction_of_liquid_precipitation_in_air": {
        "value": 0.0,
        "units": "kg/kg",
        "domain": "atmosphere",
    },
    "mass_fraction_of_snow_in_air": {
        "value": 0.0,
        "units": "kg/kg",
        "domain": "atmosphere",
    },
    "cloud_ice_mixing_ratio": {
        "value": 0.0,
        "units": "kg/kg",
        "domain": "atmosphere",
    },
    "lagrangian_tendency_of_air_pressure": {
        "value": 0.0,
        "units": "Pa s^-1",
        "domain": "atmosphere",
    },
    "tendency_of_atmosphere_mass_content_of_water_vapor_due_to_stochastic_perturbation": {
        "value": 0.0,
        "units": "kg m^-2 s^-1",
        "domain": "atmosphere_horizontal",
    },
    "tendency_of_atmosphere_enthalpy_content_due_to_stochastic_perturbation": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "atmosphere_horizontal",
    },
    "tendency_of_atmosphere_kinetic_energy_content_due_to_stochastic_perturbation": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "atmosphere_horizontal",
    },
    "cloud_ice_particle_size": {
        "value": 20.0,
        "units": "micrometer",
        "domain": "atmosphere",
    },
    "cloud_water_droplet_radius": {
        "value": 10.0,
        "units": "micrometer",
        "domain": "atmosphere",
    },
    "cloud_base_mass_flux": {
        "value": 0.0,
        "units": "kg m^-2 s^-1",
        "domain": "atmosphere_horizontal",
    },
    "solar_zenith_angle": {
        "value": 0.0,
        "units": "radians",
        "domain": "atmosphere_horizontal",
    },
    "downwelling_shortwave_flux_in_air": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "atmosphere_interface",
    },
    "downwelling_longwave_flux_in_air": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "atmosphere_interface",
    },
    "upwelling_shortwave_flux_in_air": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "atmosphere_interface",
    },
    "upwelling_longwave_flux_in_air": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "atmosphere_interface",
    },
    "air_temperature_tendency_from_longwave": {
        "value": 0.0,
        "units": "degK day^-1",
        "domain": "atmosphere",
    },
    "air_temperature_tendency_from_shortwave": {
        "value": 0.0,
        "units": "degK day^-1",
        "domain": "atmosphere",
    },
    "upward_sensible_heat_flux_in_air_due_to_boundary_layer_mixing": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "atmosphere_interface",
    },
    "upward_water_vapor_flux_in_air_due_to_boundary_layer_mixing": {
        "value": 0.0,
        "units": "kg m^-2 s^-1",
        "domain": "atmosphere_interface",
    },
    "downward_eastward_momentum_flux_in_air_due_to_boundary_layer_mixing": {
        "value": 0.0,
        "units": "N m^-2",
        "domain": "atmosphere_interface",
    },
    "downward_northward_momentum_flux_in_air_due_to_boundary_layer_mixing": {
        "value": 0.0,
        "units": "N m^-2",
        "domain": "atmosphere_interface",
    },
    "boundary_layer_height": {"value": 0.0, "units": "m", "domain": "surface"},
    "surface_specific_humidity": {"value": 0.0, "units": "kg/kg", "domain": "surface"},
    "surface_evaporation_efficiency": {
        "value": 1.0,
        "units": "dimensionless",
        "domain": "surface",
    },
    "surface_temperature": {"value": 300.0, "units": "degK", "domain": "surface"},
    "soil_surface_temperature": {"value": 300.0, "units": "degK", "domain": "surface"},
    "surface_geopotential": {"value": 0.0, "units": "m^2 s^-2", "domain": "surface"},
    "surface_thermal_capacity": {
        "value": 4.1813e3,
        "units": "J kg^-1 degK^-1",
        "domain": "surface",
    },
    "depth_of_slab_surface": {"value": 50.0, "units": "m", "domain": "surface"},
    "surface_material_density": {
        "constant": "density_of_sea_water",    # the slab's density; vary it for other slabs
        "units": "kg m^-3",
        "domain": "surface",
    },
    "surface_albedo_for_direct_shortwave": {
        "value": 0.06,
        "units": "dimensionless",
        "domain": "surface",
    },
    "surface_albedo_for_diffuse_shortwave": {
        "value": 0.06,
        "units": "dimensionless",
        "domain": "surface",
    },
    "surface_albedo_for_direct_near_infrared": {
        "value": 0.06,
        "units": "dimensionless",
        "domain": "surface",
    },
    "surface_albedo_for_diffuse_near_infrared": {
        "value": 0.06,
        "units": "dimensionless",
        "domain": "surface",
    },
    "surface_roughness_length": {
        "value": 3.21e-5,
        "units": "m",
        "domain": "surface",
    },
    "surface_drag_coefficient_for_heat_in_air": {
        "value": 0.0011,
        "units": "dimensionless",
        "domain": "surface",
    },
    "surface_drag_coefficient_for_momentum_in_air": {
        "value": 0.0011,
        "units": "dimensionless",
        "domain": "surface",
    },
    "area_type": {
        "value": "sea",
        "units": "dimensionless",
        "dtype": "S100",
        "domain": "surface",
    },
    "surface_upward_sensible_heat_flux": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "surface",
    },
    "surface_upward_latent_heat_flux": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "surface",
    },
    "surface_upward_sensible_heat_flux_derivative": {
        "value": 0.0,
        "units": "W m^-2 K^-1",
        "domain": "surface",
    },
    "surface_upward_latent_heat_flux_derivative": {
        "value": 0.0,
        "units": "W m^-2 K^-1",
        "domain": "surface",
    },
    "surface_upward_sensible_heat_flux_correction": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "surface",
    },
    "surface_upward_latent_heat_flux_correction": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "surface",
    },
    "air_response_resistance_to_surface_flux": {
        "value": 0.0,
        "units": "m^2 s kg^-1",
        "domain": "surface",
    },
    "air_temperature_response_to_surface_flux": {
        "value": 0.0,
        "units": "K",
        "domain": "surface",
    },
    "specific_humidity_response_to_surface_flux": {
        "value": 0.0,
        "units": "kg kg^-1",
        "domain": "surface",
    },
    "surface_downward_eastward_stress": {
        "value": 0.0,
        "units": "N m^-2",
        "domain": "surface",
    },
    "surface_downward_northward_stress": {
        "value": 0.0,
        "units": "N m^-2",
        "domain": "surface",
    },
    "surface_net_downward_heat_flux": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "surface",
    },
    "soil_type": {
        "value": "clay",
        "units": "dimensionless",
        "dtype": "S100",
        "domain": "land_horizontal",
    },
    "soil_temperature": {
        "value": 285.0, "units": "degK", "domain": "soil_interface"},
    "soil_liquid_water_content": {
        "value": 0.2, "units": "m^3/m^3", "domain": "soil_interface"},
    "soil_ice_content": {
        "value": 0.0, "units": "m^3/m^3", "domain": "soil_interface"},
    "soil_layer_thickness": {"value": 50.0, "units": "m", "domain": "land_horizontal"},
    "upward_heat_flux_at_ground_level_in_soil": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "land_horizontal",
    },
    "heat_capacity_of_soil": {
        "value": 2000.0,
        "units": "J kg^-1 degK^-1",
        "domain": "land_horizontal",
    },
    "deep_soil_moisture_content": {
        "value": 0.25, "units": "m", "domain": "land_horizontal"},
    "deep_soil_temperature": {
        "value": 285.0, "units": "degK", "domain": "land_horizontal"},
    "runoff_rate": {
        "value": 0.0, "units": "m s^-1", "domain": "land_horizontal"},
    "subsurface_runoff_rate": {
        "value": 0.0, "units": "m s^-1", "domain": "land_horizontal"},
    "sea_surface_temperature": {
        "value": 300.0,
        "units": "degK",
        "domain": "ocean_horizontal",
    },
    "ocean_mixed_layer_thickness": {
        "value": 50.0,
        "units": "m",
        "domain": "ocean_horizontal",
    },
    "ocean_heat_transport_convergence": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "ocean_horizontal",
    },
    "deep_ocean_temperature": {
        "value": 290.0,
        "units": "degK",
        "domain": "ocean_horizontal",
    },
    "snow_and_ice_temperature": {
        "value": 270.0,
        "units": "degK",
        "domain": "ice_interface",
    },
    "heat_flux_into_sea_water_due_to_sea_ice": {
        "value": 0.0,
        "units": "W m^-2",
        "domain": "ice_horizontal",
    },
    "land_ice_thickness": {"value": 0.0, "units": "m", "domain": "ice_horizontal"},
    "sea_ice_thickness": {"value": 0.0, "units": "m", "domain": "ice_horizontal"},
    "surface_snow_thickness": {"value": 0.0, "units": "m", "domain": "ice_horizontal"},
    "solar_cycle_fraction": {"value": 0.0, "units": "dimensionless", "domain": None},
    "flux_adjustment_for_earth_sun_distance": {
        "value": 1.0,
        "units": "dimensionless",
        "domain": None,
    },
    "lwe_thickness_of_soil_moisture_content": {
        "value": 0,
        "units": "m",
        "domain": "surface",
    },
    "convective_precipitation_rate": {
        "value": 0.0,
        "units": "mm day^-1",
        "domain": "surface",
    },
    "stratiform_precipitation_rate": {
        "value": 0.0,
        "units": "m s^-1",
        "domain": "surface",
    },
    "irradiation_temperature": {
        "value": 0.0,
        "units": "degK",
        "domain": "atmosphere_horizontal",
    },
    "internal_temperature": {
        "value": 0.0,
        "units": "degK",
        "domain": "atmosphere_horizontal",
    },
}
for d in default_values.values():
    if "grid" not in d.keys():
        d["grid"] = "air_pressure"


def aggregate_input_properties(component_list):
    """
    Takes in a list of objects with an input_properties dictionary as an
    attribute, and returns an input_properties dictionary that satisfies all
    of those components.
    """
    return combine_component_properties(component_list, "input_properties")


def _default_value(entry):
    """The value of a ``default_values`` entry: its ``"value"``, or, for an entry
    with ``"constant"``, that constant of the registry in the entry's units (read
    now, so ``set_constant`` before ``get_default_state`` changes it)."""
    if "constant" in entry:
        return get_constant(entry["constant"], entry["units"])
    return entry["value"]


def get_init_diagnostic(name, grid_state):
    """
    Takes in a quantity name. Returns a DiagnosticComponent object which calculates that
    quantity from a grid state.
    """
    from .atmospheric_properties import active_composition

    composition = active_composition()

    # First, check if the quantity is in the default_values dict, and return
    # a constructed ConstantDefaultValue DiagnosticComponent if it is.
    if name in default_values:
        val = composition[name] if name in composition else _default_value(default_values[name])
        return ConstantDefaultValue(
            name,
            val,
            default_values[name]["units"],
            dtype=default_values[name].get("dtype", None),
            domain=default_values[name]["domain"],
        )
    elif name[-20:] == "_on_interface_levels" and name[:-20] in default_values:
        base = name[:-20]
        val = composition[base] if base in composition else _default_value(default_values[base])
        return ConstantDefaultValue(
            name,
            val,
            default_values[base]["units"],
            dtype=default_values[base].get("dtype", None),
            domain=default_values[base]["domain"] + "_interface",
        )
    elif name in composition:
        return ConstantDefaultValue(
            name, composition[name], "dimensionless", domain="atmosphere"
        )
    # If it isn't, check if there is a diagnostic defined in some library of DiagnosticComponent
    # classes (probably a list stored here) that can calculate the quantity,
    # and return that one.
    else:
        for diag in init_diagnostics:
            if name in diag.diagnostic_properties:
                return diag
        # SOCRATES's optional trace gases (trace_gases=("so2", ...)) start at
        # zero, the same as not requesting them; the caller sets the amount.
        from .._components.socrates._gases import GASES
        if any(name == gas.state_name and not gas.state_gas for gas in GASES.values()):
            return ConstantDefaultValue(
                name, composition.get(name, 0.0), "dimensionless", domain="atmosphere"
            )
    # A registered tracer climt has no default for starts at zero.
    tracer_units = get_tracer_unit_dict()
    if name in tracer_units:
        return ConstantDefaultValue(name, 0.0, tracer_units[name], domain="atmosphere")
    # If it still isn't, raise an exception because we can't calculate it.
    raise NotImplementedError(
        "No initialization method for quantity name {}".format(name)
    )


def get_diagnostics_for(input_properties, grid_state):
    diagnostic_list = []
    for name in input_properties.keys():
        if name not in grid_state.keys():
            diagnostic_list.append(get_init_diagnostic(name, grid_state))
    return diagnostic_list


def compute_all_diagnostics(state, diagnostic_list):
    return_dict = {}
    for diagnostic in diagnostic_list:
        return_dict.update(diagnostic(state))
    return return_dict


def get_default_state(
    component_list, grid_state=None, n_ice_interface_levels=30, n_soil_interface_levels=4
):
    """
    Retrieves a reasonable initial state for the set of components given.

    Args:
        component_list (list): Components for which to retrieve an
            initial state.
        grid_state (dict, optional): An initial state containing grid
            quantities. If none is given, a default will be created.
        n_ice_interface_levels (int, optional): Number of vertical
            interface levels to use for ice. Use None to disable the ice
            vertical grid.
        n_soil_interface_levels (int, optional): Number of vertical
            interface levels to use for soil. Use None to disable the soil
            vertical grid.

    Returns:
        default_state (dict): A reasonable initial state.

    Raises:
        ValueError: If the components passed declare different numbers of
            longwave or shortwave bands.

    Notes:
        Band dimensions are sized from the components passed that declare
        ``num_longwave_bands`` / ``num_shortwave_bands``. Components that do
        not declare them (including wrapped components) fall back to the
        module setting (``set_num_longwave_bands`` /
        ``set_num_shortwave_bands``), and then to RRTMG's band counts.
    """
    lw_bands = _band_count_from_components(component_list, "num_longwave_bands")
    sw_bands = _band_count_from_components(component_list, "num_shortwave_bands")
    lw_limits = _band_limits_from_components(component_list)
    with _band_counts(lw_bands, sw_bands, lw_limits):
        return _get_default_state(
            component_list, grid_state, n_ice_interface_levels, n_soil_interface_levels
        )


def _band_limits_from_components(component_list):
    """Longwave band edges declared by the components, or None."""
    for component in component_list:
        limits = getattr(component, "longwave_band_wavenumber_limits", None)
        if limits is not None:
            return np.asarray(limits, dtype=float)
    return None


def _band_count_from_components(component_list, attr):
    """Band count declared by the components, or None if none declares one.

    Raises ValueError if the components declare different counts.
    """
    counts = []
    for component in component_list:
        n = getattr(component, attr, None)
        if n is None:
            continue
        name = getattr(component, "__name__", type(component).__name__)
        counts.append((name, int(n)))
    if len({n for _, n in counts}) > 1:
        raise ValueError(
            "Components declare different {}: {}".format(
                attr, ", ".join("{}={}".format(name, n) for name, n in counts)
            )
        )
    return counts[0][1] if counts else None


@contextmanager
def _band_counts(lw_bands, sw_bands, lw_limits=None):
    """Temporarily set the module band-count globals; always restore them."""
    global _num_longwave_bands, _num_shortwave_bands, _longwave_band_limits
    saved = (_num_longwave_bands, _num_shortwave_bands, _longwave_band_limits)
    try:
        if lw_bands is not None:
            _num_longwave_bands = lw_bands
        if sw_bands is not None:
            _num_shortwave_bands = sw_bands
        _longwave_band_limits = lw_limits
        yield
    finally:
        _num_longwave_bands, _num_shortwave_bands, _longwave_band_limits = saved


def _get_default_state(
    component_list, grid_state, n_ice_interface_levels, n_soil_interface_levels
):
    grid_state = grid_state or get_grid(
        n_ice_interface_levels=n_ice_interface_levels,
        n_soil_interface_levels=n_soil_interface_levels,
    )
    input_properties = aggregate_input_properties(component_list)
    diagnostic_list = get_diagnostics_for(input_properties, grid_state)
    return_state = {}
    return_state.update(grid_state)
    return_state.update(compute_all_diagnostics(grid_state, diagnostic_list))
    # return_state = broadcast_dims_to_match_component_properties(return_state, component_list)
    return return_state


def init_ozone(p, ps):
    p_ref = 1e5 * np.linspace(0.998, 0.001, 30)
    data_path = importlib_resources.files("climt._data").joinpath("ozone_profile.npy")
    with importlib_resources.as_file(data_path) as f:
        ozone_ref = np.load(f)
    # cubic_spline_interpolate requires the reference x-array to be
    # increasing; p_ref is descending (surface->TOA), so pass reversed
    # views. A not-a-knot cubic spline (rather than np.interp's linear
    # interpolation) is used to reproduce scipy.interpolate.CubicSpline's
    # default behavior bit-closely, since RRTMG's cached-output tests were
    # generated against that scipy-based ozone profile.
    return cubic_spline_interpolate(p, p_ref[::-1], ozone_ref[::-1])


init_diagnostics = [
    PressureFunctionDiagnosticComponent(
        "longwave_optical_depth",
        lambda p, ps: 1.0 * (1.0 - p / ps),
        "dimensionless",
        "interface",
    ),
    PressureFunctionDiagnosticComponent(
        "mole_fraction_of_ozone_in_air", init_ozone, "mole/mole", "mid"
    ),
    RRTMGShortwaveDefaultValues(),
    RRTMGLongwaveDefaultValues(),
    LongwaveBandEdgesDefaultValues(),
]

for diag in init_diagnostics:
    output_overlap = set(diag.diagnostic_properties.keys()).intersection(
        default_values.keys()
    )
    if len(output_overlap) > 0:
        raise AssertionError(
            "Initialization diagnostic {} outputs quantity(ies) {} for which a "
            "default value is also present. The default value should probably "
            "be removed.".format(diag.__class__.__name__, output_overlap)
        )
    for diag2 in init_diagnostics:
        output_overlap = set(diag.diagnostic_properties.keys()).intersection(
            diag2.diagnostic_properties.keys()
        )
        if diag2 is diag:
            pass
        elif len(output_overlap) > 0:
            raise AssertionError(
                "Initialization diagnostics {} and {} both outputs quantity(ies)"
                " {}. One of these should probably "
                "be removed.".format(
                    diag.__class__.__name__, diag2.__class__.__name__, output_overlap
                )
            )
