# -*- coding: utf-8 -*-
from ._components import (
    BergerSolarInsolation,
    BucketHydrology,
    CorkLongwaveRadiation,
    CorkShortwaveRadiation,
    CorkCloudOptics,
    DataOcean,
    DcmipInitialConditions,
    DryConvectiveAdjustment,
    EmanuelConvection,
    EmanuelConvectionPython,
    Frierson06LongwaveOpticalDepth,
    GrayLongwaveRadiation,
    GridScaleCondensation,
    HeldSuarez,
    IceSheet,
    Instellation,
    KeplerInstellation,
    LandIce,
    LandIceSurface,
    LandMask,
    RRTMGLongwave,
    RRTMGShortwave,
    SeaIce,
    ThicknessDistributionSeaIce,
    initial_sea_ice_state,
    SecondBEST,
    FriersonDrag,
    SimpleBoundaryLayer,
    LouisDrag,
    StableBoundaryLayer,
    YSUBoundaryLayer,
    YSUBoundaryLayerFortran,
    SimCloud,
    HuangCondensation,
    LagrangianPressureTendency,
    SurfaceSpecificHumidity,
    DiagnosticAsTendency,
    GrundnerCloudCover,
    InCloudWaterPath,
    SundqvistCondensation,
    BulkMicrophysics,
    TiedtkeForbesClouds,
    ReedJablonowskiDrag,
    SimplePhysics,
    SlabSurface,
    SoilProperties,
    BareSoilAlbedo,
    MonthlyAlbedo,
    CodronOcean,
    CoupledSurface,
    MonthlyClimatology,
    Surface,
    SurfaceLayerDiagnostics,
    SurfaceLayerDrag,
    ConstantDrag,
    SocratesLongwave,
    SocratesShortwave,
)
from ._core import (
    CompileError,
    ConstantNotFoundError,
    FortranUnavailableError,
    UnytBackend,
    UnytStateContainer,
    UnytTimeDelta,
    bolton_dqsat_dT,
    bolton_q_sat,
    calculate_q_sat,
    compile_component,
    build_column_model,
    with_parameters,
    ColumnModel,
    PlanetDate,
    RunResult,
    Scenarios,
    fortran_status,
    get_constant_checked,
    get_default_state,
    get_grid,
    get_interface_values,
    list_available_constants,
    list_components,
    load_atmospheric_properties,
    reset_atmospheric_properties,
    mass_to_volume_mixing_ratio,
    numpy_version_of,
    planet_date,
    planet_day,
    planet_year,
    register_climt_constants,
    set_constants_from_dict,
    show_versions,
    SPPT,
    VorticityNoise,
)


# climt's own constants (sea water, the melting point of ice, snow on sea ice, ...);
# the table is climt._core.constants.CLIMT_CONSTANTS.
register_climt_constants()


#: The first gfs_dynamical_core with the pure, jittable step build_gcm compiles
#: (gfs_dynamical_core.jax.pure_step).
_MIN_GFS_DYNAMICAL_CORE = (0, 3, 6)


def _require_gfs_dynamical_core():
    """Raise ImportError naming the version if gfs_dynamical_core is missing or too old."""
    wanted = ".".join(str(part) for part in _MIN_GFS_DYNAMICAL_CORE)
    try:
        import gfs_dynamical_core
    except ImportError as err:
        raise ImportError(
            "build_gcm needs gfs_dynamical_core >= {}, which is not installed".format(wanted)
        ) from err
    found = getattr(gfs_dynamical_core, "__version__", "0")
    parts = []
    for piece in found.split(".")[:3]:
        digits = "".join(ch for ch in piece if ch.isdigit())
        parts.append(int(digits) if digits else 0)
    if tuple(parts) < _MIN_GFS_DYNAMICAL_CORE:
        raise ImportError(
            "build_gcm needs gfs_dynamical_core >= {}, found {}".format(wanted, found)
        )


def build_gcm(
    state,
    *,
    timestep,
    tendency_components=(),
    diagnostic_components=(),
    steppers=(),
    surface=None,
    dycore=None,
    stochastic=None,
    backend="jax",
):
    """Compile components and the JAX GFS dynamical core into a ``JaxGCM``.

    Only ``backend="jax"`` is supported. ``steppers`` are refused; wrap them in
    ``sympl.TimeDifferencingWrapper`` and pass them in ``tendency_components``.
    ``stochastic=climt.SPPT(...)`` multiplies the summed physics tendencies of
    temperature, wind and humidity by a random pattern before the dynamics take
    them, and ``stochastic=climt.VorticityNoise(...)`` adds a random wind tendency
    without divergence; a tuple of the two does both, in this order. Neither
    conserves energy, nor SPPT water: diagnostics, added to the state, give what
    they add to each column.
    """
    if backend != "jax":
        raise CompileError(
            "build_gcm only supports backend='jax', got {!r}".format(backend)
        )
    if steppers:
        raise CompileError(
            "build_gcm does not accept steppers; wrap them in "
            "sympl.TimeDifferencingWrapper and pass them in tendency_components"
        )
    _require_gfs_dynamical_core()
    from ._core.gcm_jax import build_jax_gcm

    return build_jax_gcm(
        state,
        timestep=timestep,
        tendency_components=tendency_components,
        diagnostic_components=diagnostic_components,
        steppers=steppers,
        surface=surface,
        dycore=dycore,
        stochastic=stochastic,
    )


__all__ = (
    get_default_state,
    get_grid,
    mass_to_volume_mixing_ratio,
    numpy_version_of,
    get_interface_values,
    list_available_constants,
    load_atmospheric_properties,
    reset_atmospheric_properties,
    set_constants_from_dict,
    get_constant_checked,
    ConstantNotFoundError,
    FortranUnavailableError,

    bolton_q_sat,
    bolton_dqsat_dT,
    calculate_q_sat,
    UnytBackend,
    UnytStateContainer,
    UnytTimeDelta,
    Frierson06LongwaveOpticalDepth,
    GrayLongwaveRadiation,
    HeldSuarez,
    GridScaleCondensation,
    BergerSolarInsolation,
    ReedJablonowskiDrag,
    SimplePhysics,
    RRTMGLongwave,
    RRTMGShortwave,
    SocratesLongwave,
    SocratesShortwave,
    CorkLongwaveRadiation,
    CorkShortwaveRadiation,
    CorkCloudOptics,
    EmanuelConvection,
    EmanuelConvectionPython,
    SlabSurface,
    SoilProperties,
    BareSoilAlbedo,
    MonthlyAlbedo,
    CodronOcean,
    CoupledSurface,
    MonthlyClimatology,
    Surface,
    DcmipInitialConditions,
    IceSheet,
    Instellation,
    KeplerInstellation,
    LandMask,
    DryConvectiveAdjustment,
    BucketHydrology,
    SecondBEST,
    SeaIce,
    ThicknessDistributionSeaIce,
    initial_sea_ice_state,
    LandIce,
    LandIceSurface,
    DataOcean,
    FriersonDrag,
    SimpleBoundaryLayer,
    LouisDrag,
    StableBoundaryLayer,
    YSUBoundaryLayer,
    YSUBoundaryLayerFortran,
    SurfaceLayerDiagnostics,
    SurfaceLayerDrag,
    ConstantDrag,
    SimCloud,
    HuangCondensation,
    LagrangianPressureTendency,
    SurfaceSpecificHumidity,
    DiagnosticAsTendency,
    GrundnerCloudCover,
    InCloudWaterPath,
    SundqvistCondensation,
    BulkMicrophysics,
    TiedtkeForbesClouds,
    show_versions,
    list_components,
    compile_component,
    CompileError,
    build_column_model,
    build_gcm,
    SPPT,
    VorticityNoise,
    with_parameters,
    ColumnModel,
    RunResult,
    Scenarios,
    PlanetDate,
    planet_date,
    planet_day,
    planet_year,
)


def has_fortran_extensions():
    """Return True if every compiled Fortran extension from climt-fortran loaded."""
    return fortran_status()["state"] == "available"


__version__ = "0.31.0"
