"""The atmosphere's physics, the same for the two Earth AMIP drivers with CORK radiation.

``examples/amip/run.py`` (JAX) and ``examples/simcloud_test/amip_runs.py --radiation cork``
(sympl, Fortran dynamics) both build it here, so that a difference between their runs comes
from the numerics and the coupling, not from the physics.
"""
import climt
import sympl

from . import settings

SW_TABLE = "earth_low_res_sw"
LW_TABLE = "earth_low_res_lw"
# the one surface albedo CORK reads, for LandIceSurface's albedo_names
CORK_ALBEDOS = ("surface_albedo_for_direct_shortwave",)


def set_constants(reference_pressure=settings.REFERENCE_SURFACE_PRESSURE):
    """climt's Earth profile (its rotation rate is not rounded, sympl's is),
    then the runs' solar constant and atmospheric mass (Pa). All global."""
    climt.load_atmospheric_properties("earth")
    sympl.set_constant("stellar_irradiance", settings.SOLAR_CONSTANT, "W m^-2")
    sympl.set_constant("reference_air_pressure", reference_pressure, "Pa")


def make_physics(nx, ny, qcl_val=settings.SIMCLOUD_QCL_VAL):
    """``(diagnostics, tendencies)``: the diagnostics run in order before the dynamics, each
    seeing the ones before it; the dynamics take the tendencies. Call ``set_constants`` first."""
    diagnostics = [
        climt.KeplerInstellation(),
        climt.LagrangianPressureTendency(ny=ny, nx=nx),
        climt.SimCloud(qcl_val=qcl_val, **settings.SIMCLOUD_CRITICAL_HUMIDITY),
        climt.CorkCloudOptics(),
    ]
    tendencies = [
        sympl.UpdateFrequencyWrapper(
            climt.CorkShortwaveRadiation(optics="correlated_k", table=SW_TABLE),
            settings.RADIATION_TIME_STEP),
        sympl.UpdateFrequencyWrapper(
            climt.CorkLongwaveRadiation(optics="correlated_k", table=LW_TABLE),
            settings.RADIATION_TIME_STEP),
        sympl.TimeDifferencingWrapper(climt.HuangCondensation()),
        climt.EmanuelConvectionPython(minimum_convecting_layer=settings.CONVECTION_MIN_LAYER),
        sympl.TimeDifferencingWrapper(climt.StableBoundaryLayer(surface_fluxes="external")),
    ]
    return diagnostics, tendencies
