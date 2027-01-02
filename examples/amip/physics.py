"""The atmosphere's physics, the same for the two Earth AMIP drivers with CORK radiation.

``examples/amip/run.py`` (JAX) and ``examples/simcloud_test/amip_runs.py --radiation cork``
(sympl, Fortran dynamics) both build it here, so that a difference between their runs comes
from the numerics and the coupling, not from the physics.

``amip_runs.py --radiation socrates`` builds the same physics with SOCRATES radiation in
place of CORK's, so that a difference between a CORK and a SOCRATES run comes from the
radiation alone.
"""
import climt
import sympl

from . import settings

SW_TABLE = "earth_low_res_sw"
LW_TABLE = "earth_low_res_lw"
# the one surface albedo CORK reads, for LandIceSurface's albedo_names
CORK_ALBEDOS = ("surface_albedo_for_direct_shortwave",)
# SOCRATES reads visible and near-infrared albedos, direct and diffuse, as RRTMG does
SOCRATES_ALBEDOS = ("surface_albedo_for_direct_shortwave", "surface_albedo_for_diffuse_shortwave",
                    "surface_albedo_for_direct_near_infrared", "surface_albedo_for_diffuse_near_infrared")
RADIATIONS = ("cork", "socrates")


def set_constants(reference_pressure=settings.REFERENCE_SURFACE_PRESSURE):
    """climt's Earth profile (its rotation rate is not rounded, sympl's is),
    then the runs' solar constant and atmospheric mass (Pa). All global."""
    climt.load_atmospheric_properties("earth")
    sympl.set_constant("stellar_irradiance", settings.SOLAR_CONSTANT, "W m^-2")
    sympl.set_constant("reference_air_pressure", reference_pressure, "Pa")


def make_physics(nx, ny, qcl_val=settings.SIMCLOUD_QCL_VAL, radiation="cork"):
    """``(diagnostics, tendencies)``: the diagnostics run in order before the dynamics, each
    seeing the ones before it; the dynamics take the tendencies. Call ``set_constants`` first.

    ``radiation="socrates"`` replaces the two CORK components with SOCRATES's (Earth's GA9
    spectral files, ``maximum_random`` cloud overlap) in the same hourly wrapper, and leaves out
    ``CorkCloudOptics``: SOCRATES reads SimCloud's in-cloud water paths and particle sizes itself.
    Everything else is the same."""
    if radiation not in RADIATIONS:
        raise ValueError(f"radiation must be one of {RADIATIONS}, got {radiation!r}")
    diagnostics = [
        climt.KeplerInstellation(),
        climt.LagrangianPressureTendency(ny=ny, nx=nx),
        climt.SimCloud(qcl_val=qcl_val, **settings.SIMCLOUD_CRITICAL_HUMIDITY),
    ]
    if radiation == "cork":
        diagnostics.append(climt.CorkCloudOptics())
        shortwave = climt.CorkShortwaveRadiation(optics="correlated_k", table=SW_TABLE)
        longwave = climt.CorkLongwaveRadiation(optics="correlated_k", table=LW_TABLE)
    else:
        shortwave = climt.SocratesShortwave()
        longwave = climt.SocratesLongwave()
    tendencies = [
        sympl.UpdateFrequencyWrapper(shortwave, settings.RADIATION_TIME_STEP),
        sympl.UpdateFrequencyWrapper(longwave, settings.RADIATION_TIME_STEP),
        sympl.TimeDifferencingWrapper(climt.HuangCondensation()),
        climt.EmanuelConvectionPython(minimum_convecting_layer=settings.CONVECTION_MIN_LAYER),
        sympl.TimeDifferencingWrapper(climt.StableBoundaryLayer(surface_fluxes="external")),
    ]
    return diagnostics, tendencies


def surface_albedos(radiation):
    """The surface albedos `radiation` reads, for LandIceSurface's albedo_names."""
    return {"cork": CORK_ALBEDOS, "socrates": SOCRATES_ALBEDOS}[radiation]
