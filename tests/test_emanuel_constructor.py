"""Constructor keywords of ``EmanuelConvectionPython``.

Tuning keywords (``DTMAX``, ``ALPHA``, ...) set the scheme's parameters;
sympl's own keywords (``name``, ``tendencies_in_diagnostics``) still reach
``ImplicitTendencyComponent.__init__``.
"""

import pytest

import climt
from climt._components.emanuel.pure_python_v3 import EmanuelParams


@pytest.mark.parametrize(
    "key, value",
    [("DTMAX", 0.85), ("ALPHA", 0.2), ("ELCRIT", 0.002), ("SIGD", 0.07),
     ("MINORIG", 2)],
)
def test_tuning_keyword_lands_in_params(key, value):
    conv = climt.EmanuelConvectionPython(**{key: value})
    assert getattr(conv._params, key) == value
    assert getattr(conv, key) == value


def test_other_params_keep_defaults():
    default = climt.EmanuelConvectionPython()._params
    tuned = climt.EmanuelConvectionPython(DTMAX=0.85)._params
    for field in EmanuelParams._fields:
        if field != "DTMAX":
            assert getattr(tuned, field) == getattr(default, field)


def test_sympl_keywords_pass_through():
    conv = climt.EmanuelConvectionPython(
        DTMAX=0.85, name="deep_convection", tendencies_in_diagnostics=True)
    assert conv.name == "deep_convection"
    assert conv.tendencies_in_diagnostics is True
    assert "air_temperature_tendency_from_deep_convection" in \
        conv.diagnostic_properties
    assert conv._params.DTMAX == 0.85


def test_unknown_keyword_still_raises():
    with pytest.raises(TypeError):
        climt.EmanuelConvectionPython(NOT_A_PARAMETER=1.0)


def test_tendencies_in_diagnostics_does_not_leak_into_class():
    """sympl adds the tendency diagnostics to diagnostic_properties; that must
    stay on the instance, or every later instance is asked for them."""
    before = dict(climt.EmanuelConvectionPython.diagnostic_properties)
    climt.EmanuelConvectionPython(name="deep_convection", tendencies_in_diagnostics=True)
    assert climt.EmanuelConvectionPython.diagnostic_properties == before
    assert not any("_tendency_from_deep_convection" in k
                   for k in climt.EmanuelConvectionPython().diagnostic_properties)


def test_dry_air_constants_and_gravity_come_from_the_loaded_profile():
    climt.load_atmospheric_properties("titan")
    try:
        p = climt.EmanuelConvectionPython()._params
        assert (p.G, p.CPD, p.RD) == (1.352, 1040.0, 297.05)
    finally:
        climt.reset_atmospheric_properties()
    p = climt.EmanuelConvectionPython()._params
    assert (p.G, p.CPD, p.RD) == (9.80665, 1004.64, 287.0)


@pytest.mark.parametrize("key", ["CPD", "RD", "G"])
def test_physical_constant_keywords_are_refused(key):
    with pytest.raises(TypeError, match="set_constant"):
        climt.EmanuelConvectionPython(**{key: 1.0})
