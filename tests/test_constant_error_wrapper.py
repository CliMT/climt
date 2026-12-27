import re

import pytest
import sympl

from tests.profile_text import complete


def test_constant_not_found_error_has_helpful_message(tmp_path):
    """Requesting a missing constant after loading a sparse profile raises
    ConstantNotFoundError with profile name and remediation hints."""
    from climt import (
        ConstantNotFoundError,
        get_constant_checked,
        load_atmospheric_properties,
        reset_atmospheric_properties,
    )

    toml = """
[planetary]
gravitational_acceleration = { value = 3.721, units = "m/s^2" }
"""
    p = tmp_path / "sparse.toml"
    p.write_text(complete(toml))
    load_atmospheric_properties(str(p))

    try:
        with pytest.raises(ConstantNotFoundError) as exc_info:
            get_constant_checked("molar_mass_of_xenon", "g/mol")
        msg = str(exc_info.value)
        assert "molar_mass_of_xenon" in msg
        assert "sparse" in msg or str(p) in msg
        assert "set_constant" in msg or "profile" in msg.lower()
    finally:
        reset_atmospheric_properties()


def test_the_error_names_a_function_that_exists():
    """The message once advised climt.set_constant, which climt does not have."""
    from climt import ConstantNotFoundError

    advice = re.search(r"Set it directly: (\w+)\.(\w+)\(", str(ConstantNotFoundError("some_constant")))
    assert advice.group(1) == "sympl"
    assert callable(getattr(sympl, advice.group(2)))
