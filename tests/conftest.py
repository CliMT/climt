import os

import pytest
import sympl
from sympl._core.backend import DataArrayBackend

from climt import FortranUnavailableError

# No test depends on whether HITRAN's site is up: tests fake the download, or
# use files that are already there.
os.environ["CLIMT_HITRAN_OFFLINE"] = "1"


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    """Report a FortranUnavailableError as a skip, not a failure.

    Covers the setup phase (components built in fixtures) and the call phase
    (components built in the test body). With CLIMT_REQUIRE_FORTRAN=1 the
    error is left alone, so a job that is meant to have the climt-fortran
    binaries cannot pass by skipping everything that needs them.
    """
    outcome = yield
    report = outcome.get_result()
    if (
        call.when in ("setup", "call")
        and call.excinfo is not None
        and call.excinfo.errisinstance(FortranUnavailableError)
        and os.environ.get("CLIMT_REQUIRE_FORTRAN") != "1"
    ):
        path, lineno, _ = item.reportinfo()
        report.outcome = "skipped"
        report.longrepr = (str(path), (lineno or 0) + 1, "Skipped: " + str(call.excinfo.value))


@pytest.fixture(autouse=True)
def reset_sympl_backend():
    """Save and restore sympl backend, constants, and climt globals after each test.

    Prevents leaks of:
    - sympl backend state (e.g. UnytBackend set in one test
      breaking sympl.set_constant in a later test that runs with a
      backend whose get_container_type() returns None).
    - climt's atmospheric-profile snapshot stack, condensible,
      composition, and orbit state, and configurable radiation band
      counts (set by Cork* schemes at init, which otherwise cause
      shape mismatches in later RRTMG tests).
    """
    saved_backend = sympl.get_backend()
    yield
    sympl.set_backend(saved_backend)
    sympl.reset_constants()
    # Re-set climt's custom constants that reset_constants() clears
    from climt._core.constants import register_climt_constants
    register_climt_constants()   # reset_constants() also points the condensible back at water

    # Reset climt-side global state that survives sympl.reset_constants().
    from climt._core import initialization as _init
    _init._num_longwave_bands = None
    _init._num_shortwave_bands = None
    from climt._core import atmospheric_properties as _ap
    _ap._snapshot_stack.clear()
    _ap._active_profile["name"] = None
    _ap._active_profile["path"] = None
    _ap._condensible_stack.clear()
    _ap._active_condensible.update(species="water", svp_formula=0)
    _ap._composition_stack.clear()
    _ap._active_composition.clear()
    _ap._orbit_stack.clear()
    _ap._active_orbit.update(defined=True, synchronous=False)


@pytest.fixture
def empty_tracer_registry():
    """Start and leave with no registered tracers: they are global to the session."""
    from sympl._core.tracers import reset_packers, reset_tracers

    sympl.set_backend(DataArrayBackend())   # reset_sympl_backend restores the backend
    reset_tracers()
    reset_packers()
    yield
    reset_tracers()
    reset_packers()
