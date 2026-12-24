import subprocess
import sys
from datetime import datetime, timedelta

import pytest

from climt.io.schedule import Every, Monthly, emit_times, period_bounds, plan_cuts


def test_every_must_divide_timestep():
    assert Every(hours=6).step_multiple(timedelta(minutes=10)) == 36
    with pytest.raises(ValueError, match="7 min"):
        Every(minutes=7).step_multiple(timedelta(minutes=10))


def test_labels():
    assert Every(days=1).label == "1d"
    assert Every(hours=6).label == "6h"
    assert Every(minutes=10).label == "10min"
    assert Every(seconds=30).label == "30s"
    assert Every(hours=36).label == "36h"
    assert Monthly().label == "monthly"


def test_monthly_emit_times_follow_the_calendar():
    t = emit_times(Monthly(), datetime(2000, 1, 1), datetime(2000, 1, 15), datetime(2000, 4, 1))
    assert t == [datetime(2000, 2, 1), datetime(2000, 3, 1), datetime(2000, 4, 1)]


def test_cuts_cover_n_steps_and_respect_max_stretch():
    cuts = plan_cuts(datetime(2000, 1, 1), datetime(2000, 1, 30, 12), 6 * 24 * 3,
                     timedelta(minutes=10), {"monthly": Monthly(), "daily": Every(days=1)},
                     None, timedelta(days=1))
    assert sum(c[0] for c in cuts) == 6 * 24 * 3
    assert all(c[0] <= 144 for c in cuts)
    assert [c[1] for c in cuts if "monthly" in c[2]] == [datetime(2000, 2, 1)]


def test_cuts_checkpoint_flag():
    cuts = plan_cuts(datetime(2000, 1, 1), datetime(2000, 1, 1), 6 * 24 * 2,
                     timedelta(minutes=10), {}, Every(days=1), timedelta(days=5))
    assert [(c[0], c[3]) for c in cuts] == [(144, True), (144, True)]


def test_calendar_alignment_not_epoch_time_of_day():
    t = emit_times(Every(days=1), datetime(2000, 1, 1, 3), datetime(2000, 1, 1, 3), datetime(2000, 1, 3))
    assert t == [datetime(2000, 1, 2), datetime(2000, 1, 3)]
    t = emit_times(Monthly(), datetime(2000, 1, 15, 3), datetime(2000, 1, 15, 3), datetime(2000, 2, 1))
    assert t == [datetime(2000, 2, 1)]
    assert period_bounds(Monthly(), datetime(2000, 1, 15), datetime(2000, 2, 1)) == \
        (datetime(2000, 1, 1), datetime(2000, 2, 1))
    assert period_bounds(Monthly(), datetime(2000, 1, 1), datetime(2000, 1, 1)) == \
        (datetime(1999, 12, 1), datetime(2000, 1, 1))


def test_cuts_with_03h_start():
    cuts = plan_cuts(datetime(2000, 1, 1, 3), datetime(2000, 1, 1, 3), 6 * 24,
                     timedelta(minutes=10), {"daily": Every(days=1)}, None, timedelta(days=5))
    assert [(c[0], c[1], c[2]) for c in cuts] == [
        (126, datetime(2000, 1, 2), ("daily",)), (18, datetime(2000, 1, 2, 3), ())]


def test_period_bounds():
    assert period_bounds(Monthly(), datetime(2000, 1, 1), datetime(2000, 3, 1)) == \
        (datetime(2000, 2, 1), datetime(2000, 3, 1))
    assert period_bounds(Every(hours=6), datetime(2000, 1, 1), datetime(2000, 1, 1, 12)) == \
        (datetime(2000, 1, 1, 6), datetime(2000, 1, 1, 12))


def test_monthly_refused_for_elapsed_time():
    with pytest.raises(TypeError, match="Monthly"):
        emit_times(Monthly(), timedelta(0), timedelta(0), timedelta(days=60))


def test_every_elapsed_time():
    t = emit_times(Every(days=1), timedelta(0), timedelta(hours=12), timedelta(days=3))
    assert t == [timedelta(days=1), timedelta(days=2), timedelta(days=3)]


def test_cftime_refused():
    cftime = pytest.importorskip("cftime")
    with pytest.raises(TypeError):
        emit_times(Every(days=1), cftime.DatetimeNoLeap(2000, 1, 1),
                   cftime.DatetimeNoLeap(2000, 1, 1), cftime.DatetimeNoLeap(2000, 1, 3))


def test_import_climt_does_not_import_io():
    # pandas itself imports pyarrow when it is installed, so compare with pandas alone
    code = ("import sys, pandas; had = 'pyarrow' in sys.modules; import climt; "
            "assert 'climt.io' not in sys.modules and 'zarr' not in sys.modules; "
            "assert ('pyarrow' in sys.modules) == had")
    subprocess.run([sys.executable, "-c", code], check=True)


def test_climt_io_exports_only_user_facing_names():
    import climt.io
    public = {"Every", "Monthly", "Analysis", "DeviceAnalysis", "Snapshot", "TimeMean",
              "TimeMin", "TimeMax", "Derived", "PressureLevels", "GlobalMean", "ZonalMean",
              "HostAnalysis", "OutputPlan", "Checkpoint", "RunInterrupted", "PlanMonitor",
              "RunStore", "open_run", "ArraySpec", "latest_checkpoint", "Mean"}
    assert set(climt.io.__all__) == public
    assert set(dir(climt.io)) == public
    from climt._core.compile import ArraySpec
    assert climt.io.ArraySpec is ArraySpec
    for name in ("HostWorker", "check_unique_names", "plan_cuts", "Stretch", "emit_times",
                 "period_bounds"):
        with pytest.raises(AttributeError):
            getattr(climt.io, name)
