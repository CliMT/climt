"""Output schedules and the planner that cuts a run into stretches.

Times are standard-library ``datetime`` (proleptic Gregorian) or elapsed
``timedelta``. cftime calendars are refused.  This module imports only the
standard library, so it is safe to import without zarr or pyarrow.
"""
from datetime import datetime, timedelta


def _check_time(*times):
    for t in times:
        if not isinstance(t, (datetime, timedelta)):
            raise TypeError(
                "output times must be datetime.datetime or datetime.timedelta, "
                f"got {type(t).__name__} (cftime calendars are not supported)")
    kinds = {isinstance(t, timedelta) for t in times}
    if len(kinds) > 1:
        raise TypeError(
            "output times mixes datetime and timedelta: give every time as a "
            "datetime.datetime (calendar run) or every time as a datetime.timedelta "
            "(elapsed run), got " + ", ".join(type(t).__name__ for t in times))


def _fmt_seconds(seconds):
    for unit, size in (("d", 86400), ("h", 3600), ("min", 60), ("s", 1)):
        if seconds % size == 0:
            return f"{int(seconds // size)}{unit}"
    return f"{seconds:g}s"


class Every:
    """A fixed period: ``Every(hours=6)`` emits every six hours from 00:00 of the epoch's date."""

    def __init__(self, *, seconds=0, minutes=0, hours=0, days=0):
        self.period = timedelta(seconds=seconds, minutes=minutes, hours=hours, days=days)
        if self.period <= timedelta(0):
            raise ValueError("Every needs a positive period")

    @property
    def label(self):
        return _fmt_seconds(self.period.total_seconds())

    def __repr__(self):
        return f"Every({self.label})"

    def step_multiple(self, timestep):
        n, rem = divmod(self.period, timestep)
        if rem != timedelta(0):
            raise ValueError(
                f"{self!r} ({self.period.total_seconds() / 60:g} min) is not a whole "
                f"multiple of the time step dt = {timestep.total_seconds() / 60:g} min")
        return n

    @staticmethod
    def _anchor(epoch):
        if isinstance(epoch, datetime):
            return datetime.combine(epoch.date(), datetime.min.time())
        return timedelta(0)

    def _emit_times(self, epoch, start, end):
        anchor = self._anchor(epoch)
        k = (start - anchor) // self.period + 1
        out = []
        t = anchor + k * self.period
        while t <= end:
            out.append(t)
            k += 1
            t = anchor + k * self.period
        return out

    def _bounds(self, epoch, emit_time):
        return emit_time - self.period, emit_time


class Monthly:
    """Calendar months: emits at 00:00 on the 1st of each month.  The epoch does
    not shift the calendar, so a run started mid-month has a partial first period."""

    label = "monthly"

    def __repr__(self):
        return "Monthly()"

    def step_multiple(self, timestep):
        return None

    @staticmethod
    def _first_of(year, month_index):
        return datetime(year + month_index // 12, month_index % 12 + 1, 1)

    def _check(self, *times):
        for t in times:
            if not isinstance(t, datetime):
                raise TypeError("Monthly needs datetime times, not elapsed time (timedelta)")

    def _emit_times(self, epoch, start, end):
        self._check(epoch, start, end)
        k = start.month - 1
        out = []
        while True:
            t = self._first_of(start.year, k)
            if t > end:
                break
            if t > start:
                out.append(t)
            k += 1
        return out

    def _bounds(self, epoch, emit_time):
        self._check(epoch, emit_time)
        return self._first_of(emit_time.year, emit_time.month - 2), emit_time


def emit_times(schedule, epoch, start, end):
    """Emit times in ``(start, end]``, on the calendar: ``Every`` counts from 00:00 of
    the epoch's date (``timedelta(0)`` for elapsed runs), ``Monthly`` is the 1st."""
    _check_time(epoch, start, end)
    return schedule._emit_times(epoch, start, end)


def period_bounds(schedule, epoch, emit_time):
    """The ``(start, end)`` of the period that ends at ``emit_time``: one period
    back for ``Every``, the previous 1st of the month for ``Monthly``."""
    _check_time(epoch, emit_time)
    return schedule._bounds(epoch, emit_time)


def plan_cuts(epoch, start, n_steps, timestep, emit_schedules, checkpoint_schedule,
              max_stretch):
    """Cut ``n_steps`` steps into stretches.

    Each stretch ends at the earliest of the next emit time (any schedule), the
    next checkpoint time, ``max_stretch`` after its start, or the run end.
    Returns ``(n_steps, end_time, names emitting at end_time, is_checkpoint)``.
    """
    end = start + n_steps * timestep
    max_steps = max(1, max_stretch // timestep)

    def steps_of(schedule):
        out = []
        for t in emit_times(schedule, epoch, start, end):
            k, rem = divmod(t - start, timestep)
            if rem != timedelta(0):
                raise ValueError(f"{schedule!r} emits at {t}, which is not on a time step "
                                 f"of dt = {timestep}")
            out.append(k)
        return out

    emits = {name: set(steps_of(s)) for name, s in emit_schedules.items()}
    checks = set(steps_of(checkpoint_schedule)) if checkpoint_schedule is not None else set()
    marks = sorted(set().union(*emits.values(), checks) | {n_steps})

    cuts, done = [], 0
    for mark in marks:
        while done < mark:
            stop = min(mark, done + max_steps)
            names = tuple(n for n, ks in emits.items() if stop in ks)
            cuts.append((stop - done, start + stop * timestep, names, stop in checks))
            done = stop
    return cuts
