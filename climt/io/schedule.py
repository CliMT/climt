"""Output schedules and the planner that cuts a run into stretches.

Times are standard-library ``datetime`` (proleptic Gregorian) or elapsed
``timedelta``. cftime calendars are refused.  This module imports only the
standard library, so it is safe to import without zarr or pyarrow.
"""
import calendar
from datetime import datetime, timedelta


def _check_time(*times):
    for t in times:
        if not isinstance(t, (datetime, timedelta)):
            raise TypeError(
                "output times must be datetime.datetime or datetime.timedelta, "
                f"got {type(t).__name__} (cftime calendars are not supported)")


def _fmt_seconds(seconds):
    for unit, size in (("d", 86400), ("h", 3600), ("min", 60), ("s", 1)):
        if seconds % size == 0:
            return f"{int(seconds // size)}{unit}"
    return f"{seconds:g}s"


class Every:
    """A fixed period: ``Every(hours=6)`` emits every six hours from the epoch."""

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

    def _emit_times(self, epoch, start, end):
        k = (start - epoch) // self.period + 1
        out = []
        t = epoch + k * self.period
        while t <= end:
            out.append(t)
            k += 1
            t = epoch + k * self.period
        return out

    def _bounds(self, epoch, emit_time):
        return emit_time - self.period, emit_time


class Monthly:
    """Calendar months: emits on the epoch's day and time of each month."""

    label = "monthly"

    def __repr__(self):
        return "Monthly()"

    def step_multiple(self, timestep):
        return None

    @staticmethod
    def _add_months(epoch, k):
        m = epoch.month - 1 + k
        year, month = epoch.year + m // 12, m % 12 + 1
        day = min(epoch.day, calendar.monthrange(year, month)[1])
        return epoch.replace(year=year, month=month, day=day)

    def _check(self, *times):
        for t in times:
            if not isinstance(t, datetime):
                raise TypeError("Monthly needs datetime times, not elapsed time (timedelta)")

    def _emit_times(self, epoch, start, end):
        self._check(epoch, start, end)
        k = (start.year - epoch.year) * 12 + start.month - epoch.month - 1
        out = []
        while True:
            t = self._add_months(epoch, k)
            if t > end:
                break
            if t > start:
                out.append(t)
            k += 1
        return out

    def _bounds(self, epoch, emit_time):
        self._check(epoch, emit_time)
        k = (emit_time.year - epoch.year) * 12 + emit_time.month - epoch.month
        return self._add_months(epoch, k - 1), emit_time


def emit_times(schedule, epoch, start, end):
    """Emit times in ``(start, end]``, counted from ``epoch``."""
    _check_time(epoch, start, end)
    return schedule._emit_times(epoch, start, end)


def period_bounds(schedule, epoch, emit_time):
    """The ``(start, end)`` of the period that ends at ``emit_time``."""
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
