"""Mid-month (Taylor, Williamson & Zwiers 2000) SST time interpolation.

Monthly-mean SSTs are treated as the average, over each month, of a
piecewise-linear profile through mid-month boundary values. With mid-months
placed at the center of each (equal-length) month, month ``m`` runs from the
midpoint of ``(mm[m-1], mm[m])`` to the midpoint of ``(mm[m], mm[m+1])``.
Averaging that two-segment linear curve over the month gives the cyclic
tridiagonal relation

    mean_m = (1/8)*mm[(m-1) % n] + (3/4)*mm[m] + (1/8)*mm[(m+1) % n]

We solve this cyclic tridiagonal system for the mid-month values ``mm`` whose
linear reconstruction reproduces the input monthly means exactly. The
resulting matrix is strictly diagonally dominant (3/4 > 1/8 + 1/8) and hence
non-singular, unlike a naive bidiagonal averaging discretization
(``mean_m = 0.5*(mm[m] + mm[m+1])``), which is a singular circulant matrix
for n=12 (it has a zero eigenvalue at the alternating mode) and cannot be
solved directly.

By default this assumes equal-length months (idealized calendar), while
`interp_time` below uses the true calendar day-of-year for interpolation, a
minor, accepted inconsistency (AMIP-grade simplification) that DataOcean keeps.
Passing ``month_lengths`` (e.g. ``_DAYS``) solves the same relation with the
calendar's month lengths, so the reconstruction `interp_time` evaluates keeps
each month's mean exactly in a 365-day year. Month m then spans
``[s_m, e_m]`` of length ``L_m``; the curve at its start is
``(1 - a) mm[m-1] + a mm[m]`` with ``a = L[m-1] / (L[m-1] + L[m])``, at its
end ``(1 - b) mm[m] + b mm[m+1]`` with ``b = L[m] / (L[m] + L[m+1])``, and
averaging the two half-month trapezoids gives

    mean_m = (1/4) [ (1 - a) mm[m-1] + (3 + a - b) mm[m] + b mm[m+1] ],

which is the equal-month relation when a = b = 1/2. The diagonal still
dominates, since (3 + a - b) - (1 - a) - b = 2 (1 + a - b) > 0.
"""
import numpy as np

_DAYS = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], float)
_MID = np.cumsum(_DAYS) - _DAYS + _DAYS / 2.0   # day-of-year of each mid-month


def mid_month_values(monthly_means, month_lengths=None):
    """Solve for mid-month values from monthly means.

    Parameters
    ----------
    monthly_means : array_like
        Array of shape ``(n, ...)`` giving the monthly mean values (n is
        typically 12, but the solve is general for any n).
    month_lengths : array_like, optional
        Length of each of the n months (any unit). None (default) treats the
        months as equal, as DataOcean does.

    Returns
    -------
    np.ndarray
        Array of shape ``(n, ...)`` of mid-month values whose piecewise-linear
        reconstruction reproduces ``monthly_means`` (see module docstring for
        the cyclic tridiagonal system that is solved).
    """
    means = np.asarray(monthly_means, dtype=float)
    n = means.shape[0]
    lead = means.shape[1:]
    flat = means.reshape(n, -1)

    # Cyclic tridiagonal: (1/8) on (m-1)%n, (3/4) on m, (1/8) on (m+1)%n.
    A = np.zeros((n, n))
    if month_lengths is None:
        for m in range(n):
            A[m, (m - 1) % n] += 0.125
            A[m, m] += 0.75
            A[m, (m + 1) % n] += 0.125
    else:
        length = np.asarray(month_lengths, dtype=float)
        if length.shape != (n,) or not np.all(length > 0):
            raise ValueError("month_lengths must be {} positive numbers, got {!r}".format(
                n, month_lengths))
        for m in range(n):
            before, after = length[(m - 1) % n], length[(m + 1) % n]
            a = before / (before + length[m])
            b = length[m] / (length[m] + after)
            A[m, (m - 1) % n] += 0.25 * (1.0 - a)
            A[m, m] += 0.25 * (3.0 + a - b)
            A[m, (m + 1) % n] += 0.25 * b

    x = np.linalg.solve(A, flat)
    return x.reshape((n,) + lead)


def _day_of_year(dt):
    return (dt - type(dt)(dt.year, 1, 1)).days + \
        (dt.hour * 3600 + dt.minute * 60 + dt.second) / 86400.0


def interp_weights(day_of_year, xp=np):
    """``(m0, m1, fraction)``: the SST at ``day_of_year`` (from 0) is
    ``(1 - fraction) * mid_month[m0] + fraction * mid_month[m1]``."""
    mids = xp.asarray(_MID)
    inner = (day_of_year > mids[0]) & (day_of_year < mids[11])
    # bracketing mid-month indices, on a cyclic 365-day year
    upper = xp.clip(xp.searchsorted(mids, day_of_year), 1, 11)
    lower = upper - 1
    between = (day_of_year - mids[lower]) / (mids[upper] - mids[lower])
    since_december = xp.where(day_of_year <= mids[0], day_of_year + (365.0 - mids[11]),
                              day_of_year - mids[11])
    wrapped = since_december / (mids[0] + (365.0 - mids[11]))
    return (xp.where(inner, lower, 11), xp.where(inner, upper, 0),
            xp.where(inner, between, wrapped))


def interp_time(mid_month, model_time):
    m0, m1, frac = interp_weights(_day_of_year(model_time))
    return (1 - frac) * mid_month[m0] + frac * mid_month[m1]
