"""How one series of flow differs from another.

A series is the water of every step at some places, m3, by the time where the
step begins. The measures are those of the acceptance runs of this package
(scripts/acceptance/t18_end_to_end.py), so that a report says of a case what
they say of it:

- the volume of all steps, of each year and month, and of November to March,
  in % of the other series. A year has twelve months from that on in which
  the run starts;
- low flow: the volume of a day that 5% of the days stay below, in %;
- high flow: the volume of the highest 1% of the steps of each series, in %;
- daily NSE: the efficiency of Nash and Sutcliffe of the volumes of the days,
  1 where they are the same and below 0 where the mean of the other series
  would do better.
"""

from dataclasses import dataclass
from datetime import timedelta

import numpy as np
import pandas as pd

WINTER = (11, 12, 1, 2, 3)          # months, November to March
LOW, HIGH = 0.05, 0.99              # quantiles, of days and of steps
DAY = timedelta(days=1)


class FlowError(Exception):
    """Two series that cannot be compared; the message says why."""


@dataclass(frozen=True)
class Series:
    """The flow at some places."""

    values: pd.DataFrame        # m3 in each step, a column for each place;
    #                             NaN where it is not known
    step: timedelta

    def coarser(self, step):
        """The same in longer steps of the length ``step``, which begin at
        midnight. A step that is not known as a whole is NaN."""
        each, rest = divmod(step, self.step)
        if each == 1 and not rest:
            return self
        if rest or DAY % step:
            raise FlowError(f"steps of {self.step} do not add up to steps of "
                            f"{step} from midnight on")
        groups = self.values.groupby(self.values.index.floor(step))
        known = groups.count() == each
        return Series(groups.sum().where(known), step)


@dataclass(frozen=True)
class Pair:
    """Two series on the same steps, with those in which both are known."""

    new: pd.Series
    other: pd.Series
    asked: int                  # steps that the run has when it is whole
    step: timedelta

    @property
    def shared(self):
        """How many steps both have."""
        return len(self.new)


def pair(new, other, place, theirs, begin, end):
    """The series ``new`` at ``place`` beside ``other`` at ``theirs``, from
    the time ``begin`` to ``end``, in the longer of their steps. ``new`` may
    end before ``end``: a run that did not come to its end."""
    step = max(new.step, other.step)
    a, b = (series.coarser(step).values[name] for series, name in (
        (new, place), (other, theirs)))
    first = begin if step == new.step else pd.Timestamp(begin).ceil(step)
    a = a[a.index >= first]
    b = b[~b.index.duplicated()].reindex(a.index)
    both = a.notna() & b.notna()
    return Pair(a[both], b[both], max(0, (end - first) // step), step)


def percent(new, other):
    """How much more ``new`` is, % of ``other``; None where that is 0."""
    return None if other == 0 else round(100 * (float(new) / float(other)
                                                - 1), 2)


def measures(found):
    """The measures of a Pair over its whole time, by name."""
    new, other = found.new, found.other
    days = [_days(series, found.step) for series in (new, other)]
    spread = ((days[1] - days[1].mean()) ** 2).sum()
    return {
        "volume": percent(new.sum(), other.sum()),
        "winter": percent(*(series[series.index.month.isin(WINTER)].sum()
                            for series in (new, other))),
        "low": percent(*(day.quantile(LOW) for day in days)),
        "high": percent(*(series[series >= series.quantile(HIGH)].sum()
                          for series in (new, other))),
        "nse": None if spread == 0 else round(float(
            1 - ((days[0] - days[1]) ** 2).sum() / spread), 4)}


def marks(found):
    """What lies behind the measures low and high of a Pair, m3/s of each of
    the two series: the flow of the day that 5% of the days stay below, NaN
    without a whole day, and the one from which on a step is one of the
    highest 1%."""
    both = found.new, found.other
    return (tuple(float(_days(series, found.step).quantile(LOW))
                  / DAY.total_seconds() for series in both),
            tuple(float(series.quantile(HIGH)) / found.step.total_seconds()
                  for series in both))


def _days(series, step):
    """The volume of every day that has all of its steps."""
    groups = series.groupby(series.index.floor("D"))
    return groups.sum()[groups.count() == DAY // step]


def years(index, start):
    """The years of a run that starts at ``start``, as (name, whether each of
    the times in ``index`` lies in it). A year begins on the day and the hour
    of the start."""
    found, first = [], pd.Timestamp(start)
    while first <= index[-1]:
        last = first + pd.DateOffset(years=1)
        inside = (index >= first) & (index < last)
        if inside.any():
            found.append((_name(first, last - pd.Timedelta(seconds=1)),
                          inside))
        first = last
    return found


def _name(first, last):
    if first.year == last.year:
        return str(first.year)
    return f"{first:%b %Y} to {last:%b %Y}"


def by_year(found, start):
    """{name of a year: how the volume differs in it, %}."""
    return {name: percent(found.new[inside].sum(), found.other[inside].sum())
            for name, inside in years(found.new.index, start)}


def by_month(found):
    """{month, as 2016-10: how the volume differs in it, %}."""
    months = found.new.index.strftime("%Y-%m")
    return {month: percent(found.new[months == month].sum(),
                           found.other[months == month].sum())
            for month in dict.fromkeys(months)}


def millimeters(volume, area):
    """m3 as mm over ``area``, m2."""
    return float(np.asarray(volume, float) / area * 1000)
