"""How the report compares two flows (casewright/report/flow.py)."""

import importlib
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from casewright.report.flow import (FlowError, Series, by_month, by_year,
                                    marks, measures, millimetres, pair,
                                    percent, years)

HOUR, DAY = timedelta(hours=1), timedelta(days=1)
START = datetime(2016, 10, 1)


def series(values, start=START, step=HOUR, name="outlet"):
    index = pd.date_range(start, periods=len(values), freq=step)
    return Series(pd.DataFrame({name: np.asarray(values, float)}, index),
                  step)


def compared(new, other, begin=START, end=None):
    if end is None:
        end = new.values.index[-1] + new.step
    return pair(new, other, "outlet", "outlet", begin, end)


def test_measures_of_a_series_that_is_a_tenth_higher():
    flow = 1 + np.random.default_rng(1).random(365 * 24)
    found = compared(series(1.1 * flow), series(flow))
    assert found.shared == found.asked == 365 * 24
    said = measures(found)
    assert {said[key] for key in ("volume", "winter", "low", "high")} == {10}
    days = flow.reshape(-1, 24).sum(axis=1)
    assert said["nse"] == round(
        1 - (0.01 * days ** 2).sum() / ((days - days.mean()) ** 2).sum(), 4)
    assert set(by_month(found).values()) == {10}
    assert by_month(found).keys() == {
        f"{month:%Y-%m}" for month in pd.date_range(START, periods=12,
                                                    freq="MS")}


@pytest.mark.parametrize("month, days, of_winter", [
    (10, 31, 0), (11, 30, 30), (12, 31, 31), (1, 31, 31), (2, 28, 28),
    (3, 31, 31), (4, 30, 0)])
def test_winter_is_november_to_march(month, days, of_winter):
    index = pd.date_range("2016-10-01", "2017-09-30 23:00", freq="h")
    more = np.where(index.month == month, 1.5, 1)
    said = measures(compared(series(more), series(np.ones(len(index)))))
    assert said["winter"] == round(100 * 0.5 * of_winter / 151, 2)
    assert said["volume"] == round(100 * 0.5 * days / 365, 2)


def test_low_and_high_flow_look_at_the_ends():
    flow = np.ones(100 * 24)
    more = flow.copy()
    more[:24 * 8] = 0.5             # eight days of low flow
    said = measures(compared(series(more), series(flow)))
    assert said["low"] == -50 and said["volume"] == -4
    flow = np.arange(1.0, 2401)     # an hour more than the one before
    more = flow.copy()
    more[-24:] *= 2                 # the highest 1% of the steps
    said = measures(compared(series(more), series(flow)))
    assert said["high"] == 100 and said["low"] == 0
    # each series has its own highest steps, wherever they are
    assert measures(compared(series(flow[::-1]), series(flow)))["high"] == 0


def test_a_day_that_is_there_in_part_counts_for_no_day():
    begin = START + 5 * HOUR
    other = np.ones(19 + 10 * 24)
    other[:19] = 2                  # on the first day, which has 19 hours
    said = measures(compared(series(np.ones(len(other)), begin),
                             series(other, begin), begin))
    assert said["low"] == 0 and said["nse"] is None     # all days the same
    assert said["volume"] == round(100 * (259 / 278 - 1), 2)


def test_measures_are_those_of_the_acceptance_runs(monkeypatch):
    """The same numbers as t12_soil.change(), which made the tables of T18.
    The script asks for files and folders that only its runs need."""
    for name in ("CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK",
                 "CHI_WORK"):
        monkeypatch.setenv(name, "/not/there")
    scripts = Path(__file__).resolve().parents[1] / "scripts"
    monkeypatch.syspath_prepend(scripts / "diagnostics" / "chiwawa_ef5")
    monkeypatch.syspath_prepend(scripts / "acceptance")
    t12_soil = importlib.import_module("t12_soil")
    random = np.random.default_rng(2)
    a, b = np.exp(random.normal(size=(2, 400 * 8)))
    new, other = (series(flow, datetime(1970, 10, 1), 3 * HOUR)
                  for flow in (a, b))
    theirs = t12_soil.change(new.values.outlet, other.values.outlet)
    ours = measures(compared(new, other, datetime(1970, 10, 1)))
    assert list(ours.values()) == [theirs[key] for key in (
        "all_pct", "nov_mar_pct", "low_flow_day_pct",
        "highest_1pct_steps_pct", "nse_daily")]


def test_the_first_days_are_left_out():
    flow = np.r_[np.full(120, 100.0), np.ones(240)]
    other = np.ones(360)
    found = compared(series(flow), series(other), START + 5 * DAY)
    assert (found.shared, found.asked) == (240, 240)
    assert measures(found)["volume"] == 0


def test_a_part_that_is_not_known_is_left_out_and_counted():
    flow, other = np.ones(240), np.full(240, 2.0)
    other[24:72] = np.nan
    found = compared(series(flow), series(other))
    assert (found.shared, found.asked) == (192, 240)
    assert measures(found)["volume"] == -50
    # the other flow begins later and ends earlier
    found = compared(series(flow), series(other[96:192], START + 4 * DAY))
    assert (found.shared, found.asked) == (96, 240)


def test_a_run_that_ended_early_is_compared_for_a_part():
    whole = START + timedelta(days=10)
    found = compared(series(np.ones(100)), series(np.ones(240)), end=whole)
    assert (found.shared, found.asked) == (100, 240)
    # in days, of which only those count that are whole
    days = series(np.full(10, 24.0), step=DAY)
    found = compared(series(np.ones(100)), days, end=whole)
    assert (found.shared, found.asked) == (4, 10)
    found = compared(series(np.ones(100)), days, START + HOUR, whole)
    assert (found.shared, found.asked) == (3, 9)
    # ten days from one o'clock on have nine whole days
    own = series(np.ones(240), START + HOUR)
    found = compared(own, days, START + HOUR, whole + HOUR)
    assert (found.shared, found.asked) == (9, 9)


def test_the_longer_step_is_the_one_that_is_compared():
    hours = np.arange(240.0)
    days = hours.reshape(-1, 24).sum(axis=1)
    found = compared(series(hours), series(days, step=DAY))
    assert found.step == DAY and found.shared == found.asked == 10
    assert measures(found)["volume"] == 0
    assert measures(found)["nse"] == 1
    # the other way round too
    assert measures(compared(series(days, step=DAY), series(hours)))[
        "nse"] == 1


def test_a_day_that_is_not_known_as_a_whole_is_left_out():
    hours = np.ones(240)
    hours[30] = np.nan
    found = compared(series(hours), series(np.full(10, 24.0), step=DAY))
    assert found.shared == 9
    # and one that a series does not reach the end of
    found = compared(series(np.ones(230)), series(np.full(10, 24.0),
                                                  step=DAY))
    assert found.shared == 9


def test_steps_that_do_not_fit_into_each_other_are_refused():
    for own, other in (3, 4), (1, 5):       # 5 h do not divide a day
        with pytest.raises(FlowError, match="do not add up"):
            compared(series(np.ones(48), step=own * HOUR),
                     series(np.ones(9), step=other * HOUR))


def test_a_time_that_is_there_twice_counts_once():
    other = series(np.ones(48))
    doubled = Series(pd.concat([other.values, other.values.iloc[-1:]]), HOUR)
    assert compared(series(np.ones(48)), doubled).shared == 48


def test_nothing_is_divided_by_zero():
    assert percent(1, 0) is None
    said = measures(compared(series(np.ones(240)), series(np.zeros(240))))
    assert said == {"volume": None, "winter": None, "low": None,
                    "high": None, "nse": None}


def test_the_flows_behind_low_and_high():
    """In m3/s, for a reader who does not think in quantiles."""
    days = np.repeat(np.arange(1.0, 101.0), 24)         # m3/s of each day
    (low, there), high = marks(compared(series(3600 * days),
                                        series(1800 * days)))
    assert low == pytest.approx(np.quantile(np.arange(1, 101), 0.05))
    assert there == pytest.approx(low / 2)
    assert high == pytest.approx((np.quantile(days, 0.99),
                                  np.quantile(days, 0.99) / 2))
    (low, there), high = marks(compared(series(3600 * np.ones(20)),
                                        series(np.ones(20))))
    assert np.isnan([low, there]).all() and high[0] == 1    # no whole day


def test_years_begin_where_the_run_does():
    index = pd.date_range("2016-01-01", "2018-12-31 23:00", freq="h")
    names = [name for name, _ in years(index[120:], index[0])]
    assert names == ["2016", "2017", "2018"]
    index = pd.date_range("1970-10-01", "1972-01-31", freq="3h")
    found = years(index, index[0])
    assert [name for name, _ in found] == ["Oct 1970 to Sep 1971",
                                           "Oct 1971 to Sep 1972"]
    assert [int(inside.sum()) for _, inside in found] == [
        365 * 8, len(index) - 365 * 8]
    # the days that are left out belong to the first year
    assert int(years(index[40:], index[0])[0][1].sum()) == 360 * 8


def test_a_year_is_compared_by_itself():
    index = pd.date_range("2016-01-01", "2017-12-31 23:00", freq="h")
    flow = np.where(index.year == 2016, 1.1, 0.8)
    found = compared(series(flow, index[0]), series(np.ones(len(index)),
                                                    index[0]), index[0])
    assert by_year(found, index[0]) == {"2016": 10, "2017": -20}


def test_a_depth_is_the_volume_over_the_area():
    assert millimetres(3390.0, 3.39e6) == 1
