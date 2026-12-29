"""The flows that a report compares, from their files to the measures: their
clocks, their steps and their places (casewright/report/look.py)."""

from dataclasses import replace
from datetime import datetime, timedelta
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from report_case import HOUR, set_report, streamflow
from test_routing import configuration

from casewright.cli import main
from casewright.config import OtherFlow, Point
from casewright.report import look as looking
from casewright.report.flow import FlowError, Series
from casewright.report.runs import Run

WEST = timedelta(hours=-5)


def table(folder, *lines, **more):
    """A flow whose file has these lines, m3/s."""
    path = folder / "flow.csv"
    path.write_text("\n".join(["time,flow", *lines]) + "\n")
    return OtherFlow(**{"name": "it", "kind": "gauge", "form": "table",
                        "path": path, "clock": WEST,
                        "points": (Point(None, "flow"),), **more})


# -------------------------------- a file -------------------------------
def test_a_table_has_the_flow_of_a_second(tmp_path):
    """The volume is that of its own step, which begins where the last one
    ends if the time is that of the end."""
    lines = ["2016-10-01T03:00,1", "2016-10-01T06:00,2",
             "2016-10-01T12:00,4"]
    read = looking.read_flow(table(tmp_path, *lines, stamp="end"))
    assert read.step == timedelta(hours=3)
    assert read.values.index.equals(pd.date_range(
        "2016-10-01", periods=4, freq="3h"))
    assert read.values.flow.fillna(-1).tolist() == [10800, 21600, -1, 43200]
    read = looking.read_flow(table(tmp_path, *lines))
    assert read.values.index[0] == pd.Timestamp("2016-10-01T03:00")


def test_the_flow_of_dhsvm_is_a_volume(tmp_path):
    path = tmp_path / "Streamflow.Only"
    streamflow(path, {"1": [7, 8, 9]}, datetime(2016, 10, 1), 3 * HOUR)
    read = looking.read_flow(table(tmp_path, form="dhsvm", path=path,
                                   points=(Point(None, "1"),)))
    assert read.step == 3 * HOUR
    assert read.values["1"].fillna(-1).tolist() == [-1, 8, 9]


def test_lines_in_another_order(tmp_path):
    read = looking.read_flow(table(
        tmp_path, "2016-10-01T01:00,2", "2016-10-01T02:00,3",
        "2016-10-01T00:00,1"))
    assert (read.values.flow / 3600).tolist() == [1, 2, 3]


@pytest.mark.parametrize("lines, said", [
    (["2016-10-01T00:00,1"], "flow.csv has fewer than two times"),
    ([], "flow.csv has fewer than two times"),
    (["2016-10-01T00:00,1", "2016-10-01T01:00,1", "2016-10-01T02:30,1"],
     "the times in flow.csv are not whole steps of 0 days 01:00:00 apart"),
    # which of the two is it?
    (["2016-11-06T00:00,1", "2016-11-06T01:00,2", "2016-11-06T01:00,3"],
     "flow.csv has 2016-11-06 01:00 twice, as a clock with summer time has"),
    (["2016-10-01T00:00Z,1", "2016-10-01T01:00Z,1"],
     "a time has a time zone, and utc_offset_hours says the clock"),
    (["2016-10-01T00:00,1", "2016-10-01T01:00,ice"],
     "is not a table with times such as"),
    (["10/1/2016 0:00,1", "10/1/2016 1:00,1"],
     "is not a table with times such as")])
def test_a_table_that_says_no_flow(tmp_path, lines, said):
    with pytest.raises(FlowError) as raised:
        looking.read_flow(table(tmp_path, *lines))
    assert said in str(raised.value)


# ------------------------------- a place -------------------------------
def test_the_names_of_an_outlet_and_of_a_reach():
    """DHSVM counts its outlets in the order of their reaches. EF5 has a
    name for the largest one."""
    case = SimpleNamespace(network=SimpleNamespace(
        reaches=pd.DataFrame({"reach_id": [4, 1, 2, 3],
                              "downstream_id": [0, 3, 4, 0],
                              "drainage_area": [2e6, 1e6, 1e6, 9e6]}),
        outlets=pd.DataFrame({"reach_id": [3, 4],
                              "drainage_area": [9e6, 2e6]})))
    names = {reach: looking.names_of(case, reach)
             for reach in (None, 3, 4, 1)}
    assert names[None] == names[3] == {"dhsvm": "outlet_1", "ef5": "outlet"}
    assert names[4] == {"dhsvm": "outlet_2", "ef5": "reach_4"}
    assert names[1] == {"dhsvm": "reach_1", "ef5": "reach_1"}
    assert [looking._area(case, reach) for reach in (None, 4, 7)] == [
        9, 2, None]


def run(days, begin=datetime(2016, 10, 31, 19), clock=WEST):
    """A run of DHSVM with a flow that rises from step to step."""
    steps = pd.date_range(begin, periods=24 * days, freq=HOUR)
    return Run("DHSVM", begin, HOUR, len(steps), clock, flow=Series(
        pd.DataFrame({"here": np.arange(1.0, len(steps) + 1)}, steps), HOUR))


def placed(made, other, clock=WEST, days=0):
    return looking._place("the outlet", 1.0, Point(None, "there"), made,
                          "here", Series(other.rename(
                              columns={"here": "there"}), HOUR), "there",
                          clock, days)


def test_the_first_days_are_left_out():
    """They are those of the run, and nothing that is in them counts."""
    made = run(4)
    other = made.flow.values.copy()
    other.iloc[:24] *= 10
    found = placed(made, other, days=1)
    assert found.measures["volume"] == 0 and found.found.shared == 72
    assert found.found.asked == 72
    assert found.found.new.index[0] == pd.Timestamp("2016-11-01T19:00")
    assert placed(made, other).measures["volume"] < -20


def test_a_flow_on_another_clock():
    """The two are set side by side at the same moment, and the months are
    those of the other clock."""
    made = run(2)
    other = made.flow.values.copy()
    other.index = other.index - WEST            # on that of UTC
    found = placed(made, other, clock=timedelta(0))
    assert found.found.shared == 48
    assert found.measures["volume"] == 0 and found.measures["nse"] == 1
    assert found.months == {"2016-11": 0}
    assert placed(made, made.flow.values).months == {"2016-10": 0,
                                                     "2016-11": 0}


def test_the_limit_holds_for_every_volume():
    measured = {"volume": 1.0, "winter": -7.0, "low": 90.0, "high": 80.0}
    found = looking.Place("a", 1.0, None, 5.0, None, timedelta(days=730),
                          measured, {"2017": 3.0, "2018": -4.0},
                          {"2017-01": 60.0})
    assert found.volumes == {"all": 1.0, "2017": 3.0, "2018": -4.0,
                             "November to March": -7.0}
    # and for no part in which the other flow is 0 or there is none
    found = replace(found, measures={**measured, "winter": None}, years={})
    assert found.volumes == {"all": 1.0}


def test_the_largest_difference_at_any_place():
    def place(name, volume, winter):
        return looking.Place(name, 1.0, None, None, None, HOUR,
                             {"volume": volume, "winter": winter}, {}, {})
    made = looking.Compared("DHSVM", "it", "model", places=(
        place("the outlet", 1.0, -2.0), place("reach 7", None, None),
        place("reach 9", 1.5, -2.5)))
    volumes = [each.volumes for each in made.places]
    assert made.largest(lambda at: at.volumes) == (
        made.places[2], "November to March", -2.5)
    assert volumes[1] == {}
    assert replace(made, places=made.places[1:2]).largest(
        lambda at: at.volumes) is None


@pytest.mark.parametrize("days, left_out, said", [
    (10, 0, "10 of 10 days"), (10, 4, "6 of 10 days"),
    (365, 5, "360 of 365 days"), (2, 1, "1 of 2 days"),
    (1, 0, "24 of 24 h")])
def test_how_much_of_a_run_is_compared(days, left_out, said):
    """leave_out_days takes the first days away, and what the limit is held
    to is the rest."""
    made = run(days)
    found = placed(made, made.flow.values, days=left_out)
    assert found.said == said
    assert found.compared == timedelta(days=days - left_out)
    assert found.length == timedelta(days=days)


def test_a_day_that_is_not_whole_is_not_there():
    made = run(3)
    found = placed(made, made.flow.values.iloc[1:])
    assert found.compared == 71 * HOUR and found.said == "2.9 of 3 days"


# ------------------------------- the basin -----------------------------
@pytest.mark.parametrize("known, said", [
    (["#####", "#####", "#####", "#####"], None),
    (["#####", "#####", "#####"], "2 cells: 2 in the south"),
    (["#####", "###..", "###..", "#####"], "2 cells: 2 in the east"),
    (["....", "####", "####"], "4 cells: 2 in the north, 2 in the south"),
    # beside a corner of a cell
    ([".####", "#####", "#####", "#####"], "1 cell: 1 in the north"),
    (["###.#", "#####", "#####", "#####"], "1 cell: 1 in the north"),
    (["#####", "#####", "#####", ".####"], "1 cell: 1 in the south"),
    (["#####", "#####", "#####", "###.#"], "1 cell: 1 in the south"),
    (["#####", ".####", "#####", "#####"], "2 cells: 1 in the north, 1 in the "
     "west"),
    # one that has it on two sides
    (["##", "##", "##"], "2 cells: 1 in the south, 1 in the east")])
def test_the_cells_beside_which_the_map_ends(known, said):
    """Each counts once, with one side; the basin has at most 2 by 2
    cells."""
    there = np.array([list(line) for line in known]) == "#"
    basin = np.zeros(there.shape)
    basin[1:3, 1:3] = 1
    case = SimpleNamespace(fields={
        "elevation": SimpleNamespace(values=np.where(there, 5.0, np.nan)),
        "basin_mask": SimpleNamespace(values=basin)})
    assert looking.at_the_edge(case) == said


# --------------------------- what is not there -------------------------
def test_a_key_without_a_value_is_another_configuration():
    """`c:` with nothing behind it is not the same as no such line."""
    assert looking.differences("a: {b: 1, c: }", "a: {b: 1}") == ["a.c"]
    assert not looking.differences("a: {b: 1}\nreport: {d: 1}", "a: {b: 1}")


def test_a_flow_beside_a_case_without_a_model(tmp_path):
    table(tmp_path, "2016-10-01T00:00,1", "2016-10-01T01:00,1")
    path = configuration(tmp_path)
    set_report(path, {"flows": [{
        "name": "a gauge of /home/li/x", "kind": "gauge", "form": "table",
        "path": "flow.csv", "utc_offset_hours": 0, "stamp": "end",
        "points": [{"reach": "outlet", "column": "flow"}]}]})
    assert main(["build", str(path)]) == 0
    item, = looking.look(path).flows
    assert (item.name, item.model, item.places) == (
        "a gauge of \N{HORIZONTAL ELLIPSIS}/x", "", ())
    assert item.problem == "the case has no input of a model"
