"""What the report reads of the runs of a model
(casewright/report/runs.py)."""

import os
import shutil
from datetime import datetime, timedelta

import numpy as np
import pandas as pd
import pytest
from report_case import (AHEAD, BALANCE, HOUR, START, STEPS, WAVE, build,
                         run_dhsvm, run_ef5, square_metres, streamflow)
from test_ef5 import GOOD_LOG

from casewright.report import runs


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    return build(tmp_path_factory.mktemp("camp_branch"))[0]


@pytest.fixture
def folder(built, tmp_path):
    """A copy of the built case that a test may change."""
    return shutil.copytree(built, tmp_path / "out")


def of_dhsvm(folder, reaches=("outlet_1",)):
    return runs.dhsvm(folder / "dhsvm", reaches)


def of_ef5(folder, gauges=("outlet",)):
    return runs.ef5(folder / "ef5", gauges, AHEAD)


# --------------------------------- DHSVM -------------------------------
def test_a_model_that_has_not_run(folder):
    run = of_dhsvm(folder)
    assert (run.begin, run.step, run.steps, run.clock) == (
        START, HOUR, STEPS, AHEAD)
    assert run.end == START + timedelta(days=1)
    assert (run.done, run.finished, run.written, run.flow) == (
        0, False, None, None)
    assert run.newer == run.wrong == run.balance == []
    run = of_ef5(folder)
    assert (run.begin, run.step, run.steps, run.done, run.finished) == (
        START, HOUR, STEPS, 0, False)


def test_a_run_of_dhsvm(folder):
    run_dhsvm(folder / "dhsvm", {"reach_1": 2 * WAVE, "outlet_1": WAVE})
    run = of_dhsvm(folder, ("outlet_1", "reach_7"))
    assert run.finished and run.done == STEPS
    assert run.wrong == run.newer == []
    assert list(run.flow.values) == ["outlet_1"]
    assert run.flow.step == HOUR
    assert run.flow.values.index[0] == START
    assert np.isnan(run.flow.values.outlet_1.iloc[0])
    assert run.flow.values.outlet_1.to_numpy()[1:] == pytest.approx(
        WAVE[1:], rel=1e-4)
    assert run.of_balance("Precip/Inflow") == 4.5
    assert run.of_balance("Mass Error (mm)") == 0.001
    assert run.of_balance("Final Surface") == 0.008
    assert run.of_balance("nothing") is None
    assert len(run.balance) == 16


def test_what_is_left_without_the_rounding(folder):
    """The two sums of the water are off by as much as each other here
    (tests/report_case.py), so nothing of the mass error is their rounding."""
    run_dhsvm(folder / "dhsvm", error=-0.75)
    run = of_dhsvm(folder)
    assert run.rounding.cells == 4276 and not run.rounding.unknown
    assert run.rounding.start == pytest.approx(0.0244, abs=1e-4)
    assert run.left == pytest.approx(-0.75, abs=1e-5)
    assert runs.lost(run)
    # 0.75 mm of 750 are what may be
    run.balance = [("Precip/Inflow", 751.0), *run.balance[-1:]]
    assert not runs.lost(run) and runs.lost(run) is not None


def test_a_rounding_that_nobody_knows(folder):
    """Then the run is there all the same, and what its mass error says is
    left open."""
    run_dhsvm(folder / "dhsvm")
    path, = (folder / "dhsvm" / "output").glob("Snow.State.*")
    path.unlink()
    run = of_dhsvm(folder)
    assert run.finished and run.wrong == []
    assert run.rounding.unknown == "Snow.State of the end is not there"
    assert run.left is None and runs.lost(run) is None
    # without a balance there is nothing to say
    (path.parent / "Mass.Final.Balance").unlink()
    run = of_dhsvm(folder)
    assert run.rounding is None and run.left is None


def test_the_water_in_the_channels_of_dhsvm(folder):
    """What Streamflow.Only does not say: the first line of Stream.Flow has
    the first step of all outlets together, and the states have the rest."""
    dhsvm = folder / "dhsvm"
    run_dhsvm(dhsvm, {"outlet_1": WAVE, "reach_4": 5 * WAVE,
                      "outlet_2": 2 * WAVE})
    run = of_dhsvm(folder)
    assert run.first == pytest.approx(300)
    into = 0.000835 * square_metres(dhsvm)
    assert run.more == pytest.approx(into - 3 * WAVE.sum(), abs=1e-2)
    start, end = (sum(float(line.split()[1]) for line in next(
        (dhsvm / place).glob("Channel.State.*")).read_text().splitlines())
        for place in ("state", "output"))
    assert run.more == pytest.approx(end - start) and end != start
    # the state of another time is none of these
    later_, = (dhsvm / "output").glob("Channel.State.*")
    (later_.parent / "Channel.State.06.03.2016.00.00.00").write_text("1 9e9")
    assert of_dhsvm(folder).more == run.more
    later_.unlink()
    assert (of_dhsvm(folder).first, of_dhsvm(folder).more) == (run.first,
                                                               None)


@pytest.mark.parametrize("text", [
    None, "", "\n", "05.31.2016-19:00:00          1            0         12.5"
    '         11.5            1   "reach_1"\n',
    '05.31.2016-19:00:00 0 7000 many 0 0 6900 "Totals"\n', "\xff\n"])
def test_a_first_step_that_nobody_wrote(folder, text):
    run_dhsvm(folder / "dhsvm")
    path = folder / "dhsvm" / "output" / "Stream.Flow"
    path.unlink()
    if text is not None:
        path.write_bytes(text.encode("latin-1"))
    run = of_dhsvm(folder)
    assert run.first is None and run.more is not None and run.finished


@pytest.mark.parametrize("place", ["state", "output"])
@pytest.mark.parametrize("text", [None, "", "1 2.5 3\n", "1 much\n",
                                  "1 2.5\n\n2 3.5\n", "\xff 1\n\xff"])
def test_a_state_of_the_channels_that_is_none(folder, place, text):
    run_dhsvm(folder / "dhsvm")
    path, = (folder / "dhsvm" / place).glob("Channel.State.*")
    path.unlink()
    if text is not None:
        path.write_bytes(text.encode("latin-1"))
    run = of_dhsvm(folder)
    assert run.more is None and run.first is not None and run.finished


@pytest.mark.parametrize("cut", ["06.01.2016-06:0", "06.01.2016-06:00:00",
                                 "06.01.2016-06:00:00 12.5 "])
def test_a_run_of_dhsvm_that_ended_early(folder, cut):
    """Without its final balance, and with a line that was cut: in the time,
    before the first number and before the second."""
    run_dhsvm(folder / "dhsvm")
    output = folder / "dhsvm" / "output"
    (output / "Mass.Final.Balance").unlink()
    path = output / "Streamflow.Only"
    streamflow(path, {"outlet_1": WAVE, "reach_3": WAVE})
    lines = path.read_text().splitlines()[:12]
    path.write_text("\n".join(lines) + "\n" + cut)
    run = of_dhsvm(folder)
    assert run.done == 11 and not run.finished and run.written
    assert run.wrong == []


@pytest.mark.parametrize("text", ["", "DATE outlet_1 \n"])
def test_a_run_of_dhsvm_that_has_just_begun(folder, text):
    """DHSVM writes in blocks: the file is there, and empty for a while."""
    output = folder / "dhsvm" / "output"
    (output / "Streamflow.Only").write_text(text)
    run = of_dhsvm(folder)
    assert (run.done, run.finished, run.flow, run.wrong) == (0, False, None,
                                                             [])
    assert run.written


def test_a_balance_that_is_empty_ends_no_run(folder):
    """It is there, and DHSVM was stopped or the disk was full."""
    run_dhsvm(folder / "dhsvm")
    (folder / "dhsvm" / "output" / "Mass.Final.Balance").write_text("")
    run = of_dhsvm(folder)
    assert run.done == STEPS and not run.finished


def test_a_balance_does_not_make_a_short_run_whole(folder):
    run_dhsvm(folder / "dhsvm")
    path = folder / "dhsvm" / "output" / "Streamflow.Only"
    path.write_text("\n".join(path.read_text().splitlines()[:-1]) + "\n")
    assert not of_dhsvm(folder).finished


def test_output_of_another_period(folder):
    run_dhsvm(folder / "dhsvm")
    streamflow(folder / "dhsvm" / "output" / "Streamflow.Only",
               {"outlet_1": WAVE}, START - timedelta(days=30))
    assert of_dhsvm(folder).wrong == [
        "the steps in Streamflow.Only are not those of INPUT"]
    streamflow(folder / "dhsvm" / "output" / "Streamflow.Only",
               {"outlet_1": np.r_[WAVE, WAVE]})
    assert len(of_dhsvm(folder).wrong) == 1


def test_a_step_without_a_number(folder):
    """The first one always has none."""
    flow = WAVE.copy()
    flow[7] = np.nan
    run_dhsvm(folder / "dhsvm", {"outlet_1": flow})
    assert of_dhsvm(folder).wrong == [
        "Streamflow.Only has steps without a number"]


def test_input_that_is_newer_than_the_output(folder):
    run_dhsvm(folder / "dhsvm")
    changed = folder / "dhsvm" / "input" / "dem.bin"
    os.utime(changed, (changed.stat().st_mtime + 5000,) * 2)
    # what somebody keeps beside the input is none
    (folder / "dhsvm" / "log").write_text("...")
    os.utime(folder / "dhsvm" / "log", (changed.stat().st_mtime,) * 2)
    assert of_dhsvm(folder).newer == [os.path.join("input", "dem.bin")]
    # some disks keep whole seconds, so the same time is not newer
    made = folder / "dhsvm" / "output" / "Mass.Final.Balance"
    os.utime(changed, (made.stat().st_mtime,) * 2)
    assert of_dhsvm(folder).newer == []


def test_the_log_of_ef5_is_no_input(folder):
    """It ends after the output, and stands beside the control file."""
    run_ef5(folder / "ef5")
    os.utime(folder / "ef5" / "ef5.log", (9e9,) * 2)
    assert of_ef5(folder).newer == []
    os.utime(folder / "ef5" / "control.txt", (9e9,) * 2)
    assert of_ef5(folder).newer == ["control.txt"]


@pytest.mark.parametrize("begin", ["5/31/2016-19", "05/31/2016-19:00:00",
                                   "05-31-2016 19:00"])
def test_a_time_is_read_as_dhsvm_reads_it(folder, begin):
    """Three to six numbers, whatever stands between them."""
    path = folder / "dhsvm" / "INPUT"
    lines = [f"Model Start = {begin}" if line.startswith("Model Start")
             else line for line in path.read_text().splitlines()]
    path.write_text("\n".join(lines) + "\n")
    run = of_dhsvm(folder)
    assert (run.begin, run.steps) == (START, STEPS)


@pytest.mark.parametrize("begin", ["20160601", "2016060100",
                                   "20160601000000"])
def test_a_time_is_read_as_ef5_reads_it(folder, begin):
    path = folder / "ef5" / "control.txt"
    lines = [f"TIME_BEGIN={begin}" if line.startswith("TIME_BEGIN") else line
             for line in path.read_text().splitlines()]
    path.write_text("\n".join(lines) + "\n")
    run = of_ef5(folder)
    assert (run.begin, run.steps) == (START, STEPS)


def test_the_channels_of_dhsvm(folder):
    """Its classes and not those of the case: with these it computes."""
    dhsvm = folder / "dhsvm"
    entries = runs.read_input(dhsvm / "INPUT")
    named = {item.key: dhsvm / item.value for item in entries
             if item.key in ("Stream Class File", "Stream Network File")}
    found = runs.classes_of(dhsvm, entries)
    lines = [line.split() for line in named["Stream Network File"]
             .read_text().splitlines() if not line.startswith("#")]
    assert list(found.index) == [int(line[0]) for line in lines]
    assert list(found["class"]) == [int(line[4]) for line in lines]
    # every reach gets another width by hand, through the class that it has
    path = named["Stream Class File"]
    text = path.read_text().splitlines()
    last = text[-1].split()
    text[-1] = " ".join([last[0], "7.25", "1.5", *last[3:]])
    path.write_text("\n".join(["# a remark", "", *text]) + "\n")
    again = runs.classes_of(dhsvm, entries)
    of_the_last = again["class"] == int(last[0])
    assert of_the_last.any()
    assert (again.width[of_the_last] == 7.25).all()
    assert (again.bank_height[of_the_last] == 1.5).all()
    assert again[~of_the_last].equals(found[~of_the_last])


@pytest.mark.parametrize("text", [None, "", "1 wide 0.5 0.03 0.0001",
                                  "999 1.0 0.5 0.03 0.0001", "1 0.5"])
def test_channels_that_cannot_be_read(folder, text):
    dhsvm = folder / "dhsvm"
    entries = runs.read_input(dhsvm / "INPUT")
    name, = (item.value for item in entries
             if item.key == "Stream Class File")
    if text is None:
        (dhsvm / name).unlink()
    else:
        (dhsvm / name).write_text(text + "\n")
    assert runs.classes_of(dhsvm, entries) is None
    assert runs.classes_of(dhsvm, [item for item in entries if item.key
                                   != "Stream Network File"]) is None


def test_the_time_of_writing_is_utc(folder):
    run_dhsvm(folder / "dhsvm")
    path = folder / "dhsvm" / "output" / "Mass.Final.Balance"
    os.utime(path, (1467331200,) * 2)
    assert of_dhsvm(folder).written == datetime(2016, 7, 1)


def test_the_entries_of_the_input_file(folder):
    entries = runs.read_input(folder / "dhsvm" / "INPUT")
    assert runs.value_of(entries, "time step") == "1"
    entry, = [e for e in entries if e.key == "Reference Height"]
    assert entry.section == "CONSTANTS" and entry.remark
    assert not [e for e in entries if "#" in e.value]
    with pytest.raises(runs.ResultError, match="'Tme Step' is missing"):
        runs.value_of(entries, "Tme Step")


def test_a_line_that_is_no_entry_is_named(folder):
    path = folder / "dhsvm" / "INPUT"
    path.write_text(path.read_text() + "\nTime Step 1\n")
    number = len(path.read_text().splitlines())
    with pytest.raises(runs.ResultError, match=f"line {number}: not under"):
        runs.read_input(path)


def balance(rain=1575.773, error=-0.226):
    """What DHSVM writes at its end, where its lines hang together."""
    change = rain - 3.189 + error
    return BALANCE.format(rain=rain, first=618.599, change=change,
                          final=618.599 + change, soil=618.591 + change,
                          error=error)


def test_the_balance_of_dhsvm_in_full(tmp_path):
    path = tmp_path / "Mass.Final.Balance"
    path.write_text(balance())
    found = runs.read_balance(path)
    assert found[0] == ("Total Inflow", 1575.773)
    assert found[-1] == ("Mass Error (mm)", -0.226)
    assert ("Final Soil Moisture", 2190.949) in found
    assert runs.complaints(path) == []


def test_what_dhsvm_says_below_its_balance(tmp_path):
    """FinalMassBalance.c:108-119."""
    path = tmp_path / "Mass.Final.Balance"
    path.write_text(balance() + """
FINAL MASS BALANCE ERROR:  Negative soil moisture -3.218
FINAL MASS BALANCE ERROR:  TOO MUCH SURFACE WATER PONDING 0.512
""")
    assert runs.complaints(path) == [
        "Negative soil moisture -3.218",
        "TOO MUCH SURFACE WATER PONDING 0.512"]
    assert len(runs.read_balance(path)) == 16


@pytest.mark.parametrize("name, value, said", [
    ("ChannelInt", 999.0, "Total Outflow is 3.189 mm, and its parts come to "
     "1,001.354 mm"),
    ("RoadInt", 2.0, "Total Outflow is 3.189 mm, and its parts come to "
     "5.189 mm"),
    ("Precip/Inflow", 1570.0, "Total Inflow is 1,575.773 mm, and its parts "
     "come to 1,570.000 mm"),
    ("SnowVaporFlux", 5.0, "Total Inflow is 1,575.773 mm, and its parts come "
     "to 1,580.773 mm"),
    ("Initial Storage", 600.0, "Storage Change is 1,572.358 mm, and its "
     "parts come to 1,590.957 mm"),
    ("Mass Error (mm)", 0.0, "Mass Error (mm) is 0.000 mm, and its parts "
     "come to -0.226 mm"),
    ("Mass Error (mm)", np.nan, "Mass Error (mm) is nan mm, and its parts "
     "come to -0.226 mm")])
def test_lines_of_the_balance_that_do_not_hang_together(tmp_path, name,
                                                        value, said):
    path = tmp_path / "Mass.Final.Balance"
    path.write_text(balance())
    found = runs.read_balance(path)
    assert runs.odd_lines(found) == []
    # DHSVM rounds each line to three decimals
    near = [(key, number + 0.004 * (key == name)) for key, number in found]
    assert runs.odd_lines(near) == []
    changed = [(key, value if key == name else number)
               for key, number in found]
    assert runs.odd_lines(changed) == [said]
    # what is not there cannot be looked at
    assert runs.odd_lines([]) == []


@pytest.mark.parametrize("rain, most", [
    (0, 0.5), (4.5, 0.5), (500, 0.5), (501, 0.501), (1576, 1.576)])
def test_how_large_the_mass_error_may_be(rain, most):
    """A share of the precipitation, and in a short or dry run half a mm."""
    assert runs.allowed(rain) == pytest.approx(most)


def test_every_reach_of_the_file(tmp_path):
    path = tmp_path / "Streamflow.Only"
    streamflow(path, {'"reach_1"': WAVE, "outlet_1": 2 * WAVE})
    table = runs.read_streamflow(path)
    assert list(table) == ["reach_1", "outlet_1"] and len(table) == STEPS
    assert list(runs.read_streamflow(path, ["nothing"])) == []
    path.write_text("")
    assert len(runs.read_streamflow(path)) == 0
    path.write_text("DATE outlet_1\n2016-06-01 1.0\n")
    with pytest.raises(runs.ResultError, match="Streamflow.Only"):
        runs.read_streamflow(path)
    with pytest.raises(runs.ResultError, match="cannot be read"):
        runs.read_streamflow(tmp_path / "nothing")


# ---------------------------------- EF5 --------------------------------
def test_a_run_of_ef5(folder):
    run_ef5(folder / "ef5", {"outlet": WAVE, "reach_3": WAVE / 2})
    run = of_ef5(folder)
    assert run.finished and run.done == STEPS
    assert run.wrong == run.newer == []
    assert list(run.flow.values) == ["outlet"]
    # the discharge at the end of a step, by the time where it begins, on
    # the clock that is asked for
    assert list(run.flow.values.index) == list(
        pd.date_range(START, periods=STEPS, freq=HOUR))
    assert run.flow.values.outlet.to_numpy() == pytest.approx(WAVE, abs=0.01)
    assert list(of_ef5(folder, ("outlet", "reach_3")).flow.values) == [
        "outlet", "reach_3"]
    in_utc = runs.ef5(folder / "ef5", ("outlet",))
    assert in_utc.begin == in_utc.flow.values.index[0] == START - AHEAD


def test_a_run_of_ef5_that_ended_early(folder):
    run_ef5(folder / "ef5")
    (folder / "ef5" / "output" / "results.json").unlink()
    path = folder / "ef5" / "output" / "discharge.csv"
    path.write_text("\n".join(path.read_text().splitlines()[:9]) + "\n")
    run = of_ef5(folder)
    assert run.done == 9 and not run.finished and run.written
    assert run.wrong == [] and len(run.flow.values) == 9


def test_a_run_of_ef5_that_has_just_begun(folder):
    """As with DHSVM."""
    (folder / "ef5" / "output" / "discharge.csv").write_text("")
    run = of_ef5(folder)
    assert (run.done, run.finished, run.flow, run.wrong) == (0, False, None,
                                                             [])
    assert run.written


@pytest.mark.parametrize("text", ["", '{"missingQPE": 0, "missi'])
def test_a_last_file_of_ef5_that_was_cut_ends_no_run(folder, text):
    run_ef5(folder / "ef5")
    path = folder / "ef5" / "output" / "results.json"
    path.write_text(text)
    run = of_ef5(folder)
    assert run.done == STEPS and not run.finished and run.dry == 0


def test_a_last_file_of_another_ef5(folder):
    run_ef5(folder / "ef5")
    path = folder / "ef5" / "output" / "results.json"
    path.write_text('{"runTimeSeconds": 1.5}')
    with pytest.raises(runs.ResultError, match="results.json: has no missin"):
        of_ef5(folder)


def test_a_discharge_without_a_number(folder):
    flow = WAVE.copy()
    flow[7] = np.nan
    run_ef5(folder / "ef5", {"outlet": flow})
    assert of_ef5(folder).wrong == [
        "output/discharge.csv has times without a number"]


def test_steps_without_precipitation(folder):
    run_ef5(folder / "ef5")
    assert of_ef5(folder).dry == 0
    run_ef5(folder / "ef5", missing=3)
    run = of_ef5(folder)
    assert run.dry == 3 and run.wrong == run.log == []


def test_what_the_log_of_ef5_says(folder):
    """A missing file of the evapotranspiration is not in missingQPE."""
    run_ef5(folder / "ef5", log=GOOD_LOG + "Missing PET file\n")
    said, = of_ef5(folder).log
    assert said.startswith("1 step without a PET file")
    assert of_ef5(folder).dry == 0
    run_ef5(folder / "ef5", log="")
    assert of_ef5(folder).log == [
        "the log does not say that the basin was walked"]


def test_a_log_that_was_not_kept(folder):
    run_ef5(folder / "ef5", log=None)
    run = of_ef5(folder)
    assert run.log is run.state is run.version is None


def test_what_ef5_says_of_itself_and_of_its_start(folder):
    run_ef5(folder / "ef5", log=(
        "****\n**       Version 1.3.3        **\n"
        "**  Last modified date: 2023-02-14  **\n****\n"
        "Using CREST SM State Grid states/crest_SM_20160601_0000.tif\n"
        "Kinematic Wave Routing IR State Grid "
        "states/kwr_IR_20160601_0000.tif not found!\n" + GOOD_LOG))
    run = of_ef5(folder)
    assert run.version == "1.3.3 of 2023-02-14"
    assert run.state == (["states/crest_SM_20160601_0000.tif"],
                         ["states/kwr_IR_20160601_0000.tif"])
    # a grid that is not there is no fault of a cold start: the log alone
    # cannot tell which of the two it was
    assert run.log == []
    run_ef5(folder / "ef5")
    run = of_ef5(folder)
    assert run.version is None and run.state == ([], [])


def test_two_runs_in_one_file(folder):
    """EF5 adds to discharge.csv."""
    run_ef5(folder / "ef5")
    path = folder / "ef5" / "output" / "discharge.csv"
    path.write_text(path.read_text() * 2)
    run = of_ef5(folder)
    assert not run.finished and run.flow is None
    wrong, = run.wrong
    assert "has 48 times for 24 steps" in wrong


def test_discharge_of_another_period(folder):
    run_ef5(folder / "ef5")
    path = folder / "ef5" / "output" / "discharge.csv"
    path.write_text(path.read_text().replace("2016-06", "2016-07"))
    run = of_ef5(folder)
    assert run.flow is None
    assert run.wrong == ["the times in output/discharge.csv are not those of "
                         "control.txt"]


def test_input_of_ef5_that_is_newer(folder):
    run_ef5(folder / "ef5")
    made = (folder / "ef5" / "output" / "results.json").stat().st_mtime
    states = folder / "ef5" / "states"
    # the state at the end is output, whatever its date
    for name in ("crest_SM_20160602_0000.tif", "crest_SM_20160601_0000.tif"):
        (states / name).touch()
        os.utime(states / name, (made + 50,) * 2)
    assert of_ef5(folder).newer == [
        os.path.join("states", "crest_SM_20160601_0000.tif")]
