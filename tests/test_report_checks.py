"""What of a case is in order (casewright/report/look.py and checks.py). Each
of the faults that a report must show is made here in the folder of a small
case that is in order."""

import json
import os
import shutil
from dataclasses import replace

import numpy as np
import pytest
import yaml
from report_case import (HOUR, START, STEPS, WAVE, build, later, run_dhsvm,
                         run_ef5, set_report, streamflow)
from test_dhsvm_input import DHSVM, camp_branch
from test_ef5 import GOOD_LOG
from test_report_wader import CLOCK, FLATS, answer
from test_routing import configuration

from casewright.cli import main
from casewright.report.checks import FAILED, OPEN, PASSED, checks
from casewright.report.look import look
from casewright.report.whole import NUMBER, verdict

ENDS, MASS = "DHSVM came to its end", "The mass error of DHSVM"
NEWEST = "DHSVM has read the input that is there now"
WADER = "Errors in the input of DHSVM that nobody expected"
SUN = "The sunlight fits the clock and the place"
MEANS = "The means of the 6 variables of the weather"
OTHER = "The flow beside another run or a gauge"
BEFORE = "The flow of DHSVM beside the run before, the outlet"


@pytest.fixture(scope="module")
def made(tmp_path_factory):
    """A case that both models have run, with an answer of wader and the flow
    of another run."""
    folder = tmp_path_factory.mktemp("camp_branch")
    out, _ = build(folder)
    run_dhsvm(out / "dhsvm")
    run_ef5(out / "ef5")
    streamflow(folder / "before.txt", {"outlet_1": 0.98 * WAVE})
    return folder


@pytest.fixture
def case(made, tmp_path):
    """A copy that a test may change, with everything in order."""
    folder = shutil.copytree(made, tmp_path / "case")
    ask(folder)
    report(folder)
    return folder


def path_of(folder):
    path, = folder.glob("*.yaml")
    return path


def ask(folder, about=None, **findings):
    """Keep an answer of wader."""
    path = folder / "wader.json"
    path.write_text(json.dumps(answer(
        about or folder / "out" / "dhsvm", **findings)))
    os.utime(path)


def flow(**more):
    return {"name": "the run before", "kind": "model", "form": "dhsvm",
            "path": "before.txt", "utc_offset_hours": -5,
            "points": [{"reach": "outlet", "column": "outlet_1",
                        "limit_pct": 5}], **more}


def report(folder, *flows, **sections):
    set_report(path_of(folder), {
        "wader": "wader.json", "leave_out_days": 0,
        "flows": list(flows) or [flow()], **sections})


def found(folder):
    """{what is looked at: (word, what was found)}"""
    return {check.what: (check.word, check.found)
            for check in checks(look(path_of(folder)))}


def words(folder):
    return [check.word for check in checks(look(path_of(folder)))]


# ------------------------------- in order ------------------------------
def test_everything_is_in_order(case):
    made = checks(look(path_of(case)))
    assert {check.word for check in made} == {PASSED}, made
    assert [check.what for check in made] == [
        "The basin is the one of the polygon",
        "The outlet is the lowest place of the basin",
        "The outlet is where the polygon has its lowest place",
        "What leaves the basin elsewhere",
        "Water that DHSVM leads to no channel", SUN, MEANS,
        "The configuration is the one of the build", WADER, ENDS, NEWEST,
        MASS, "EF5 came to its end",
        "EF5 has read the input that is there now",
        "EF5 found the precipitation of every step", "The log of EF5",
        BEFORE]
    assert {check.part for check in made} <= NUMBER.keys()
    assert all(check.limit for check in made)
    assert verdict(made) == \
        "Nothing that was looked at is out of order: 17 checks passed."
    said = {check.what: check.found for check in made}
    assert said[ENDS] == "24 of 24 steps"
    assert said[MASS] == "0.022%, 0.00 mm of 4.50 mm"
    assert said[BEFORE] == "at most +2.04%"
    assert said[WADER] == "none in 3 rules"


# ------------------------------- the runs ------------------------------
def test_a_model_that_has_not_run(case):
    """Its checks are not done, and none of them is said to be passed."""
    before = found(case)
    for name in "dhsvm", "ef5":
        shutil.rmtree(case / "out" / name / "output")
        (case / "out" / name / "output").mkdir()
    after = found(case)
    assert after[ENDS] == (OPEN, "DHSVM has not run")
    assert after["EF5 came to its end"] == (OPEN, "EF5 has not run")
    assert after["The flow of DHSVM beside the run before"] == (
        OPEN, "DHSVM has left no flow to compare")
    gone = before.keys() - after.keys()
    assert gone == {
        NEWEST, MASS, BEFORE, "EF5 has read the input that is there now",
        "EF5 found the precipitation of every step", "The log of EF5"}
    assert verdict(checks(look(path_of(case)))) == (
        "Nothing that was looked at is out of order: 9 checks passed. 3 "
        "checks were not done.")


def test_a_run_that_ended_early(case):
    output = case / "out" / "dhsvm" / "output"
    (output / "Mass.Final.Balance").unlink()
    streamflow(output / "Streamflow.Only", {"outlet_1": WAVE[:10]})
    later(output, output.parent)
    said = found(case)
    assert said[ENDS] == (FAILED, "10 of 24 steps")
    assert said[MASS] == (OPEN, "DHSVM did not write its balance")
    (case / "out" / "ef5" / "output" / "results.json").unlink()
    said = found(case)
    assert said["EF5 came to its end"] == (
        FAILED, "24 of 24 steps, but no complete results.json, which it "
        "writes last")
    assert "EF5 found the precipitation of every step" not in said


def test_a_run_that_stopped_before_its_balance(case):
    (case / "out" / "dhsvm" / "output" / "Mass.Final.Balance").unlink()
    assert found(case)[ENDS] == (
        FAILED, "24 of 24 steps, but no balance after the last one")


@pytest.mark.parametrize("model, name, what", [
    ("dhsvm", "input/dem.bin", NEWEST),
    ("ef5", "control.txt", "EF5 has read the input that is there now")])
def test_output_that_is_older_than_the_input(case, model, name, what):
    folder = case / "out" / model
    newest = max(path.stat().st_mtime for path in folder.rglob("*"))
    os.utime(folder / name, (newest + 50,) * 2)
    ask(case)
    os.utime(case / "wader.json", (newest + 90,) * 2)
    assert found(case)[what] == (FAILED, f"1 file newer, such as {name}")
    assert words(case).count(FAILED) == 1


@pytest.mark.parametrize("rain, error, word, text", [
    (5000, 5.0, PASSED, "0.100%, 5.00 mm of 5,000 mm"),
    (5000, 5.01, FAILED, "0.100%, 5.01 mm of 5,000 mm"),
    (5000, -5.01, FAILED, "0.100%, 5.01 mm of 5,000 mm"),
    # it rounds in a short or a dry run as well
    (20, -1.0, PASSED, "5.000%, 1.00 mm of 20 mm"),
    (20, 1.001, FAILED, "5.005%, 1.00 mm of 20 mm"),
    (0.17, 0.025, PASSED, "14.706%, 0.03 mm of 0.17 mm"),
    (0, 0.23, PASSED, "0.23 mm, without any precipitation"),
    (0, 1.01, FAILED, "1.01 mm, without any precipitation")])
def test_the_mass_error_is_a_share_of_the_precipitation(case, rain, error,
                                                        word, text):
    run_dhsvm(case / "out" / "dhsvm", rain=rain, error=error)
    assert found(case)[MASS] == (word, text)


def test_output_that_is_not_that_of_the_input(case):
    output = case / "out" / "dhsvm" / "output"
    streamflow(output / "Streamflow.Only", {"outlet_1": WAVE},
               START + 5 * HOUR)
    later(output, output.parent)
    assert found(case)["The output of DHSVM"] == (
        FAILED, "the steps in Streamflow.Only are not those of INPUT")


def test_a_file_that_ef5_did_not_find(case):
    """It goes on with zeros and says so in its log alone."""
    folder = case / "out" / "ef5"
    run_ef5(folder, log=GOOD_LOG + "WARNING: Missing PET file "
            "pet/pet_2016060100.tif!\n")
    word, said = found(case)["The log of EF5"]
    assert word == FAILED and "pet" in said
    (folder / "ef5.log").unlink()
    word, said = found(case)["The log of EF5"]
    assert word == OPEN and said.startswith("nobody kept it as ef5.log")
    # those of the precipitation are counted in its results
    run_ef5(folder, missing=3)
    assert found(case)["EF5 found the precipitation of every step"] == (
        FAILED, "it took 3 steps for dry")


# -------------------------------- wader --------------------------------
def test_wader_was_not_asked(case):
    report(case, wader=None)
    assert found(case)[WADER] == (
        OPEN, "report.wader names no file with its answer")
    report(case, wader="answers/wader.json")
    assert found(case)[WADER] == (OPEN, "there is no file wader.json")
    report(case)
    (case / "wader.json").write_text("Traceback")
    word, said = found(case)[WADER]
    assert word == OPEN and "is not what `wader check dhsvm" in said


def test_wader_was_asked_about_another_input(case):
    ask(case, about=case / "old" / "dhsvm")
    assert found(case)[WADER] == (OPEN,
                                  "wader was asked about another folder")
    ask(case)
    path = case / "out" / "dhsvm" / "INPUT"
    after = (case / "wader.json").stat().st_mtime + 5
    os.utime(path, (after,) * 2)
    later(case / "out" / "dhsvm" / "output", case / "out" / "dhsvm")
    assert found(case)[WADER] == (
        OPEN, "1 file of the input is newer than what wader said")


def test_a_finding_of_wader_that_nobody_expected(case):
    ask(case, DHSVM_CFG_001=(1, 0), DHSVM_NET_014=(2, 3))
    assert found(case)[WADER] == (
        FAILED, f"3 errors of {CLOCK}, {FLATS}; 3 warnings that nobody "
        "expected")
    ask(case, DHSVM_NET_014=(0, 8))
    assert found(case)[WADER] == (
        PASSED, "none in 3 rules; 8 warnings that nobody expected")


def test_a_finding_of_wader_that_is_listed(case):
    what = "Findings of wader that were expected"
    listed = [{"rule": FLATS, "errors": 2, "reason": "flats of the DEM"}]
    report(case, expected_findings=listed)
    ask(case, DHSVM_NET_014=(2, 0))
    said = found(case)
    assert said[WADER] == (PASSED, "none in 3 rules")
    assert said[what] == (PASSED, "1 rule as expected")
    ask(case)                           # it does not come
    assert found(case)[what] == (FAILED, f"fewer than expected: {FLATS}")
    ask(case, DHSVM_NET_014=(1, 0))
    assert found(case)[what][0] == FAILED


def test_a_rule_that_wader_did_not_evaluate(case):
    ask(case, outcomes={FLATS: "error"})
    assert found(case)["Rules that wader did not evaluate"] == (OPEN, FLATS)
    ask(case, outcomes={FLATS: "skip"})     # nothing there that it is about
    assert "Rules that wader did not evaluate" not in found(case)


# --------------------------------- flow --------------------------------
def before(folder, flows, start=START, column="outlet_1"):
    streamflow(folder / "before.txt", {column: flows}, start)


def test_a_flow_that_differs_by_more_than_the_limit(case):
    before(case, 0.94 * WAVE)
    assert found(case)[BEFORE] == (FAILED, "at most +6.38%")
    before(case, 1.06 * WAVE)
    assert found(case)[BEFORE] == (FAILED, "at most -5.66%")


def test_a_flow_that_covers_a_part_of_the_time(case):
    """Within the limit nobody knows the rest; beyond it is beyond it."""
    # the first of the 24 steps has no number
    before(case, 0.98 * WAVE[:13])
    assert found(case)[BEFORE] == (OPEN,
                                   "at most +2.04%, in 12 of 23 steps")
    before(case, 0.9 * WAVE[:13])
    assert found(case)[BEFORE] == (FAILED,
                                   "at most +11.11%, in 12 of 23 steps")
    before(case, WAVE, START + 10 * STEPS * HOUR)
    assert found(case)["The flow of DHSVM beside the run before"] == (
        OPEN, "no step of the outlet is in both flows")


def test_a_run_that_ended_early_is_not_compared_as_a_whole(case):
    before(case, 0.98 * WAVE)
    output = case / "out" / "dhsvm" / "output"
    streamflow(output / "Streamflow.Only", {"outlet_1": WAVE[:10]})
    later(output, output.parent)
    assert found(case)[BEFORE] == (OPEN, "at most +2.04%, in 9 of 23 steps")


def test_a_flow_of_nothing(case):
    before(case, 0 * WAVE)
    assert found(case)[BEFORE] == (OPEN, "the other flow is 0")


def test_the_limit_holds_for_a_year_and_for_the_winter(case):
    """And only at the places that have one."""
    def change(seen):
        place, = seen.flows[0].places
        other = replace(place, name="reach 7", limit=None, measures={
            **place.measures, "volume": 50.0})
        seen.flows[0] = replace(seen.flows[0], places=(other, replace(
            place, years={"2016": 1.0, "2017": more}, measures={
                **place.measures, "winter": winter})))
    for more, winter, said in ((-5.01, 2.0, (FAILED, "at most -5.01%")),
                               (4.0, 5.5, (FAILED, "at most +5.50%")),
                               (-5.0, 2.0, (PASSED, "at most -5.00%"))):
        made = judged(case, change)
        assert made[BEFORE] == said
        assert not [what for what in made if "reach 7" in what]


def test_a_flow_that_cannot_be_compared(case):
    what = "The flow of DHSVM beside the run before"
    before(case, WAVE, column="outlet_2")
    assert found(case)[what] == (OPEN, "before.txt has no column outlet_1")
    (case / "before.txt").unlink()
    word, said = found(case)[what]
    assert word == OPEN and "cannot be read" in said
    before(case, WAVE)
    report(case, flow(points=[{"reach": 999, "column": "outlet_1",
                               "limit_pct": 5}]))
    assert found(case)[what] == (OPEN, "the case has no reach 999")
    report(case, flow(points=[{"reach": 1, "column": "outlet_1",
                               "limit_pct": 5}]))
    word, said = found(case)[what]
    assert word == OPEN and "models.dhsvm.output.streamflow" in said


def test_no_flow_to_compare_with(case):
    report(case, flows=[])
    assert found(case)[OTHER] == (
        OPEN, "the configuration names none to compare with, report.flows")
    report(case, flow(points=[{"reach": "outlet", "column": "outlet_1"}]))
    assert found(case)[OTHER] == (OPEN,
                                  "it is compared, but without a limit")


def test_a_gauge_is_set_beside_each_model(case):
    lines = [f"{START + (n + 1) * HOUR:%Y-%m-%dT%H:%M},{value / 3600:.7f}"
             for n, value in enumerate(0.98 * WAVE)]
    (case / "gauge.csv").write_text("\n".join(["time,flow", *lines]))
    report(case, flow(
        kind="gauge", name="the gauge", form="table", path="gauge.csv",
        stamp="end", points=[{"reach": "outlet", "column": "flow",
                              "limit_pct": 5}]))
    said = found(case)
    assert said["The flow of DHSVM beside the gauge, the outlet"] == (
        PASSED, "at most +2.04%")
    assert said["The flow of EF5 beside the gauge, the outlet"] == (
        PASSED, "at most +2.04%")


# ------------------------------- the build -----------------------------
def test_a_configuration_that_was_changed(case):
    path = path_of(case)
    data = yaml.safe_load(path.read_text())
    data["channels"] = {"manning_n": 0.05, "min_slope": 0.001}
    data["models"]["dhsvm"]["start"] = {"folder": "states"}
    path.write_text(yaml.safe_dump(data))
    what = "The configuration is the one of the build"
    assert found(case)[what] == (FAILED, "4 keys changed: channels.manning_n"
                                 ", channels.min_slope, models.dhsvm.start, "
                                 "models.dhsvm.start.folder")
    (case / "out" / "build.yaml").unlink()
    assert found(case)[what] == (OPEN, "build.yaml is missing")

    def change(seen):
        seen.changed = list("abcdef")
    assert judged(case, change)[what] == (
        FAILED, "6 keys changed: a, b, c, d, e and 1 more")


def judged(case, change):
    """The checks after a ``change`` of what was gathered."""
    seen = look(path_of(case))
    change(seen)
    return {check.what: (check.word, check.found) for check in checks(seen)}


@pytest.mark.parametrize("check, key, value, what, said", [
    ("basin.outline", "overlap", 0.899, "The basin is the one of the polygon",
     "89.9%"),
    ("basin.outlets", "above_the_lowest_place", 0.5,
     "The outlet is the lowest place of the basin", "0.50 m"),
    ("basin.outlets", "cells_from_the_lowest_place_of_the_polygon", 4,
     "The outlet is where the polygon has its lowest place", "4 cells"),
    ("basin.outlets", "share_of_the_others", 0.011,
     "What leaves the basin elsewhere", None),
    ("dhsvm.stranded_water", "stranded_share", 0.001,
     "Water that DHSVM leads to no channel", None)])
def test_what_the_build_found_beyond_a_limit(case, check, key, value, what,
                                             said):
    def change(seen):
        seen.manifest["checks"][check]["found"][key] = value
    word, text = judged(case, change)[what]
    assert word == FAILED
    assert said is None or text == said


def test_a_case_of_an_older_build(case):
    def change(seen):
        del seen.manifest["checks"]["basin.outline"]
    word, said = judged(case, change)["The basin and its outlet"]
    assert word == OPEN and "build it again" in said


@pytest.mark.parametrize("shares, word, said", [
    ({"a": 0.0, "b": 0.02}, PASSED, "2.00% at b"),
    ({"a": 0.0201, "b": 0.0}, FAILED, "2.01% at a"),
    ({"a": 0.5}, FAILED, "50.00%"), ({"a": 0.0, "b": None}, PASSED, "0.00%"),
    ({"a": None, "b": None}, OPEN, "the weather has no sunlight")])
def test_the_clock_of_the_weather(case, shares, word, said):
    def change(seen):
        seen.case.forcing.record["above_the_sky"] = shares
    assert judged(case, change)[SUN] == (word, said)


def test_means_of_the_weather_that_are_unlikely(case):
    assert found(case)[MEANS] == (
        PASSED, "all of them; the precipitation of less than 30 days says "
        "nothing")

    def change(seen):
        seen.case.forcing.record["unlikely"] = {
            "wind_speed": ["a", "b"], "longwave": ["a"]}
    assert judged(case, change)[MEANS] == (
        FAILED, "not that of the wind speed, at 2 places; not that of the "
        "longwave, at 1 place; the precipitation of less than 30 days says "
        "nothing")


# ----------------------------- less of a case --------------------------
def test_a_case_without_a_model(tmp_path):
    """Nothing but the terrain. What is not there is not in order."""
    path = configuration(tmp_path)
    assert main(["build", str(path)]) == 0
    said = found(tmp_path)
    assert said[ENDS] == (OPEN, "the case has no input of DHSVM")
    assert said["EF5 came to its end"] == (OPEN,
                                           "the case has no input of EF5")
    assert said[WADER] == (OPEN, "report.wader names no file with its answer")
    assert said[OTHER][0] == OPEN
    assert SUN not in said and MEANS not in said


def test_a_case_with_one_model(tmp_path):
    path = camp_branch(tmp_path, models={"dhsvm": DHSVM})
    assert main(["build", str(path)]) == 0
    run_dhsvm(tmp_path / "out" / "dhsvm")
    said = found(tmp_path)
    assert said[ENDS][0] == PASSED
    assert said["EF5 came to its end"] == (OPEN,
                                           "the case has no input of EF5")


def test_the_largest_difference_of_any_part_counts(case):
    """Each year and the winter have the limit too."""
    seen = look(path_of(case))
    place, = seen.flows[0].places
    place.years["2016"] = -7.25
    what = [check for check in checks(seen) if check.what == BEFORE]
    assert [(check.word, check.found) for check in what] == [
        (FAILED, "at most -7.25%")]
    assert np.isclose(place.measures["volume"], 2.04)
