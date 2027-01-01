"""What of a case is in order (casewright/report/look.py and checks.py). Each
of the faults that a report must show is made here in the folder of a small
case that is in order."""

import json
import os
import re
import shutil
from dataclasses import replace
from datetime import timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from report_case import (HOUR, RAIN, START, STEPS, WAVE, build, later,
                         run_dhsvm, run_ef5, set_report, streamflow)
from test_dhsvm_input import DHSVM, camp_branch
from test_ef5 import GOOD_LOG
from test_report_wader import CLOCK, FLATS, answer, says
from test_routing import configuration

from casewright.cli import main
from casewright.config import GivenStates
from casewright.report.checks import (FAILED, NONE, OPEN, PASSED, checks)
from casewright.report.look import look
from casewright.report.storage import Rounding
from casewright.report.wader import RULES
from casewright.report.whole import NUMBER, verdict
from casewright.standard_case import read_case

ENDS = "DHSVM came to its end"
MASS = "The mass error of DHSVM, without the rounding of its sums"
NEWEST = "No input of DHSVM is newer than its output"
BUILT = "The input of DHSVM is the one that the build wrote"
GOT = "DHSVM got the precipitation of the case"
THROUGH = "What runs into the channels of DHSVM leaves them at the outlet"
LEAVES = "The flow of DHSVM"
EDGE = "The basin lies inside the elevation map"
WADER = "Errors in the input of DHSVM that nobody expected"
WARNINGS = "Warnings in the input of DHSVM that nobody expected"
KNOWN = "The known findings of wader are unchanged"
SAYS = "What DHSVM says of its own balance"
HEADS = "The area at which channels begin, by the constant drop test"
SUN = "The sunlight fits the clock and the place"
MEANS = "The means of the 6 variables of the weather"
OTHER = "The flow beside another run or a gauge"
STATE = "EF5 began as the configuration says"
BESIDE = "The volume of the flow of DHSVM beside the run before"
BEFORE = f"{BESIDE}, the outlet (3.39 km\N{SUPERSCRIPT TWO})"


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
        "The basin is the one of the polygon", EDGE,
        "The outlet is the lowest place of the basin",
        "The outlet is where the polygon has its lowest place",
        "What leaves the basin elsewhere",
        "Water that DHSVM leads to no channel", HEADS, SUN, MEANS,
        "The configuration is the one of the build", WADER, WARNINGS,
        BUILT, ENDS, NEWEST, LEAVES, MASS, SAYS, GOT, THROUGH,
        "The input of EF5 is the one that the build wrote",
        "EF5 came to its end", "No input of EF5 is newer than its output",
        "The flow of EF5", "EF5 found the precipitation of every step",
        "The log of EF5", STATE, BEFORE]
    assert {check.part for check in made} <= NUMBER.keys()
    assert all(check.limit for check in made)
    assert verdict(made) == \
        "Nothing that was looked at is out of order: 28 checks passed."
    said = {check.what: check.found for check in made}
    assert said[HEADS].startswith("|t| 1.40 at 0.0475715 km")
    assert said[ENDS] == "24 of 24 steps"
    assert said[MASS] == ("0.0222%, 0.001 mm of 4.50 mm; with the rounding "
                          "0.001 mm")
    assert said[BEFORE] == "largest difference +2.04% (all), in 23 of 24 h"
    assert said[WADER] == said[WARNINGS] == "none in 40 rules"
    assert said[BUILT] == "none of its 14 files is changed"
    # the station is lower than the basin, and it rains more above it
    assert said[GOT] == "4.50 mm, and the case has 4.51 mm"
    assert said[THROUGH] == \
        "0.682 mm leave them, and by the balance it is 0.682 mm"
    limits = {check.what: check.limit for check in made}
    assert limits[GOT] == "within 0.1% or 0.05 mm, whichever is more, with " \
        "its change by the elevation"
    assert limits[THROUGH] == "within 0.01% or 0.005 mm, whichever is " \
        "more, but for the first step and what the channels hold more at " \
        "the end"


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
    assert after[BESIDE] == (OPEN, "DHSVM has left no flow to compare")
    gone = before.keys() - after.keys()
    assert gone == {
        NEWEST, MASS, SAYS, GOT, THROUGH, LEAVES, BEFORE, "The flow of EF5",
        "No input of EF5 is newer than its output",
        "EF5 found the precipitation of every step", "The log of EF5", STATE}
    # what they have is looked at all the same
    assert after[BUILT] == before[BUILT]
    assert verdict(checks(look(path_of(case)))) == (
        "Nothing that was looked at is out of order: 14 checks passed. 3 "
        "checks were not done.")


def test_a_run_that_ended_early(case):
    output = case / "out" / "dhsvm" / "output"
    (output / "Mass.Final.Balance").unlink()
    streamflow(output / "Streamflow.Only", {"outlet_1": WAVE[:10]})
    later(output, output.parent)
    said = found(case)
    assert said[ENDS] == (FAILED, "10 of 24 steps")
    assert said[MASS] == (OPEN, "DHSVM did not write its balance")
    assert len(said) == 25 and not {SAYS, GOT, THROUGH} & said.keys()
    (case / "out" / "ef5" / "output" / "results.json").unlink()
    said = found(case)
    assert said["EF5 came to its end"] == (
        FAILED, "24 of 24 steps, but no complete results.json, which it "
        "writes last")
    assert "EF5 found the precipitation of every step" not in said


def test_a_balance_without_the_precipitation(case):
    """A line can be gone. Nothing is held against the rest."""
    path = case / "out" / "dhsvm" / "output" / "Mass.Final.Balance"
    lines = path.read_text().splitlines(keepends=True)
    rest = [line for line in lines if "Precip/Inflow" not in line]
    assert len(rest) == len(lines) - 1
    path.write_text("".join(rest))
    said = found(case)
    assert said[MASS] == (OPEN, "DHSVM did not write its balance")
    assert said[ENDS][0] == PASSED and not {SAYS, GOT} & said.keys()


def test_a_run_that_stopped_before_its_balance(case):
    (case / "out" / "dhsvm" / "output" / "Mass.Final.Balance").unlink()
    assert found(case)[ENDS] == (
        FAILED, "24 of 24 steps, but no balance after the last one")


@pytest.mark.parametrize("model, name, what", [
    ("dhsvm", "input/dem.bin", NEWEST),
    ("ef5", "control.txt", "No input of EF5 is newer than its output")])
def test_output_that_is_older_than_the_input(case, model, name, what):
    folder = case / "out" / model
    newest = max(path.stat().st_mtime for path in folder.rglob("*"))
    os.utime(folder / name, (newest + 50,) * 2)
    ask(case)
    os.utime(case / "wader.json", (newest + 90,) * 2)
    assert found(case)[what] == (FAILED, f"1 file newer, such as {name}")
    assert words(case).count(FAILED) == 1


@pytest.fixture(scope="module")
def looked(made):
    """What there is of the case, as it is."""
    return look(path_of(made))


def of_the_mass(looked, rain, error, asked=None, what=MASS, **rounding):
    """The word and the text of the check, with these two lines of DHSVM's
    balance and this Rounding, and with so much precipitation in the case."""
    run = replace(looked.runs["dhsvm"], rounding=Rounding(**rounding),
                  asked=asked, balance=[("Precip/Inflow", rain),
                                        ("Mass Error (mm)", error)])
    said, = [check for check in checks(replace(looked, runs={
        **looked.runs, "dhsvm": run})) if check.what == what]
    if what == MASS:
        assert said.limit == "at most 0.1% of the precipitation or 0.5 mm, " \
            "whichever is more"
    return said.word, said.found


@pytest.mark.parametrize("rain, error, word, text", [
    (5000, 5.0, PASSED, "0.1000%, 5.000 mm of 5,000 mm"),
    # as many digits as DHSVM writes, so that one sees why
    (5000, 5.001, FAILED, "0.1000%, 5.001 mm of 5,000 mm"),
    (5000, -5.01, FAILED, "0.1002%, 5.010 mm of 5,000 mm"),
    # it rounds in a short or a dry run as well, and the page says what
    # is no more than that
    (500, 0.5, PASSED, "0.1000%, 0.500 mm of 500 mm"),
    (20, -0.5, PASSED, "2.5000%, 0.500 mm of 20 mm; above 0.1%, and passed "
     "only because it is not above 0.5 mm"),
    (20, 0.501, FAILED, "2.5050%, 0.501 mm of 20 mm"),
    (0.17, 0.025, PASSED, "14.7059%, 0.025 mm of 0.17 mm; above 0.1%, and "
     "passed only because it is not above 0.5 mm"),
    (0, 0.23, PASSED, "0.230 mm, without any precipitation; passed only "
     "because it is not above 0.5 mm"),
    (0, 0, PASSED, "0.000 mm, without any precipitation"),
    # what DHSVM's three digits do not show is nothing
    (0, 0.0004, PASSED, "0.000 mm, without any precipitation"),
    (0.17, 0.0004, PASSED, "0.0000%, 0.000 mm of 0.17 mm"),
    (0, 0.501, FAILED, "0.501 mm, without any precipitation")])
def test_the_mass_error_is_a_share_of_the_precipitation(looked, rain, error,
                                                        word, text):
    """What DHSVM says itself is no more of it than its rounding: here 0, or
    2 mm at the start and 9 at the end."""
    assert of_the_mass(looked, rain, error, start=0.0, end=0.0) == (
        word, f"{text}; with the rounding {abs(error):.3f} mm")
    assert of_the_mass(looked, rain, error + 7, start=2.0, end=9.0) == (
        word, f"{text}; with the rounding {error + 7:.3f} mm")


@pytest.mark.parametrize("rain, error, start, end, word, text", [
    # a month of Cane Creek: nothing is lost
    (112.871, 0.985, -0.911, 0.073, PASSED, "0.0009%, 0.001 mm of 113 mm; "
     "with the rounding 0.985 mm"),
    # and where 1 mm is lost the balance of DHSVM does not show it
    (112.871, -0.017, -0.911, 0.070, FAILED, "0.8842%, 0.998 mm of 113 mm; "
     "with the rounding 0.017 mm")])
def test_the_rounding_is_taken_away(looked, rain, error, start, end, word,
                                    text):
    assert of_the_mass(looked, rain, error, start=start, end=end) == (word,
                                                                      text)


@pytest.mark.parametrize("rain, error, most, word, text", [
    # it can be rounding, and it can hide what is lost
    (113, 0.985, 9.7656, OPEN, "0.8717%, 0.985 mm of 113 mm. It has the "
     "rounding in it, up to 9.77 mm, and nobody can say how much that is: no "
     "state"),
    (1500, 0.0, 1.501, OPEN, "0.0000%, 0.000 mm of 1,500 mm. It has the "
     "rounding in it, up to 1.50 mm, and nobody can say how much that is: no "
     "state"),
    # whatever it is, no more is lost than may be, or more
    (1500, -0.3, 1.2, PASSED, "0.0200%, 0.300 mm of 1,500 mm. It has the "
     "rounding in it, up to 1.20 mm, and nobody can say how much that is: no "
     "state"),
    (100, 0.03, 0.4, PASSED, "0.0300%, 0.030 mm of 100 mm; passed only "
     "because it is not above 0.5 mm. It has the rounding in it, up to 0.40 "
     "mm, and nobody can say how much that is: no state"),
    (100, 0.2, 0.3, PASSED, "0.2000%, 0.200 mm of 100 mm; above 0.1%, and "
     "passed only because it is not above 0.5 mm. It has the rounding in it, "
     "up to 0.30 mm, and nobody can say how much that is: no state"),
    (1500, -9.0, 7.4, FAILED, "0.6000%, 9.000 mm of 1,500 mm. It has the "
     "rounding in it, up to 7.40 mm, and nobody can say how much that is: no "
     "state"),
    (1500, -9.0, 7.6, OPEN, "0.6000%, 9.000 mm of 1,500 mm. It has the "
     "rounding in it, up to 7.60 mm, and nobody can say how much that is: no "
     "state"),
    (0, 0.2, None, OPEN, "0.200 mm, without any precipitation. It has the "
     "rounding in it, and nobody can say how much that is: no state")])
def test_a_rounding_that_nobody_knows(looked, rain, error, most, word, text):
    assert of_the_mass(looked, rain, error, most=most,
                       unknown="no state") == (word, text)


def test_a_run_without_its_state_at_the_end(case):
    """`state_at_end: false` is such a run. 4,276 cells with half a metre of
    water are at most 0.6 mm off at each end."""
    output = case / "out" / "dhsvm" / "output"
    path, = output.glob("Soil.State.*")
    kept = path.read_bytes()
    path.unlink()
    assert found(case)[MASS] == (OPEN, "0.0222%, 0.001 mm of 4.50 mm. It has "
                                 "the rounding in it, up to 1.22 mm, and "
                                 "nobody can say how much that is: Soil.State "
                                 "of the end is not there")
    # and with that of another run
    soil = np.frombuffer(kept, "<f4").copy()
    soil[:soil.size // 10] += np.float32(0.01)      # the first layer, 0.1 m
    path.write_bytes(soil.tobytes())
    later(output, output.parent)
    word, text = found(case)[MASS]
    assert word == OPEN and re.search(
        r"nobody can say how much that is: by the states of the end the basin "
        r"holds 525\.6\d\d mm, and by the balance 524\.639 mm$", text)


def test_a_balance_without_a_number(looked):
    """A run that divides by 0 somewhere writes `nan`, which is not larger
    than anything."""
    assert of_the_mass(looked, 100, float("nan"), start=0.1, end=0.2)[0] \
        == FAILED


def test_water_that_dhsvm_loses(case):
    """The states and the balance hang together, and still it is lost."""
    run_dhsvm(case / "out" / "dhsvm", error=-0.75)
    assert found(case)[MASS] == (FAILED, "16.6667%, 0.750 mm of 4.50 mm; with "
                                 "the rounding 0.750 mm")


@pytest.mark.parametrize("line, number, said", [
    ("ChannelInt", "999.000", "Total Outflow is 3.189 mm, and its parts "
     "come to 1,001.354 mm"),
    ("Final Storage", "524.659", "Storage Change is 1.312 mm, and its "
     "parts come to 1.332 mm"),
    ("Total Inflow", "4.480", "Total Inflow is 4.480 mm, and its parts "
     "come to 4.500 mm"),
    ("Mass Error (mm)", "0.021", "Mass Error (mm) is 0.021 mm, and its "
     "parts come to 0.001 mm")])
def test_a_balance_whose_lines_do_not_add_up(case, line, number, said):
    """DHSVM writes its error, and the lines that it comes from."""
    path = case / "out" / "dhsvm" / "output" / "Mass.Final.Balance"
    times, text = path.stat(), path.read_text()
    changed = re.sub(rf"(?m)^(\s*{re.escape(line)}\s*\.+\s+)\S+$",
                     rf"\g<1>{number}", text)
    assert changed != text
    path.write_text(changed)
    os.utime(path, ns=(times.st_atime_ns, times.st_mtime_ns))
    word, found_ = found(case)[MASS]
    assert word == FAILED
    assert f"its lines do not add up: {said}" in found_


@pytest.mark.parametrize("text, word", [
    ("TOO MUCH SURFACE WATER PONDING 4.502", OPEN),
    ("Negative soil moisture -0.310", FAILED)])
def test_what_dhsvm_says_of_its_own_balance(case, text, word):
    """It writes two complaints below its lines, and more than one of them
    need be no mistake: a tenth of the water that came in is little in a dry
    run."""
    assert found(case)[SAYS] == (PASSED, "none")
    path = case / "out" / "dhsvm" / "output" / "Mass.Final.Balance"
    times = path.stat()
    path.write_text(f"{path.read_text()}FINAL MASS BALANCE ERROR:  {text}\n")
    os.utime(path, ns=(times.st_atime_ns, times.st_mtime_ns))
    said = found(case)
    assert said[SAYS] == (word, text) and said[MASS][0] == PASSED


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
    said = found(case)
    assert said["The log of EF5"][0] == said[STATE][0] == OPEN
    assert said["The log of EF5"][1].startswith("nobody kept it as ef5.log")
    assert said[STATE][1] == ("nobody kept its log as ef5.log, and nothing "
                              "else says it")
    # those of the precipitation are counted in its results
    run_ef5(folder, missing=3)
    assert found(case)["EF5 found the precipitation of every step"] == (
        FAILED, "it took 3 steps for dry")


def grid(kind, there):
    """What EF5 prints of a grid of the state at its start."""
    name = f"states/{kind}_20160601_0000.tif"
    return (f"Using {kind} State Grid {name}\n" if there else
            f"{kind} State Grid {name} not found!\n")


GRIDS = "crest_SM", "kwr_pCQ", "kwr_pOQ", "kwr_IR"


@pytest.mark.parametrize("warm, there, word, said", [
    (False, (0, 0, 0, 0), PASSED, "it read no state"),
    (False, (), PASSED, "it read no state"),
    # a state that somebody has put there
    (False, (1, 1, 1, 1), FAILED, "it read 4 grids of a state, such as "
     "states/crest_SM_20160601_0000.tif"),
    (False, (0, 0, 0, 1), FAILED, "it read 1 grid of a state, such as "
     "states/kwr_IR_20160601_0000.tif"),
    (True, (1, 1, 1, 1), PASSED, "it read the 4 grids of the state"),
    # one that was not there when EF5 ran, and is there now
    (True, (0, 0, 0, 0), FAILED, "it did not find 4 of the 4 grids of the "
     "state, such as states/crest_SM_20160601_0000.tif, and began without "
     "them"),
    (True, (1, 0, 1, 1), FAILED, "it did not find 1 of the 4 grids of the "
     "state, such as states/kwr_pCQ_20160601_0000.tif, and began without "
     "it"),
    (True, (), FAILED, "its log names no state that it read")])
def test_the_state_from_which_ef5_began(case, warm, there, word, said):
    """EF5 goes on without a state that it does not find, says so in its log
    alone, and no file shows it (N1 of the second review)."""
    run_ef5(case / "out" / "ef5", log=GOOD_LOG + "".join(
        map(grid, GRIDS, there)))

    seen = look(path_of(case))
    if warm:
        seen.config = replace(seen.config, ef5=replace(
            seen.config.ef5, start=GivenStates(Path("states"), None)))
    made = {check.what: check for check in checks(seen)}
    assert (made[STATE].word, made[STATE].found) == (word, said)
    assert made[STATE].limit == ("from the state that it names" if warm else
                                 "cold, without a state")
    assert made["The log of EF5"].word == PASSED


# ------------------------------ the input -----------------------------
def by_hand(case, name, change, seconds=0):
    """Change a file of the input. Its time stays, as it does where somebody
    copies another one there with its own time, or is ``seconds`` later."""
    path = case / "out" / name
    times, text = path.stat(), path.read_text()
    changed = change(text)
    assert changed != text
    path.write_text(changed)
    os.utime(path, (times.st_mtime + seconds,) * 2)


def twice_the_rain(text):
    rows = [line.split(" ") for line in text.splitlines()]
    return "\n".join(" ".join([*row[:-1], repr(2 * float(row[-1]))])
                     for row in rows) + "\n"


def test_input_that_the_build_did_not_write(case):
    """Somebody changes it before the run, so that nothing is newer than the
    output and wader was asked about it."""
    by_hand(case, "dhsvm/forcing/valley.txt", twice_the_rain)
    run_dhsvm(case / "out" / "dhsvm", rain=2 * RAIN.sum())
    said = found(case)
    assert said[BUILT] == (
        FAILED, "1 of its 14 files is changed: forcing/valley.txt")
    # DHSVM's own balance shows it too
    assert said[GOT] == (FAILED, "9.00 mm, and the case has 4.51 mm")
    assert said[NEWEST][0] == PASSED and said[WADER][0] == PASSED
    by_hand(case, "dhsvm/INPUT",
            lambda text: text.replace("Shading = FALSE", "Shading = TRUE"))
    (case / "out" / "dhsvm" / "input" / "dem.bin").unlink()
    assert found(case)[BUILT] == (
        FAILED, "2 of its 14 files are changed: INPUT, forcing/valley.txt; "
        "1 is missing: input/dem.bin")


def test_input_of_ef5_that_the_build_did_not_write(case):
    what = "The input of EF5 is the one that the build wrote"
    grids = sorted((case / "out" / "ef5" / "precip").iterdir())
    for path in grids[:5]:
        path.unlink()
    word, said = found(case)[what]
    assert word == FAILED
    named = ", ".join(f"precip/{path.name}" for path in grids[:3])
    assert said.endswith(f"; 5 are missing: {named} and 2 more")


def test_files_that_a_model_or_somebody_adds_are_no_input(case):
    before = found(case)
    for name in "dhsvm/log", "dhsvm/input/notes.txt", "ef5/ef5.log.old":
        path = case / "out" / name
        path.write_text("...")
        os.utime(path, (0, 0))
    assert found(case) == before


def test_a_build_that_kept_no_checksums(case):
    """As those before this check did."""
    path = case / "out" / "build.sha256"
    lines = path.read_text().splitlines(keepends=True)
    path.write_text("".join(line for line in lines if "  dhsvm/" in line))
    said = found(case)
    assert said[BUILT][0] == PASSED
    assert said["The input of EF5 is the one that the build wrote"] == (
        OPEN, "build.sha256 names no file of it")
    path.unlink()
    assert found(case)[BUILT] == (
        OPEN, "build.sha256 is missing. The build keeps the checksums of the "
        "input there")


@pytest.mark.parametrize("key, value, said", [
    ("Model End", "06/01/2016-12:00",
     "18 of 24 steps, for its input asks for 18"),
    ("Model End", "06/02/2016-18:00",
     "24 of 24 steps, but its input asks for 48"),
    ("Model Start", "05/31/2016-18:00",
     "24 of 24 steps, but its input asks for 25")])
def test_input_for_another_time_than_that_of_the_configuration(
        case, key, value, said):
    """The run is whole by what its input asks for."""
    by_hand(case, "dhsvm/INPUT", lambda text: re.sub(
        rf"(?m)^({key} = )\S+", rf"\g<1>{value}", text))
    flows = {"outlet_1": WAVE[:18] if said.startswith("18") else WAVE}
    run_dhsvm(case / "out" / "dhsvm", flows)
    checked = found(case)
    assert checked[ENDS] == (FAILED, said)
    # its balance is there, so what came in is told beside what the case has
    assert checked[GOT] == (PASSED, "4.50 mm, and the case has 4.51 mm")


def test_input_with_another_step(case):
    """As many steps, and three times the time."""
    by_hand(case, "dhsvm/INPUT", lambda text: re.sub(
        r"(?m)^(Time Step = )\S+", r"\g<1>3", re.sub(
            r"(?m)^(Model End = )\S+", r"\g<1>06/03/2016-16:00", text)))
    run_dhsvm(case / "out" / "dhsvm")
    output = case / "out" / "dhsvm" / "output"
    streamflow(output / "Streamflow.Only", {"outlet_1": WAVE},
               step=3 * HOUR)
    later(output, case / "out" / "dhsvm")
    assert found(case)[ENDS] == (
        FAILED, "24 of 24 steps, but a step of its input has 3 h and one of "
        "the configuration 1 h")


def test_input_that_begins_at_another_time(case):
    """As many steps, on a clock that is another one."""
    by_hand(case, "dhsvm/INPUT", lambda text: text.replace(
        "Time Zone Meridian = -75", "Time Zone Meridian = 0"))
    run_dhsvm(case / "out" / "dhsvm")
    assert found(case)[ENDS] == (
        FAILED, "24 of 24 steps, but its input begins at 2016-05-31 19:00 UTC "
        "and the time of the configuration at 2016-06-01 00:00 UTC")


# ---------------------------- the numbers -----------------------------
def test_a_flow_that_none_can_be(case):
    run_dhsvm(case / "out" / "dhsvm", {
        "outlet_1": np.where(np.arange(STEPS) == 5, -1, WAVE)})
    assert found(case)[LEAVES] == (FAILED, "below 0 in 1 step")
    run_ef5(case / "out" / "ef5", {"outlet": -WAVE})
    assert found(case)["The flow of EF5"] == (FAILED, "below 0 in 24 steps")
    # at any place that is compared, not at the outlet alone
    both = {"outlet_1": WAVE,
            "reach_35": np.where(np.arange(STEPS) > 21, -1, WAVE)}
    run_dhsvm(case / "out" / "dhsvm", both)
    streamflow(case / "before.txt", both)
    report(case, flow(points=[{"reach": reach, "column": column} for
                              reach, column in zip(("outlet", 35), both)]))
    assert found(case)[LEAVES] == (FAILED, "below 0 in 2 steps")


def test_a_flow_that_is_not_that_of_the_outlet(case):
    run_dhsvm(case / "out" / "dhsvm", {"reach_12": WAVE})
    assert found(case)[LEAVES] == (OPEN, "it has left none at the outlet")


@pytest.mark.parametrize("times, word, leaves", [
    (0.5, FAILED, "0.341"), (100, FAILED, "68.193"),
    (1.005, PASSED, "0.685"), (1.01, FAILED, "0.689"),
    (0.99, FAILED, "0.675")])
def test_a_flow_that_does_not_go_with_the_balance(case, times, word, leaves):
    """Half of the water, or a hundred times as much, leaves by the file from
    which the report takes the flow: the other lines have nothing against it
    (the third review of the report)."""
    output = case / "out" / "dhsvm" / "output"
    streamflow(output / "Streamflow.Only", {"outlet_1": times * WAVE})
    later(output, output.parent)
    said = found(case)
    assert said[THROUGH] == (word, f"{leaves} mm leave them, and by the "
                             "balance it is 0.682 mm")
    assert {said[key][0] for key in (LEAVES, MASS, SAYS, GOT, ENDS)} == {
        PASSED}


def test_a_flow_of_nothing_in_a_run_of_little_water(case):
    """The limit has to be less than all of that water (review of #79)."""
    dhsvm = case / "out" / "dhsvm"
    streamflow(dhsvm / "output" / "Streamflow.Only", {"outlet_1": 0 * WAVE})
    later(dhsvm / "output", dhsvm)
    assert found(case)[THROUGH] == (
        FAILED, "0.000 mm leave them, and by the balance it is 0.682 mm")


@pytest.mark.parametrize("lost, word", [
    (0.0049, PASSED), (0.0051, FAILED), (-0.0049, PASSED),
    (-0.0051, FAILED)])
def test_water_that_a_network_loses_or_makes(case, lost, word):
    run_dhsvm(case / "out" / "dhsvm", lost=lost)
    said = found(case)
    assert said[THROUGH][0] == word and said[MASS][0] == PASSED


def test_the_water_of_all_outlets(case, monkeypatch):
    """The balance is that of all of them together."""
    def of_two(folder):
        read = read_case(folder)
        reaches, outlets = read.network.reaches, read.network.outlets
        main, other = outlets.reach_id.iloc[0], reaches.reach_id.iloc[0]
        assert main != other and len(outlets) == 1
        return replace(read, network=replace(
            read.network, reaches=reaches.assign(
                downstream_id=reaches.downstream_id.where(
                    reaches.reach_id != other, 0)),
            outlets=pd.concat([outlets, outlets.assign(
                reach_id=other, drainage_area=1e5)], ignore_index=True)))
    monkeypatch.setattr("casewright.report.look.read_case", of_two)
    dhsvm = case / "out" / "dhsvm"
    run_dhsvm(dhsvm, {"outlet_1": 0.2 * WAVE, "outlet_2": WAVE})
    assert found(case)[THROUGH] == (
        PASSED, "0.818 mm leave them, and by the balance it is 0.818 mm")
    # one of them alone is not all, and nobody knows of the other
    run_dhsvm(dhsvm, {"outlet_2": WAVE})
    assert found(case)[THROUGH] == (
        OPEN, "nobody can say: Streamflow.Only lacks the flow of an outlet")


def test_water_of_which_nobody_knows(case):
    """The files that say what lies between the two are large, or a case does
    not ask for them, so they can be gone."""
    output = case / "out" / "dhsvm" / "output"
    (output / "Stream.Flow").unlink()
    first = "Stream.Flow does not have the flow of the first step"
    assert found(case)[THROUGH] == (OPEN, f"nobody can say: {first}")
    state, = output.glob("Channel.State.*")
    state.unlink()
    assert found(case)[THROUGH] == (
        OPEN, f"nobody can say: {first} and Channel.State of the start or of "
        "the end is not there")


def test_no_water_leaves_in_the_whole_run(case):
    """That can be right, a cold start in dry weather, or wrong: somebody has
    to look."""
    run_ef5(case / "out" / "ef5", {"outlet": 0 * WAVE})
    said = found(case)
    assert said[LEAVES] == (PASSED, "none is below 0, and water leaves")
    word, text = said["The flow of EF5"]
    assert word == OPEN and text.startswith("0 at the outlet in every step. ")


@pytest.mark.parametrize("asked, rain, word", [
    (None, 4.5, PASSED), (None, 4.555, PASSED), (None, 4.565, FAILED),
    (None, 4.465, PASSED), (None, 4.455, FAILED), (None, 0, FAILED),
    (2000, 2001.9, PASSED), (2000, 1997.9, FAILED)])
def test_the_precipitation_that_dhsvm_got(case, monkeypatch, asked, rain,
                                          word):
    """The case has 4.509 mm. DHSVM keeps the weights of the stations in one
    byte each, which makes less than 0.05 mm of so little and less than 0.1%
    of the precipitation of years."""
    if asked:
        monkeypatch.setattr("casewright.report.look.for_dhsvm",
                            lambda case, rate: asked)
    run_dhsvm(case / "out" / "dhsvm", rain=rain)
    assert found(case)[GOT][0] == word


def test_a_lapse_rate_that_ends_the_precipitation(case):
    """DHSVM takes 0 where less than nothing would fall, and this check does
    not follow it there."""
    path = case / "out" / "dhsvm" / "INPUT"
    text = re.sub(r"(?m)^(Precipitation Lapse Rate *= *)\S+", r"\g<1>-0.002",
                  path.read_text())
    assert text != path.read_text()
    path.write_text(text)
    word, said = found(case)[GOT]
    assert word == OPEN and "the lapse rate" in said


# An even storm over 781,043 cells: the sum of DHSVM can be off by 2.3% of it
OFF_AS_WELL = "; with the rounding {:.3f} mm. DHSVM's sum of the " \
    "precipitation can be off by up to {} mm as well, and nobody can say by " \
    "how much, because the case may have another one"


@pytest.mark.parametrize("rain, error, asked, unknown, mass, got", [
    # the sum of the storm is off, and with it the balance
    (98.932, -9.708, 100.005, "", (PASSED, "0.0010%, 0.001 mm of 99 mm; "
                                   "with the rounding 9.708 mm"),
     (PASSED, "98.93 mm, and the case has 100.00 mm; passed only because the "
      "sum of DHSVM can be off by 2.33 mm for its rounding, and its balance "
      "adds up with what the case has")),
    # something else came in, for the balance adds up with that; or as much is
    # lost as the sum of the storm lacks, but for what was left before
    (98.932, -10.700, 100.005, "", (OPEN, "0.0809%, 0.080 mm of 99 mm"
                                    + OFF_AS_WELL.format(10.7, "2.30")),
     (FAILED, "98.93 mm, and the case has 100.00 mm. For its rounding the sum "
      "of DHSVM can be off by 2.33 mm, but then 0.993 mm of water are lost")),
    (101.0, -10.780, 100.005, "", (OPEN, "0.0000%, 0.000 mm of 101 mm"
                                   + OFF_AS_WELL.format(10.78, 2.35)),
     (FAILED, "101.00 mm, and the case has 100.00 mm. For its rounding the "
      "sum of DHSVM can be off by 2.33 mm, but then 0.995 mm of water are "
      "made")),
    # it adds up with both, as far as the mass error goes, and with neither as
    # far as the precipitation may be off: 0.4 mm are more than 0.1%
    (99.200, -10.380, 100.0, "", (PASSED, "0.4032%, 0.400 mm of 99 mm; above "
                                  "0.1%, and passed only because it is not "
                                  "above 0.5 mm; with the rounding 10.380 mm"),
     (OPEN, "99.20 mm, and the case has 100.00 mm. For its rounding the sum "
      "of DHSVM can be off by 2.33 mm, and its balance does not tell what "
      "came in")),
    # what came in by the balance is held against the limit that is told
    (98.932, -9.607, 100.005, "", (PASSED, "0.1011%, 0.100 mm of 99 mm; above "
                                   "0.1%, and passed only because it is not "
                                   "above 0.5 mm; with the rounding 9.607 mm"),
     (PASSED, "98.93 mm, and the case has 100.00 mm; passed only because the "
      "sum of DHSVM can be off by 2.33 mm for its rounding, and its balance "
      "adds up with what the case has")),
    (98.932, -9.606, 100.005, "", (PASSED, "0.1021%, 0.101 mm of 99 mm; above "
                                   "0.1%, and passed only because it is not "
                                   "above 0.5 mm; with the rounding 9.606 mm"),
     (OPEN, "98.93 mm, and the case has 100.00 mm. For its rounding the sum "
      "of DHSVM can be off by 2.33 mm, and its balance does not tell what "
      "came in")),
    # it adds up with neither: 2 mm are lost
    (98.932, -11.708, 100.005, "", (FAILED, "2.0226%, 2.001 mm of 99 mm; "
                                    "with the rounding 11.708 mm"),
     (OPEN, "98.93 mm, and the case has 100.00 mm. For its rounding the sum "
      "of DHSVM can be off by 2.33 mm, and its balance does not tell what "
      "came in")),
    # nobody can say how far the other sums are off
    (98.932, -9.708, 100.005, "no state", (
        OPEN, "9.8128%, 9.708 mm of 99 mm. It has the rounding in it, up to "
        "625.00 mm, and nobody can say how much that is: no state"),
     (OPEN, "98.93 mm, and the case has 100.00 mm. For its rounding the sum "
      "of DHSVM can be off by 2.33 mm, and its balance does not tell what "
      "came in")),
    # more than any rounding makes. So another storm came in, and nobody knows
    # how far the sum of that is off: it can be what is left, and it can hide
    # as much that is lost. Of 94.102 mm it is 2.19 at most
    (94.102, -9.898, 100.005, "", (OPEN, "0.9373%, 0.882 mm of 94 mm"
                                   + OFF_AS_WELL.format(9.898, 2.19)),
     (FAILED, "94.10 mm, and the case has 100.00 mm")),
    (94.102, -10.778, 100.005, "", (OPEN, "0.0021%, 0.002 mm of 94 mm"
                                    + OFF_AS_WELL.format(10.778, 2.19)),
     (FAILED, "94.10 mm, and the case has 100.00 mm")),
    (200.0, -10.780, 100.005, "", (OPEN, "0.0000%, 0.000 mm of 200 mm"
                                   + OFF_AS_WELL.format(10.78, 4.66)),
     (FAILED, "200.00 mm, and the case has 100.00 mm")),
    # but not more than that: 0.5 and 2.2584 mm of 97 mm
    (97.000, -13.538, 100.005, "", (OPEN, "2.8433%, 2.758 mm of 97 mm"
                                    + OFF_AS_WELL.format(13.538, 2.26)),
     (FAILED, "97.00 mm, and the case has 100.00 mm")),
    (97.000, -13.539, 100.005, "", (FAILED, "2.8443%, 2.759 mm of 97 mm; with "
                                    "the rounding 13.539 mm"),
     (FAILED, "97.00 mm, and the case has 100.00 mm")),
    # and next to nothing where next to nothing came in, or nothing at all
    (10.0, -11.516, 100.005, "", (FAILED, "7.3600%, 0.736 mm of 10 mm; with "
                                  "the rounding 11.516 mm"),
     (FAILED, "10.00 mm, and the case has 100.00 mm")),
    (0.0, -11.2, 100.005, "", (PASSED, "0.420 mm, without any precipitation; "
                               "passed only because it is not above 0.5 mm; "
                               "with the rounding 11.200 mm"),
     (FAILED, "0.00 mm, and the case has 100.00 mm")),
    # what passes as the precipitation of the case is what came in: 0.53 mm
    # are lost then, and not 0.45
    (99.92, -11.23, 100.0, "", (FAILED, "0.5304%, 0.530 mm of 100 mm; with "
                                "the rounding 11.230 mm"),
     (PASSED, "99.92 mm, and the case has 100.00 mm")),
    # and what DHSVM always rounds
    (100.0, -10.8, 100.005, "", (PASSED, "0.0250%, 0.025 mm of 100 mm; with "
                                 "the rounding 10.800 mm"),
     (PASSED, "100.00 mm, and the case has 100.00 mm"))])
def test_the_sum_of_the_precipitation_is_rounded_too(looked, rain, error,
                                                     asked, unknown, mass,
                                                     got):
    off = {"start": 18.748, "end": 7.968} if not unknown else {}
    for what, said in (MASS, mass), (GOT, got):
        assert of_the_mass(looked, rain, error, asked, what, cells=781043,
                           most=625.0, unknown=unknown, **off) == said


def test_how_far_the_sum_of_the_precipitation_can_be_off(looked):
    """It rounds with each cell and with each step."""
    run = replace(looked.runs["dhsvm"], asked=1000.0, steps=8760,
                  rounding=Rounding(4276, 0.0, 0.0), balance=[
                      ("Precip/Inflow", 999.7), ("Mass Error (mm)", -0.3)])
    # 1000 x (4,276 + 8,760) x 2^-25, and half of the last digit
    assert run.rain_most == pytest.approx(0.3885 + 0.0005, abs=5e-5)
    assert run.rain_off == pytest.approx(-0.3) and run.left == -0.6
    assert replace(run, steps=24).rain_off is None      # at most 0.128 mm
    run = replace(run, rounding=None)
    assert run.rain_off is None and run.left is None


@pytest.mark.parametrize("cells, rain, error, asked, most, word, more", [
    # on a small grid another storm does not matter
    (4276, 95.0, 0.4, 100.0, None, PASSED, "; above 0.1%, and passed only "
     "because it is not above 0.5 mm; with the rounding 0.400 mm"),
    (4276, 95.0, -0.05, 100.0, None, PASSED, "; with the rounding 0.050 mm"),
    # 0.09 mm, and 0.013 that nobody knows: more than 0.1% together
    (4276, 95.0, 0.09, 100.0, None, PASSED, "; passed only because it is not "
     "above 0.5 mm; with the rounding 0.090 mm"),
    # nobody can say what came in, for the lapse rate takes more away than
    # there is. Then no two cells get the same, and no side comes before
    (781043, 95.0, 0.4, None, None, PASSED, "; above 0.1%, and passed only "
     "because it is not above 0.5 mm; with the rounding 0.400 mm"),
    # the sums of the water can be off, and that of the storm: 2.0 + 2.21 mm
    (781043, 95.0, 4.7, 100.005, 2.0, OPEN, None),
    (781043, 95.0, 4.72, 100.005, 2.0, FAILED, None),
    (781043, 100.0, 2.6, 100.005, 2.0, FAILED, None),     # and here is not
    # a balance that is none
    (781043, 95.0, np.nan, 100.005, 2.0, FAILED, None),
    (781043, 95.0, np.nan, 100.005, None, FAILED, None)])
def test_another_precipitation_than_that_of_the_case(
        looked, cells, rain, error, asked, most, word, more):
    off = {"unknown": "no state"} if most else {"start": 0.0, "end": 0.0}
    said, text = of_the_mass(looked, rain, error, asked, cells=cells,
                             most=most, **off)
    assert said == word
    if more:
        assert text == f"{100 * abs(error) / rain:.4f}%, {abs(error):.3f} " \
            f"mm of 95 mm{more}"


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
    said = found(case)
    assert said[WADER] == (FAILED, f"3 errors of {CLOCK}, {FLATS}")
    # a warning need be no mistake, but somebody has to look at it
    assert said[WARNINGS] == (OPEN, f"3 warnings of {FLATS}. Nobody has "
                              "said why they are accepted")
    ask(case, DHSVM_NET_014=(0, 8))
    said = found(case)
    assert said[WADER] == (PASSED, "none in 40 rules")
    assert said[WARNINGS][0] == OPEN


def test_a_finding_of_wader_that_is_listed(case):
    listed = [{"rule": FLATS, "errors": 2, "says": says(FLATS),
               "reason": "flats of the DEM"}]
    report(case, expected_findings=listed)
    ask(case, DHSVM_NET_014=(2, 0))
    said = found(case)
    # the row that has nothing against it says that there are some
    assert said[WADER] == (PASSED, "none in 40 rules. 2 errors are known: "
                           + FLATS)
    assert said[WARNINGS] == (PASSED, "none in 40 rules")
    assert said[KNOWN] == (PASSED, "2 errors of 1 rule, as listed")
    ask(case, DHSVM_NET_014=(3, 0))
    assert found(case)[WADER] == (FAILED, f"1 error of {FLATS}. 2 errors are "
                                  f"known: {FLATS}")
    ask(case)                           # it does not come
    assert found(case)[KNOWN] == (FAILED, f"not as listed: {FLATS}")
    ask(case, DHSVM_NET_014=(1, 0))
    assert found(case)[KNOWN][0] == FAILED
    # as many, and another thing
    ask(case, DHSVM_NET_014=(2, 0), words={FLATS: "no channel at all"})
    said = found(case)
    assert said[KNOWN] == (FAILED, f"not as listed: {FLATS}")
    assert said[WADER] == (FAILED, f"2 errors of {FLATS}")


def test_known_errors_and_warnings_of_several_rules(case):
    listed = [{"rule": rule, **numbers, "says": says(rule), "reason": "so"}
              for rule, numbers in ((CLOCK, {"errors": 1}),
                                    (FLATS, {"warnings": 8}))]
    report(case, expected_findings=listed)
    ask(case, DHSVM_CFG_001=(1, 0), DHSVM_NET_014=(0, 8))
    said = found(case)
    assert said[WADER] == (PASSED, "none in 40 rules. 1 error is known: "
                           + CLOCK)
    assert said[WARNINGS] == (PASSED, "none in 40 rules. 8 warnings are "
                              f"known: {FLATS}")
    assert said[KNOWN] == (PASSED, "1 error and 8 warnings of 2 rules, as "
                           "listed")


def test_wader_was_asked_for_some_of_its_rules(case):
    """What was not looked at is not in order."""
    ask(case, rules=(CLOCK, FLATS))
    said = found(case)
    for what in WADER, WARNINGS:
        assert said[what] == (
            OPEN, "none in 2 rules, and the answer lacks 38 of the 40 that "
            "this report knows, such as DHSVM-CFG-002")
    ask(case, rules=(CLOCK, FLATS), DHSVM_NET_014=(1, 0))
    said = found(case)
    assert said[WADER] == (
        FAILED, f"1 error of {FLATS}; the answer lacks 38 of the 40 that this "
        "report knows, such as DHSVM-CFG-002")
    assert said[WARNINGS][0] == OPEN
    ask(case, rules=())
    assert found(case)[WADER][0] == OPEN
    ask(case, rules=(*RULES, "DHSVM-NET-999"))     # a newer one
    assert found(case)[WADER] == (PASSED, "none in 41 rules")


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
    assert found(case)[BEFORE] == (FAILED, "largest difference +6.38% (all), "
                                   "in 23 of 24 h")
    before(case, 1.06 * WAVE)
    assert found(case)[BEFORE] == (FAILED, "largest difference -5.66% (all), "
                                   "in 23 of 24 h")


def test_the_volume_says_nothing_of_the_days(case):
    """So the efficiency of the days stands beside it."""
    def change(seen):
        place, = seen.flows[0].places
        seen.flows[0] = replace(seen.flows[0], places=(replace(
            place, measures={**place.measures, "volume": 0.05,
                             "winter": -0.04, "nse": -0.2937},
            years={}),))
    assert judged(case, change)[BEFORE] == (
        PASSED, "largest difference +0.05% (all), in 23 of 24 h; daily NSE "
        "-0.2937")


def test_a_flow_that_covers_a_part_of_the_time(case):
    """Within the limit nobody knows the rest; beyond it is beyond it."""
    # the first of the 24 steps has no number
    rest = ", for the rest is not in both flows"
    before(case, 0.98 * WAVE[:13])
    assert found(case)[BEFORE] == (
        OPEN, "largest difference +2.04% (all), in 12 of 24 h" + rest)
    before(case, 0.9 * WAVE[:13])
    assert found(case)[BEFORE] == (
        FAILED, "largest difference +11.11% (all), in 12 of 24 h" + rest)
    before(case, WAVE, START + 10 * STEPS * HOUR)
    assert found(case)[BESIDE] == (
        OPEN, "no step of the outlet is in both flows")


def test_a_run_that_ended_early_is_not_compared_as_a_whole(case):
    before(case, 0.98 * WAVE)
    output = case / "out" / "dhsvm" / "output"
    streamflow(output / "Streamflow.Only", {"outlet_1": WAVE[:10]})
    later(output, output.parent)
    assert found(case)[BEFORE] == (
        OPEN, "largest difference +2.04% (all), in 9 of 24 h, less than half "
        "of the run, for the rest is not in both flows")


@pytest.mark.parametrize("days, word, said", [
    (1.9, PASSED, "in 23 of 45.6 h"), (1.95, OPEN, "in 23 of 46.8 h, less "
                                       "than half of the run"),
    (2, OPEN, "in 0.9 of 2 days, less than half of the run"),
    (365, OPEN, "in 0.9 of 365 days, less than half of the run")])
def test_less_than_half_of_the_run_is_compared(case, days, word, said):
    """report.leave_out_days can be so large that hardly a day is left. That
    is not the run, and the page says how much it is (N2 of the second
    review)."""
    def change(seen):
        place, = seen.flows[0].places
        assert place.found.shared == place.found.asked
        seen.flows[0] = replace(seen.flows[0], places=(replace(
            place, length=timedelta(days=days)),))
    assert judged(case, change)[BEFORE] == (
        word, f"largest difference +2.04% (all), {said}")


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
    for more, winter, word, said in (
            (-5.01, 2.0, FAILED, "-5.01% (2017)"),
            (4.0, 5.5, FAILED, "+5.50% (November to March)"),
            (-5.0, 2.0, PASSED, "-5.00% (2017)")):
        made = judged(case, change)
        assert made[BEFORE] == (word, f"largest difference {said}, in 23 of "
                                "24 h")
        assert not [what for what in made if "reach 7" in what]


@pytest.mark.parametrize("years, winter, limit", [
    ({"2016": 1.0, "2017": 1.0}, 2.0,
     "within 5%: all, each year, November to March"),
    ({"2016": 1.0}, 2.0, "within 5%: all, November to March"),
    # in the time that is compared there is no winter
    ({"2016": 1.0}, None, "within 5%: all")])
def test_the_limit_names_only_what_there_is(case, years, winter, limit):
    seen = look(path_of(case))
    place, = seen.flows[0].places
    seen.flows[0] = replace(seen.flows[0], places=(replace(
        place, years=years, measures={**place.measures, "winter": winter}),))
    assert [check.limit for check in checks(seen)
            if check.what == BEFORE] == [limit]


def test_a_flow_that_cannot_be_compared(case):
    before(case, WAVE, column="outlet_2")
    assert found(case)[BESIDE] == (OPEN,
                                   "before.txt has no column outlet_1")
    (case / "before.txt").unlink()
    word, said = found(case)[BESIDE]
    assert word == OPEN and "cannot be read" in said
    before(case, WAVE)
    report(case, flow(points=[{"reach": 999, "column": "outlet_1",
                               "limit_pct": 5}]))
    assert found(case)[BESIDE] == (OPEN, "the case has no reach 999")
    report(case, flow(points=[{"reach": 1, "column": "outlet_1",
                               "limit_pct": 5}]))
    word, said = found(case)[BESIDE]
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
    said, place = found(case), "the outlet (3.39 km\N{SUPERSCRIPT TWO})"
    for model, hours in ("DHSVM", 23), ("EF5", 24):
        assert said[f"The volume of the flow of {model} beside the gauge, "
                    f"{place}"] == (PASSED, "largest difference +2.04% (all), "
                                    f"in {hours} of 24 h")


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


def test_a_basin_at_the_edge_of_the_elevation_map(case):
    """Nobody can say from the map what lies beyond it."""
    assert found(case)[EDGE] == (PASSED, "no cell of it is at the edge")

    def change(seen):
        seen.manifest["checks"]["basin.outline"]["found"][
            "touches_the_edge_of_the_dem"] = True
        if cells:               # the map ends north of its first row
            known = seen.case.fields["elevation"].values
            top = np.flatnonzero(
                (seen.case.fields["basin_mask"].values == 1).any(axis=1))[0]
            known[:top] = np.nan
    said = (". Somebody has to say whether a part of the basin is missing "
            "there")
    cells = False
    assert judged(case, change)[EDGE] == (OPEN, "it touches the edge" + said)
    cells = True
    word, text = judged(case, change)[EDGE]
    assert word == OPEN and re.fullmatch(
        rf"it touches the edge with (\d+) cells?: \1 in the north{said}",
        text)


@pytest.mark.parametrize("there, word, said", [
    ((0, 0.0, 0.0), PASSED, "no two tiles meet in it"),
    ((23964, 0.0, 0.0), PASSED, "at most 0.00 m, in 23,964 cells"),
    ((1, 0.1, 0.1), PASSED, "at most 0.10 m, in 1 cell"),
    ((5699, 0.159, 1.245), OPEN,
     "at most 1.25 m, and 0.16 m in the median, in 5,699 cells. Somebody has "
     "to say whether there is a step in the terrain"),
    # Salt Spring in California: the two agree, but for a part of the line
    ((9556, 0.04, 4.05), OPEN,
     "at most 4.05 m, and 0.04 m in the median, in 9,556 cells. Somebody has "
     "to say whether there is a step in the terrain")])
def test_two_tiles_of_the_elevation_map(case, there, word, said):
    """The build knows it of the map of 3DEP. A file of the user says nothing
    of tiles."""
    what = "Two tiles of the elevation map fit together in the basin"
    assert what not in found(case)

    def change(seen):
        seen.manifest["checks"]["dem.tiles"] = {
            "found": dict(zip(("cells", "median", "largest"), there))}
    assert judged(case, change)[what] == (word, said)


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
    found_ = judged(case, change)[SUN]
    if word == FAILED:
        # the build went on with it, and the reader sees why at once
        assert found_ == (word, f"{said}. The configuration lets the build go "
                          "on with it and gives no reason")
        # the reason can be long, and stands with the weather
        report(case, expected_findings=[{
            "rule": CLOCK, "errors": 1, "says": says(CLOCK),
            "reason": "the case before reads it so."}])
        found_ = judged(case, change)[SUN]
        said = (f"{said}. The configuration knows of it, and part 4 has its "
                "reason")
    assert found_ == (word, said)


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
    # it is for DHSVM, by its configuration, and not for EF5
    assert said[ENDS] == (OPEN, "the case has no input of DHSVM")
    assert said["EF5 came to its end"] == (NONE, "the case is not for EF5")
    assert not [what for what in said if "that the build wrote" in what]
    assert said[WADER] == (OPEN, "report.wader names no file with its answer")
    assert said[OTHER][0] == OPEN
    assert SUN not in said and MEANS not in said


def test_a_case_with_one_model(tmp_path):
    out, path = build(tmp_path, models={"dhsvm": DHSVM})
    run_dhsvm(out / "dhsvm")
    said = found(tmp_path)
    assert said[ENDS][0] == PASSED
    assert said["EF5 came to its end"] == (NONE, "the case is not for EF5")
    # what does not apply is no check, neither done nor open
    made = checks(look(path))
    words_ = [check.word for check in made]
    assert verdict(made).startswith(
        f"Nothing that was looked at is out of order: {words_.count(PASSED)} "
        f"checks passed. {words_.count(OPEN)} checks were not done.")
    assert words_.count(NONE) == 1


def test_the_largest_difference_of_any_part_counts(case):
    """Each year and the winter have the limit too."""
    seen = look(path_of(case))
    place, = seen.flows[0].places
    place.years["2016"] = -7.25
    what = [check for check in checks(seen) if check.what == BEFORE]
    assert [(check.word, check.found) for check in what] == [
        (FAILED, "largest difference -7.25% (2016), in 23 of 24 h")]
    assert np.isclose(place.measures["volume"], 2.04)
