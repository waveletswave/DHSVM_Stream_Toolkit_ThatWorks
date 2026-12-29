"""What wader says of an input of DHSVM, and what it is expected to say.

Used by the acceptance scripts. wader finds on PNNL's Chiwawa case what is
known there and kept on purpose. EXPECTED lists it with its reason; on Camp
Branch and Arrowwood no error is expected. The list was written before the
runs of T18 (issue #69), as the maintainer decided on 2026-12-27: a finding
that is not in it fails a script, and one that does not come means that the
list is wrong. The rule for the water in a state, DHSVM-STA-003, came with a
later wader, and the warnings on the present cases were added when they had
been seen. How many rules there are is asked of wader and stands nowhere.
"""

import json
import subprocess
import sys
from typing import NamedTuple


class Expected(NamedTuple):
    """The findings of one rule on the inputs that it names. None stands for
    every engine, and for every reading of the time stamps. "pnnl" stands
    for a present case, PNNL's and that of Camp Branch, with its own network
    and its own first state, in the folder of its run."""

    basin: str
    rule: str
    engine: str | None
    stamp: str | None
    errors: int
    warnings: int
    reason: str


EXPECTED = (
    Expected("chiwawa", "DHSVM-CFG-001", None, "start", 1, 0,
             "PNNL's case reads its forcing three hours late, and a "
             "comparison with it keeps that reading"),
    Expected("chiwawa", "DHSVM-NET-014", "pyflwdir", None, 0, 8,
             "flats in PNNL's DEM, which is not changed: the water of 234 "
             "cells reaches no channel"),
    Expected("chiwawa", "DHSVM-NET-014", "grass", None, 12, 0,
             "the same, for 997 cells"),
    Expected("chiwawa", "DHSVM-NET-014", "pnnl", None, 0, 6,
             "the same, for 147 cells with PNNL's network"),
    Expected("chiwawa", "DHSVM-STA-003", "pnnl", None, 1, 3,
             "PNNL's first state: in 3,130 cells it has less than no water "
             "below the roots, which is the error. In 941 it has more than "
             "the pores hold, in 12,110 less than the field capacity below "
             "the roots, and 57.9 mm stand on the ground"),
    Expected("chiwawa", "DHSVM-NET-013", "pnnl", None, 0, 1,
             "PNNL's network has -1 for what follows its outlet, and DHSVM "
             "reads that as reach 1. The outlet has its flow all the same; "
             "only the total of the network is 0"),
    Expected("chiwawa", "DHSVM-CFG-003", "pnnl", None, 0, 2,
             "PNNL's INPUT has Precipitation Multiplier, an entry that DHSVM "
             "has not read since October 2018, and the dates of seven "
             "states, of which these runs write one"),
    Expected("camp_branch", "DHSVM-CFG-003", "pnnl", None, 0, 1,
             "its INPUT has the first of the two as well"),
    *(Expected(basin, "DHSVM-RUN-003", "pnnl", None, 0, 1,
               "wader is asked after the run, and its results are there")
      for basin in ("chiwawa", "camp_branch")))
# The rules that read the station files. The present ones of Camp Branch and
# Arrowwood are not in this repository, so of these rules the tables say only
# whether there is an error.
OF_THE_STATION_FILES = ("DHSVM-CFG-001", "DHSVM-MET-001", "DHSVM-MET-002",
                        "DHSVM-MET-003", "DHSVM-MET-004")
NOT_HERE = "camp_branch", "arrowwood"
NOT_GIVEN = "not given"


def _said(*arguments, folder=None):
    done = subprocess.run([sys.executable, "-m", "wader", *arguments,
                           "--json"], cwd=folder, capture_output=True,
                          text=True)
    if not done.stdout:
        raise SystemExit(f"wader, {folder}: {done.stderr.strip()}")
    return json.loads(done.stdout)


def rules():
    """The rules that wader has for DHSVM."""
    return {rule["id"] for rule in _said("rules", "dhsvm")}


def results(folder, workdir="."):
    """What each rule finds in the INPUT file of a folder, as wader has it.
    DHSVM is started in ``workdir``."""
    return _said("check", "dhsvm", "INPUT", "--workdir", str(workdir),
                 folder=folder)["results"]


def rows(basin, said, present_forcing=True):
    """What results() gave, as rows of a table. ``present_forcing`` is whether
    the input has the forcing that the case has now."""
    found = []
    for result in said:
        kinds = [item["severity"] for item in result["findings"]]
        row = {"basin": basin, "rule": result["rule"]["id"],
               "outcome": result["outcome"],
               "errors": kinds.count("error"),
               "warnings": kinds.count("warning"),
               "summary": result["summary"]}
        if present_forcing and basin in NOT_HERE \
                and row["rule"] in OF_THE_STATION_FILES \
                and row["outcome"] in ("pass", "fail"):
            row |= {"outcome": "an error" if row["errors"] else "no error",
                    "warnings": NOT_GIVEN, "summary": NOT_GIVEN}
        found.append(row)
    return found


def parted(table, *columns):
    """The rows of a table of several inputs, {values of these columns: the
    rows that have them}."""
    parts = {}
    for row in table:
        parts.setdefault(tuple(row[key] for key in columns), []).append(row)
    return parts


def expected(basin, engine, stamp="start"):
    """The errors and warnings of each rule that has findings on an input of
    this package. ``stamp`` is how the station files are read, None for other
    forcing than that of the case."""
    return {item.rule: (item.errors, item.warnings) for item in EXPECTED
            if item.basin == basin and item.engine in (None, engine)
            and item.stamp in (None, stamp)}


def problems(found, basin, engine, stamp="start", only=None):
    """What the rows of one input have that is not expected, and what they
    lack: rules that are missing or were not evaluated, and findings in
    another number. For an input that has files of PNNL ``only`` can name the
    rules that are looked at."""
    known, said = expected(basin, engine, stamp), {
        row["rule"]: row for row in found}
    wrong = [f"{rule} is missing" for rule in sorted(rules() - set(said))]
    for rule, row in said.items():
        errors, others = known.get(rule, (0, 0))
        if only is not None and rule not in only:
            continue
        if row["outcome"] not in ("pass", "fail", "an error", "no error"):
            wrong.append(f"{rule} was not evaluated: {row['summary']}")
        elif row["errors"] != errors or row["warnings"] not in (
                others, NOT_GIVEN):
            wrong.append(f"{rule}: {row['errors']} errors, {row['warnings']} "
                         f"warnings, not {errors} and {others}")
    return wrong
