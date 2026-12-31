"""The check report of four cases, each with both routing engines (T19).

    python scripts/acceptance/t19_report.py EF5 WORK [CASE ...]
        [--browser CHROMIUM] [--look] [--write FOLDER] [--reports FOLDER]

EF5 is the program built from chrimerss/EF5 at ac5b513, and WORK a folder for
the cases and for the data that they fetch, as for t20_ef5.py. The cases:

- `camp_branch_aorc`: Camp Branch in the water year 2017 with the weather of
  AORC, for DHSVM and EF5, that of t20_against_dhsvm.py. The only one that
  needs EF5.
- `chiwawa`: with the weather and the values of PNNL's example, `values` in
  t18_end_to_end.py. Its flow is compared with PNNL's case without terrain
  shading and without the snow of its first state, and, without a limit, with
  the same case with that snow.
- `camp_branch` and `arrowwood`: with the station files, `values` in
  t18_end_to_end.py, beside the present case.

Without a CASE it takes them all. camp_branch_aorc and chiwawa need nothing
that is not public. scripts/diagnostics/chiwawa_ef5/setup.sh fetches and
builds it: DHSVM, EF5, wader and PNNL's example; and it lists the packages of
Ubuntu that it needs, GRASS among them. DHSVM and the example are taken from
where setup.sh leaves them, CHI_WORK or else ~/chiwawa_ef5, and CB_DHSVM can
name another DHSVM. wader has to be installed beside casewright, with pip. Then
this makes chiwawa, which starts no EF5, in about 10 minutes:

    python scripts/acceptance/t19_report.py none ~/chiwawa_again chiwawa

camp_branch needs CB_MET and CB_GDAL_PYTHON besides, and arrowwood what begins
with AR: see t18_end_to_end.py.

Each case is made as somebody makes it who has the README: its files lie in
its folder, `casewright build` runs there, wader is asked and its answer is
kept, the models run, and `casewright report` writes the report. Then the case
is made once more from the states at the end, and the report of this second
one is looked at. The criteria are those of issue #76:

1. A second call writes the same bytes. The file has no script, it loads
   nothing from elsewhere, and it is at most 2 MB. It has neither a folder of
   this computer nor the comments of the configuration.
2. It has the eleven parts. The first page names what a case does not have, as
   not done or, for a model that the case is not made for, as what does not
   apply.
3. report_again.py computes every number of the tables again, as printed. It
   does so for the short runs below too.
4. The differences of flow are those of flow_change.csv in the record of T18.
5. MISTAKES are made one after the other, on ten wet days of Camp Branch, on
   its year, on ten wet days of Chiwawa, where wader has findings that are
   known, and on the year of Chiwawa. The first page says of each what the
   table here expects. No check has a limit for the days of a flow, so of one
   that came at another time the page has only the daily NSE.
6. The build says which of the 16 constants of DHSVM are PNNL's, and these are
   those that report_again.py finds in PNNL's file. (That each parameter of a
   model has a line with its source is a part of 3.)
7. build.txt has every line that the build printed.
9. Laid out for paper, A4 and Letter, nothing is wider than a page, no word
   of a figure is cut at its edge, and no figure and no row of a table is
   higher than a page. This needs --browser.

Criterion 8, a reader who has nothing but the report, is no matter for a
program: docs/audit/check_report_2026_12_29.md has the questions. But one can
do what the report says: the commands of part 10 are typed once in empty
folders, with the configurations of that part and, where it says that they
have to be, the files that they name. Every file that a model reads or writes,
and every line of the report but for its times, has to come out as it was
(`by_its_report`). That is done for camp_branch_aorc, and for a day of Chiwawa
after a run whose output somebody has moved or given another name, or that
starts from a state itself (MOVED).

The mass error is taken without the rounding of DHSVM's sums, and its limit is
not only the 0.1% of the precipitation of the issue, but 0.5 mm where that is
more. Sixteen runs of 1, 10 and 30 days on Camp Branch and Chiwawa, when little
fell and when much fell, show what that is worth (`short_runs`): at most 0.002
mm may be left in each of them. Where that is above the 0.1% the report has to
say so. docs/audit/mass_error_2026_12_31.md has runs on finer grids, and those
of a DHSVM that loses water.

--look takes the runs that an earlier start left and looks at the reports
only. --write is for the tables of the record, and --reports for the reports
themselves. camp_branch and arrowwood have files that are not in this
repository and are not public. So there is no report of them, and the tables
have neither rain nor flow of them, and not how many checks are passed. Which
ones are not is printed for the owner of the files.

26 runs of DHSVM of one to three years, 16 of 1 to 30 days and 25 of a day,
four at a time, in about 23 minutes; --look takes 4. No other script may use
CB_WORK, CHI_WORK or AR_WORK meanwhile. Exit status 1 if a criterion fails; the
script stops if a build or a run does not end well.
"""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))
sys.path.insert(0, str(HERE))

from common import BASELINE, DHSVM  # noqa: E402
from common import WORK as CHI_WORK  # noqa: E402

# What two of the cases need of the owner of their files. The scripts below ask
# for a part of it at once, also where neither of the two is wanted.
OWNED = {"camp_branch": ("CB_MET", "CB_GDAL_PYTHON"),
         "arrowwood": ("AR_INPUT", "AR_CASE", "AR_MET", "AR_WORK")}
MISSING = {name: [key for key in keys if key not in os.environ]
           for name, keys in OWNED.items()}
for key, value in (("CB_DHSVM", DHSVM), ("CB_WORK", CHI_WORK / "camp_branch"),
                   ("CB_MET", "none"), ("CB_GDAL_PYTHON", "none")):
    os.environ.setdefault(key, str(value))

import t18_end_to_end as t18  # noqa: E402  (looks at the environment)
import t20_against_dhsvm as against  # noqa: E402
import t20_ef5 as t20  # noqa: E402
import wader_rules  # noqa: E402
from report_again import (Case, Page, compared,  # noqa: E402
                          of_the_runs_before)

from casewright.report.wader import KNOWN_AT, RULES  # noqa: E402

RECORD = HERE.parents[1] / "docs" / "audit" / "end_to_end_2026_12_28"
ENGINES, PASSES = ("pyflwdir", "grass"), ("first", "second")
AORC, WET = "camp_branch_aorc", "ten_wet_days"
PUBLIC = (AORC, "chiwawa")
PARTS = ("short", "basin", "network", "ground", "wader", "runs", "flow",
         "sources", "parameters", "again", "limits")
PASSED, FAILED, OPEN = "passed", "not passed", "not done"
IDLE = "does not apply"
CLOCK, EDGE, FLOWS, HEADS = (
    "The sunlight fits the clock and the place",
    "The basin lies inside the elevation map",
    "The flow beside another run or a gauge",
    "The area at which channels begin, by the constant drop test")
# What of the first page is neither passed nor does not apply, by case and
# engine. PNNL's 0.405 km2 for Chiwawa do not pass the drop test with the
# channels of pyflwdir, and those of GRASS leave too few streams on Camp
# Branch.
KNOWN = {
    (AORC, "pyflwdir"): {FLOWS: OPEN},
    (AORC, "grass"): {FLOWS: OPEN, HEADS: OPEN},
    ("chiwawa", "pyflwdir"): {CLOCK: FAILED, EDGE: OPEN, HEADS: OPEN},
    ("chiwawa", "grass"): {CLOCK: FAILED, EDGE: OPEN}}
NOTE = "a comment for nobody else, somebody@example.org"
PAPER = {"A4": (180, 267), "Letter": (185.9, 249.4)}    # mm, inside 15 mm
MOST = 2e6                                              # bytes
PNNL = {"version": "commit e6f333d of https://github.com/pnnl/DHSVM-PNNL",
        "licence": "BSD 2-clause, Copyright Battelle Memorial Institute 2020, "
        "that of the whole repository: the file may be used and passed on, "
        "changed or not, if this notice, the conditions and the disclaimer "
        "stay with it. They stand in LICENSE.txt, which was added to the "
        "repository at d9a7d10 on 2026-12-19, so e6f333d does not have it "
        "yet. The example names no other terms"}
SCRIPT = "scripts/acceptance/{}.py of casewright"
TYPED = """\
    git clone https://github.com/waveletswave/DHSVM_Stream_Toolkit_ThatWorks
    cd DHSVM_Stream_Toolkit_ThatWorks
    git checkout {commit}
    bash scripts/diagnostics/chiwawa_ef5/setup.sh
    python3.12 -m venv ~/casewright
    ~/casewright/bin/pip install -e ".[dev]" ~/chiwawa_ef5/wader
    ~/casewright/bin/python scripts/acceptance/t19_report.py \\
      """
THEN = ("On Ubuntu 24.04, with the packages that the head of "
        "scripts/diagnostics/chiwawa_ef5/setup.sh lists, these lines start "
        "it. Whoever types them needs none of the commands further down:")
VERSIONS = ("pip takes the newest numpy and the like, and the table below has "
            "the versions of this case. Nothing of it needs a file that is "
            "not public.")
PREPARED = {    # how the files of a case were made, and its runs
    "chiwawa": (
        "One script makes all of this case from PNNL's example: the files in "
        "given/, the run before, this case, the two flows of part 7 and this "
        f"page. {THEN}",
        TYPED + "none ~/chiwawa_again chiwawa",
        "setup.sh fetches the example, DHSVM at e6f333d and wader at {wader}, "
        "with which this case was made, and builds DHSVM, in about 3 minutes. "
        "The last line takes about 10 minutes on four cores. " + VERSIONS,
        "The case lies in ~/chiwawa_again/t19/chiwawa/pyflwdir/second then. "
        "The other script that parts 2, 4 and 8 name, t18_end_to_end.py, is "
        "called by this one, and nobody has to start it."),
    AORC: (
        "The two files in given/ are those of tests/fixtures/camp_branch in "
        "the repository of casewright. The README there says how they were "
        "made: two commands of GDAL cut the DEM out of a tile of 3DEP, and "
        "the polygon is the outline of the basin in an earlier DEM. The build "
        "fetches the soil, the vegetation and the weather by itself.",
        f"One script makes the run before, this case and this page. {THEN}",
        TYPED + "~/chiwawa_ef5/ef5_fork/bin/ef5 ~/camp_branch_again "
        "camp_branch_aorc",
        "setup.sh fetches DHSVM at e6f333d, EF5 at ac5b513 and wader at "
        "{wader}, with which this case was made, and builds the first two, in "
        "about 3 minutes. The last line takes about 10 minutes on four cores. "
        + VERSIONS, "The case lies in ~/camp_branch_again/t19/"
        "camp_branch_aorc/pyflwdir/second then."),
    "camp_branch": (
        "The DEM and the polygon in given/ are those of "
        "tests/fixtures/camp_branch in the repository of casewright, and the "
        "README there says how they were made. The station file is the user's "
        "own, and so is the input of the case as it is now.",
        "scripts/acceptance/t19_report.py there makes the run before, this "
        "case, the flow of part 7 and this page. Its head says how to start "
        "it."),
    "arrowwood": (
        "The DEM in given/ is that of tests/fixtures/arrowwood in the "
        "repository of casewright, and the README there says how it was made. "
        "The polygon is the outline of the basin in the case as it is now. "
        "That case and the station file are the user's own.",
        "scripts/acceptance/t19_report.py there makes the run before, this "
        "case, the flow of part 7 and this page. Its head says how to start "
        "it.")}
OWN = ("passed", "not_passed", "not_done",      # for the owner of the files
       "does_not_apply", "tables")
COLUMNS = {"all_pct": "All, %", "nov_mar_pct": "Nov to Mar, %",
           "low_flow_day_pct": "Low flow, %",
           "highest_1pct_steps_pct": "High flow, %",
           "nse_daily": "Daily NSE"}


# ----------------------------- the cases -------------------------------
def own(kind):
    """A basin of T18 with folders of its own."""
    class Basin(kind):
        task = "t19"

        def folder_of(self, run):
            return self.runs / f"t19_{run}"
    return Basin()


BASINS = {"chiwawa": t18.Chiwawa, "camp_branch": t18.CampBranch,
          "arrowwood": t18.Arrowwood}
OTHERS = {      # what the flow is set beside, and whether it has a limit
    "chiwawa": (("no_old_snow", True), ("no_shadows", False)),
    "camp_branch": (("present", True),), "arrowwood": (("present", True),)}
SAID_OF = {
    "no_old_snow": ("PNNL's case without the snow of its first state",
                    "DHSVM with PNNL's own input, but without terrain shading "
                    "(slope, aspect and shadows) and without the 76.6 mm of "
                    "snow of earlier years that its first state holds"),
    "no_shadows": ("PNNL's case with that snow",
                   "DHSVM with PNNL's own input and its first state, which "
                   "holds 76.6 mm of snow of earlier years, but without "
                   "terrain shading (slope, aspect and shadows)"),
    "present": ("the case as it is now",
                "DHSVM with the input that the earlier pipeline made")}
SAYS = {        # wader of the year of Chiwawa, by rule and engine
    ("DHSVM-CFG-001", None): "the light of the forcing lies around 15.3 h "
    "solar time; DHSVM's sun is down for 5.3% of it",
    ("DHSVM-NET-014", "pyflwdir"): "the water of 234 of 55056 basin cells "
    "(0.43%) reaches no channel; it ends in 8 places (8 routing neighbours)",
    ("DHSVM-NET-014", "grass"): "the water of 997 of 55033 basin cells "
    "(1.81%) reaches no channel; it ends in 12 places (8 routing neighbours)"}
WHY = {         # more than wader_rules.py says, for a reader of the report
    ("chiwawa", "DHSVM-CFG-001"): "PNNL's tables name each three hours by the "
    "time at which they end, and DHSVM takes it for the time at which they "
    "begin. So DHSVM gets all of the weather three hours late: the light of a "
    "day lies around 15.3 h and not around noon, 12 h. PNNL's case does so "
    "too, and the flow is compared with it, so this case keeps it. With the "
    "times read as they are meant the outlet has 0.7% less flow in the year, "
    "2.5% more from November to March, and 15% more in the highest 1% of the "
    "steps",
    ("chiwawa", "DHSVM-NET-014"): "PNNL's DEM has flats, and this case does "
    "not change it. How much of the basin has no way to a channel there "
    "depends on the program that draws the channels: 0.43% with pyflwdir and "
    "1.81% with GRASS. So 2% are allowed"}


def configuration(basin, engine):
    """That of T18, which says where its files come from. The report has the
    checksum of each file as it lies in the folder of the case, and those of
    Chiwawa are not PNNL's own: the maps are written as a GeoTIFF or a
    GeoPackage, and of the tables of the weather there is the time of the
    case."""
    _, data = t18.configuration(basin, engine, "values")
    if basin.name == "chiwawa":
        there = "PNNL's Chiwawa example, TestCase/Chiwawa"
        by = SCRIPT.format("t18_end_to_end")
        raster = (f"written as a GeoTIFF on the grid of [AREA] in its INPUT "
                  f"file ({by})")
        data["dem"] |= {"source": f"{there}/input/dem.bin, {raster}; PNNL "
                        "does not say which elevation product it is from",
                        **PNNL}
        data["basin"] |= {"source": f"{there}/input/mask.bin, its outline, "
                          f"written as a GeoPackage ({by})", **PNNL}
        data["soil"]["depth"] |= {
            "source": f"{there}/input/soild.bin, {raster}", **PNNL}
        data["forcing"] |= {
            "source": f"{there}/LivnehForcing, the 2,929 lines from "
            "1970-10-01 00 h to 1971-10-02 00 h of the file of this place; by "
            "the name of the folder the weather data of Livneh and others, a "
            "grid with cells of 1/16 of a degree, and this is one of them",
            **PNNL}
        for part in ("soil", "vegetation"):
            for values in data[part]["classes"].values():
                values["source"] = ("PNNL's TestCase/Chiwawa/INPUT.Chiwawa."
                                    "Baseline at e6f333d")
    return data


def gathered(folder, data):
    """Copy the files that a configuration names into the folder of the case,
    and name them from there."""
    if isinstance(data, list):
        return [gathered(folder, item) for item in data]
    if not isinstance(data, dict):
        return data
    found = {}
    for key, value in data.items():
        if key in ("path", "polygon"):
            target = folder / "given" / Path(value).name
            target.parent.mkdir(exist_ok=True)
            if target.exists():
                raise SystemExit(f"{value}: there is another {target.name}")
            shutil.copy(value, target)
            value = f"given/{target.name}"
        elif key == "cache_dir":
            value = os.path.relpath(value, folder)
        found[key] = gathered(folder, value)
    return found


def told(folder, *arguments):
    """Run a command of the package in a folder; return what it said."""
    done = subprocess.run([sys.executable, "-m", "casewright", *arguments],
                          cwd=folder, capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(f"{folder}: casewright {' '.join(arguments)} "
                         f"failed\n{done.stderr}")
    return done.stdout


def ask(folder, into, *more):
    """Ask wader about the input of DHSVM in the case at ``folder``."""
    with open(into, "w") as file:
        subprocess.run([sys.executable, "-m", "wader", "check", "dhsvm",
                        "INPUT", "--json", *more],
                       cwd=folder / "out" / "dhsvm", stdout=file)


def start(program, folder, *more):
    """Start a model in the folder of its input."""
    log = "ef5.log" if more[0] == "control.txt" else "log"
    with open(folder / log, "w") as file:
        return subprocess.Popen([program, *more], cwd=folder, stdout=file,
                                stderr=subprocess.STDOUT)


def run(folder, ef5, *models):
    """Run these models in the case at ``folder``, if it has them; without
    their names, all."""
    jobs = {"dhsvm": (os.environ["CB_DHSVM"], "INPUT"),
            "ef5": (ef5, "control.txt")}
    for name in models or jobs:
        program, given = jobs[name]
        if (folder / "out" / name).is_dir() and start(
                program, folder / "out" / name, given).wait():
            raise SystemExit(f"{name} stopped in {folder}")


def of_this_code():
    """The commit of this repository, whether a file of the package is
    another one than there, and whether the commit was pushed: what a build
    has to say of itself."""
    def git(*arguments):
        return subprocess.run(["git", "-C", HERE.parents[1], *arguments],
                              capture_output=True, text=True,
                              check=True).stdout.strip()
    return {"id": git("rev-parse", "HEAD"), "changed": bool(
        git("status", "--porcelain", "--", "src/casewright")),
        "public": bool(git("branch", "--remotes", "--contains", "HEAD"))}


def made(folder, data, ef5):
    """Make a case as somebody would who has the README."""
    t18.t16.empty(folder)
    (folder / "case.yaml").write_text(f"# {NOTE}\n" + yaml.safe_dump(
        gathered(folder, data), sort_keys=False))
    (folder / "said.txt").write_text(told(folder, "build", "case.yaml"))
    if built_by(folder) != of_this_code():
        raise SystemExit(f"{folder}: the manifest names the commit "
                         f"{built_by(folder)}")
    ask(folder, folder / "wader.json")
    run(folder, ef5)
    return folder


def twice(folder, data, ef5):
    """Make a case, and once more from the states at its end; return the
    folder of the second."""
    data["case"]["output_dir"] = "out"
    made(folder / "first", data, ef5)
    out, begin = folder / "first" / "out", {}
    path, = (out / "dhsvm" / "output").glob("Soil.State.*")
    begin["dhsvm"] = "dhsvm/output", path.name[len("Soil.State."):-4]
    if "ef5" in data["models"]:
        path, = (out / "ef5" / "states").glob("crest_SM_*")
        begin["ef5"] = "ef5/states", path.stem[len("crest_SM_"):]
        del data["models"]["ef5"]["parameters"]["iwu"]
    for name, (states, stamp) in begin.items():
        data["models"][name]["start"] = {"folder": f"../first/out/{states}",
                                         "stamp": stamp}
    return made(folder / "second", data, ef5)


def points_of(basin, engine):
    """The compared places of T18: the number of the reach there with this
    engine, and what drains through the place in the present case, km2."""
    known = pd.read_csv(RECORD / "points.csv").query(
        "basin == @basin.name and engine == @engine")
    return {row.point: ("outlet" if row.point == "outlet"
                        else int(row.new_reach), float(row.present_km2))
            for row in known.itertuples()}


def known_findings(basin, engine, says):
    """What wader is expected to find, as a configuration lists it.
    ``says`` has its words by rule."""
    return [{"rule": item.rule, "errors": item.errors,
             "warnings": item.warnings, "says": says[item.rule],
             "reason": WHY.get((basin, item.rule), item.reason)}
            for item in wader_rules.EXPECTED if item.basin == basin
            and item.engine in (None, engine)
            and item.stamp in (None, "start")]


def built_by(folder):
    """What the build of the case at ``folder`` says of its own code."""
    return json.loads((folder / "out" / "standard_case" / "manifest.json"
                       ).read_text())["software"]["casewright_commit"]


def section(folder, basin, engine, others):
    """The section `report` of the configuration. ``others`` are the folders
    of the other runs, whose flow is copied into that of the case."""
    made_ = {"preparation": "\n\n".join(
        PREPARED[basin.name if basin else AORC]).format(
            commit=built_by(folder)["id"][:7], wader=KNOWN_AT),
        "wader": "wader.json"}
    if basin is None:
        return made_
    names = basin.names()
    expected = known_findings(basin.name, engine, {
        rule: words_ for (rule, own_), words_ in SAYS.items()
        if own_ in (None, engine)})
    if expected:
        made_["expected_findings"] = expected
    made_["flows"] = []
    for name, limited in OTHERS[basin.name]:
        title, source = SAID_OF[name]
        flow = {"name": title, "kind": "model", "source": source,
                "version": "DHSVM at e6f333d, run by "
                + SCRIPT.format("t19_report"),
                "utc_offset_hours": basin.clock}
        columns = {point: own[0] for point, own in names.items()}
        if all(len(own) == 1 for own in names.values()):
            path = folder / "given" / f"{name}.Streamflow.Only"
            shutil.copy(others[name] / "output" / "Streamflow.Only", path)
            flow |= {"form": "dhsvm"}
        else:           # an outlet of two reaches: its flow is their sum
            path = folder / "given" / f"{name}.csv"
            columns = {point: point for point in names}
            table = t18.flow_at(others[name], names).iloc[1:] \
                / basin.step.total_seconds()
            table.index = table.index.strftime("%Y-%m-%dT%H:%M")
            table.to_csv(path, index_label="time", float_format="%.9g")
            flow |= {"form": "table", "stamp": "start"}
        flow["path"] = f"given/{path.name}"
        flow["points"] = [{
            "reach": reach, "column": columns[point],
            "drainage_area_km2": area,
            **({"limit_pct": basin.limits[point]} if limited else {})}
            for point, (reach, area) in points_of(basin, engine).items()]
        made_["flows"].append(flow)
    return made_


def configured(folder, report):
    """Give the case at ``folder`` this section `report`."""
    path = folder / "case.yaml"
    data = yaml.safe_load(path.read_text())
    path.write_text(yaml.safe_dump({**data, "report": report},
                                   sort_keys=False))


# ----------------------------- the reports -----------------------------
def words(page):
    """{what was looked at: (its word, what was found)} on the first page."""
    return {row[0]: (row[3], row[2]) for row in page.tables["checks"][1:]}


def others(found):
    """{what was looked at: its word} for what is not passed and applies."""
    return {what: word for what, (word, _) in found.items()
            if word not in (PASSED, IDLE)}


def looked_at(name, engine, folder, basin, browser):
    """Write the report of a case and look at it: a row for the table, the
    rows of report_again.py, the text, and what is not as it has to be."""
    wrong, path = [], folder / "out" / "report.html"

    def need(good, what):
        if not good:
            wrong.append(f"{name}, {engine}: {what}")
    path.unlink(missing_ok=True)
    told(folder, "report", "case.yaml")
    first = path.read_bytes()
    told(folder.parent, "report", str(folder / "case.yaml"))
    text = first.decode("utf-8")
    page = Page(text)
    need(path.read_bytes() == first, "a second call writes other bytes")
    need(len(first) <= MOST, f"has {len(first)} bytes")
    need(not re.search(r"<script|<link|<iframe|@import|url\(|\son\w+=", text),
         "is no page that stands alone")
    need(all(source.startswith("data:") for source
             in re.findall(r'\ssrc="([^"]*)"', text)), "loads something")
    need(tuple(page.parts)[1:] == PARTS, f"has the parts {[*page.parts]}")
    need(NOTE in (folder / "out" / "build.yaml").read_text(),
         "the comment is not in the configuration of the build")
    for own_ in (NOTE, str(folder.parents[2]), str(Path.home()) + "/"):
        need(own_ not in text, f"has {own_}")
    found = words(page)
    if (name, engine) in KNOWN:
        need(others(found) == KNOWN[name, engine], f"on the first page: "
             f"{others(found)}")
    else:
        print(f"{name}, {engine}, for the owner of its files: "
              f"{others(found) or 'all passed'}")
    for model, program in (("dhsvm", "DHSVM"), ("ef5", "EF5")):
        idle = found.get(f"{program} came to its end", ("",))[0] == IDLE
        need(idle != (folder / "out" / model).is_dir(),
             f"does not say whether it is for {program}")

    said, kept = ((folder / part).read_text().splitlines()
                  for part in ("said.txt", "out/build.txt"))
    need(said and said == kept, "build.txt is not what the build said")
    case = Case(folder / "case.yaml", BASELINE)
    again = compared(page, case)
    for row in again:
        wrong += [f"{name}, {engine}, {row['table']}: {text_}"
                  for text_ in row["wrong"]]
    ours = sum(row[-1] == "the same" for row in case.constants())
    note, = (line for line in kept if "models.dhsvm.constants for" in line)
    need(f"{ours} are those of PNNL's" in note,
         f"the build does not say that {ours} constants are PNNL's")
    paper = {}
    for size, (width, height) in PAPER.items() if browser else ():
        paper[size] = printed(browser, text, size, width, height)
        need(not paper[size]["wide"], f"wider than {size}: "
             f"{paper[size]['wide']}")
        need(not paper[size]["high"], f"higher than {size}: "
             f"{paper[size]['high']}")
    kinds = [word for word, _ in found.values()]
    return {"case": name, "engine": engine, "kB": round(len(first) / 1000),
            "passed": kinds.count(PASSED),
            "not_passed": kinds.count(FAILED), "not_done": kinds.count(OPEN),
            "does_not_apply": kinds.count(IDLE),
            "lines_of_the_build": len(kept),
            "tables": len(page.tables),
            "cells_again": sum(row["cells"] for row in again),
            "numbers_again": sum(row["numbers"] for row in again),
            "that_differ": sum(len(row["wrong"]) for row in again),
            "constants_of_pnnl": ours, **{
                f"pages_{size}": found_["pages"]
                for size, found_ in paper.items()}}, page, wrong


def flow_rows(name, engine, basin, page):
    """What the report says of the flow beside what the record of T18 says;
    and what is not the same."""
    known = pd.read_csv(RECORD / "flow_change.csv")
    rows, wrong = [], []
    columns = COLUMNS | {f"{year}_pct": f"{year}, %" for year in basin.years}
    for number, (other, _) in enumerate(OTHERS[name], start=1):
        head, *lines = page.tables[f"flow_{number}"]
        for line, point in zip(lines, points_of(basin, engine), strict=True):
            row = known[(known.basin == name) & (known.against == other)
                        & (known.run == f"{engine}_values")
                        & (known["pass"] == "second")
                        & (known.point == point)].iloc[0]
            said = {key: float(line[head.index(title)].replace(",", ""))
                    for key, title in columns.items()}
            same = sum(said[key] == row[key] for key in columns)
            rows.append({"case": name, "engine": engine, "against": other,
                         "point": point, **said, "numbers": len(columns),
                         "as_in_t18": same})
            if same != len(columns):
                wrong.append(f"{name}, {engine}, {point}: {said} is not "
                             f"{row[[*columns]].to_dict()}")
    return rows, wrong


def by_its_report(folder, ef5):
    """Make the case at ``folder`` again with nothing but its report, the
    files that the configuration names, and the state from which the run
    before starts, if the page says that it does not tell how to make that
    one: type what part 10 says, in empty folders. Returns a row, and what
    does not come out as it was."""
    config = yaml.safe_load((folder / "case.yaml").read_text())
    out = config["case"]["output_dir"]
    begin = next(Path(model["start"]["folder"]) for model
                 in config["models"].values() if "start" in model)
    page = Page((folder / out / "report.html").read_text(encoding="utf-8"))
    said, (run,) = page.parts["again"], of_the_runs_before(page)
    first, then, text = page.files
    root = t18.t16.empty(folder.parent.with_name(
        f"{folder.parent.name}_by_its_report"))         # as deep
    programs = root / "bin"
    programs.mkdir()
    for name, program in (("casewright", f"{sys.executable} -m casewright"),
                          ("wader", f"{sys.executable} -m wader"),
                          ("DHSVM", os.environ["CB_DHSVM"]), ("ef5", ef5)):
        (programs / name).write_text(f'#!/bin/sh\nexec {program} "$@"\n')
        (programs / name).chmod(0o755)

    home = root / folder.name
    own_ = home / run["place"] if run["place"] else root / "of its own"
    needed = re.search(r"with all of these files in the folder (.+?) beside "
                       r"it\.", said)[1]
    for name, place in (needed, home), (run["needs"], own_):
        if name:
            shutil.copytree(folder / name, place / name)
    if run["lacks"]:
        shutil.copytree(folder / run["place"] / run["lacks"],
                        own_ / run["lacks"])
    if not run["place"]:
        left = re.search("The commands leave the state in (.+?), seen from "
                         "that folder", said)[1]
        text = text.replace(f"folder: \N{HORIZONTAL ELLIPSIS}/{begin.name}",
                            f"folder: {own_ / left}")
    for name, place, text_, typed in (
            ("before_case.yaml", own_,
             yaml.safe_dump(run["data"], sort_keys=False), first),
            ("case.yaml", home, text, then)):
        (place / name).write_text(text_)
        done = subprocess.run(
            ["bash", "-e", "-c", typed], cwd=place, capture_output=True,
            text=True, env=os.environ | {"OMP_NUM_THREADS": "1", "PATH":
                                         f"{programs}:/usr/bin:/bin"})
        if done.returncode:
            return {}, [f"{folder}, by its report: {place}: {typed}\n"
                        f"{done.stderr}"]

    cases = {"the run before": [
        Path(os.path.normpath(place / begin)).parents[1]
        for place in (folder, home)], "the case": [folder / out, home / out]}
    if not run["place"]:
        cases["the run before"][1] = own_ / run["data"]["case"]["output_dir"]

    def read(which):
        """{name: checksum} of the files that the models read."""
        return {f"{case}, {name}": total for case, there in cases.items()
                for total, name in (line.split("  ", 1) for line in (
                    there[which] / "build.sha256").read_text().splitlines())}

    def written(which):
        """{name: checksum} of the files that they wrote, but for the seconds
        that EF5 took."""
        return {f"{case}, {path.relative_to(there[which])}": hashlib.sha256(
            re.sub(rb'"runTimeSeconds": [\d.]+', b"", path.read_bytes())
            ).hexdigest() for case, there in cases.items()
            for part in ("dhsvm/output", "ef5/output", "ef5/states")
            for path in (there[which] / part).rglob("*") if path.is_file()}

    def lines(which):
        """Those of the report, but for the times of the build and of the
        output."""
        text_ = (cases["the case"][which] / "report.html").read_text(
            encoding="utf-8")
        return dict(enumerate(re.sub(
            r"(?<=built on )[-\d]+|[-\d]+ [:\d]+ UTC", "", text_
            ).splitlines(), start=1))
    row, wrong = {}, []
    for what, look in (("files_that_the_models_read", read),
                       ("files_that_they_wrote", written),
                       ("lines_of_the_report", lines)):
        old, new = look(0), look(1)
        unlike = sorted(name for name in old.keys() | new.keys()
                        if old.get(name) != new.get(name))
        row |= {what: len(old), f"{what}_that_differ": len(unlike)}
        wrong += [f"{folder}, by its report: {what}: {name} is another one"
                  for name in unlike]
    return row, wrong


def looked_at_again(folder):
    """What report_again.py says of the report at ``folder``. It is a process
    of its own, for the library behind the maps does not go with threads."""
    return subprocess.run(
        [sys.executable, HERE / "report_again.py", "case.yaml", BASELINE],
        cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True)


LAST_OF_THREE = "a run that starts from a state too"
MOVED = {               # what became of the run before, a day of Chiwawa: the
    #                     folder that it was made in and its output there, the
    #                     name that this case has for that, {} for the folder
    #                     above both, and the output of this case
    "its output got another name": ("case", "out", "warm", "out"),
    "its output got another name, in another folder": (
        "first", "out", "../first/spinup", "out"),
    "its output went to another folder": ("first", "out", "../warm", "out"),
    "names with a space": (
        "case", "my runs/first", "my runs/warm", "my runs/second"),
    "both outputs beside the folder of the configuration": (
        "case", "../runs/first", "../runs/first", "../runs/second"),
    "a whole path in the configuration": (
        "first", "out", "{}/first/out", "out"),
    LAST_OF_THREE: ("first", "out", "../first/out", "out")}


def moved(work, ef5, data):
    """Make a case for each of MOVED, look at its report as at the others,
    and make it again from there. ``data`` is the configuration of Chiwawa.
    Returns rows and what is not as expected."""
    begin = datetime.fromisoformat(SHORT["chiwawa"]["wet"])
    data["period"] |= {"start": begin.isoformat(), "end": (
        begin + timedelta(days=1)).isoformat()}

    def one(job):
        number, (what, (place, output, name, own_)) = job
        root = work / "t19" / "moved" / str(number)
        name = name.format(root)

        def make(folder, output, start="cold"):
            """Make the case that writes into ``output``; return its folder
            and the date in the names of its last state."""
            new = yaml.safe_load(yaml.safe_dump(data))
            new["models"]["dhsvm"]["start"] = start
            new["case"]["output_dir"] = output
            shutil.rmtree(root / folder / "given", ignore_errors=True)
            (root / folder).mkdir(parents=True, exist_ok=True)
            (root / folder / "case.yaml").write_text(yaml.safe_dump(
                gathered(root / folder, new), sort_keys=False))
            told(root / folder, "build", "case.yaml")
            dhsvm = root / folder / output / "dhsvm"
            (root / folder / "wader.json").write_text(subprocess.run(
                [sys.executable, "-m", "wader", "check", "dhsvm", "INPUT",
                 "--json"], cwd=dhsvm, capture_output=True, text=True).stdout)
            subprocess.run([os.environ["CB_DHSVM"], "INPUT"], cwd=dhsvm,
                           check=True, stdout=subprocess.DEVNULL)
            state, = (dhsvm / "output").glob("Soil.State.*")
            return dhsvm.parent, state.name[len("Soil.State."):-4]
        t18.t16.empty(root)
        start = "cold"
        if what == LAST_OF_THREE:
            start = {"folder": "../zero/out/dhsvm/output",
                     "stamp": make("zero", "out")[1]}
        left, stamp = make(place, output, start)
        now = Path(os.path.normpath(root / "case" / name))
        if left != now:
            shutil.move(left, now)
        folder = root / "case"
        make("case", own_, {"folder": f"{name}/dhsvm/output", "stamp": stamp})
        configured(folder, {"wader": "wader.json"})
        told(folder, "report", "case.yaml")
        again_ = looked_at_again(folder)
        row, wrong = by_its_report(folder, ef5)
        return {"case": "chiwawa", "the_run_before": what, **row}, wrong + (
            [f"{folder}: {again_.stdout}"] if again_.returncode else [])
    with ThreadPoolExecutor(4) as pool:
        rows, wrong = zip(*pool.map(one, enumerate(MOVED.items(), start=1)))
    return [*rows], [text for texts in wrong for text in texts]


def printed(browser, text, size, width, height):
    """How the page is laid out for paper: what is wider than a page, or than
    its figure; what is higher than a page and must not be cut; and how many
    pages there are. The sizes are those inside the margins, mm."""
    wide, high = (round(size_ * 96 / 25.4) for size_ in (width, height))
    screen = text.replace("@media print", "@media all")
    if screen == text:
        raise SystemExit("the report has no rules for paper")
    look = f"""<style>html {{ width: {wide}px; }}</style><script>
addEventListener("load", () => {{
  const edge = document.documentElement.getBoundingClientRect().left + {wide};
  const name = item => item.tagName + " " + (item.id || (item.closest(
    "[id]") || {{}}).id || "") + ": " + item.textContent.slice(0, 40);
  const beyond = (box, frame) => box.right > frame.right + 1
    || box.left < frame.left - 1 || box.bottom > frame.bottom + 1
    || box.top < frame.top - 1;
  const wide = [...document.querySelectorAll("body *")].filter(item =>
    item.ownerSVGElement ? item.tagName === "text" && beyond(
      item.getBoundingClientRect(),
      item.ownerSVGElement.getBoundingClientRect())
    : item.getBoundingClientRect().right > edge + 1
      || item.scrollWidth > item.clientWidth + 1 && item.clientWidth);
  const high = [...document.querySelectorAll("figure, tr")].filter(item =>
    item.getBoundingClientRect().height > {high});
  const said = JSON.stringify({{wide: wide.map(name), high: high.map(name),
    rows: document.querySelectorAll("tr").length}});
  document.body.textContent = "";
  document.body.append(Object.assign(document.createElement("pre"),
    {{id: "said", textContent: said}}));
}});</script></body>"""
    paper = f"<style>@page {{ size: {size}; }}</style></body>"
    with tempfile.TemporaryDirectory() as folder:
        def chromium(more, *flags):
            path = Path(folder) / "page.html"
            path.write_text(more, encoding="utf-8")
            return subprocess.run([
                browser, "--headless", "--no-sandbox", "--disable-gpu",
                "--host-resolver-rules=MAP * ~NOTFOUND", "--hide-scrollbars",
                f"--user-data-dir={folder}/profile", *flags,
                f"file://{path}"], capture_output=True, text=True,
                check=True).stdout
        dom = chromium(screen.replace("</body>", look),
                       f"--window-size={wide + 200},2000", "--dump-dom")
        found = yaml.safe_load(re.search(
            r'<pre id="said">(.*?)</pre>', dom, re.S)[1].replace(
                "&lt;", "<").replace("&gt;", ">").replace("&amp;", "&"))
        chromium(text.replace("</body>", paper),
                 f"--print-to-pdf={folder}/page.pdf", "--no-pdf-header-footer")
        pages = len(re.findall(rb"/Type\s*/Page\b", (
            Path(folder) / "page.pdf").read_bytes()))
    if not found["rows"] or not pages:
        raise SystemExit("the browser did not lay the report out")
    return {**found, "pages": pages}


# ---------------------------- the mistakes -----------------------------
def has_not_run(folder, ef5):
    """EF5 was not started."""
    out = folder / "out" / "ef5"
    shutil.rmtree(out / "output")
    (out / "output").mkdir()
    (out / "ef5.log").unlink()


def was_stopped(folder, ef5):
    """DHSVM is killed on its way."""
    out = folder / "out" / "dhsvm"
    flow = out / "output" / "Streamflow.Only"
    shutil.rmtree(out / "output")
    (out / "output").mkdir()
    job = start(os.environ["CB_DHSVM"], out, "INPUT")
    while job.poll() is None and not (
            flow.exists() and flow.stat().st_size > 4096):
        time.sleep(0.001)
    job.kill()
    if not job.wait():
        raise SystemExit("DHSVM was faster than the hand that stops it")


def by_hand(folder, key, value):
    """Change a line of DHSVM's input file."""
    path = folder / "out" / "dhsvm" / "INPUT"
    text, count = re.subn(rf"(?m)^({re.escape(key)}\s*=\s*)[^\s#]+",
                          rf"\g<1>{value}", path.read_text())
    if count != 1:
        raise SystemExit(f"{path}: {key} is there {count} times")
    path.write_text(text)


def again(folder, ef5):
    """Ask wader about the input as it is now, and run DHSVM."""
    ask(folder, folder / "wader.json")
    run(folder, ef5, "dhsvm")


def more_rain(folder, ef5):
    """The files that DHSVM reads get twice the precipitation, before wader is
    asked and DHSVM runs."""
    for path in (folder / "out" / "dhsvm" / "forcing").iterdir():
        rows = [line.split() for line in path.read_text().splitlines()]
        path.write_text("".join(
            " ".join([*row[:-1], f"{2 * float(row[-1]):.9g}"]) + "\n"
            for row in rows))
    again(folder, ef5)


def another_soil(folder, ef5):
    """The soils get ten times the lateral conductivity in the input file of
    DHSVM, before wader is asked and DHSVM runs."""
    path = folder / "out" / "dhsvm" / "INPUT"
    path.write_text(re.sub(
        r"(?m)^(Lateral Conductivity \d+\s*=\s*)(\S+)",
        lambda found: f"{found[1]}{10 * float(found[2]):.6g}",
        path.read_text()))
    again(folder, ef5)


def ends_early(folder, ef5):
    """The input file of DHSVM asks for three days less, before wader is asked
    and DHSVM runs."""
    said = re.search(r"(?m)^Model End\s*=\s*(\S+)", (
        folder / "out" / "dhsvm" / "INPUT").read_text())[1]
    form = "%m/%d/%Y-%H:%M"
    by_hand(folder, "Model End", (datetime.strptime(
        said, form) - timedelta(days=3)).strftime(form))
    again(folder, ef5)


def another_parameter(folder, ef5):
    """The control file of EF5 gets twice the evapotranspiration, before EF5
    runs."""
    path = folder / "out" / "ef5" / "control.txt"
    text, count = re.subn(r"(?m)^KE=\S+", "KE=2", path.read_text())
    if count != 1:
        raise SystemExit(f"{path}: KE is there {count} times")
    path.write_text(text)
    once_more(folder, ef5)


def with_its_old_time(folder, ef5):
    """A constant is changed by hand after the run, and the file keeps its
    time, as it does with cp -p."""
    path = folder / "out" / "dhsvm" / "INPUT"
    times = path.stat()
    by_hand(folder, "Rain LAI Multiplier", "0.0002")
    os.utime(path, ns=(times.st_atime_ns, times.st_mtime_ns))


def weather_is_gone(folder, ef5):
    """A file of the weather of DHSVM is removed after the run."""
    min((folder / "out" / "dhsvm" / "forcing").iterdir()).unlink()


def changed_after_the_run(folder, ef5):
    """A constant is changed by hand after the run."""
    by_hand(folder, "Rain LAI Multiplier", "0.0002")


def mass_error(folder, ef5):
    """A tenth of the precipitation is missing. DHSVM made no such error here;
    the number is changed in its file."""
    path = folder / "out" / "dhsvm" / "output" / "Mass.Final.Balance"
    rain = float(re.search(r"Precip/Inflow \.+\s+(\S+)",
                           path.read_text())[1])
    in_output(path, r"(Mass Error \(mm\)\.+\s+)\S+", f"{rain / 10:.3f}")


def water_is_lost(folder, ef5):
    """5 mm less evaporate than DHSVM took out of the basin. The numbers are
    changed in its file, and the lines still add up."""
    path = folder / "out" / "dhsvm" / "output" / "Mass.Final.Balance"
    for line in (r"Total Outflow \.+", r"ET \.+", r"Mass Error \(mm\)\.+"):
        now = float(re.search(line + r"\s+(\S+)", path.read_text())[1])
        in_output(path, rf"({line}\s+)\S+", f"{now - 5:.3f}")


def soil_is_gone(folder, ef5):
    """The soil of DHSVM at the end of the run is removed."""
    path, = (folder / "out" / "dhsvm" / "output").glob("Soil.State.*")
    path.unlink()


def soil_of_the_start(folder, ef5):
    """The soil of DHSVM at the end of the run is that of its start."""
    here, there = (next((folder / "out" / "dhsvm" / place).glob(
        "Soil.State.*")) for place in ("output", "state"))
    times = here.stat()
    shutil.copyfile(there, here)
    os.utime(here, ns=(times.st_atime_ns, times.st_mtime_ns))


def in_output(path, before, number):
    """Put a number behind this text of a file, which keeps its time."""
    times = path.stat()
    text, count = re.subn(before, rf"\g<1>{number}", path.read_text())
    if not count:
        raise SystemExit(f"{path}: there is no {before}")
    path.write_text(text)
    os.utime(path, ns=(times.st_atime_ns, times.st_mtime_ns))


def odd_balance(folder, ef5):
    """999 mm flow into the channels by the balance of DHSVM, more than leaves
    by it. The number is changed in its file."""
    in_output(folder / "out" / "dhsvm" / "output" / "Mass.Final.Balance",
              r"(ChannelInt \.+\s+)\S+", "999.000")


def below_nothing(folder, ef5):
    """Less than no water leaves DHSVM in its last step. The number is changed
    in its file."""
    in_output(folder / "out" / "dhsvm" / "output" / "Streamflow.Only",
              r"(\s)\S+(?=\s*\Z)", "-1")


def _times(factor, words):
    def made_(folder, ef5):
        path = folder / "out" / "dhsvm" / "output" / "Streamflow.Only"
        times = path.stat()
        head, *lines = path.read_text().splitlines()
        for i, (stamp, *numbers) in enumerate(map(str.split, lines)):
            lines[i] = " ".join([stamp, *(
                f"{factor * float(number):.5g}" for number in numbers)])
        path.write_text("\n".join([head, *lines]) + "\n")
        os.utime(path, ns=(times.st_atime_ns, times.st_mtime_ns))
    made_.__doc__ = (f"{words} leaves DHSVM in each step. The numbers are "
                     "changed in its file.")
    return made_


def without_water(folder, ef5):
    """The flow of EF5 is 0 in every step. The numbers are changed in its
    file."""
    in_output(folder / "out" / "ef5" / "output" / "discharge.csv",
              r"(?m)(,)[^,\n]+$", "0")


def not_asked(folder, ef5):
    """Nobody asked wader."""
    (folder / "wader.json").unlink()


def another_case(folder, ef5):
    """wader was asked about the same input in another folder."""
    ask(folder.with_name("good"), folder / "wader.json")


def one_rule(folder, ef5):
    """wader was asked for one of its rules alone."""
    ask(folder, folder / "wader.json", "--rules", "NET-001")


def no_rule(folder, ef5):
    """The answer of wader has no rule."""
    path = folder / "wader.json"
    path.write_text(json.dumps({**json.loads(path.read_text()),
                                "results": []}))


def wrong_clock(folder, ef5):
    """The meridian of DHSVM's clock is that of Greenwich, and wader is asked
    about it before the run."""
    by_hand(folder, "Time Zone Meridian", "0.0")
    again(folder, ef5)


def no_such_finding(folder, ef5):
    """The configuration lists what wader does not find here."""
    report = yaml.safe_load((folder / "case.yaml").read_text())["report"]
    configured(folder, {**report, "expected_findings": [{
        "rule": "DHSVM-NET-014", "warnings": 8, "reason": "flats",
        "says": SAYS["DHSVM-NET-014", "pyflwdir"]}]})


def _without(kind):
    def made_(folder, ef5):
        sorted((folder / "out" / "ef5" / kind).glob("*.tif"))[100].unlink()
        once_more(folder, ef5)
    made_.__doc__ = f"A file of the folder {kind} is gone, and EF5 runs."
    return made_


def of_the_first_state(folder):
    """The names that the grids of a state have for the time at which EF5
    begins: what stands behind the name of a grid."""
    return "_{}_{}.tif".format(*re.search(
        r"(?m)^TIME_BEGIN=(\d{8})(\d{4})",
        (folder / "out" / "ef5" / "control.txt").read_text()).groups())


def once_more(folder, ef5):
    """Run EF5 again, which adds to an output that is there."""
    shutil.rmtree(folder / "out" / "ef5" / "output")
    (folder / "out" / "ef5" / "output").mkdir()
    run(folder, ef5, "ef5")


def a_state_by_hand(folder, ef5):
    """Somebody puts the state of another time into the folder states of a
    case that begins cold, and EF5 runs."""
    begin, states = of_the_first_state(folder), folder / "out/ef5/states"
    for path in [*states.iterdir()]:
        shutil.copy(path, states / re.sub(r"_\d{8}_\d{4}\.tif$", begin,
                                          path.name))
    once_more(folder, ef5)


def state_was_away(folder, ef5):
    """The files of the first state are elsewhere while EF5 runs, and are put
    back with their own time."""
    states, away = folder / "out" / "ef5" / "states", folder / "away"
    away.mkdir()
    for path in states.glob("*" + of_the_first_state(folder)):
        path.rename(away / path.name)
    once_more(folder, ef5)
    for path in [*away.iterdir()]:
        path.rename(states / path.name)
    away.rmdir()


def one_day_of_a_year(folder, ef5):
    """The configuration leaves 364 of the 365 days of the run out of the
    comparison."""
    report = yaml.safe_load((folder / "case.yaml").read_text())["report"]
    configured(folder, {**report, "leave_out_days": 364})


def no_log(folder, ef5):
    """Nobody kept the log of EF5."""
    (folder / "out" / "ef5" / "ef5.log").unlink()


def half_a_flow(folder, ef5):
    """The flow to compare with ends on the eighth day."""
    path = folder / "given" / "before.csv"
    lines = path.read_text().splitlines()
    path.write_text("\n".join(lines[:1 + 7 * 24]) + "\n")


def no_flow(folder, ef5):
    """There is no flow to compare with."""
    configured(folder, {"wader": "wader.json"})


def other_settings(folder, ef5):
    """The configuration was changed after the build."""
    path = folder / "case.yaml"
    data = yaml.safe_load(path.read_text())
    data["channels"]["manning_n"] = 0.06
    path.write_text(yaml.safe_dump(data, sort_keys=False))


def at_another_time(folder, ef5):
    """The flow to compare with is moved by 30 days from April to September,
    and as much water runs off as before."""
    path = folder / "given" / "no_old_snow.Streamflow.Only"
    lines = path.read_text().splitlines()
    here = [i for i, line in enumerate(lines[1:], start=1)
            if 4 <= int(line[:2]) <= 9]
    numbers = [lines[i].split(maxsplit=1)[1] for i in here]
    for i, moved in zip(here, numbers[-240:] + numbers[:-240]):  # 3 h each
        lines[i] = f"{lines[i].split()[0]} {moved}"
    path.write_text("\n".join(lines) + "\n")


ERRORS = "Errors in the input of DHSVM that nobody expected"
FINDINGS = "The known findings of wader are unchanged"
AS_BUILT = "The input of {} is the one that the build wrote"
BEGAN = "EF5 began as the configuration says"
MASS = "The mass error of DHSVM, without the rounding of its sums"
THROUGH = "What runs into the channels of DHSVM leaves them at the outlet"
BESIDE = "The volume of the flow of DHSVM beside {}, the outlet ({} " \
    "km\N{SUPERSCRIPT TWO})"
TEN, YEAR = "chiwawa_ten_days", "chiwawa_year"
MISTAKES = {            # with the line of the first page, its word and, where
    #                     it matters, what is found
    WET: (
        (more_rain, "DHSVM got the precipitation of the case", FAILED),
        (another_soil, AS_BUILT.format("DHSVM"), FAILED),
        (another_parameter, AS_BUILT.format("EF5"), FAILED),
        (with_its_old_time, AS_BUILT.format("DHSVM"), FAILED),
        (weather_is_gone, AS_BUILT.format("DHSVM"), FAILED,
         "1 is missing"),
        (changed_after_the_run,
         "No input of DHSVM is newer than its output", FAILED),
        (has_not_run, "EF5 came to its end", OPEN),
        (was_stopped, "DHSVM came to its end", FAILED),
        (ends_early, "DHSVM came to its end", FAILED,
         "its input asks for 168"),
        (mass_error, MASS, FAILED),
        (odd_balance, MASS, FAILED, "do not add up"),
        (water_is_lost, MASS, FAILED, "%, 5.0"),
        (soil_is_gone, MASS, OPEN, "Soil.State of the end is not there"),
        (soil_of_the_start, MASS, OPEN, "by the states of the end the basin "
         "holds"),
        (below_nothing, "The flow of DHSVM", FAILED),
        (without_water, "The flow of EF5", OPEN),
        (not_asked, ERRORS, OPEN), (another_case, ERRORS, OPEN),
        (one_rule, ERRORS, OPEN), (no_rule, ERRORS, OPEN),
        (wrong_clock, ERRORS, FAILED), (no_such_finding, FINDINGS, FAILED),
        (_without("precip"), "EF5 found the precipitation of every step",
         FAILED),
        (_without("pet"), "The log of EF5", FAILED),
        (a_state_by_hand, BEGAN, FAILED, "it read 4 grids of a state"),
        (no_log, "The log of EF5", OPEN),
        (half_a_flow, BESIDE.format("the run before", 3.39), OPEN),
        (no_flow, FLOWS, OPEN),
        (other_settings, "The configuration is the one of the build",
         FAILED)),
    # This flow is not compared with another one.
    AORC: ((state_was_away, BEGAN, FAILED,
            "it did not find 4 of the 4 grids"),
           (_times(0.5, "Half of the water"), THROUGH, FAILED),
           (_times(100, "A hundred times the water"), THROUGH, FAILED)),
    TEN: ((wrong_clock, FINDINGS, FAILED, "DHSVM-CFG-001"),),
    # A limit of the volume cannot see the first. So the row has to show it.
    YEAR: ((at_another_time, BESIDE.format(SAID_OF["no_old_snow"][0], 445.95),
            PASSED, "daily NSE -"),
           (one_day_of_a_year, BESIDE.format(
               SAID_OF["no_old_snow"][0], 445.95), OPEN,
            "in 1 of 365 days, less than half of the run"))}


def wet_days(work, ef5):
    """A case of ten days in which everything is in order: made, run, and with
    its own flow, as a table, to compare with."""
    folder = work / "t19" / WET / "case"
    data = t20.configuration(work, folder, "pyflwdir", *t20.WET)
    data["models"]["dhsvm"] = {
        **yaml.safe_load(against.template_text())["models"]["dhsvm"],
        "output": {"streamflow": "all"}}
    data["case"]["output_dir"] = "out"
    made(folder, data, ef5)
    flow = against.t16.flow(folder / "out" / "dhsvm").outlet_1.iloc[1:] / 3600
    pd.DataFrame({"flow": flow}).rename(
        index=lambda moment: f"{moment:%Y-%m-%dT%H:%M}").to_csv(
            folder / "given" / "before.csv", index_label="time",
            float_format="%.9g")
    configured(folder, {"wader": "wader.json", "flows": [{
        "name": "the run before", "kind": "model", "form": "table",
        "path": "given/before.csv", "utc_offset_hours": -5,
        "stamp": "start", "points": [{"reach": "outlet", "column": "flow",
                                      "limit_pct": 5}]}]})
    return folder


def mistakes(name, folder, ef5):
    """Make each mistake of MISTAKES[name] in the case at ``folder`` and read
    the first page. The case stays in its place, which the answer of wader
    names. Returns rows and what is not as expected."""
    def first_page():
        told(folder, "report", "case.yaml")
        return words(Page((folder / "out" / "report.html").read_text(
            encoding="utf-8")))
    good = folder.with_name("good")
    if good.exists():                   # an earlier start was broken off
        shutil.rmtree(folder, ignore_errors=True)
        good.rename(folder)
    shutil.copytree(folder, good)
    before, rows, wrong = first_page(), [], []
    basin = KNOWN["chiwawa", ENGINES[0]]
    known = {WET: {}, AORC: KNOWN[AORC, ENGINES[0]], YEAR: basin,
             TEN: basin | {FLOWS: OPEN}}[name]
    if others(before) != known:
        wrong.append(f"{name}: before a mistake is made: {others(before)}")
    for make, what, word, *found_ in MISTAKES[name]:
        shutil.rmtree(folder)
        shutil.copytree(good, folder)
        make(folder, ef5)
        found = first_page()
        said, text = found.get(what, ("is not there", ""))
        rows.append({"mistake": " ".join(make.__doc__.split()), "case": name,
                     "check": what, "before": before.get(what, ("", ""))[0],
                     "word": said, "found": text, "other_checks": "; ".join(
                         f"{key}: {value}" for key, (value, _) in found.items()
                         if key != what
                         and value != before.get(key, (IDLE,))[0])})
        if said != word or not all(part in text for part in found_):
            wrong.append(f"{name}, {make.__name__}: {what}: {said}, {text}")
    shutil.rmtree(folder)
    good.rename(folder)                 # as it was
    return rows, wrong


# --------------------------- short and dry runs -------------------------
SHORT = {               # the days with the least and the most rain or snow
    AORC: {"dry": "2016-10-08T00:00-05:00", "wet": "2017-05-20T00:00-05:00"},
    "chiwawa": {"dry": "1971-08-01T00:00-08:00",
                "wet": "1971-01-10T00:00-08:00"}}
RUNS = (("dry", 1, False), ("dry", 10, False), ("dry", 10, True),
        ("dry", 30, False), ("dry", 30, True), ("wet", 1, False),
        ("wet", 10, False), ("wet", 10, True))      # days; from a state


def short_runs(work, ef5, settings, look):
    """How large the mass error of DHSVM is where little or nothing falls,
    what is left of it without the rounding of its sums, and what the report
    says of that. report_again.py looks at these reports too, for a run of a
    few days lacks much of what a year has. ``settings`` are those of the
    cases by name; with ``look`` the runs are there. Returns rows and what is
    not as expected."""
    def one(name, kind, days, warm):
        folder = work / "t19" / "short" / (
            f"{name}_{kind}_{days}_{'state' if warm else 'cold'}")
        if not look:
            make(folder, name, kind, days, warm)
        configured(folder, {"wader": "wader.json"})
        told(folder, "report", "case.yaml")
        found = words(Page((folder / "out" / "report.html").read_text(
            encoding="utf-8")))
        word, text = found[MASS]
        left = float(re.search(r"([\d.]+) mm", text)[1])
        said = (folder / "out" / "dhsvm" / "output" / "Mass.Final.Balance"
                ).read_text()
        rain, error = (float(re.search(
            rf"(?m)^\s*{re.escape(key)}\s*\.+\s+(\S+)", said)[1])
            for key in ("Precip/Inflow", "Mass Error (mm)"))
        again_ = looked_at_again(folder)
        if again_.returncode:
            print(f"{folder.name}: {again_.stdout}")
        return {"case": name, "weather": kind, "days": days,
                "start": "a state" if warm else "cold",
                "precipitation_mm": rain, "mass_error_mm": error,
                "without_rounding_mm": left,
                "share_pct": round(100 * left / rain, 3)
                if rain else None, "word": word,
                "only_by_the_half_mm": "passed only because" in text,
                "got_its_precipitation": found[
                    "DHSVM got the precipitation of the case"][0],
                "numbers_again": sum(map(int, re.findall(
                    r"(?m) (\d+) numbers$", again_.stdout))),
                "all_as_printed": not again_.returncode}

    def make(folder, name, kind, days, warm):
        data = yaml.safe_load(yaml.safe_dump(settings[name]))
        begin = datetime.fromisoformat(SHORT[name][kind])
        data["period"] |= {"start": begin.isoformat(), "end": (
            begin + timedelta(days=days)).isoformat()}
        data["models"].pop("ef5", None)
        year = work / "t19" / name / ENGINES[0] / "first" / "out" / "dhsvm"
        state, = (year / "output").glob("Soil.State.*")
        data["models"]["dhsvm"]["start"] = {
            "folder": str(year / "output"),
            "stamp": state.name[len("Soil.State."):-4]} if warm else "cold"
        data["case"]["output_dir"] = "out"
        made(folder, data, ef5)
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(lambda job: one(*job), (
            (name, *run_) for name in settings for run_ in RUNS)))
    return rows, [f"{row['case']}, {row['days']} {row['weather']} days, "
                  f"{row['start']}: {row}" for row in rows if not (
                      row["word"] == row["got_its_precipitation"] == PASSED
                      and row["all_as_printed"]
                      and row["without_rounding_mm"] <= 0.002
                      and row["only_by_the_half_mm"] == (
                          row["without_rounding_mm"]
                          > 0.001 * row["precipitation_mm"]))]


# -------------------------------- all ----------------------------------
def made_cases(names, work, ef5, basins):
    """Make every case with both engines, and run what they are compared
    with, four at a time."""
    os.environ["OMP_NUM_THREADS"] = "1"
    with ThreadPoolExecutor(4) as pool:
        other, jobs = {}, []
        for name, basin in basins.items():
            present = basin.present_cases()
            other[name] = {what: pool.submit(
                t18.present_runs, basin, what, *present[what][:2], 2)
                for what, _ in OTHERS[name]}
        for name in names:
            for engine in ENGINES:
                data = against.aorc(work, engine)[1] if name == AORC \
                    else configuration(basins[name], engine)
                jobs.append(pool.submit(twice, work / "t19" / name / engine,
                                        data, ef5))
        for job in [*jobs, *(job for own_ in other.values()
                             for job in own_.values())]:
            job.result()


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    known = (AORC, *BASINS)
    parser.add_argument("ef5", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("cases", nargs="*", metavar="CASE",
                        help=f"one or more of {', '.join(known)}; all "
                        "without it")
    parser.add_argument("--browser", metavar="CHROMIUM")
    parser.add_argument("--look", action="store_true")
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    parser.add_argument("--reports", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    if set(args.cases) - set(known):
        parser.error(f"the cases are {', '.join(known)}")
    ef5, work = args.ef5.resolve(), args.work.resolve()
    names = [name for name in known if name in (args.cases or known)]
    for name in names:
        if MISSING.get(name):
            parser.error(f"{name} needs {', '.join(MISSING[name])}: see the "
                         "head of t18_end_to_end.py. These need no file of "
                         f"somebody's own: {', '.join(PUBLIC)}")
    for program in [Path(os.environ["CB_DHSVM"]), *[ef5] * (AORC in names)]:
        if not program.is_file():
            parser.error(f"there is no {program}: scripts/diagnostics/"
                         "chiwawa_ef5/setup.sh builds it")
    basins = {name: own(BASINS[name]) for name in names if name in BASINS}

    if not args.look:
        made_cases(names, work, ef5, basins)
        if AORC in names:
            wet_days(work, ef5)
    tables, wrong = {"reports": [], "flows": [], "by_its_report": []}, []
    if {*RULES} != wader_rules.rules():
        wrong.append("the report does not know the rules that wader has")
    for name in names:
        basin = basins.get(name)
        for engine in ENGINES:
            folder = work / "t19" / name / engine / "second"
            configured(folder, section(folder, basin, engine, {
                what: basin.folder_of(f"{what}_second")
                for what, _ in OTHERS.get(name, ())}))
            row, page, unlike = looked_at(name, engine, folder, basin,
                                          args.browser)
            tables["reports"].append(row)
            wrong += unlike
            if basin:
                rows, unlike = flow_rows(name, engine, basin, page)
                tables["flows"] += rows
                wrong += unlike
            if args.reports and engine == ENGINES[0] and name in PUBLIC:
                args.reports.mkdir(parents=True, exist_ok=True)
                shutil.copy(folder / "out" / "report.html",
                            args.reports / f"{name}.html")
    if AORC in names and not args.look:
        row, unlike = by_its_report(
            work / "t19" / AORC / ENGINES[0] / "second", ef5)
        tables["by_its_report"].append(
            {"case": AORC, "the_run_before": "as it was left", **row})
        wrong += unlike
    if "chiwawa" in names and not args.look:
        rows, unlike = moved(work, ef5, configuration(basins["chiwawa"],
                                                      ENGINES[0]))
        tables["by_its_report"] += rows
        wrong += unlike
    settings = {name: against.aorc(work, ENGINES[0])[1] if name == AORC
                else configuration(basins[name], ENGINES[0])
                for name in names if name in SHORT}
    if settings:
        tables["short_runs"], unlike = short_runs(work, ef5, settings,
                                                  args.look)
        wrong += unlike
    places = {}
    if AORC in names:
        places |= {WET: work / "t19" / WET / "case", AORC: work / "t19"
                   / AORC / ENGINES[0] / "second"}
    if "chiwawa" in names:
        ten = work / "t19" / "short" / "chiwawa_wet_10_cold"
        says = json.loads((ten / "wader.json").read_text())["results"]
        configured(ten, {"wader": "wader.json", "expected_findings":
                         known_findings("chiwawa", ENGINES[0], {
                             item["rule"]["id"]: item["summary"]
                             for item in says})})
        places |= {TEN: ten, YEAR: work / "t19" / "chiwawa" / ENGINES[0]
                   / "second"}
    tables["mistakes"] = []
    for name, folder in places.items():
        rows, unlike = mistakes(name, folder, ef5)
        tables["mistakes"] += rows
        wrong += unlike

    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(
            index=False, na_rep=""))
        if args.write and rows:
            args.write.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([{key: None if key in OWN and row["case"] not in
                           PUBLIC else value for key, value in row.items()}
                          for row in rows]).convert_dtypes().to_csv(
                args.write / f"{name}.csv", index=False, lineterminator="\n")
    print("\n" + ("\n".join(wrong) or "all criteria are met"))
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
