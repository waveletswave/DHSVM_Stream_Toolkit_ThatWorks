"""The check report of four cases, each with both routing engines (T19).

    (the environment of t18_end_to_end.py: CB_*, CHI_WORK, AR_*)
    python scripts/acceptance/t19_report.py EF5 WORK [CASE ...]
        [--browser CHROMIUM] [--look] [--write FOLDER] [--reports FOLDER]

EF5 and WORK are those of t20_ef5.py, which fetches the data. The cases:

- `camp_branch_aorc`: Camp Branch in the water year 2017 with the weather of
  AORC, for DHSVM and EF5, that of t20_against_dhsvm.py. The only one that
  needs EF5.
- `chiwawa`: with the weather and the values of PNNL's example, `values` in
  t18_end_to_end.py. Its flow is compared with PNNL's case without shadows
  and without the snow of its first state, and, without a limit, with the
  same case with that snow.
- `camp_branch` and `arrowwood`: with the station files, `values` in
  t18_end_to_end.py, beside the present case.

Without a CASE it takes them all. arrowwood alone needs what begins with AR.

Each case is made as somebody makes it who has the README: its files lie in
its folder, `casewright build` runs there, wader is asked and its answer is
kept, the models run, and `casewright report` writes the report. Then the case
is made once more from the states at the end, and the report of this second
one is looked at. The criteria are those of issue #76:

1. A second call writes the same bytes. The file has no script, it loads
   nothing from elsewhere, and it is at most 2 MB.
2. It has the eleven parts. What a case does not have is named as not done.
3. report_again.py computes every number of the tables again, as printed.
4. The differences of flow are those of flow_change.csv in the record of T18.
5. MISTAKES are made on ten wet days of Camp Branch, one after the other. The
   first page says of each what the table here expects.
6. The build says which of the 16 constants of DHSVM are PNNL's, and these are
   those that report_again.py finds in PNNL's file. (That each parameter of a
   model has a line with its source is a part of 3.)
7. build.txt has every line that the build printed.
9. Laid out for paper, A4 and Letter, nothing is wider than a page, no word
   of a figure is cut at its edge, and no figure and no row of a table is
   higher than a page. This needs --browser.

Criterion 8, a reader who has nothing but the report, is no matter for a
program: docs/audit/check_report_2026_12_29.md has the questions.

The limit of the mass error is not only the 0.1% of the precipitation of the
issue, but also 1 mm. Sixteen runs of 1, 10 and 30 days on Camp Branch and
Chiwawa, when little fell and when much fell, show why (`short_runs`).

--look takes the runs that an earlier start left and looks at the reports
only. --write is for the tables of the record, and --reports for the reports
themselves. camp_branch and arrowwood have files that are not in this
repository and are not public. So there is no report of them, and the tables
have neither rain nor flow of them, and not how many checks are passed.

24 runs of DHSVM of one to three years and 16 of 1 to 30 days, four at a time,
in about 16 minutes; --look takes 4. No other script may use CB_WORK, CHI_WORK
or AR_WORK meanwhile. Exit status 1 if a criterion fails; the script stops if a
build or a run does not end well.
"""

import argparse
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
sys.path.insert(0, str(HERE))

import t18_end_to_end as t18  # noqa: E402  (looks at the environment)
import t20_against_dhsvm as against  # noqa: E402
import t20_ef5 as t20  # noqa: E402
import wader_rules  # noqa: E402
from common import BASELINE  # noqa: E402
from report_again import Case, Page, compared, table_of_flow  # noqa: E402

RECORD = HERE.parents[1] / "docs" / "audit" / "end_to_end_2026_12_28"
ENGINES, PASSES = ("pyflwdir", "grass"), ("first", "second")
AORC, WET = "camp_branch_aorc", "ten_wet_days"
PUBLIC = (AORC, "chiwawa")
PARTS = ("short", "basin", "network", "ground", "wader", "runs", "flow",
         "sources", "parameters", "again", "limits")
FAILED, OPEN = "not passed", "not done"
PAPER = {"A4": (180, 267), "Letter": (185.9, 249.4)}    # mm, inside 15 mm
MOST = 2e6                                              # bytes
PNNL = {"version": "e6f333d", "licence": "BSD 2-clause, Battelle Memorial "
        "Institute 2020, that of the repository"}
OWN = ("passed", "not_passed", "not_done")      # for the owner of the files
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
    "no_old_snow": ("PNNL's case without its old snow",
                    "DHSVM with PNNL's own input, without shadows and without "
                    "the snow of its first state"),
    "no_shadows": ("PNNL's case with its old snow",
                   "DHSVM with PNNL's own input, without shadows"),
    "present": ("the case as it is now",
                "DHSVM with the input that the earlier pipeline made")}


def configuration(basin, engine):
    """That of T18, which says where its files come from."""
    _, data = t18.configuration(basin, engine, "values")
    if basin.name == "chiwawa":
        there = "pnnl/DHSVM-PNNL, TestCase/Chiwawa"
        data["dem"] |= PNNL
        data["basin"] |= {"source": f"{there}/input/mask.bin, its outline",
                          **PNNL}
        data["soil"]["depth"] |= {"source": f"{there}/input/soild.bin",
                                  **PNNL}
        data["forcing"] |= {"source": f"{there}/LivnehForcing", **PNNL}
        for part in ("soil", "vegetation"):
            for values in data[part]["classes"].values():
                values["source"] = (f"{there}/INPUT.Chiwawa.Baseline at "
                                    f"{PNNL['version']}")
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


def ask(folder, into):
    """Ask wader about the input of DHSVM in the case at ``folder``."""
    with open(into, "w") as file:
        subprocess.run([sys.executable, "-m", "wader", "check", "dhsvm",
                        "INPUT", "--json"], cwd=folder / "out" / "dhsvm",
                       stdout=file)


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


def made(folder, data, ef5):
    """Make a case as somebody would who has the README."""
    t18.t16.empty(folder)
    (folder / "case.yaml").write_text(yaml.safe_dump(
        gathered(folder, data), sort_keys=False))
    (folder / "said.txt").write_text(told(folder, "build", "case.yaml"))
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


def section(folder, basin, engine, others):
    """The section `report` of the configuration. ``others`` are the folders
    of the other runs, whose flow is copied into that of the case."""
    if basin is None:
        return {"wader": "wader.json"}
    made_, names = {"wader": "wader.json"}, basin.names()
    expected = [{"rule": item.rule, "errors": item.errors,
                 "warnings": item.warnings, "reason": item.reason}
                for item in wader_rules.EXPECTED if item.basin == basin.name
                and item.engine in (None, engine)
                and item.stamp in (None, "start")]
    if expected:
        made_["expected_findings"] = expected
    made_["flows"] = []
    for name, limited in OTHERS[basin.name]:
        title, source = SAID_OF[name]
        flow = {"name": title, "kind": "model", "source": source,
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
    found = words(page)
    undone = {what for what, (word, _) in found.items() if word == OPEN}
    lacks = {"The flow beside another run or a gauge"} if basin is None \
        else {"EF5 came to its end"}
    need(undone == lacks, f"not done: {', '.join(undone)}")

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
            "passed": kinds.count("passed"),
            "not_passed": kinds.count(FAILED), "not_done": kinds.count(OPEN),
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


def changed_after_the_run(folder, ef5):
    """A constant is changed by hand after the run."""
    by_hand(folder, "Rain LAI Multiplier", "0.0002")


def mass_error(folder, ef5):
    """A tenth of the precipitation is missing. DHSVM made no such error here;
    the number is changed in its file."""
    path = folder / "out" / "dhsvm" / "output" / "Mass.Final.Balance"
    times, text = path.stat(), path.read_text()
    rain = float(re.search(r"Precip/Inflow \.+\s+(\S+)", text)[1])
    path.write_text(re.sub(r"(Mass Error \(mm\)\.+\s+)\S+",
                           rf"\g<1>{rain / 10:.3f}", text))
    os.utime(path, ns=(times.st_atime_ns, times.st_mtime_ns))


def not_asked(folder, ef5):
    """Nobody asked wader."""
    (folder / "wader.json").unlink()


def another_case(folder, ef5):
    """wader was asked about the same input in another folder."""
    ask(folder.with_name("good"), folder / "wader.json")


def wrong_clock(folder, ef5):
    """The meridian of DHSVM's clock is that of Greenwich, and wader is asked
    about it before the run."""
    by_hand(folder, "Time Zone Meridian", "0.0")
    ask(folder, folder / "wader.json")
    run(folder, ef5, "dhsvm")


def no_such_finding(folder, ef5):
    """The configuration lists what wader does not find here."""
    report = yaml.safe_load((folder / "case.yaml").read_text())["report"]
    configured(folder, {**report, "expected_findings": [{
        "rule": "DHSVM-NET-014", "warnings": 8, "reason": "flats"}]})


def _without(kind):
    def made_(folder, ef5):
        out = folder / "out" / "ef5"
        path = sorted((out / kind).glob("*.tif"))[100]
        path.unlink()
        shutil.rmtree(out / "output")
        (out / "output").mkdir()
        run(folder, ef5, "ef5")
    made_.__doc__ = f"A file of the folder {kind} is gone, and EF5 runs."
    return made_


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


INPUT = "Errors in the input of DHSVM that nobody expected"
MISTAKES = (            # with the line of the first page and its word
    (has_not_run, "EF5 came to its end", OPEN),
    (was_stopped, "DHSVM came to its end", FAILED),
    (changed_after_the_run, "DHSVM has read the input that is there now",
     FAILED),
    (mass_error, "The mass error of DHSVM", FAILED),
    (not_asked, INPUT, OPEN), (another_case, INPUT, OPEN),
    (wrong_clock, INPUT, FAILED),
    (no_such_finding, "Findings of wader that were expected", FAILED),
    (_without("precip"), "EF5 found the precipitation of every step", FAILED),
    (_without("pet"), "The log of EF5", FAILED),
    (no_log, "The log of EF5", OPEN),
    (half_a_flow, "The flow of DHSVM beside the run before, the outlet",
     OPEN),
    (no_flow, "The flow beside another run or a gauge", OPEN),
    (other_settings, "The configuration is the one of the build", FAILED))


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


def mistakes(folder, ef5):
    """Make each mistake in a copy of the case at ``folder``, which lies in
    the same place, and read the first page. Returns rows and what is not as
    expected."""
    def first_page():
        told(folder, "report", "case.yaml")
        return words(Page((folder / "out" / "report.html").read_text(
            encoding="utf-8")))
    good = folder.with_name("good")
    shutil.rmtree(good, ignore_errors=True)
    shutil.copytree(folder, good)
    right, rows, wrong = first_page(), [], []
    if {word for word, _ in right.values()} != {"passed"}:
        wrong.append(f"{WET}: not all is in order before a mistake is made: "
                     f"{right}")
    for make, what, word in MISTAKES:
        shutil.rmtree(folder)
        shutil.copytree(good, folder)
        make(folder, ef5)
        found = first_page()
        name = " ".join(make.__doc__.split())
        others = {key: value[0] for key, value in found.items()
                  if key != what and value[0] != "passed"}
        rows.append({"mistake": name, "check": what,
                     "word": found.get(what, ("is not there", ""))[0],
                     "found": found.get(what, ("", ""))[1],
                     "other_checks": "; ".join(
                         f"{key}: {value}" for key, value in others.items())})
        if rows[-1]["word"] != word:
            wrong.append(f"{name} {what}: {rows[-1]['word']}, not {word}")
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
    and what the report says of it. ``settings`` are those of the cases by
    name; with ``look`` the runs are there. Returns rows and what is not as
    expected."""
    def one(name, kind, days, warm):
        folder = work / "t19" / "short" / (
            f"{name}_{kind}_{days}_{'state' if warm else 'cold'}")
        if not look:
            make(folder, name, kind, days, warm)
        told(folder, "report", "case.yaml")
        word, _ = words(Page((folder / "out" / "report.html").read_text(
            encoding="utf-8")))["The mass error of DHSVM"]
        said = (folder / "out" / "dhsvm" / "output" / "Mass.Final.Balance"
                ).read_text()
        rain, error = (float(re.search(
            rf"(?m)^\s*{re.escape(key)}\s*\.+\s+(\S+)", said)[1])
            for key in ("Precip/Inflow", "Mass Error (mm)"))
        return {"case": name, "weather": kind, "days": days,
                "start": "a state" if warm else "cold",
                "precipitation_mm": rain, "mass_error_mm": error,
                "share_pct": round(100 * abs(error) / rain, 3)
                if rain else None, "word": word}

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
        configured(made(folder, data, ef5), {"wader": "wader.json"})
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(lambda job: one(*job), (
            (name, *run_) for name in settings for run_ in RUNS)))
    return rows, [f"{row['case']}, {row['days']} {row['weather']} days, "
                  f"{row['start']}: the mass error is {row['word']}"
                  for row in rows if row["word"] != "passed"]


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
    basins = {name: own(BASINS[name]) for name in names if name in BASINS}

    if not args.look:
        made_cases(names, work, ef5, basins)
        if AORC in names:
            wet_days(work, ef5)
    tables, wrong = {"reports": [], "flows": []}, []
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
    if AORC in names:
        tables["mistakes"], unlike = mistakes(
            work / "t19" / WET / "case", ef5)
        wrong += unlike
    settings = {name: against.aorc(work, ENGINES[0])[1] if name == AORC
                else configuration(basins[name], ENGINES[0])
                for name in names if name in SHORT}
    if settings:
        tables["short_runs"], unlike = short_runs(work, ef5, settings,
                                                  args.look)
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
