"""Everything that the report looks at, gathered from the folder of a case.

    standard_case/      what the build made
    build.txt           what it said, and
    build.yaml          the configuration that it read, and
    build.sha256        the checksums of the input that it wrote
    dhsvm/, ef5/        the input of the models, and what they left there
    report.html         the report itself

and from the section `report` of the configuration, which names the answer of
wader and the flows to compare with. A part that is missing or cannot be read
is kept as such, with the reason in words, for the report to say.
"""

import json
from dataclasses import dataclass, field
from datetime import timedelta
from functools import cached_property
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from casewright import constant_drop
from casewright.checksums import as_built
from casewright.config import Config, Point, load_config
from casewright.ef5.input_set import OUTLET as GAUGE
from casewright.report import runs, wader
from casewright.report.flow import (FlowError, Pair, Series, by_month,
                                    by_year, measures, pair)
from casewright.report.page import Paths, count, plain
from casewright.report.rain import for_dhsvm
from casewright.standard_case import (CASE, MANIFEST, READ, SAID, SUMS,
                                      StandardCase, read_case)

MODELS = {"dhsvm": "DHSVM", "ef5": "EF5"}
MODEL, MEASURED = "model", "gauge"      # kinds of a flow
FEW = 3                         # files that are named
WHOLE, WINTER = "all", "November to March"      # parts of the time
SIDES = (                       # of a cell: its name, rows down and right
    ("north", -1, 0), ("south", 1, 0), ("west", 0, -1), ("east", 0, 1),
    ("north", -1, -1), ("north", -1, 1), ("south", 1, -1), ("south", 1, 1))


@dataclass(frozen=True)
class Place:
    """Where a flow is compared, and what it comes to."""

    name: str                   # in words
    area: float                 # km2, what drains through it
    theirs: float | None        # km2, the same by the other flow
    limit: float | None         # %, for the volumes
    found: Pair
    length: timedelta           # of the run
    measures: dict
    years: dict
    months: dict

    @property
    def volumes(self):
        """{part of the time: the difference in it, %}, for those that the
        limit holds for and in which the other flow is not 0."""
        parts = {WHOLE: self.measures["volume"], **self.years,
                 WINTER: self.measures["winter"]}
        return {name: value for name, value in parts.items()
                if value is not None}

    @property
    def compared(self):
        """How long the time is that both flows have."""
        return self.found.shared * self.found.step

    @property
    def said(self):
        """The same in words, beside the length of the run."""
        day = timedelta(days=1)
        unit, name = (day, "days") if self.length >= 2 * day \
            else (timedelta(hours=1), "h")
        # a run without one of its steps is not there as a whole
        parts = [plain(10 * time // unit / 10)
                 for time in (self.compared, self.length)]
        return f"{parts[0]} of {parts[1]} {name}"


@dataclass(frozen=True)
class Compared:
    """The flow of a model of the case beside another one."""

    model: str                  # of the case
    name: str                   # of the other flow, without folders
    kind: str
    described: tuple = ("", "", "")     # its title, version and licence
    clock: timedelta = timedelta(0)     # on which the two are compared
    places: tuple = ()          # Place
    problem: str | None = None  # why there is nothing to compare
    named: bool = True          # by the configuration; else it is that of
    #                             the other model of the case

    def largest(self, of):
        """The place, the part of the time and the number that is furthest
        from 0, %, among those that ``of`` gives for a place as {part:
        number}; None if there is no number."""
        return max(((place, part, value) for place in self.places
                    for part, value in of(place).items()
                    if value is not None),
                   key=lambda item: abs(item[2]), default=None)


@dataclass
class Look:
    """What there is of a case."""

    path: Path                  # of the configuration
    now: str                    # its text, and
    config: Config              # what it says
    case: StandardCase
    manifest: dict
    clean: Paths                # takes the folders out of a text
    said: list | None = None    # lines; None where the file is missing
    read: str | None = None     # the text of build.yaml
    changed: list | None = None     # keys that are not as they were read
    built: dict | None = None   # {a key of MODELS: checksums.AsBuilt}
    runs: dict = field(default_factory=dict)        # {a key of MODELS: Run}
    entries: list = field(default_factory=list)     # of DHSVM's input file
    answer: wader.Answer | None = None
    no_answer: str | None = None    # why it says nothing about this input
    flows: list = field(default_factory=list)       # Compared

    @property
    def folder(self):
        return self.config.output_dir

    @property
    def clock(self):
        """That of the report: DHSVM's where it is one of the models."""
        run = self.runs.get("dhsvm")
        return run.clock if run else timedelta(0)

    @cached_property
    def drops(self):
        """Whether the area at which channels begin passes the constant drop
        test, a constant_drop.Drops."""
        return constant_drop.of_case(self.case)

    @property
    def altered(self):
        """The models whose input is not the one that the build wrote."""
        return [MODELS[key] for key, item in (self.built or {}).items()
                if not item.same]

    @property
    def judged(self):
        """The findings of wader by what was known of them, or None."""
        return self.answer and wader.judge(self.answer.rules,
                                           self.config.report.expected)


def look(path):
    """Gather what there is of the case of the configuration ``path``."""
    path = Path(path)
    config, now = load_config(path), path.read_text(encoding="utf-8")
    folder = config.output_dir
    case = read_case(folder / CASE)
    read = (folder / READ).read_text(encoding="utf-8") \
        if (folder / READ).is_file() else None
    found = Look(
        path, now, config, case, json.loads(
            (folder / CASE / MANIFEST).read_text(encoding="utf-8")),
        Paths.of(folder, path.parent, *(yaml.safe_load(text) for text
                                        in (read, now) if text)))
    if (folder / SAID).is_file():
        found.said = (folder / SAID).read_text(encoding="utf-8").splitlines()
    if read is not None:
        found.read, found.changed = read, differences(read, now)
    found.built = as_built(folder)
    reaches = {place.reach for flow in config.report.flows
               for place in flow.points} | {None}
    if (folder / "dhsvm").is_dir():
        found.entries = runs.read_input(folder / "dhsvm" / runs.INPUT)
        # its balance is that of all outlets together
        run = found.runs["dhsvm"] = runs.dhsvm(folder / "dhsvm", [
            names_of(case, reach)["dhsvm"]
            for reach in reaches | set(case.network.outlets.reach_id)])
        if run.balance:
            run.asked = for_dhsvm(case, runs.number_of(
                [item for item in found.entries
                 if item.section == "CONSTANTS"], "Precipitation Lapse Rate"))
    if (folder / "ef5").is_dir():
        found.runs["ef5"] = runs.ef5(
            folder / "ef5", [names_of(case, r)["ef5"] for r in reaches],
            found.clock)
    found.answer, found.no_answer = _answer(config.report.wader, folder)
    found.flows = [*_with_others(found), *_with_each_other(found)]
    return found


# ------------------------------ the basin ------------------------------
def at_the_edge(case):
    """The cells of the basin beside which the elevation map ends, in words
    and with the side of each, or None if there are none. A cell in a corner
    counts once."""
    known = np.pad(~np.isnan(case.fields["elevation"].values), 1)
    rows, cols = np.nonzero(case.fields["basin_mask"].values == 1)
    found = {side: 0 for side, *_ in SIDES}
    left = np.ones(len(rows), dtype=bool)
    for side, down, right in SIDES:
        here = left & ~known[rows + 1 + down, cols + 1 + right]
        found[side] += int(here.sum())
        left &= ~here
    return None if left.all() else (
        f"{count(sum(found.values()), 'cell')}: " + ", ".join(
            f"{number} in the {side}" for side, number in found.items()
            if number))


# ------------------------------ the input ------------------------------
def beside_the_build(found, key):
    """Whether the input of a model is the one that the build wrote, None if
    nobody can say, and that in words."""
    if found.built is None:
        return None, (f"{SUMS} is missing. The build keeps the checksums of "
                      "the input there")
    if key not in found.built:
        return None, f"{SUMS} names no file of it"
    item = found.built[key]
    changed, missing = len(item.changed), len(item.missing)
    text = f"none of its {count(item.files, 'file')} is changed"
    if changed:
        text = (f"{changed} of its {count(item.files, 'file')} "
                f"{_are(changed)} changed: {_some(item.changed)}")
    if missing:
        text += (f"; {missing} {_are(missing)} missing: "
                 f"{_some(item.missing)}")
    return item.same, text


def _are(number):
    return "is" if number == 1 else "are"


def _some(names):
    """The first of some names, and how many more there are."""
    more = len(names) - FEW
    return ", ".join(names[:FEW]) + (f" and {more} more" if more > 0 else "")


# -------------------------------- wader --------------------------------
def _answer(path, folder):
    """The answer of wader, and why there is none about this input."""
    if path is None:
        return None, "report.wader names no file with its answer"
    if not path.is_file():
        return None, f"there is no file {path.name}"
    if not (folder / "dhsvm").is_dir():
        return None, "the case has no input of DHSVM"
    try:
        answer = wader.read_answer(path)
    except runs.ResultError as exc:
        return None, str(exc)
    return answer, wader.about_this(answer, folder / "dhsvm")


# --------------------------- the configuration -------------------------
def differences(before, now):
    """The keys of two configurations that do not say the same. The section
    `report` does not count, for no build reads it."""
    old, new = (leaves(without_report(text)) for text in (before, now))
    return sorted(key for key in old.keys() | new.keys()
                  if old.get(key, leaves) != new.get(key, leaves))


def without_report(text):
    """What a configuration says, but for its section `report`."""
    return {key: value for key, value in (yaml.safe_load(text) or {}
                                          ).items() if key != "report"}


def leaves(data, prefix=""):
    """{a.b.c: value} of a nested mapping."""
    found = {}
    for key, value in data.items():
        if isinstance(value, dict) and value:
            found |= leaves(value, f"{prefix}{key}.")
        else:
            found[f"{prefix}{key}"] = value
    return found


# ------------------------------- the flows ------------------------------
def names_of(case, reach):
    """What the models call the flow of a reach, or of the outlet for None,
    in their output."""
    reaches = case.network.reaches
    ends = sorted(reaches.reach_id[reaches.downstream_id == 0])
    main = case.network.outlets.sort_values("drainage_area").reach_id.iloc[-1]
    reach = main if reach is None else reach
    return {"dhsvm": f"outlet_{ends.index(reach) + 1}" if reach in ends
            else f"reach_{reach}",
            "ef5": GAUGE if reach == main else f"reach_{reach}"}


def _area(case, reach):
    """What drains through the end of a reach, or through the outlet, km2;
    None where there is no such reach."""
    if reach is None:
        return float(case.network.outlets.drainage_area.max()) / 1e6
    known = case.network.reaches.set_index("reach_id").drainage_area
    return float(known[reach]) / 1e6 if reach in known.index else None


def _with_others(found):
    """The flow of the models beside those that the configuration names."""
    made = []
    for flow in found.config.report.flows:
        # a model is set beside one, a gauge beside each
        models = list(found.runs)
        for model in models[:1] if flow.kind == MODEL else models:
            made.append(_compared(found, model, flow))
        if not models:
            made.append(Compared("", found.clean(flow.name), flow.kind,
                                 flow.described,
                                 problem="the case has no input of a model"))
    return made


def _compared(found, model, flow):
    """One of them."""
    run, case = found.runs[model], found.case
    said = dict(model=MODELS[model], name=found.clean(flow.name),
                kind=flow.kind, described=flow.described, clock=flow.clock)
    if run.flow is None:
        return Compared(**said, problem=f"{MODELS[model]} has left no flow "
                                        "to compare")
    try:
        other = read_flow(flow)
        places = []
        for point in flow.points:
            name = "the outlet" if point.reach is None \
                else f"reach {point.reach}"
            area = _area(case, point.reach)
            if area is None:
                raise FlowError(f"the case has no {name}")
            own = names_of(case, point.reach)[model]
            if own not in run.flow.values:
                raise FlowError(f"{MODELS[model]} did not write the flow of "
                                f"{name}: models.{model}.output.streamflow")
            places.append(_place(name, area, point, run, own, other,
                                 point.column, flow.clock,
                                 found.config.report.leave_out))
    except (FlowError, runs.ResultError) as exc:
        return Compared(**said, problem=str(exc))
    return Compared(**said, places=tuple(places))


def _place(name, area, point, run, own, other, theirs, clock, days):
    """The flow of a run at a place beside another one, on its clock."""
    begin, end = (moment - run.clock + clock for moment in (run.begin,
                                                            run.end))
    values = run.flow.values.set_axis(run.flow.values.index - run.clock
                                      + clock)
    start = begin + timedelta(days=days)
    if not days and np.isnan(values[own].iloc[0]):
        start += run.step       # DHSVM has no number for its first step
    both = pair(Series(values, run.flow.step), other, own, theirs, start, end)
    if not both.shared:
        raise FlowError(f"no step of {name} is in both flows")
    return Place(name, area, point.area, point.limit, both, end - begin,
                 measures(both), by_year(both, begin), by_month(both))


def _with_each_other(found):
    """The flow of EF5 beside that of DHSVM at the outlet, without a
    limit."""
    if len(found.runs) < 2:
        return []
    said = dict(model="EF5", name="DHSVM", kind=MODEL, clock=found.clock,
                named=False)
    new, old = found.runs["ef5"], found.runs["dhsvm"]
    names = names_of(found.case, None)
    if any(run.flow is None or names[key] not in run.flow.values
           for key, run in found.runs.items()):
        return [Compared(**said, problem="one of the two has left no flow at "
                                         "the outlet")]
    try:
        area = _area(found.case, None)
        both = Point(None, names["dhsvm"], area)    # on the same cells
        return [Compared(**said, places=(_place(
            "the outlet", area, both, new, names["ef5"], old.flow,
            both.column, found.clock, found.config.report.leave_out),))]
    except FlowError as exc:
        return [Compared(**said, problem=str(exc))]


def read_flow(flow):
    """The series of a config.OtherFlow, m3 in each step, by the time where
    the step begins."""
    wanted = list(dict.fromkeys(point.column for point in flow.points))
    if flow.form == "dhsvm":
        table = runs.read_streamflow(flow.path, wanted)
    else:
        table = _table(flow.path, wanted)
    for name in wanted:
        if name not in table:
            raise FlowError(f"{flow.path.name} has no column {name}")
    twice = table.index[table.index.duplicated()]
    if len(twice):
        raise FlowError(f"{flow.path.name} has {twice[0]:%Y-%m-%d %H:%M} "
                        "twice, as a clock with summer time has in autumn")
    table = table.sort_index()
    if len(table) < 2:
        raise FlowError(f"{flow.path.name} has fewer than two times")
    between = np.diff(table.index)
    step = between.min()
    if (between % step).any():
        raise FlowError(f"the times in {flow.path.name} are not whole steps "
                        f"of {pd.Timedelta(step)} apart")
    step = pd.Timedelta(step).to_pytimedelta()
    if flow.form == "table":
        table = table * step.total_seconds()
        if flow.stamp == "end":
            table.index = table.index - step
    return Series(table.asfreq(step), step)


def _table(path, wanted):
    """A table with the time in its first column and m3/s in the others."""
    try:
        table = pd.read_csv(path, comment="#", index_col=0)
        table.columns = [str(name).strip() for name in table]
        table = table[[name for name in wanted if name in table]]
        index = pd.DatetimeIndex(pd.to_datetime(table.index,
                                                format="ISO8601"))
        if index.tz is not None:
            raise ValueError("a time has a time zone, and utc_offset_hours "
                             "says the clock of all of them")
        return table.astype("float64").set_axis(index)
    except (OSError, ValueError) as exc:
        raise FlowError(f"{path.name}: is not a table with times such as "
                        f"2016-10-01T06:00 and m3/s: {exc}") from exc
