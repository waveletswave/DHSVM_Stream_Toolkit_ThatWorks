"""What a run of a model left in its folder, and whether it is a whole one.

DHSVM (source, at e6f333d; run):

- `output/Streamflow.Only` has a line for every step, with the time where the
  step begins and the water that leaves each saved reach in it, m3. The first
  step has a line without a number.
- That number stands in the first line of `output/Stream.Flow`, for all outlets
  together (channel.c:603-683): the loop that looks for the names of the
  reaches adds it up, and leaves none of them for the lines of the first step.
- `output/Mass.Final.Balance` is written after the last step alone
  (MainDHSVM.c:408). So a run without it did not come to its end. The exit
  status stands in no file.
- Below its lines DHSVM says there what it finds wrong with the water of the
  basin: soil with less than nothing in it, or more water on the ground and
  on the plants than a tenth of what came in (FinalMassBalance.c:108-119).

EF5 (source, at ac5b513; run):

- `output/results.json` is written last (Simulator.cpp:1760-1776), and
  `missingQPE` in it counts the steps without a file of the precipitation, of
  the precipitation alone.
- `output/discharge.csv` has the discharge of every gauge at the end of a
  step, m3/s. EF5 adds to it where it is there already.
- What it did not find stands in its log, if that is kept, and so do the
  grids of the state from which it began. It goes on without those that are
  not there.

Neither writes which input it had. A file of the input that is newer than the
output is one that the run did not read as it is now. One that is older says
less: another file may have been there while the model ran.
"""

import json
import re
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

from casewright.dhsvm.entries import COMMENT
from casewright.dhsvm.input_set import INPUT, OUTPUT, STATE
from casewright.dhsvm.states import CHANNEL, state_stamp
from casewright.ef5.check import (LOG, check_log, length, moment,
                                  read_control, states_in_log,
                                  version_in_log)
from casewright.ef5.input_set import CONTROL, DISCHARGE, STATES
from casewright.ef5.input_set import OUTLET as GAUGE
from casewright.ef5.terrain import EF5Error
from casewright.report.flow import Series
from casewright.report.rain import most, near
from casewright.report.storage import Rounding, rounding

BALANCE, STREAMFLOW = "Mass.Final.Balance", "Streamflow.Only"
FLOWS = "Stream.Flow"       # what runs into each reach and out of it
ERROR, RAIN = "Mass Error (mm)", "Precip/Inflow"     # lines of the first
INTO = "ChannelInt"
# How its lines add up, without roads: a line, its parts and what is taken off
# (FinalMassBalance.c:46-57). It has three decimals of each.
LINES = (("Total Inflow", (RAIN, "SnowVaporFlux"), ()),
         ("Total Outflow", ("ET", INTO, "RoadInt"), ()),
         ("Storage Change", ("Final Storage",), ("Initial Storage",)),
         (ERROR, ("Storage Change", "Total Outflow"), ("Total Inflow",)))
ADDS_UP = 0.01              # mm
NEGATIVE = "Negative soil moisture"     # what DHSVM says of it
# What the mass error of DHSVM may come to without the rounding of its sums of
# the water in the basin: a share of the precipitation or, if that is less, a
# part of a mm, because DHSVM rounds its other numbers in dry days too.
MASS_ERROR, LEAST = 0.1, 0.5        # %, mm
RESULTS = "results.json"
SECOND = timedelta(seconds=1)


class ResultError(Exception):
    """A file of a model that cannot be read; the message names it."""


@dataclass(frozen=True)
class Entry:
    """A line of the input file of DHSVM."""

    section: str
    key: str
    value: str
    remark: str = ""


@dataclass
class Run:
    """A run of a model, or that there is none."""

    model: str
    begin: datetime             # of the first step, on the model's clock
    step: timedelta
    steps: int                  # as many as the input asks for
    clock: timedelta            # how far that clock is ahead of UTC
    done: int = 0               # steps that the output has
    finished: bool = False
    written: datetime | None = None         # UTC; the output, if there is one
    newer: list = field(default_factory=list)       # files of the input
    wrong: list = field(default_factory=list)       # with the output, words
    balance: list = field(default_factory=list)     # (name, mm), of DHSVM
    rounding: Rounding | None = None        # of its sums, with a balance
    asked: float | None = None  # mm, the precipitation that the case has for
    #                             DHSVM, if anybody can say
    first: float | None = None  # m3 that leave its channels in the first step
    more: float | None = None   # m3 that they hold more at the end than at
    #                             the start. None where no file says it
    dry: int = 0                # steps for which EF5 found no precipitation
    log: list | None = None     # what the model complains of, EF5 in its log,
    #                             None if nobody kept it, and DHSVM in its
    #                             balance
    state: tuple | None = None  # the grids of a state that EF5 read when it
    #                             began, and those that it did not find, by
    #                             its log
    version: str | None = None  # of the program, by the log of EF5
    flow: Series | None = None

    @property
    def end(self):
        """Where the last step ends."""
        return self.begin + self.steps * self.step

    def of_balance(self, name):
        """A number of the balance, mm; None if it is not there."""
        return dict(self.balance).get(name)

    @property
    def rain_most(self):
        """How far DHSVM's sum of the precipitation can be off, mm, for its
        rounding, if what the case has came in."""
        return self._most(self.asked)

    def _most(self, rain):
        cells = self.rounding.cells if self.rounding else None
        return most(rain, cells or 0, self.steps)

    @property
    def rain_off(self):
        """How far DHSVM's sum of the precipitation is off, mm: what it has
        more than the case. None if nobody can say, if that is more than a
        rounding, and if it is much and the balance adds up with this sum and
        not with what the case has: then something else came in."""
        got, error = self.of_balance(RAIN), self.of_balance(ERROR)
        off = self.rounding
        if None in (got, error, self.asked, off) or off.unknown:
            return None
        more, rest = got - self.asked, error - off.change
        if abs(more) > self.rain_most or not near(got, self.asked) \
                and abs(rest) <= allowed(got) < abs(rest + more):
            return None
        return more

    @property
    def rain_unsure(self):
        """By how much DHSVM's sum of the precipitation can be off, mm, where
        nobody can say how far it is, because the case may have another one;
        else 0. Nobody can say it either where the case has none. But then the
        lapse rate takes more away than there is, and the cells get so
        different amounts that they are not all rounded to the same side."""
        got = self.of_balance(RAIN)
        if None in (got, self.asked) or self.rain_off is not None \
                or near(got, self.asked):
            return 0
        return self._most(got)

    @property
    def left(self):
        """What does not add up in the balance of DHSVM, mm, without the
        rounding of its sums, in as many digits as DHSVM writes; None if
        nobody can say. That of the precipitation is still in it where nobody
        knows it."""
        if self.rounding is None or self.rounding.unknown:
            return None
        return round(self.of_balance(ERROR) - self.rounding.change
                     + (self.rain_off or 0), 3)


# --------------------------------- DHSVM -------------------------------
def read_input(path):
    """The lines of DHSVM's input file, as Entry."""
    found, section = [], ""
    for number, line in enumerate(_text(path).splitlines(), start=1):
        said, _, remark = line.partition(COMMENT)
        said = said.strip()
        if said.startswith("[") and said.endswith("]"):
            section = said[1:-1]
        elif said:
            key, equals, value = said.partition("=")
            if not equals:
                raise ResultError(f"{path}, line {number}: not understood: "
                                  f"{said}")
            found.append(Entry(section, key.strip(), value.strip(),
                               remark.strip()))
    return found


def value_of(entries, key):
    """The value of the ``key``, whatever its case."""
    for item in entries:
        if item.key.lower() == key.lower():
            return item.value
    raise ResultError(f"{INPUT}: {key!r} is missing")


def number_of(entries, key):
    """The same as a number."""
    text = value_of(entries, key)
    try:
        return float(text)
    except ValueError:
        raise ResultError(f"{INPUT}: {key} is no number: {text}") from None


def _moment(entries, key):
    """The same as a time: month, day and year, and hour, minute and second
    if they are there, whatever stands between them, as DHSVM reads it
    (Calendar.c:100-143)."""
    text = value_of(entries, key)
    try:
        if not re.fullmatch(r"\d+(\D\d+){2,5}", text):
            raise ValueError
        month, day, year, *rest = map(int, re.split(r"\D", text))
        return datetime(year, month, day, *rest)
    except ValueError:
        raise ResultError(f"{INPUT}: {key} is no time: {text}") from None


def dhsvm(folder, reaches):
    """The run in the folder of DHSVM's input. ``reaches`` are the names in
    the output whose flow is wanted; one that is not there is left out."""
    folder = Path(folder)
    entries = read_input(folder / INPUT)
    begin, last = (_moment(entries, key)
                   for key in ("Model Start", "Model End"))
    # as DHSVM makes seconds of it (InitConstants.c:513-523)
    step = timedelta(seconds=int(float(np.float32(
        number_of(entries, "Time Step"))) * 3600))
    run = Run("DHSVM", begin, step, (last - begin) // step + 1, timedelta(
        hours=number_of(entries, "Time Zone Meridian") / 15))
    path = folder / OUTPUT / STREAMFLOW
    if not path.is_file():
        return run
    flow = read_streamflow(path, reaches)
    run.done = len(flow)
    if run.done:            # the file is empty until DHSVM writes a block
        run.flow = Series(flow, step)
    asked = pd.date_range(begin, periods=len(flow), freq=step)
    if len(flow) > run.steps or not flow.index.equals(asked):
        run.wrong.append(f"the steps in {STREAMFLOW} are not those of "
                         f"{INPUT}")
    if len(flow) > 1 and flow.iloc[1:].isna().any(axis=None):
        run.wrong.append(f"{STREAMFLOW} has steps without a number")
    balance = folder / OUTPUT / BALANCE
    if balance.is_file():
        run.balance, run.log = read_balance(balance), complaints(balance)
        run.finished = run.done == run.steps and bool(run.balance)
        run.rounding = rounding(folder, entries, dict(run.balance), run.begin,
                                run.end)
        path = balance
    run.first = read_first_step(folder / OUTPUT / FLOWS)
    start, end = (read_channels(folder / place / (
        f"{CHANNEL}.{state_stamp(time)}")) for place, time in (
            (STATE, run.begin), (OUTPUT, run.end)))
    if None not in (start, end):
        run.more = end - start
    _times(run, path, input_files(folder), folder)
    return run


def input_files(folder):
    """The files that the package writes for DHSVM: its input file and all in
    the folders but that of the output. What else lies beside them, such as a
    log that somebody keeps, is no input."""
    folder = Path(folder)
    return [folder / INPUT, *(
        path for part in folder.iterdir() if part.is_dir()
        and part.name != OUTPUT for path in part.rglob("*")
        if path.is_file())]


def classes_of(folder, entries):
    """The class of channel that DHSVM has for each reach, by the files that
    its input in ``folder`` names: a table with class, width and bank_height,
    m, by reach. None where there is no such file, or it is not one."""
    named = {item.key: item.value for item in entries}
    try:
        classes, reaches = (
            [line.split() for line in (Path(folder) / named[key]).read_text(
                encoding="utf-8").splitlines()
             if line.strip() and not line.startswith("#")]
            for key in ("Stream Class File", "Stream Network File"))
        known = {int(row[0]): (int(row[0]), float(row[1]), float(row[2]))
                 for row in classes}
        return pd.DataFrame(
            [known[int(row[4])] for row in reaches],
            [int(row[0]) for row in reaches],
            ["class", "width", "bank_height"])
    except (KeyError, IndexError, OSError, ValueError):
        return None


def read_streamflow(path, names=None):
    """`Streamflow.Only` as a table, m3 in each step; all of its reaches, or
    those of ``names`` that it has. A line that ends early, as the last one
    of a run that was stopped may, is left out."""
    lines = _text(path).splitlines()
    head = [name.strip('"') for name in lines[0].split()[1:]] \
        if lines else []
    places = {name: head.index(name) + 1 for name in (
        head if names is None else names) if name in head}
    times, rows = [], []
    for number, line in enumerate(lines[1:]):
        parts = line.split()
        if number == 0 and len(parts) == 1:         # as DHSVM writes it
            numbers = [np.nan] * len(places)
        elif len(parts) == len(head) + 1:
            numbers = [float(parts[place]) for place in places.values()]
        else:
            continue
        times.append(parts[0])
        rows.append(numbers)
    try:
        index = pd.DatetimeIndex(pd.to_datetime(
            times, format="%m.%d.%Y-%H:%M:%S"))
    except ValueError as exc:
        raise ResultError(f"{path}: {exc}") from exc
    return pd.DataFrame(rows, index, list(places), dtype="float64")


def read_balance(path):
    """The lines of `Mass.Final.Balance` with a number, as (name, mm)."""
    found = re.findall(r"(?m)^\s*(\S.*?)\s*\.{2,}\s+(\S+)\s*$", _text(path))
    return [(name, float(value)) for name, value in found]


def read_first_step(path):
    """What leaves the channels of DHSVM in its first step, m3, by the first
    line of `Stream.Flow`; None if it does not say it. The file has a line for
    each reach in each step, so no more of it is read."""
    try:
        with open(path, encoding="utf-8") as file:
            _, _, _, out, *_, name = file.readline().split()
        return float(out) if name == '"Totals"' else None
    except (OSError, ValueError):
        return None


def read_channels(path):
    """The water in all channels by a state of DHSVM, m3; None if the file is
    not there or is not one."""
    try:
        found = [float(volume) for _, volume in map(
            str.split, path.read_text(encoding="utf-8").splitlines())]
    except (OSError, ValueError):
        return None
    return sum(found) if found else None


def complaints(path):
    """What DHSVM finds wrong with the water, below these lines."""
    return re.findall(r"(?m)^FINAL MASS BALANCE ERROR:\s*(\S.*?)\s*$",
                      _text(path))


def allowed(rain):
    """How large the mass error may be, mm, with this precipitation."""
    return max(LEAST, rain * MASS_ERROR / 100)


def lost(run):
    """Whether more does not add up in the balance of DHSVM than may be,
    without the rounding of its sums: then it lost water or made some. None if
    nobody can say how large that rounding is and it can be the reason, or can
    hide it."""
    may_be, size, unsure = (allowed(run.of_balance(RAIN) or 0), run.left,
                            run.rain_unsure)
    if size is None:
        if run.rounding.most is None:
            return None
        size, unsure = run.of_balance(ERROR), unsure + run.rounding.most
    if not abs(size) - unsure <= may_be:            # or no number
        return True
    return False if abs(size) + unsure <= may_be else None


def odd_lines(balance):
    """The lines that are not what their parts come to, in words."""
    found, odd = dict(balance), []
    for name, parts, less in LINES:
        if not {name, *parts, *less} <= found.keys():
            continue
        total = sum(found[part] for part in parts) \
            - sum(found[part] for part in less)
        if not abs(found[name] - total) <= ADDS_UP:     # or no number
            odd.append(f"{name} is {found[name]:,.3f} mm, and its parts "
                       f"come to {total:,.3f} mm")
    return odd


# ---------------------------------- EF5 --------------------------------
def ef5(folder, gauges, clock=timedelta(0)):
    """The run in the folder of EF5's control file, on a clock that is ahead
    of UTC by ``clock``. ``gauges`` are those whose flow is wanted."""
    folder = Path(folder)
    begin, end, step = _task(folder / CONTROL)
    run = Run("EF5", begin + clock, step, (end - begin) // step, clock)
    path = folder / DISCHARGE
    if not path.is_file():
        return run
    table = pd.read_csv(path, header=None, names=["time", "gauge", "flow"])
    outlet = table[table.gauge == GAUGE]
    run.done = len(outlet)
    asked = pd.date_range(begin + step, periods=len(outlet), freq=step)
    if len(outlet) > run.steps:
        run.wrong.append(f"{DISCHARGE} has {len(outlet)} times for "
                         f"{run.steps} steps: EF5 adds to it, and it holds "
                         "more than one run")
    elif not pd.DatetimeIndex(pd.to_datetime(outlet.time)).equals(asked):
        run.wrong.append(f"the times in {DISCHARGE} are not those of "
                         f"{CONTROL}")
    elif run.done:
        flow = {name: part.flow.to_numpy(float) for name, part
                in table.groupby("gauge") if name in gauges}
        run.flow = Series(pd.DataFrame(
            flow, asked - step + clock) * step.total_seconds(), step)
        if run.flow.values.isna().any(axis=None):
            run.wrong.append(f"{DISCHARGE} has times without a number")
    results = folder / OUTPUT / RESULTS
    if results.is_file():
        dry, path = read_dry(results), results
        run.finished = run.done == run.steps and dry is not None
        run.dry = dry or 0
    log = folder / LOG
    if log.is_file():
        text = log.read_text(encoding="utf-8", errors="replace")
        run.log, run.state = check_log(text), states_in_log(text)
        run.version = version_in_log(text)
    stamp = f"_{end:%Y%m%d_%H%M}."           # the state at the end is output
    _times(run, path, [p for p in folder.rglob("*") if p.is_file()
                       and p.relative_to(folder).parts[0] not in (OUTPUT, LOG)
                       and not (p.parent.name == STATES
                                and stamp in p.name)], folder)
    return run


def _task(path):
    """When the task of a control file begins and ends, and its step."""
    _text(path)                 # or say that it cannot be read
    tasks = [keys for (kind, _), keys in read_control(path).items()
             if kind == "task"]
    if len(tasks) != 1:
        raise ResultError(f"{path}: has {len(tasks)} sections [task], not "
                          "one")
    try:
        begin, end = (moment(tasks[0][key]) for key in ("time_begin",
                                                        "time_end"))
        return begin, end, length(tasks[0]["timestep"])
    except KeyError as exc:
        raise ResultError(f"{path}: {exc} is missing") from None
    except EF5Error as exc:
        raise ResultError(f"{path}: {exc}") from None


def read_dry(path):
    """For how many steps EF5 found no precipitation, by its `results.json`;
    None where the file is cut, for then EF5 was stopped as it wrote it."""
    try:
        said = json.loads(_text(path))
    except ValueError:
        return None
    if "missingQPE" not in said:
        raise ResultError(f"{path}: has no missingQPE")
    return said["missingQPE"]


# --------------------------------- both --------------------------------
def _times(run, output, inputs, folder):
    """Note when the output was written, and what of the input is newer."""
    made = output.stat().st_mtime
    run.written = datetime(1970, 1, 1) + timedelta(seconds=int(made))
    run.newer = sorted(str(path.relative_to(folder)) for path in inputs
                       if path.stat().st_mtime > made)


def _text(path):
    try:
        return Path(path).read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise ResultError(f"{path}: cannot be read: {exc}") from exc
