"""Mistakes that EF5 does not stop at, found before and after a run.

EF5 ends with status 0 when the direction codes are of another encoding than
the control file says, and no water arrives. It takes a forcing file for
zeros when it is missing or is no GeoTIFF of 4-byte floats in strips, and
says so in its log only. It says nothing where it cannot read the rows of a
file, where a grid lies at another place or has no value in a cell: a grid of
precipitation over half of the basin gives half of the rain, and one of the
temperature 0 degC in the other half, so that it snows there. A missing state
is a cold start.

check_inputs looks for all of these in the files of a case, at every grid of
the forcing, of a parameter and of a state. run_ef5 does so before it starts
EF5, and looks at the log and at results.json when EF5 has ended.
"""

import json
import math
import re
import subprocess
from datetime import datetime, timedelta
from pathlib import Path

from casewright.ef5.grids import NOT_NEGATIVE, Cells, Fault, basin_values
from casewright.ef5.states import (COLD, COLDEST, SNOW_FILES, SPANS,
                                   STATE_FILES, state_name, state_stamp)
from casewright.ef5.terrain import (NODATA, EF5Error, count_reaching,
                                    read_ascii)
from casewright.standard_case import ESRI_STEPS

# EF5's own codes, for ESRIDDM=false: counter-clockwise from east
# (Defines.h:30-38 at ac5b513).
EF5_STEPS = {1: (0, 1), 2: (-1, 1), 3: (-1, 0), 4: (-1, -1), 5: (0, -1),
             6: (1, -1), 7: (1, 0), 8: (1, 1)}

LOG = "ef5.log"             # beside the control file, what EF5 says
WARMEST = 70.0          # degC; a grid in kelvin lies above
_UNITS = {"d": "days", "h": "hours", "u": "minutes", "s": "seconds"}
# What stands in the box of asterisks at the top of a log (EF5.cpp:59-60)
_VERSION = re.compile(r"Version (\S+)[\s*]+Last modified date: (\S+)")
_TOKEN = re.compile(r"""
    \s+ | (?:\#|//)[^\n]* | /\*.*?\*/               # blanks and comments
    | \[ (?P<kind>[^]\s]*) [ ]? (?P<name>[^]\n]*) \]
    | (?P<key>[^=\n]+) = (?P<value>[^\n]*?) (?=\s*(?:\n|\Z)|\s+(?:\#|//))
    """, re.VERBOSE | re.DOTALL)


# --------------------------- the control file --------------------------
def read_control(path):
    """The sections of a control file, {(kind, name): {key: value}}, all in
    lower case but the values. Of a key that is there several times it has
    the last."""
    return {name: dict(entries) for name, entries in _entries(path).items()}


def _entries(path):
    """The sections of a control file, {(kind, name): [(key, value)]}."""
    text = Path(path).read_text()
    sections, current, at = {}, None, 0
    while at < len(text):
        found = _TOKEN.match(text, at)
        if found and found["kind"] is not None:
            current = sections.setdefault(
                (found["kind"].lower(), found["name"].strip().lower()), [])
        elif found and found["key"] and current is not None:
            current.append((found["key"].strip().lower(),
                            found["value"].strip()))
        elif not found or found["key"]:
            number = text.count("\n", 0, at) + 1
            raise EF5Error(f"{path}, line {number}: not understood: "
                           + text[at:].partition("\n")[0])
        at = found.end()
    return sections


def _only(sections, kind):
    found = [v for (k, _), v in sections.items() if k == kind]
    if len(found) != 1:
        raise EF5Error(f"expected one section [{kind}], found {len(found)}")
    return found[0]


# --------------------------- before a run ------------------------------
def check_inputs(control):
    """Return what is wrong with the files of a case with one task and one
    outlet, before EF5 runs. EF5 has to start in the folder of the control
    file: its paths may be relative to that."""
    control = Path(control)
    entries = _entries(control)
    problems = [f"{key.upper()}={value}: EF5 reads a value up to its first "
                "space" for of_section in entries.values()
                for key, value in of_section if re.search(r"\s", value)]
    if problems:
        return problems
    sections = {name: dict(found) for name, found in entries.items()}
    folder = control.parent
    try:
        problems, cells = _check_terrain(sections, folder)
        if cells is None:
            return problems
        task = _only(sections, "task")
        return [*problems, *_check_forcing(sections, task, folder, cells),
                *_check_parameters(sections, task, folder, cells),
                *_check_states(task, folder, cells),
                *_check_output(task, folder)]
    except KeyError as exc:
        raise EF5Error(f"{control}: {exc.args[0]!r} is missing") from None


def _check_terrain(sections, folder):
    """What is wrong with the terrain and the gauges, and the Cells; None for
    these where the grids do not fit each other."""
    basic = _only(sections, "basic")
    gauges = {name: v for (k, name), v in sections.items() if k == "gauge"}
    if not gauges:
        raise EF5Error("expected at least one section [gauge], found none")
    dem, header = read_ascii(folder / basic["dem"])
    codes, codes_header = read_ascii(folder / basic["ddm"])
    drained, drained_header = read_ascii(folder / basic["fam"])
    for what, other in (("the flow directions", codes_header),
                        ("the drainage areas", drained_header)):
        if other != header:
            return [f"the DEM and {what} have different grids"], None
    inside = dem != NODATA
    size = float(header["cellsize"])
    cells = Cells(float(header["xllcorner"]), float(header["yllcorner"])
                  + size * inside.shape[0], size, inside)
    places = {name: (int(gauge["celly"]), int(gauge["cellx"]))
              for name, gauge in gauges.items()}
    problems = [
        f"the gauge {name}, row {row} column {col}, is outside the basin"
        for name, (row, col) in places.items()
        if not (row < inside.shape[0] and col < inside.shape[1]
                and inside[row, col])]
    if not problems:
        problems = _check_directions(
            codes, inside, max(places.values(), key=lambda p: drained[p]),
            basic["esriddm"])
    return problems, cells


def _check_directions(codes, inside, outlet, declared):
    steps = ESRI_STEPS if declared.lower() == "true" else EF5_STEPS
    unknown = sorted({int(v) for v in codes[inside]} - set(steps))
    if unknown:
        return [f"flow directions: {unknown} are not codes of the encoding "
                f"that ESRIDDM={declared} declares"]
    reached = count_reaching(codes, inside, outlet, steps)
    if reached < inside.sum():
        return [f"flow directions: only {reached} of {int(inside.sum())} "
                "basin cells lead to the gauge. Is the encoding the one that "
                f"ESRIDDM={declared} declares?"]
    return []


def _check_forcing(sections, task, folder, cells):
    problems = []
    for key in ("precip", "pet", "temp"):
        if key == "temp" and "snow" not in task:
            continue
        forcing = sections[key + "forcing", task[key].lower()]
        lost, span = "which EF5 reads as 0", NOT_NEGATIVE
        if key == "temp":
            lost, span = lost + " degC", (COLDEST, WARMEST)
            # EF5 looks for it in any case, and warns if it is not there
            fault = _fault(folder / forcing["dem"], cells, "a height",
                           span=(-math.inf, math.inf))
            if fault:
                problems.append(f"{forcing['dem']}: {fault}")
        names = forcing_names(forcing["name"], forcing["freq"],
                              task["time_begin"], task["time_end"])
        found = {}                          # {what is wrong: [(file, text)]}
        for name in names:
            path = Path(forcing["loc"]) / name
            fault = _fault(folder / path, cells, lost, span=span,
                           geotiff=forcing["type"].lower() == "tif")
            if fault:
                found.setdefault(fault.word, []).append((path, fault))
        missing = found.pop("missing", ())
        if missing:
            problems.append(f"{key}: {len(missing)} files are missing, which "
                            "EF5 reads as zeros; the first is "
                            f"{missing[0][0].name}")
        problems += [f"{files[0][0]}: {files[0][1]}" + (
            f"; {len(files)} files are like that" if len(files) > 1 else "")
            for files in found.values()]
    return problems


def _check_parameters(sections, task, folder, cells):
    problems = []
    for kind, key in (("crestparamset", "param_set"),
                      ("kwparamset", "routing_param_set"),
                      ("snow17paramset", "snow_param_set")):
        if key == "snow_param_set" and "snow" not in task:
            continue
        for name, path in sections[kind, task[key].lower()].items():
            if name.endswith("_grid"):
                fault = _fault(folder / path, cells,
                               "where EF5 takes the number for no data as one",
                               "which EF5 reads as 0.01")
                if fault:
                    problems.append(f"{path}: {fault}")
    return problems


def _check_states(task, folder, cells):
    if "states" not in task:
        return []
    if not (folder / task["states"]).is_dir():
        return [f"STATES: there is no folder {task['states']}"]
    stamp = state_stamp(moment(task["time_begin"]))
    paths = {Path(task["states"]) / state_name(kind, stamp):
             SPANS.get(kind, NOT_NEGATIVE)
             for kind in STATE_FILES + SNOW_FILES * ("snow" in task)}
    if not any((folder / path).exists() for path in paths):
        return []                           # a cold start
    faults = {path: _fault(folder / path, cells, COLD, span=span)
              for path, span in paths.items()}
    return [f"{path}: {fault}" for path, fault in faults.items() if fault]


def _fault(path, cells, lost, nought=None, geotiff=True, span=NOT_NEGATIVE):
    """What is wrong with the file of a grid, or None."""
    try:
        basin_values(path, cells, lost, nought, geotiff, span)
    except Fault as fault:
        return fault
    return None


def _check_output(task, folder):
    if not (folder / task["output"]).is_dir():
        return [f"OUTPUT: there is no folder {task['output']}"]
    table = task.get("co_file")
    if table and (folder / table).exists():
        return [f"{table}: is there from an earlier run, and EF5 adds the "
                "discharge of the next one to it"]
    return []


def forcing_names(pattern, freq, begin, end):
    """The files EF5 opens. A file carries the time at which its interval
    ends: the first is one ``freq`` after the beginning, months included, so
    a run that starts on 1 June takes July's PET (Simulator.cpp:840-852)."""
    size, unit = re.fullmatch(r"(\d*)([a-z])", freq.lower()).groups()
    size = int(size or 1)
    now, end = moment(begin), moment(end)
    if unit not in _UNITS and unit != "m":
        raise EF5Error(f"forcing frequency {freq!r} is not supported")
    names = []
    while now < end:
        if unit == "m":
            months = now.year * 12 + now.month - 1 + size
            now = now.replace(year=months // 12, month=months % 12 + 1)
        else:
            now += timedelta(**{_UNITS[unit]: size})
        name = pattern
        for part, code in (("YYYY", "%Y"), ("MM", "%m"), ("DD", "%d"),
                           ("HH", "%H"), ("UU", "%M"), ("SS", "%S")):
            name = name.replace(part, now.strftime(code), 1)
        names.append(name)
    return list(dict.fromkeys(names))


def length(step):
    """How long a time step is that EF5 calls `1h` or `30u`."""
    found = re.fullmatch(r"(\d*)([dhus])", step.lower())
    if not found:
        raise EF5Error(f"{step} is no time step such as 1h or 30u")
    size, unit = found.groups()
    return timedelta(**{_UNITS[unit]: int(size or 1)})


def moment(text):
    """A time of a control file: 20161001, or with hour, minute, second."""
    try:
        return datetime.strptime(text + "00000101000000"[len(text):],
                                 "%Y%m%d%H%M%S")
    except ValueError:
        raise EF5Error(f"{text} is no time such as 201610010000") from None


# ---------------------------- after a run ------------------------------
def check_log(text):
    """Return what went wrong according to EF5's log."""
    problems = [line.strip() for line in text.splitlines()
                if "ERROR" in line or "WARNING" in line]
    walked = re.findall(r"Walked (\d+) \(out of (\d+)\)", text)
    if not walked:
        problems.append("the log does not say that the basin was walked")
    problems += [f"only {a} of {b} cells reach the gauge"
                 for a, b in walked if a != b]
    for kind in ("precip", "PET", "Temp"):
        count = text.count(f"Missing {kind} file")
        if count:
            problems.append(f"{count} step{'s' * (count > 1)} without a "
                            f"{kind} file, read as zeros")
    return problems


def version_in_log(text):
    """Which EF5 wrote a log, by the lines at its top; None without them."""
    found = _VERSION.search(text)
    return found and f"{found[1]} of {found[2]}"


def states_in_log(text):
    """The grids of a state that EF5 read when it began, and those that it
    did not find, by its log.

    It prints a line for each of them (CRESTModel.cpp:55, 77,
    KinematicRoute.cpp:145, 168 and Snow17Model.cpp:63, 85 at ac5b513). Where
    a grid is not there it goes on without one, and that is no fault of a
    cold start. So check_log() says nothing of it: only the configuration
    tells which of the two was meant.
    """
    found = re.findall(r" State Grid (\S+)( not found!)?", text)
    return ([name for name, lost in found if not lost],
            [name for name, lost in found if lost])


def _check_results(path):
    """What is wrong according to results.json, which EF5 writes last."""
    if not path.is_file():
        return [f"EF5 did not come to its end: it wrote no {path.name}"]
    missing = json.loads(path.read_text())["missingQPE"]
    return [f"missingQPE is {missing} in {path.name}: so many steps had no "
            "precipitation"] if missing else []


def run_ef5(program, control):
    """Check the inputs, run EF5 in the folder of the control file, check
    its log and its results.json; return the log. The log is also written
    next to the control file.

    EF5 uses every core. Set OMP_NUM_THREADS=1 to run several at a time:
    otherwise their threads wait for each other, and half a second becomes
    minutes.
    """
    control = Path(control).resolve()
    problems = check_inputs(control)
    if problems:
        raise EF5Error("\n  - ".join(["EF5 was not started:", *problems]))
    results = control.parent / _only(read_control(control), "task")[
        "output"] / "results.json"
    results.unlink(missing_ok=True)         # it marks the end of this run
    # the name of the control file alone: EF5 opens paths from where it is
    done = subprocess.run([str(Path(program).resolve()), control.name],
                          cwd=control.parent, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT)
    text = done.stdout.decode(errors="replace")
    (control.parent / LOG).write_text(text)
    problems = check_log(text)
    if done.returncode:
        problems.insert(0, f"EF5 ended with status {done.returncode}")
    else:
        problems += _check_results(results)
    if problems:
        raise EF5Error("\n  - ".join(["the EF5 run is not usable:",
                                      *problems]))
    return text
