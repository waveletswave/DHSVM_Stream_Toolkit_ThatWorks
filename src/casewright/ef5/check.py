"""Mistakes that EF5 does not stop at, found before and after a run.

EF5 ends with status 0 when the direction codes are of another encoding than
the control file says (no water arrives) and when a forcing file is missing
(it reads zeros and says so in its log only). check_inputs looks for both in
the files of a case; run_ef5 looks for them in the log.
"""

import re
import subprocess
from datetime import datetime, timedelta
from pathlib import Path

from casewright.ef5.terrain import (NODATA, EF5Error, count_reaching,
                                    read_ascii)
from casewright.standard_case import ESRI_STEPS

# EF5's own codes, for ESRIDDM=false: counter-clockwise from east
# (Defines.h:30-38 at ac5b513).
EF5_STEPS = {1: (0, 1), 2: (-1, 1), 3: (-1, 0), 4: (-1, -1), 5: (0, -1),
             6: (1, -1), 7: (1, 0), 8: (1, 1)}

_UNITS = {"d": "days", "h": "hours", "u": "minutes", "s": "seconds"}


def read_control(path):
    """The sections of a control file, {(kind, name): {key: value}}, all in
    lower case but the values."""
    sections, current = {}, None
    for number, line in enumerate(Path(path).read_text().splitlines(), 1):
        line = line.split("#")[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            kind, _, name = line[1:-1].strip().partition(" ")
            current = sections.setdefault((kind.lower(), name.strip().lower()),
                                          {})
        elif "=" in line and current is not None:
            key, _, value = line.partition("=")
            current[key.strip().lower()] = value.strip()
        else:
            raise EF5Error(f"{path}, line {number}: not understood: {line}")
    return sections


def check_inputs(control):
    """Return what is wrong with the files of a one-task, one-gauge case with
    ASCII grids, before EF5 runs."""
    sections = read_control(control)
    try:
        return (_check_directions(sections)
                + _check_forcing(sections))
    except KeyError as exc:
        raise EF5Error(f"{control}: {exc.args[0]!r} is missing") from None


def _only(sections, kind):
    found = [v for (k, _), v in sections.items() if k == kind]
    if len(found) != 1:
        raise EF5Error(f"expected one section [{kind}], found {len(found)}")
    return found[0]


def _check_directions(sections):
    basic, gauge = _only(sections, "basic"), _only(sections, "gauge")
    dem, dem_header = read_ascii(basic["dem"])
    codes, header = read_ascii(basic["ddm"])
    if header != dem_header:
        return ["the DEM and the flow directions have different grids"]
    mask = dem != NODATA
    esri = basic["esriddm"].lower() == "true"
    steps = ESRI_STEPS if esri else EF5_STEPS
    unknown = sorted({int(v) for v in codes[mask]} - set(steps))
    if unknown:
        return [f"flow directions: {unknown} are not codes of the encoding "
                f"that ESRIDDM={basic['esriddm']} declares"]
    outlet = int(gauge["celly"]), int(gauge["cellx"])
    if not (outlet[0] < mask.shape[0] and outlet[1] < mask.shape[1]
            and mask[outlet]):
        return [f"the gauge, row {outlet[0]} column {outlet[1]}, is outside "
                "the basin"]
    reached = count_reaching(codes, mask, outlet, steps)
    if reached < mask.sum():
        return [f"flow directions: only {reached} of {int(mask.sum())} basin "
                "cells lead to the gauge. Is the encoding the one that "
                f"ESRIDDM={basic['esriddm']} declares?"]
    return []


def _check_forcing(sections):
    task = _only(sections, "task")
    problems = []
    for key in ("precip", "pet"):
        forcing = sections[key + "forcing", task[key].lower()]
        missing = [name for name in forcing_names(
            forcing["name"], forcing["freq"], task["time_begin"],
            task["time_end"])
            if not (Path(forcing["loc"]) / name).is_file()]
        if missing:
            problems.append(f"{key}: {len(missing)} files are missing, which "
                            f"EF5 reads as zeros; the first is {missing[0]}")
    return problems


def forcing_names(pattern, freq, begin, end):
    """The files EF5 opens. A file carries the time at which its interval
    ends: the first is one ``freq`` after the beginning, months included, so
    a run that starts on 1 June takes July's PET (Simulator.cpp:840-852)."""
    size, unit = re.fullmatch(r"(\d*)([a-z])", freq.lower()).groups()
    size = int(size or 1)
    now, end = _time(begin), _time(end)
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


def _time(text):
    return datetime.strptime(text + "00000101000000"[len(text):],
                             "%Y%m%d%H%M%S")


def check_log(text):
    """Return what went wrong according to EF5's log."""
    problems = [line.strip() for line in text.splitlines()
                if "ERROR" in line]
    walked = re.findall(r"Walked (\d+) \(out of (\d+)\)", text)
    if not walked:
        problems.append("the log does not say that the basin was walked")
    problems += [f"only {a} of {b} cells reach the gauge"
                 for a, b in walked if a != b]
    for kind in ("precip", "PET", "Temp"):
        count = text.count(f"Missing {kind} file")
        if count:
            problems.append(f"{count} steps without a {kind} file, read as "
                            "zeros")
    return problems


def run_ef5(program, control):
    """Check the inputs, run EF5, check its log; return the log. The log is
    also written next to the control file.

    EF5 uses every core. Set OMP_NUM_THREADS=1 to run several at a time:
    otherwise their threads wait for each other, and half a second becomes
    minutes.
    """
    control = Path(control).resolve()
    problems = check_inputs(control)
    if problems:
        raise EF5Error("\n  - ".join(["EF5 was not started:", *problems]))
    done = subprocess.run([str(Path(program).resolve()), str(control)],
                          cwd=control.parent, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT)
    text = done.stdout.decode(errors="replace")
    (control.parent / "ef5.log").write_text(text)
    problems = check_log(text)
    if done.returncode:
        problems.insert(0, f"EF5 ended with status {done.returncode}")
    if problems:
        raise EF5Error("\n  - ".join(["the EF5 run is not usable:",
                                      *problems]))
    return text
