"""Everything that EF5 needs to run a case: its control file and the folder
with the files that it names.

control.txt     start EF5 in the folder that holds it: ef5 control.txt >
                ef5.log, which keeps the files that it did not find
terrain/        elevation, flow direction, drainage area (terrain.py)
precip/, pet/   precipitation and evapotranspiration of each step (forcing.py)
parameters/     those parameters that differ from cell to cell (parameters.py)
states/         the state at the start, if one is given, and that at the end
output/         empty; EF5 writes there. It does not make the folder

The paths in the control file are relative to the folder. EF5 reads a path up
to its first space (Config.cpp:252-262 at ac5b513), so only in this way can
the folder lie, or be moved, where another folder has one in its name.

A section stands before those that name it, and in the task MODEL and ROUTING
before the parameter sets that belong to them, because EF5 looks each of them
up as it reads (TaskConfigSection.cpp). A value ends at the first space, so
that a remark can follow it.

The discharge of every gauge goes to one table, output/discharge.csv, with six
decimals. The table of the outlet, output/ts.outlet.crest.csv, has the means
over the basin besides, and two decimals. EF5 adds to the first where it is
there already.
"""

from pathlib import Path

import numpy as np

from casewright import __version__
from casewright.ef5.check import LOG, check_inputs, length, read_control
from casewright.ef5.forcing import (KINDS, cold_share, frequency,
                                    write_forcing)
from casewright.ef5.grids import Writer
from casewright.ef5.parameters import make_parameters
from casewright.ef5.settings import CREST, DERIVED, PARAMETERS, ROUTING
from casewright.ef5.states import copy_states, state_stamp
from casewright.ef5.terrain import EF5Error, write_terrain

CONTROL = "control.txt"
TERRAIN, GRIDS, STATES, OUTPUT = "terrain", "parameters", "states", "output"
DISCHARGE = f"{OUTPUT}/discharge.csv"
OUTLET = "outlet"               # the gauge there; others are reach_<id>
REMARKS = 40                    # the column where they start
SNOW_BELOW = 1.0                # degC, where EF5's Snow-17 lets it snow

# What the two parameters say that are not the user's.
_OWN = {"TH": "a channel where more cells than this drain through",
        "ISU": "interflow at the start"}


def write_input_set(case, options, period, folder):
    """Write all that EF5 needs to run ``case`` over ``period`` into
    ``folder``, which is there and empty; return notes for the user.
    ``options`` is a config.Ef5Options."""
    folder = Path(folder)
    # these stop at most mistakes
    made = make_parameters(case, options, period.timestep)
    outlet = write_terrain(case, folder / TERRAIN)
    states = options.start is not None or options.state_at_end
    for part in (GRIDS, OUTPUT, *[STATES] * states):
        (folder / part).mkdir()
    writer = Writer(case)
    for key, item in made.items():
        if item.grid is not None:
            writer.write(folder / _grid_of(key), item.grid)
    write_forcing(case, period, folder)
    notes = ["EF5's parameters, not calibrated:", *_ranges(made)]
    if options.parameters["leaki"] != DERIVED:
        notes.append(
            "note: a cell beside a channel gives it the share leaki of its "
            "interflow in every step, however small under is "
            "(KinematicRoute.cpp:541-592). A derived leaki reckons with that")
    notes += _snow_notes(case)
    if options.start is None:
        notes.append(
            f"cold start: the soil holds {options.parameters['iwu']:g}% of "
            "wm, and there is no water on the ground or in the channels")
    else:
        notes += _start(case, options.start, period, made["WM"], folder)
    (folder / CONTROL).write_text(
        "\n".join(_lines(case, options, period, made, outlet)) + "\n",
        encoding="utf-8")
    problems = check_inputs(folder / CONTROL)
    if problems:
        raise EF5Error("\n  - ".join(["EF5 could not run this case:",
                                      *problems]))
    return notes


def _grid_of(key):
    return f"{GRIDS}/{key.lower()}.tif"


# --------------------------- the control file --------------------------
def _lines(case, options, period, made, outlet):
    """The lines of the control file."""
    step, stamp = frequency(period)
    gauges = {OUTLET: outlet}
    if options.streamflow == "all":
        gauges.update(_reach_ends(case.network))
    lines = [
        f"# {case.name}: input of EF5, CREST with kinematic wave routing, "
        f"written by casewright {__version__}.",
        f"# Start EF5 in the folder of this file: ef5 {CONTROL} > {LOG}",
        "# Times are UTC. The time in the name of a grid is the end of its "
        "step.",
        "# The parameters are not calibrated. Where they come from stands "
        "beside them.",
        f"# EF5 adds to {DISCHARGE}: remove it before you run again."]
    lines += _section("Basic", "", (
        ("DEM", f"{TERRAIN}/dem.asc", "elevation, m"),
        ("DDM", f"{TERRAIN}/ddm.asc", "flow direction"),
        ("FAM", f"{TERRAIN}/fam.asc", "cells that drain through a cell"),
        ("PROJ", "LAEA", f"lengths from the cells, {case.grid.dx:g} m wide; "
         f"the grid is {case.grid.crs.to_string()}"),
        ("ESRIDDM", "true", "the codes are those of ESRI"),
        ("SELFFAM", "true", "a cell counts itself")))
    for section, kind in zip(("PrecipForcing", "PETForcing"), KINDS):
        lines += _section(section, kind, (
            ("TYPE", "TIF", ""), ("UNIT", "mm/h", ""),
            ("FREQ", step, "a grid for each step"), ("LOC", kind, ""),
            ("NAME", f"{kind}_{stamp}.tif", KINDS[kind].replace("_", " "))))
    for name, (row, col) in gauges.items():
        lines += _section("Gauge", name, (
            ("CELLX", col, "column, from 0"), ("CELLY", row, "row, from 0"),
            ("OUTPUTTS", _flag(name == OUTLET),
             f"{OUTPUT}/ts.{name}.crest.csv" if name == OUTLET else ""),
            ("WANTCO", "true", f"in {DISCHARGE}")))
    lines += _section("Basin", "basin", (
        ("GAUGE", name, "") for name in gauges))
    for kind, name in ((CREST, "crest"), (ROUTING, "kw")):
        lines += _section(kind, name, (
            ("GAUGE", OUTLET, "and all that is upstream of it"),
            *_parameters(made, kind)))
    lines += _section("Task", "run", _task(options, period, step))
    return lines + _section("Execute", "", (("TASK", "run", ""),))


def _section(kind, name, entries):
    head = f"[{kind} {name}]" if name else f"[{kind}]"
    return ["", head, *(
        f"{f'{key}={value}':<{REMARKS - 1}} # {remark}" if remark
        else f"{key}={value}" for key, value, remark in entries)]


def _flag(value):
    return "true" if value else "false"


def _parameters(made, section):
    for key, item in made.items():
        known = PARAMETERS.get(key.lower())
        if (known.section if known else ROUTING) != section:
            continue
        said = _OWN[key] if known is None else ", ".join(
            text for text in ("" if known.units == "1" else known.units,
                              known.meaning) if text)
        how = " ".join(item.how.split())        # one line, whatever it is
        yield key, f"{item.number:.9g}", (
            said if item.grid is not None else f"{said}; {how}")
        if item.grid is not None:
            yield f"{key}_GRID", _grid_of(key), f"times this; {how}"


def _task(options, period, step):
    begin, end = (f"{time:%Y%m%d%H%M}" for time in (period.start,
                                                    period.end))
    entries = [
        ("STYLE", "SIMU", ""), ("MODEL", "CREST", "without snow"),
        ("ROUTING", "KW", ""), ("BASIN", "basin", ""),
        ("PRECIP", "precip", ""), ("PET", "pet", ""),
        ("OUTPUT", f"{OUTPUT}/", ""), ("PARAM_SET", "crest", ""),
        ("ROUTING_PARAM_SET", "kw", ""), ("TIMESTEP", step, ""),
        ("TIME_BEGIN", begin, "where the first step begins"),
        ("TIME_END", end, "where the last step ends"),
        ("CO_FILE", DISCHARGE, "m3/s, of every gauge")]
    if options.start is not None or options.state_at_end:
        entries.append(("STATES", STATES, "EF5 starts from the state of "
                        "TIME_BEGIN there, if there is one"))
    if options.state_at_end:
        entries.append(("TIME_STATE", end, "and leaves that of this time"))
    return entries


def _reach_ends(network):
    """The last cell of every reach but that of the outlet, {gauge: (row,
    column)}."""
    ends = network.channel_cells.sort_values("sequence").groupby(
        "reach_id").last()
    reaches = network.reaches
    return {f"reach_{reach}": (int(ends.row[reach]), int(ends.col[reach]))
            for reach in reaches.reach_id[reaches.downstream_id != 0]}


# ----------------------------- the notes -------------------------------
def _ranges(made):
    """A line for each parameter of the user, with what it is in the
    basin."""
    for name, known in PARAMETERS.items():
        item = made[name.upper()]
        if item.grid is None:
            value = f"{item.number:.4g}"
        else:
            whole = item.number * np.asarray(item.grid)
            whole = whole * 100 if name == "im" else whole
            low, high = (f"{v:.4g}" for v in (whole.min(), whole.max()))
            value = low if low == high else f"{low} to {high}"
        units = "" if known.units == "1" else f" {known.units}"
        yield f"  {name}: {value}{units}, {' '.join(item.how.split())}"


def _snow_notes(case):
    share = f"{100 * cold_share(case, SNOW_BELOW):.1f}".removesuffix(".0")
    text = (f"EF5 gets no snow model, so all precipitation is rain; {share}% "
            f"of the precipitation of the period falls at {SNOW_BELOW:g} degC "
            "or below")
    return [text if share == "0" else f"note: {text}"]


def _start(case, start, period, water, folder):
    """Copy the state files of an earlier run; return notes."""
    stamp = start.stamp or state_stamp(period.start)
    most = water.number * (1 if water.grid is None else water.grid)
    step = frequency(period)[0]
    notes = [f"start from the state of {stamp} in {start.folder}"]
    earlier = start.folder.parent / CONTROL
    if not earlier.is_file():
        notes.append(
            f"note: {earlier} is not there to say what the time step of the "
            "earlier run was. It has to have the same time step as this one, "
            f"{step}: EF5 keeps the interflow for one")
    else:
        given = [keys["timestep"] for (kind, _), keys in read_control(
            earlier).items() if kind == "task" and "timestep" in keys]
        if [length(value) for value in given] != [period.timestep]:
            raise EF5Error(
                f"{earlier} is for steps of {', '.join(given) or 'nothing'}, "
                f"and this run has steps of {step}. The state of the "
                "interflow holds for one time step")
    return notes + copy_states(case, start.folder, stamp, folder / STATES,
                               period.start, most)
