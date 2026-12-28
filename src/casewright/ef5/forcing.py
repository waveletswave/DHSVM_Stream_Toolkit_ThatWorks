"""EF5's grids of precipitation and evapotranspiration, one of each for every
step of the period:

precip/precip_2016060101.tif    the mean over the step, mm/h
pet/pet_2016060101.tif          likewise, the reference evapotranspiration

The time in a name is UTC and that of the end of the step: EF5 adds a step to
its clock before it opens the files of the step (Simulator.cpp:117-121,
840-858 at ac5b513). It has minutes where a step does not end on the hour.

A cell of the basin takes the series of the nearest station or cell of the
forcing, the first of them if there are several, or the mean of all with the
inverse squares of their distances as weights, as ``forcing.interpolation``
says and as DHSVM does it. Distances are from the middle of the cell. A
station that lies there exactly is alone in the cell.

EF5 reads one unit for both. Of ``UNIT`` only the part after the slash counts,
so `m/h` gives what `mm/h` gives (Simulator.cpp:95-107). A cell without a
value has no rain and no evapotranspiration (PrecipReader.cpp:77-105,
PETReader.cpp:54-77), and a file that is missing is one without values
(Simulator.cpp:877, 896, 917), so check.py looks at every one of them.
"""

from datetime import timedelta, timezone
from pathlib import Path

import numpy as np

from casewright.ef5.grids import Writer
from casewright.ef5.terrain import EF5Error
from casewright.evapotranspiration import NAME as EVAPOTRANSPIRATION
from casewright.forcing import needed_cells

# What EF5 reads, by the name of its folder and of its files.
KINDS = {"precip": "precipitation", "pet": EVAPOTRANSPIRATION}
BLOCK = 20_000_000              # numbers that are in memory at a time


def frequency(period):
    """The step of ``period`` in EF5's words, such as `1h` or `30u`, and the
    time in the name of a file, such as YYYYMMDDHH."""
    hour, minute = timedelta(hours=1), timedelta(minutes=1)
    if period.timestep % hour or period.start.minute:
        return f"{period.timestep // minute}u", "YYYYMMDDHHUU"
    return f"{period.timestep // hour}h", "YYYYMMDDHH"


def write_forcing(case, period, folder):
    """Write both grids of every step of ``period`` into folders in
    ``folder``."""
    forcing = _checked(case, period)
    each = period.timestep // forcing.step
    hours = period.timestep / timedelta(hours=1)
    writer = Writer(case)
    stamp = "%Y%m%d%H%M" if frequency(period)[1].endswith("UU") \
        else "%Y%m%d%H"
    start = period.start.astimezone(timezone.utc)
    at_once = max(1, BLOCK // int(writer.mask.sum()))
    for kind, name in KINDS.items():
        (Path(folder) / kind).mkdir(parents=True)
        for first in range(0, period.steps, at_once):
            last = min(first + at_once, period.steps)
            part = forcing.values[name][first * each:last * each]
            sums = part.astype("float64").reshape(
                last - first, each, *part.shape[1:]).sum(axis=1)
            for i, values in enumerate(on_the_basin(case, sums), first + 1):
                end = start + i * period.timestep
                writer.write(Path(folder) / kind / f"{kind}_{end:{stamp}}.tif",
                             values / hours)


def on_the_basin(case, series):
    """What a variable of the forcing is in every cell of the basin, as
    (time, cell). ``series`` is as in Forcing.values, for any times."""
    forcing = case.forcing
    points = forcing.points(case.grid.crs)
    if forcing.needed is not None:
        series = series[:, forcing.needed]
    cells = np.stack(case.grid.centres(*np.nonzero(
        case.fields["basin_mask"].values == 1)), axis=1)
    places = np.stack([points.x, points.y], axis=1)
    if forcing.interpolation == "nearest":
        nearest, _ = needed_cells(cells, places,
                                  np.ones(len(places), dtype=bool))
        return series[:, nearest]
    made = np.empty((len(series), len(cells)))
    size = max(1, BLOCK // len(places))
    for first in range(0, len(cells), size):
        here = np.s_[first:first + size]
        made[:, here] = series @ _weights(places, cells[here])
    return made


def _weights(places, cells):
    """The share of every place in every cell, as (place, cell)."""
    square = (places[:, :1] - cells[:, 0]) ** 2 \
        + (places[:, 1:] - cells[:, 1]) ** 2
    there = square == 0
    alone = there.any(axis=0)
    square[there] = 1
    weights = 1 / square
    weights[:, alone] = there[:, alone]
    return weights / weights.sum(axis=0)


def cold_share(case, limit):
    """The share of the precipitation on the basin that falls while the air
    has ``limit`` degC or less."""
    values = case.forcing.values
    rain = values["precipitation"]
    cold = np.where(values["air_temperature"] <= limit, rain, 0)
    # the mean of the basin, from a series of one step: the whole period
    total, part = (on_the_basin(case, v.sum(axis=0, keepdims=True)).mean()
                   for v in (rain, cold))
    return float(part / total) if total > 0 else 0.0


def _checked(case, period):
    forcing = case.forcing
    if forcing is None:
        raise EF5Error("the case has no forcing")
    if EVAPOTRANSPIRATION not in forcing.values:
        raise EF5Error("the forcing of the case has no reference "
                       "evapotranspiration, which EF5 takes ready-made")
    each, rest = divmod(period.timestep, forcing.step)
    count = len(forcing.values["precipitation"])
    if rest or forcing.start != period.start or count != each * period.steps:
        raise EF5Error(
            f"the forcing has {count} intervals of {forcing.step} from "
            f"{forcing.start:%Y-%m-%d %H:%M} UTC on, which are not the "
            f"{period.steps} steps of {period.timestep} from "
            f"{period.start:%Y-%m-%d %H:%M} UTC on")
    return forcing
