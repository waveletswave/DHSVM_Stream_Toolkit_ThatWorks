"""DHSVM's station files and the entries of the stations in [METEOROLOGY].

station file       text, a record for each time step of the model: the start
                   of the step on the clock of the model, then the six
                   numbers of COLUMNS
[METEOROLOGY]      `Number of Stations`, then five entries for each station

Stations and the cells of a grid are both written as stations. DHSVM has a
mode of its own for gridded forcing (`Gridded Met data = TRUE`); it takes the
files in the order in which the folder lists them, takes only cells whose
centre lies in the basin, and gives each the elevation of the DEM
(InitMetSources.c:312-367), so it is not used.

What DHSVM does with them (source, at e6f333d):

- It reads the record whose date is that of the step that it computes, and
  passes over those before (ReadMetRecord.c:61-82). A step has the date of
  its start. A date that is missing stops it, with status 28, or 23 at the
  end of the file.
- A record has six numbers with `Precipitation Source = STATION`, `Wind
  Source = STATION`, `Sensible Heat Flux = FALSE`, `Precipitation Separation
  = FALSE` and neither lapse rate VARIABLE. With other options DHSVM takes
  more or fewer of them (ReadMetRecord.c:109-151).
- It opens the files of all stations at the start and keeps them open
  (InitMetSources.c:192). A process may have 1,024 files open on most
  systems: 1,010 stations run, and 1,100 stop (docs/plan/PLAN.md 2.5).
- A station outside the grid of the DEM is left out without a message, unless
  `Outside = TRUE` (InitMetSources.c:195-202). The step that writes the
  configuration sets that.
- The position of a station is rounded to a cell (InitMetSources.c:182-183).
  Its elevation is taken as it is written (InitMetSources.c:185), and the
  lapse rates start from there (MakeLocalMetData.c:135-137, 257-259).
- `Interpolation = INVDIST` weighs each station with the inverse square of
  its distance and keeps the weights as whole numbers of 255
  (CalcWeights.c:126-137). A cell that holds a station takes that one alone.
  Each value is divided by the sum of the weights that are left
  (MakeLocalMetData.c:125-134), which is 0 where every weight was rounded to
  0: from 510 stations at one distance on. DHSVM then stops at the first
  temperature, which is no number. Such a case is refused here.
- `Interpolation = NEAREST` takes the first of the nearest stations
  (CalcWeights.c:155-181).
- Shortwave is set to 0 in a step in which DHSVM's own sun does not rise
  (GetMetData.c:46-58).

A number is written with as many digits as its 4-byte float needs, which is
what DHSVM makes of it.
"""

from datetime import timedelta
from pathlib import Path

import numpy as np

from casewright.dhsvm.entries import check_lines, numbers
from casewright.standard_case import FORCING_VALUES

# The numbers of a record in DHSVM's order (ReadMetRecord.c:84-115), with the
# factor from the unit of the standard case: DHSVM takes precipitation in m.
COLUMNS = (
    ("air_temperature", 1),
    ("wind_speed", 1),
    ("relative_humidity", 1),
    ("shortwave", 1),
    ("longwave", 1),
    ("precipitation", 0.001),
)
MAX_STATIONS = 1000
WEIGHTS = 255                   # MAXUCHAR, the sum of the weights of a cell


class ForcingFileError(Exception):
    """The forcing cannot be written for DHSVM."""


def station_entries(case, folder):
    """The lines of [METEOROLOGY] that describe the stations of ``case``,
    whose files are in ``folder``."""
    points = _points(case)
    lost = _without_weight(case, points)
    if lost:
        raise ForcingFileError(
            f"{lost} cells of the basin get no weight from any of the "
            f"{len(points.names)} stations: DHSVM rounds each to a whole "
            f"number of {WEIGHTS} (CalcWeights.c:134-137) and then divides "
            "by their sum, 0. Take forcing.interpolation: nearest, or fewer "
            "stations")
    lines = [f"Number of Stations = {len(points.names)}"]
    for i, name in enumerate(points.names):
        entries = (
            ("Station Name", name),
            ("North Coordinate", *numbers(points.y[i])),
            ("East Coordinate", *numbers(points.x[i])),
            ("Elevation", *numbers(points.elevation[i])),
            ("Station File", str(_file(folder, name))))
        found = [f"{key} {i + 1} = {value}" for key, value in entries]
        check_lines(found, f"station {name}", ForcingFileError)
        lines += found
    return lines


def write_station_files(case, folder, period, utc_offset_hours):
    """Write the file of each station of ``case`` into ``folder``, with a
    record for each step of ``period``.

    ``utc_offset_hours`` says how far the clock of the model is ahead of UTC.
    Where the model has a longer step than the forcing, a record holds the
    mean of its intervals, and the sum of the precipitation.
    """
    points, forcing = _points(case), case.forcing
    each, rest = divmod(period.timestep, forcing.step)
    count = len(forcing.values["precipitation"])
    if rest or forcing.start != period.start or count != each * period.steps:
        raise ForcingFileError(
            f"the forcing has {count} intervals of {forcing.step} from "
            f"{forcing.start:%Y-%m-%d %H:%M} UTC on, which are not the "
            f"{period.steps} steps of {period.timestep} from "
            f"{period.start:%Y-%m-%d %H:%M} UTC on")
    first = period.start + timedelta(hours=utc_offset_hours)
    stamps = [f"{first + i * period.timestep:%m/%d/%Y-%H:%M}"
              for i in range(period.steps)]
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    for i, station in enumerate(points.names):
        columns = [stamps]
        for name, factor in COLUMNS:
            values = points.values[name][:, i].astype("float64")
            if each > 1:
                values = values.reshape(-1, each).sum(axis=1)
                if FORCING_VALUES[name].how == "mean":
                    values /= each
            columns.append((values * factor).astype("<f4").astype(str))
        _file(folder, station).write_text("".join(
            " ".join(row) + "\n" for row in zip(*columns)))


def _file(folder, name):
    return Path(folder) / f"{name}.txt"


def _points(case):
    if case.forcing is None:
        raise ForcingFileError("the case has no forcing")
    points = case.forcing.points(case.grid.crs)
    if len(points.names) > MAX_STATIONS:
        raise ForcingFileError(
            f"the forcing has {len(points.names):,} stations, and DHSVM keeps "
            f"a file open for each; {MAX_STATIONS:,} is the most that is "
            "written")
    return points


def _without_weight(case, points):
    """In how many cells of the basin DHSVM would round the weight of every
    station to 0."""
    # the nearest of n stations has at least 1/n of the weight
    if case.forcing.interpolation != "inverse_distance" \
            or len(points.names) < 2 * WEIGHTS:
        return 0
    grid = case.grid
    station = np.stack([
        _rounded((grid.north - grid.dy / 2 - points.y) / grid.dy),
        _rounded((points.x - grid.west - grid.dx / 2) / grid.dx)], axis=1)
    cells = np.argwhere(case.fields["basin_mask"].values == 1)
    lost = 0
    for start in range(0, len(cells), 2000):
        here = cells[start:start + 2000, None]
        square = ((here - station) ** 2).sum(axis=2, dtype="float64")
        nearest = square.min(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            share = (1 / nearest) / (1 / square).sum(axis=1)
        # a half can come out just below in the sum that DHSVM makes
        lost += int(((nearest > 0) & (share * WEIGHTS < 0.5 + 1e-6)).sum())
    return lost


def _rounded(values):
    """To whole numbers as DHSVM does it: half away from zero."""
    return np.copysign(np.floor(np.abs(values) + 0.5), values)
