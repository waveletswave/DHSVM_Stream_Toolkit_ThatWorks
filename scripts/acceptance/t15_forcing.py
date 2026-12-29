"""Forcing from stations and from grids on Camp Branch and Chiwawa (T15).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    python scripts/acceptance/t15_forcing.py [--write FOLDER]

Each case keeps all it has, as in t12_soil.py. Only the station files, the
section [METEOROLOGY] and the three options that belong to them come from
this package: `Gridded Met data = FALSE`, `Outside = TRUE` and
`Interpolation`. They are made from the `forcing` section of a configuration,
as `casewright build` makes them, on the grid and with the basin mask of the
DHSVM input. Each case is written to disk and read again on the way.

The time stamps are read as DHSVM reads them now: as the start of a step, on
the clock of the model. That is not the clock of PNNL's tables (part 3), so
the build goes on only with `on_clock_problem: report`. For Camp Branch,
whose station file is not in this repository, the clock is not judged here.

Part 1, the present forcing. The configuration names the tables that the case
has now, one station on Camp Branch and 13 cells of a 1/16 degree grid on
Chiwawa. DHSVM changes some numbers when it reads them, such as a relative
humidity above 100 (ReadMetRecord.c:87-118 at e6f333d), and the package would
stop at them; so the tables are first brought to the numbers that DHSVM
holds. Then

- `present`: the tables as stations. DHSVM writes the same output files, byte
  for byte. PNNL's case uses DHSVM's own mode for gridded forcing, which
  takes the files in the order in which the folder lists them; the stations
  are given in that order, with the elevation of the DEM that DHSVM gave
  them.
- `grid` (Chiwawa): the same tables put into a NetCDF file in degrees, with
  no data in the 12 other cells of the 5 by 5. DHSVM writes the same files as
  for `stations`, the tables as stations in the order of the grid.

Part 2, one series everywhere, with both lapse rates 0.

- `flat_grid`: a grid with the same series in every cell. DHSVM writes the
  same files as for `flat_station`, that series at one station.
- `month_fine` (Chiwawa, October 1970): the same on the grid of AORC, whose
  cells are 30 arc seconds wide. DHSVM writes the files of `month_station`.

Part 3, amounts and time.

- The precipitation in every file that was written agrees with its source to
  0.1%; and so does the mean over the basin that DHSVM reports for the 13
  cells of Chiwawa without lapse rates (`flat_nearest`, `flat_inverse`),
  with the mean of the source by the exact distances.
- An hour of rain at a known time in UTC, on Camp Branch: DHSVM has it in the
  step that holds it, with stamps at the start and at the end of the hour and
  with two clocks of the model.
- PNNL's tables, read with several clocks: how many of their records with
  shortwave lie above the top of the atmosphere, how much of their shortwave
  falls into intervals without sun, by how much the middle of their light
  comes later than that of the sun on the median day, and the hour at which
  the mean day is warmest.
  The build must stop at the reading of the present case; the fewest must lie
  above with the stamps as the END of an interval, and then the warmest hour
  must fall in the afternoon. The tables were made from daily values, so the
  hour of the stamp at which the rain and the wind of another day begin says
  the same: 03:00 where a stamp is an end.

Part 4, limits. One day of made-up weather on Camp Branch, in the package and
in an input for DHSVM written by hand. What stops DHSVM or gives it numbers
that are none, the package has to refuse; and it has to write what DHSVM
takes. A station just south or just east of the grid is both: DHSVM takes it
for one in the grid, so the package writes it one cell further out.

wader looks at the runs `present` of both basins. It must find what
wader_rules.py expects of these two cases, with the reason for each finding,
and nothing else.

Reported without a limit, against the case as it is and without the first
five days: the flow of Chiwawa with `Interpolation = NEAREST`, the default of
the package for a grid, in place of PNNL's INVDIST (`nearest`); and with the
stamps of its tables read as the end of the interval (`stamp_end`), with the
snow, the evaporation and the light of the year. And the part of the
shortwave that DHSVM drops in `flat_station`, because its sun does not rise
in that step (GetMetData.c:46-58).

14 runs of DHSVM, four at a time, about 15 minutes, and 23 short ones.

Exit status 1 if a criterion fails; the script stops if a run does not end.
"""

import argparse
import os
import re
import resource
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
from pathlib import Path

for needed in ("CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK"):
    if needed not in os.environ:
        raise SystemExit(f"set {needed}; see the head of this file")

import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402
from rasterio.warp import transform  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))
sys.path.insert(0, str(HERE))

import t12_soil as t12  # noqa: E402
import wader_rules  # noqa: E402
from common import CHI  # noqa: E402
from t14_vegetation import one_day  # noqa: E402

from casewright.config import load_config, template_text  # noqa: E402
from casewright.dhsvm.forcing import (MAX_STATIONS,  # noqa: E402
                                      ForcingFileError, station_entries,
                                      write_station_files)
from casewright.dhsvm.forcing import notes as station_notes  # noqa: E402
from casewright.forcing import ForcingError, add_forcing  # noqa: E402
from casewright.standard_case import (Field, Source,  # noqa: E402
                                      StandardCase, read_case, write_case)
from casewright.sun import sky_radiation  # noqa: E402

# The numbers of a station file, in its order and with their units.
UNITS = {"air_temperature": "degC", "wind_speed": "m s-1",
         "relative_humidity": "%", "shortwave": "W m-2", "longwave": "W m-2",
         "precipitation": "m"}
# What DHSVM makes of a number outside these limits: the limit.
HELD = {"relative_humidity": (0, 100), "shortwave": (0, 1380),
        "precipitation": (0, np.inf)}
INTERPOLATION = {"inverse_distance": "INVDIST", "nearest": "NEAREST"}
LAPSE_RATES = ("Temperature Lapse Rate", "Precipitation Lapse Rate")
# Grids in degrees: latitude and longitude of the centre of a cell, and the
# step; that of AORC as in its files, version 1.1.
LIVNEH, AORC = (1 / 32, 1 / 32, 1 / 16), (20.0, -130.0, 0.008333)
# Runs that are compared file by file: with which run, and whether DHSVM must
# write the same files.
COMPARED = {"present": ("reference", True), "stations": ("reference", None),
            "grid": ("stations", True), "nearest": ("reference", False),
            "stamp_end": ("reference", False),
            "flat_grid": ("flat_station", True),
            "month_fine": ("month_station", True)}


# ----------------------------- the two cases ---------------------------
class CampBranch(t12.CampBranch):
    task = "t15"

    def tables(self):
        """The stations of the case as it is: name, x, y, elevation and
        station file, in DHSVM's order."""
        found = t12.entries(self.text, "METEOROLOGY")
        return [(found[f"Station Name {i}"],
                 *(float(found[f"{key} {i}"]) for key in (
                     "East Coordinate", "North Coordinate", "Elevation")),
                 Path(found[f"Station File {i}"]))
                for i in range(1, int(found["Number of Stations"]) + 1)]

    def log(self, run):
        return t12.log_of(self.folder_of(run))


class Chiwawa(t12.Chiwawa):
    task = "t15"

    def tables(self):
        """DHSVM reads the folder with readdir, and so does os.listdir."""
        found = []
        for name in os.listdir(CHI / "LivnehForcing"):
            lat, lon = place(name)
            x, y = transform("EPSG:4326", self.grid.crs, [lon], [lat])
            found.append((name, x[0], y[0], ground(self, x, y)[0],
                          CHI / "LivnehForcing" / name))
        return found

    def log(self, run):
        return (self.folder_of(run) / "dhsvm.stdout.log").read_text()


def ground(basin, x, y):
    """The DEM at some places, NaN where it has no elevation."""
    grid = basin.grid
    row = np.floor((grid.north - np.asarray(y)) / grid.dy).astype(int)
    col = np.floor((np.asarray(x) - grid.west) / grid.dx).astype(int)
    inside = (row >= 0) & (row < grid.rows) & (col >= 0) & (col < grid.cols)
    out = np.full(len(row), np.nan)
    out[inside] = basin.dem[row[inside], col[inside]]
    return np.where(out == -9999, np.nan, out)


def place(name):
    """Latitude and longitude in the name of one of PNNL's files."""
    return tuple(float(v) for v in name.split("_")[1:3])


def clock_and_period(text):
    """How far the clock of the model is ahead of UTC, in hours; the start
    of the run and the end of its last step on that clock; and the step."""
    found = t12.entries(text, "TIME")
    step = timedelta(hours=int(found["Time Step"]))
    start, last = (datetime.strptime(found[key], "%m/%d/%Y-%H")
                   for key in ("Model Start", "Model End"))
    meridian = float(t12.entries(text, "AREA")["Time Zone Meridian"])
    return meridian / 15, start, last + step, step


# ----------------------------- the forcing -----------------------------
def as_dhsvm_holds(source, path):
    """A copy of a station file with the numbers that DHSVM holds after its
    own limits; return its table."""
    lines = []
    for line in source.read_text().splitlines():
        stamp, *numbers = line.split()
        for i, name in enumerate(UNITS):
            low, high = HELD.get(name, (-np.inf, np.inf))
            if not low <= float(numbers[i]) <= high:
                numbers[i] = f"{np.clip(float(numbers[i]), low, high):g}"
        lines.append(" ".join([stamp, *numbers]))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return table(path)


def table(path):
    """A station file as a table of 8-byte floats, by its stamps."""
    found = pd.read_csv(path, sep=r"\s+", header=None,
                        names=["time", *UNITS])
    found["time"] = pd.to_datetime(found["time"],
                                   format=stamp_form(path))
    return found.set_index("time")


def stamp_form(path):
    with open(path) as lines:
        return "%m/%d/%Y-%H" + ":%M" * next(lines).split()[0].count(":")


def station_section(stations, **more):
    """The `forcing` section for tables of stations (name, x, y, elevation,
    path)."""
    form = stamp_form(stations[0][4])
    listed = [{"name": re.sub(r"[^\w-]", "_", name), "x": float(x),
               "y": float(y), "elevation_m": float(z), "path": str(path)}
              for name, x, y, z, path in stations]
    columns = [{"time": form}, *({k: v} for k, v in UNITS.items())]
    return {"form": "stations", "stations": listed, "columns": columns,
            **more}


def write_grid(path, series, ground, lats, lons):
    """A NetCDF file in degrees. ``series(row, col)`` gives the table of a
    cell or None, and ``ground`` holds the elevation of the cells."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tables = {(i, j): series(i, j) for i in range(len(lats))
              for j in range(len(lons))}
    stamps = next(t for t in tables.values() if t is not None).index
    with netCDF4.Dataset(path, "w") as nc:
        for name, size in (("time", len(stamps)), ("lat", len(lats)),
                           ("lon", len(lons))):
            nc.createDimension(name, size)
        time = nc.createVariable("time", "i4", ("time",))
        time.units = "minutes since 1970-01-01 00:00:00"
        time[:] = ((stamps - pd.Timestamp(1970, 1, 1))
                   // pd.Timedelta("1min")).to_numpy()
        for name, values, unit in (("lat", lats, "degrees_north"),
                                   ("lon", lons, "degrees_east")):
            axis = nc.createVariable(name, "f8", (name,))
            axis.units = unit
            axis[:] = values
        height = nc.createVariable("HGT", "f4", ("lat", "lon"),
                                   fill_value=-9999.0)
        height.units = "m"
        height[:] = np.where(np.isfinite(ground), ground, -9999.0)
        for name, unit in UNITS.items():
            var = nc.createVariable(name, "f4", ("time", "lat", "lon"),
                                    fill_value=-9999.0, zlib=True)
            var.units = unit
            for (i, j), found in tables.items():
                if found is not None:
                    var[:, i, j] = found[name].to_numpy("float32")
    return {"form": "grid", "path": str(path), "crs": "EPSG:4326",
            "variables": {name: name for name in UNITS}, "elevation": "HGT"}


def around(basin, product):
    """Latitudes from the north and longitudes from the west of the cells of
    a grid in degrees that cover the grid of the case."""
    grid = basin.grid
    x = grid.west + np.array([0, 1, 0, 1]) * grid.cols * grid.dx
    y = grid.north - np.array([0, 0, 1, 1]) * grid.rows * grid.dy
    *centre, step = product
    lons, lats = (
        first + step * np.arange(np.floor((min(values) - first) / step),
                                 np.ceil((max(values) - first) / step) + 1)
        for values, first in zip(transform(grid.crs, "EPSG:4326", x, y),
                                 reversed(centre)))
    return lats[::-1], lons


def flat_grid(basin, path, series, product):
    """A grid with one series in every cell, at the elevation of the DEM."""
    lats, lons = around(basin, product)
    cols, rows = np.meshgrid(lons, lats)
    height = ground(basin, *transform("EPSG:4326", basin.grid.crs,
                                      cols.ravel(), rows.ravel()))
    height[np.isnan(height)] = 1000.0       # any other: no lapse rate
    return write_grid(path, lambda i, j: series,
                      height.reshape(rows.shape), lats, lons)


def build(basin, name, forcing, text):
    """The forcing of a configuration for the period of an INPUT file: the
    standard case as it comes back from disk, what `casewright build` says,
    and the INPUT file with the forcing."""
    folder = basin.folder / name
    shutil.rmtree(folder / "standard_case", ignore_errors=True)
    shutil.rmtree(folder / "met", ignore_errors=True)
    folder.mkdir(parents=True, exist_ok=True)
    offset, start, end, step = clock_and_period(text)
    data = yaml.safe_load(template_text())
    data["models"] = ["dhsvm"]      # no settings: the standard case alone
    data["period"] = {
        **{key: f"{moment:%Y-%m-%dT%H:%M}{offset:+03.0f}:00"
           for key, moment in (("start", start), ("end", end))},
        "timestep_minutes": step // timedelta(minutes=1)}
    data["forcing"] = {"utc_offset_hours": offset, "stamp": "start",
                       "on_clock_problem": "report", **forcing}
    (folder / "case.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
    config = load_config(folder / "case.yaml", check_files=False)
    case = StandardCase(basin.name, basin.grid, {
        "basin_mask": Field(basin.mask.astype("uint8"), ("input",)),
        "elevation": Field(basin.dem.astype("float32"), ("input",))},
        {"input": Source("the DHSVM input of the case", "", "")})
    notes = add_forcing(case, config.forcing, config.period, MAX_STATIONS)
    write_case(case, folder / "standard_case")
    case = read_case(folder / "standard_case")
    write_station_files(case, folder / "met", config.period, offset)
    return (case, notes + station_notes(case),
            with_forcing(text, case, folder / "met"))


def with_forcing(text, case, folder):
    """An INPUT file with the forcing of a standard case."""
    start, end = t12.section(text, "METEOROLOGY")
    text = (text[:start] + "\n".join(station_entries(case, folder)) + "\n\n"
            + text[end:])
    for key, value in (
            ("Gridded Met data", "FALSE"), ("Outside", "TRUE"),
            ("Interpolation", INTERPOLATION[case.forcing.interpolation])):
        text = t12.set_entry(text, "OPTIONS", key, value)
    return text


def without_lapse(text):
    for key in LAPSE_RATES:
        text = t12.set_entry(text, "CONSTANTS", key, "0.0")
    return text


def until(text, last):
    return t12.set_entry(text, "TIME", "Model End", last)


# ----------------------------- the runs --------------------------------
def camp_branch_runs(basin):
    """{run: (case, INPUT file)} for Camp Branch, and what was said."""
    (name, x, y, z, source), = basin.tables()
    path = basin.folder / "tables" / "station.txt"
    series = as_dhsvm_holds(source, path)
    station = station_section([(name, x, y, z, path)])
    _, start, end, step = clock_and_period(basin.text)
    flat = flat_grid(basin, basin.folder / "flat_grid.nc",
                     series[start:end - step], AORC)
    level = without_lapse(basin.text)
    return {"present": (station, basin.text),
            "flat_station": (station, level), "flat_grid": (flat, level)}


def chiwawa_runs(basin):
    now = basin.tables()
    folder = basin.folder / "tables"
    series = {place(name): as_dhsvm_holds(path, folder / name)
              for name, *_, path in now}
    now = [(name, x, y, z, folder / name) for name, x, y, z, _ in now]
    in_rows = sorted(now, key=lambda row: (-place(row[0])[0],
                                           place(row[0])[1]))
    lats = np.arange(48.15625, 47.9, -1 / 16)
    lons = np.arange(-120.90625, -120.6, 1 / 16)
    height = np.full((len(lats), len(lons)), np.nan)
    for name, *_, z, _ in now:
        lat, lon = place(name)
        height[np.flatnonzero(lats == lat)[0],
               np.flatnonzero(lons == lon)[0]] = z
    grid = write_grid(basin.folder / "grid.nc",
                      lambda i, j: series.get((lats[i], lons[j])), height,
                      lats, lons)
    # the 12 other cells have no data, and parts of the basin lie in them
    grid["missing_in_basin"] = "nearest"
    inverse = {**grid, "interpolation": "inverse_distance"}
    one, *_ = now
    level = without_lapse(basin.text)
    month = until(level, "10/31/1970-21")
    first = series[place(one[0])]
    return {
        "present": (station_section(now), basin.text),
        "stamp_end": (station_section(now, stamp="end"), basin.text),
        "stations": (station_section(in_rows), basin.text),
        "grid": (inverse, basin.text),
        "nearest": (grid, basin.text),
        "flat_nearest": (grid, level),
        "flat_inverse": (inverse, level),
        "flat_station": (station_section([one]), level),
        "flat_grid": (flat_grid(basin, basin.folder / "flat_grid.nc", first,
                                LIVNEH), level),
        "month_station": (station_section([one]), month),
        "month_fine": (flat_grid(basin, basin.folder / "month_fine.nc",
                                 first[:"1970-10-31"], AORC), month)}


def made_up(path, stamps, **other):
    """Write a table in DHSVM's own format with the same weather in every
    hour, but for the columns ``other``."""
    values = {"air_temperature": 10.0, "wind_speed": 2.0,
              "relative_humidity": 70.0, "shortwave": 0.0,
              "longwave": 300.0, "precipitation": 0.0, **other}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(
        f"{stamp:%m/%d/%Y-%H} " + " ".join(f"{v:g}" for v in row) + "\n"
        for stamp, *row in pd.DataFrame(values, stamps).itertuples()))
    return path


def rain_runs(basin):
    """Two days on Camp Branch with an hour of rain, from 13:00 to 14:00 UTC
    on the first: [(run, stamp, clock of the table, clock of the model, INPUT
    file, the step that holds the hour on the clock of the model)]."""
    rain = datetime(2016, 1, 1, 13)
    (station, x, y, z, _), = basin.tables()
    found = []
    level = without_lapse(basin.text)
    for stamp, clock, model in (("end", 0, -5), ("start", -5, -5),
                                ("end", 0, 0), ("start", -5, 0)):
        text = until(t12.set_entry(level, "AREA", "Time Zone Meridian",
                                   15.0 * model), "01/02/2016-23")
        name = f"rain_{stamp}_{clock:+d}_{model:+d}"
        hours = pd.date_range("2016-01-01", periods=54, freq="h")   # UTC
        path = made_up(
            basin.folder / name / "table.txt",
            hours + timedelta(hours=clock + (stamp == "end")),
            precipitation=np.where(hours == rain, 0.01, 0.0))
        *_, text = build(basin, name, station_section(
            [(station, x, y, z, path)], stamp=stamp,
            utc_offset_hours=clock), text)
        found.append((name, stamp, clock, model, text,
                      rain + timedelta(hours=model)))
    return found


# ----------------------------- the limits ------------------------------
def limits(basin):
    """[(what, stations, interpolation, "" or how the package writes them
    otherwise)]: forcing for one day, some of which DHSVM cannot take. Every
    table is in DHSVM's own format."""
    folder = basin.folder / "limits" / "tables"
    hours = pd.date_range("2016-01-01", periods=25, freq="h")
    good = made_up(folder / "good.txt", hours)
    grid = basin.grid
    (_, x, y, z, _), = basin.tables()
    west = grid.west - 20e3

    def many(count):
        """Stations all over the grid of the case."""
        side = int(np.ceil(np.sqrt(count)))
        return [(f"s{i:04d}",
                 grid.west + (i % side + 0.5) / side * grid.cols * grid.dx,
                 grid.north - (i // side + 0.5) / side * grid.rows * grid.dy,
                 z, good) for i in range(count)]
    found = [("one station", [("one", x, y, z, good)]),
             ("a station 20 km west of the grid", [("west", west, y, z,
                                                    good)]),
             ("no record at 12:00", [("one", x, y, z, made_up(
                 folder / "gap.txt", hours[hours.hour != 12]))])]
    for name in UNITS:
        path = made_up(folder / f"{name}.txt", hours)
        values = table(path)
        values.loc[hours.hour == 12, name] = -999
        found.append((f"{name} is -999 at 12:00", [("one", x, y, z, made_up(
            path, hours, **{key: values[key] for key in UNITS}))]))
    found += [(f"{count} stations at one place 20 km west of the grid",
               [(f"s{i:04d}", west, y, z, good) for i in range(count)])
              for count in (510, 511)]
    found = [(*item, "inverse_distance", "") for item in found]
    beside = [("the row of cells just south of the grid",
               (x, grid.north - (grid.rows + 0.5) * grid.dy)),
              ("the column of cells just east of the grid",
               (grid.west + (grid.cols + 0.5) * grid.dx, y))]
    for where, spot in beside:
        for own, otherwise in (("", ""), (", at its own place",
                                          "written one cell further out")):
            found.append((f"a station in {where}{own}",
                          [("beside", *spot, z, good)], "inverse_distance",
                          otherwise))
    return found + [
        (f"{count} stations all over the grid", many(count), "nearest", "")
        for count in (MAX_STATIONS, 1100)]


def by_hand(text, stations, interpolation):
    """An INPUT file with some stations, without this package."""
    start, end = t12.section(text, "METEOROLOGY")
    lines = [f"Number of Stations = {len(stations)}"]
    for i, (name, x, y, z, path) in enumerate(stations, 1):
        lines += [f"Station Name {i} = {name}", f"North Coordinate {i} = {y}",
                  f"East Coordinate {i} = {x}", f"Elevation {i} = {z}",
                  f"Station File {i} = {path}"]
    text = text[:start] + "\n".join(lines) + "\n\n" + text[end:]
    for key, value in (("Gridded Met data", "FALSE"), ("Outside", "TRUE"),
                       ("Interpolation", INTERPOLATION[interpolation])):
        text = t12.set_entry(text, "OPTIONS", key, value)
    return text


def limit_rows(basin):
    # what most systems allow; the runs of this script take it over
    _, most = resource.getrlimit(resource.RLIMIT_NOFILE)
    resource.setrlimit(resource.RLIMIT_NOFILE, (1024, most))
    text = until(basin.text, "01/02/2016-00")
    rows = []
    for i, (what, stations, interpolation, says) in enumerate(limits(basin)):
        name, how = f"limits/{i}", "by hand"
        try:
            *_, made = build(basin, name, station_section(
                stations, interpolation=interpolation), text)
            if not says:
                says, how = "written", "the package"
        except (ForcingError, ForcingFileError) as exc:
            says = "refused: " + " ".join(str(exc).splitlines()[:2])
        if how == "by hand":
            made = by_hand(text, stations, interpolation)
        status, said, _, nan = one_day(basin.folder / name / "dhsvm", made)
        # its last words where it stops, else what it warns of
        said = said[-1:] if status else [
            line for line in said if line.lower().startswith("warning")]
        rows.append({
            "forcing": what, "interpolation": interpolation,
            "package": says, "input_of_the_run": how,
            "dhsvm_exit_status": status,
            "dhsvm_says": "; ".join(dict.fromkeys(
                re.sub(r"[: ]+/\S+", "", line) for line in said)),
            "nan_in_aggregated_values": nan})
    return rows


# ----------------------------- what came out ---------------------------
def aggregated(basin, run):
    """The precipitation of every step in Aggregated.Values, m."""
    lines = (basin.folder_of(run) / "output"
             / "Aggregated.Values").read_text().splitlines()
    column = lines[0].split().index("Precip(m)")
    rows = [line.split() for line in lines[1:]]
    return pd.Series([float(row[column]) for row in rows], pd.to_datetime(
        [row[0] for row in rows], format="%m/%d/%Y-%H:%M:%S"))


def station_summary(basin, run):
    """What DHSVM says of its stations: row, column and elevation of each,
    in its order."""
    said = basin.log(run).partition("Summary info on met stations")[2]
    return re.findall(r"\t(-?\d+)\t(-?\d+)\t\S+\t\s*(-?[\d.]+)\t", said)


def source_totals(basin, name, points):
    """The precipitation over the period in the file that the configuration
    names for each station, or in the cell at the place of each, m; read
    without this package."""
    section = yaml.safe_load((basin.folder / name / "case.yaml").read_text())
    section, period = section["forcing"], section["period"]
    first, end = (pd.Timestamp(period[key]).tz_localize(None)
                  for key in ("start", "end"))
    if section["form"] == "stations":
        found = [table(Path(item["path"]))["precipitation"]
                 for item in section["stations"]]
        return np.array([v[(v.index >= first) & (v.index < end)].sum()
                         for v in found])
    with netCDF4.Dataset(section["path"]) as nc:
        stamps = pd.Timestamp(1970, 1, 1) + pd.to_timedelta(
            np.asarray(nc["time"][:]), "min")
        take = np.asarray((stamps >= first) & (stamps < end))
        lons, lats = transform(basin.grid.crs, "EPSG:4326", points.x,
                               points.y)
        rows = [np.abs(nc["lat"][:] - lat).argmin() for lat in lats]
        cols = [np.abs(nc["lon"][:] - lon).argmin() for lon in lons]
        rain = np.asarray(nc["precipitation"][:], "float64")
    return rain[take].sum(axis=0)[rows, cols]


def rain_rows(basin, cases):
    """The precipitation of every station file against its source, and the
    mean of the basin as DHSVM has it against that of the source."""
    rows = []
    for name, case in cases.items():
        points = case.forcing.points(case.grid.crs)
        source = source_totals(basin, name, points)
        written = np.array([
            table(basin.folder / name / "met" / f"{point}.txt")[
                "precipitation"].sum() for point in points.names])
        row = {"basin": basin.name, "run": name, "files": len(written),
               "largest_difference_of_a_file_pct": worst(written, source)}
        if name.startswith("flat"):     # no lapse rate changes the rain
            y, x = np.nonzero(basin.mask)
            x = basin.grid.west + (x + 0.5) * basin.grid.dx
            y = basin.grid.north - (y + 0.5) * basin.grid.dy
            square = (x[:, None] - points.x)**2 + (y[:, None] - points.y)**2
            if case.forcing.interpolation == "nearest":
                mean = source[square.argmin(axis=1)].mean()
            else:
                share = 1 / square
                mean = ((share * source).sum(axis=1)
                        / share.sum(axis=1)).mean()
            has = aggregated(basin, name).sum()
            row["difference_of_the_basin_mean_pct"] = worst([has], [mean])
            if basin.name == "chiwawa":     # its forcing is public
                row.update({"mean_of_the_source_mm": round(1000 * mean, 3),
                            "mean_in_dhsvm_mm": round(1000 * has, 3)})
        rows.append(row)
    return rows


def worst(new, old):
    """The largest difference, % of the old value."""
    new, old = np.asarray(new), np.asarray(old)
    return float(f"{100 * np.abs(new / old - 1).max():.2g}")


def clock_tables(basin):
    """The clock check on PNNL's tables, read in several ways; and for each
    month of the second of them when the middle of the day's light falls, and
    that of the sun."""
    folder = basin.folder / "tables"
    stations = [(name, x, y, z, folder / name)
                for name, x, y, z, _ in basin.tables()]
    rows, middles = [], []
    for stamp, offset, what in (
            ("start", -8, "as DHSVM reads them"),
            ("end", -8, "3 h earlier"), ("end", -7, "4 h earlier"),
            ("end", -9, "2 h earlier"), ("start", 0, "8 h earlier, as UTC")):
        section = station_section(stations, stamp=stamp)
        # days that every reading holds, on the clock that it declares
        text = t12.set_entry(until(basin.text, "09/29/1971-21"), "TIME",
                             "Model Start", "10/03/1970-00")
        text = t12.set_entry(text, "AREA", "Time Zone Meridian",
                             15.0 * offset)
        try:
            build(basin, "clock", {**section, "on_clock_problem": "stop"},
                  text)
            said = ""
        except ForcingError as exc:
            said = str(exc)
        case, *_ = build(basin, "clock", section, text)
        share, warm = (np.array(list(case.forcing.record[key].values()))
                       for key in ("above_the_sky", "warmest_hour"))
        light, sun, dark = middles_of_the_days(case)
        middles.append((light, sun))
        rows.append({
            "stamp": stamp, "utc_offset_hours": offset, "that_is": what,
            "stations": len(share),
            **least_and_most("above_the_top_pct", 100 * share, 2),
            **least_and_most("without_sun_pct", 100 * dark, 2),
            **least_and_most("later_than_the_sun_min",
                             (light - sun).median(), 1),
            **least_and_most("warmest_solar_hour", warm, 1),
            "the_build": said.partition(":")[0] or "goes on"})
    light, sun = (found.groupby(found.index.strftime("%Y-%m")).median()
                  .median(axis=1) for found in middles[1])
    return rows, [{
        "month": month, "light_min_after_noon": round(light[month], 1),
        "sun_min_after_noon": round(sun[month], 1)} for month in light.index]


def least_and_most(name, values, digits):
    return {f"{name}_least": round(float(values.min()), digits),
            f"{name}_most": round(float(values.max()), digits)}


def middles_of_the_days(case):
    """When the middle of the shortwave falls, for each day and place, in
    minutes after noon of the mean solar time there: of the series, and of
    the sun. And for each place the share of its shortwave that lies in
    intervals without any sun."""
    forcing = case.forcing
    points = forcing.points(case.grid.crs)
    lons, lats = map(np.array, transform(case.grid.crs, "EPSG:4326",
                                         points.x, points.y))
    starts = pd.date_range(forcing.start.replace(tzinfo=None),
                           periods=len(forcing.values["shortwave"]),
                           freq=forcing.step)
    light = points.values["shortwave"].astype("float64")
    sky = sky_radiation(starts.to_numpy(), forcing.step, lats, lons)
    days = (starts + forcing.step / 2 - pd.Timestamp(1970, 1, 1)
            ) / pd.Timedelta("1D") + lons.mean() / 360
    # noon is 0 on this circle of a day
    turn = -np.exp(2j * np.pi * days.to_numpy())[:, None]

    def middle(values):
        found = pd.DataFrame(values * turn).groupby(
            pd.to_datetime(days // 1, unit="D")).sum()
        return found.apply(np.angle) * 720 / np.pi + 4 * (lons - lons.mean())
    return (middle(light), middle(sky),
            (light * (sky == 0)).sum(axis=0) / light.sum(axis=0))


def cells_rows(basin, cases, products):
    rows = []
    for name, product in products.items():
        forcing = cases[name].forcing
        rows.append({
            "basin": basin.name, "run": name, "grid": product,
            "cells_that_serve_the_basin": int(forcing.needed.sum()),
            "cells_kept": forcing.needed.size,
            "written_one_cell_further_out": beside_their_place(cases[name]),
            "interpolation": forcing.interpolation})
    return rows


def beside_their_place(case):
    """How many stations the package does not write at their own place."""
    points = case.forcing.points(case.grid.crs)
    written = dict(line.split(" = ") for line in station_entries(case, "met"))
    return sum(
        (float(written[f"North Coordinate {i}"]),
         float(written[f"East Coordinate {i}"])) != place
        for i, place in enumerate(zip(points.y, points.x), 1))


def day_rows(basin):
    """At which hour of the stamp the rain and the wind of PNNL's tables
    change, over all places. They are even over a day."""
    changes = 0
    for name, *_ in basin.tables():
        found = table(basin.folder / "tables" / name)[
            ["precipitation", "wind_speed"]]
        changes = changes + (found.diff().abs() > 1e-9).groupby(
            found.index.hour).sum()
    return [{"hour_of_the_stamp": hour, "changes_of_the_rain": row.iloc[0],
             "changes_of_the_wind": row.iloc[1]}
            for hour, row in changes.iterrows()]


def mass_balance(basin, run):
    """The mean of the basin in every step."""
    found = pd.read_csv(basin.folder_of(run) / "output" / "Mass.Balance",
                        sep=r"\s+", index_col=False)
    return found.set_index(pd.to_datetime(found["Date"],
                                          format="%m/%d/%Y-%H:%M:%S"))


def year_rows(basin, runs):
    """What DHSVM makes of the year in the mean of the basin."""
    rows = []
    for run in runs:
        found = mass_balance(basin, run)
        rows.append({
            "basin": basin.name, "run": run,
            "precipitation_mm": round(1000 * found["Precip(m)"].sum(), 1),
            "snow_mm": round(1000 * found["Snow(m)"].sum(), 1),
            "evapotranspiration_mm": round(1000 * found["TotalET"].sum(), 1),
            "shortwave_on_the_cells_w_m2": round(
                found["PixelShortIn"].mean(), 1)})
    return rows


def light_rows(basin):
    """The shortwave of the table that `flat_station` reads for the whole
    basin, and how much of it DHSVM drops: the cells get none in that
    step."""
    has = mass_balance(basin, "flat_station")["PixelShortIn"]
    name, *_ = basin.tables()[0]
    light = table(basin.folder / "tables" / name)["shortwave"][has.index]
    dropped = light[(has == 0) & (light > 0)]
    return [{"basin": basin.name, "run": "flat_station", "table": name,
             "steps": len(light), "with_shortwave": int((light > 0).sum()),
             "of_these_without_light_on_any_cell": len(dropped),
             "share_of_the_shortwave_pct": round(
                 100 * dropped.sum() / light.sum(), 2),
             "mean_of_the_table_w_m2": round(light.mean(), 1),
             "mean_on_the_cells_w_m2": round(has.mean(), 1)}]


def flow_rows(basin, runs):
    """The flow of some runs against the case as it is, both from the state
    of the case."""
    flows = {run: basin.flow(run) for run in ("reference", *runs)}
    return [{"basin": basin.name, "run": run, "against": "reference",
             "point": point,
             **t12.change(flows[run][point], flows["reference"][point])}
            for run in runs for point in flows[run]]


def compared_rows(basin, runs):
    rows = []
    for run, (other, same) in COMPARED.items():
        if run not in runs:
            continue
        files = t12.same_output(basin, other, run)
        rows.append({"basin": basin.name, "run": run, "compared_with": other,
                     "files": len(files),
                     "files_the_same": sum(row["same"] == "yes"
                                           for row in files),
                     "expected": {True: "all the same", False: "not all",
                                  None: "no limit"}[same]})
    return rows


def rain_hour_rows(basin, runs):
    rows = []
    for name, stamp, clock, model, _, step in runs:
        found = aggregated(basin, name)
        wet = found[found > 0]
        rows.append({
            "stamp": stamp, "clock_of_the_table": clock,
            "clock_of_the_model": model,
            "step_that_holds_the_hour": f"{step:%Y-%m-%d %H:%M}",
            "steps_with_rain_in_dhsvm": " ".join(
                f"{t:%Y-%m-%d %H:%M}" for t in wet.index),
            "rain_mm": round(1000 * wet.sum(), 3)})
    return rows


def station_rows(basin):
    """Whether DHSVM places the stations of `present` where it has them
    now."""
    old, new = (station_summary(basin, run)
                for run in ("reference", "present"))
    same = sum(a == b for a, b in zip(old, new))
    return [{"basin": basin.name, "stations": len(old),
             "in_the_same_cell_at_the_same_elevation":
                 same if len(old) == len(new) else 0}]


def prepare(chiwawa, camp):
    """Build every case; return the runs as (basin, name, INPUT file), the
    cases by basin and name, and the runs with an hour of rain."""
    jobs, cases = [], {}
    for basin, runs in ((chiwawa, chiwawa_runs), (camp, camp_branch_runs)):
        jobs.append((basin, "reference", None))
        cases[basin.name] = {}
        for name, (forcing, text) in runs(basin).items():
            case, notes, text = build(basin, name, forcing, text)
            cases[basin.name][name] = case
            jobs.append((basin, name, text))
            if basin is chiwawa:            # its forcing is public
                print(f"[{basin.name}, {name}] " + "\n    ".join(notes))
    rain = rain_runs(camp)
    jobs += [(camp, name, text) for name, *_, text, _ in rain]
    return jobs, cases, rain


def tables_of(chiwawa, camp, cases, rain):
    """The tables of the record, from the output of the runs."""
    both = [(basin, cases[basin.name]) for basin in (chiwawa, camp)]
    clock, months = clock_tables(chiwawa)
    others = ("stations", "nearest", "stamp_end")
    return {
        "compared": sum((compared_rows(*item) for item in both), []),
        "stations": sum((station_rows(basin) for basin, _ in both), []),
        "wader": sum((t12.wader(basin, "present") for basin, _ in both), []),
        "rain": sum((rain_rows(*item) for item in both), []),
        "rain_hour": rain_hour_rows(camp, rain),
        "cells": cells_rows(*both[0], {
            "nearest": "1/16 degree, 13 cells with data",
            "flat_grid": "1/16 degree", "month_fine": "AORC"})
        + cells_rows(*both[1], {"flat_grid": "AORC"}),
        "clock": clock, "middle_of_the_day": months,
        "days": day_rows(chiwawa),
        "flow_change": flow_rows(chiwawa, others),
        "year": year_rows(chiwawa, ("reference", *others)),
        "light": light_rows(chiwawa),
        "limits": limit_rows(camp)}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    basins = Chiwawa(), CampBranch()        # the long runs first
    jobs, cases, rain = prepare(*basins)

    def run(job):
        basin, name, text = job
        return (basin.run_reference() if name == "reference"
                else basin.run(name, text))
    errors = []
    with ThreadPoolExecutor(4) as pool:
        for (basin, name, _), error in zip(jobs, pool.map(run, jobs)):
            print(f"{basin.name}, {name}: mass error {error:g} mm",
                  flush=True)
            errors.append({"basin": basin.name, "run": name,
                           "mass_error_mm": error})
    tables = {"runs": errors, **tables_of(*basins, cases, rain)}

    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(rows).to_csv(args.write / f"{name}.csv",
                                      index=False, lineterminator="\n")
    failed = failures(tables)
    print("\n" + ("\n".join(failed) or "all criteria are met"))
    return 1 if failed else 0


def failures(tables):
    failed = [
        f"{row['basin']}, {row['run']}: {row['files_the_same']} of "
        f"{row['files']} files are those of {row['compared_with']}; expected "
        f"{row['expected']}" for row in tables["compared"]
        if row["expected"] != "no limit" and (
            not row["files"] or (row["files_the_same"] == row["files"])
            != (row["expected"] == "all the same"))]
    failed += [f"{row['basin']}: DHSVM places the stations of `present` "
               "elsewhere" for row in tables["stations"]
               if row["in_the_same_cell_at_the_same_elevation"]
               != row["stations"] or not row["stations"]]
    failed += [f"{row['basin']}, {row['run']}: {key} is {row[key]:g}"
               for row in tables["rain"] for key in (
                   "largest_difference_of_a_file_pct",
                   "difference_of_the_basin_mean_pct")
               if not row.get(key, 0) <= 0.1]
    failed += [f"rain, stamp {row['stamp']}, clock {row['clock_of_the_table']}"
               f", model {row['clock_of_the_model']}: it falls in "
               f"{row['steps_with_rain_in_dhsvm']}"
               for row in tables["rain_hour"]
               if row["steps_with_rain_in_dhsvm"]
               != row["step_that_holds_the_hour"]
               or abs(row["rain_mm"] - 10) > 0.01]
    failed += [f"{row['forcing']}: {row['package']}; DHSVM ends with status "
               f"{row['dhsvm_exit_status']}" for row in tables["limits"]
               if row["package"] == "written" and (
                   row["dhsvm_exit_status"]
                   or row["nan_in_aggregated_values"])]
    now, right, *_ = tables["clock"]
    if now["the_build"] != "the clock of the forcing looks wrong":
        failed.append(f"clock, {now['that_is']}: {now['the_build']}")
    if right != min(tables["clock"],
                    key=lambda row: row["above_the_top_pct_most"]):
        failed.append("PNNL's tables fit the sun better with another clock")
    if not 12 < right["warmest_solar_hour_least"] <= right[
            "warmest_solar_hour_most"] < 18:
        failed.append("PNNL's tables are not warmest in the afternoon")
    # the present cases, with their own networks and first states
    failed += [f"{basin}: {text}" for (basin,), rows in wader_rules.parted(
        tables["wader"], "basin").items()
        for text in wader_rules.problems(rows, basin, "pnnl")]
    return failed


if __name__ == "__main__":
    sys.exit(main())
