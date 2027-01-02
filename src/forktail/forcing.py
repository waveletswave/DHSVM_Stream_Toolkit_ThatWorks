"""The forcing of a standard case: the weather of every interval of the
period, at stations or in the cells of a grid.

Where it comes from, ``forcing.form`` in the configuration:

    stations   a text table for each station; the configuration gives its
               position and its elevation, and says what the columns hold
    grid       a NetCDF file with the variables as (time, y, x) on a regular
               grid of its own, and the elevation of its cells
    aorc       AORC, hourly on a grid of 30 arc seconds, fetched for the cells
               that the basin needs (aorc.py). From there on it is a grid
    nldas2     NLDAS-2, hourly on a grid of 1/8 degree, in the same way
               (nldas2.py)

On request the precipitation of a grid is brought to the monthly sums of PRISM
(prism.py, ``forcing.monthly_precipitation``).

All give the six variables of standard_case.FORCING_VALUES for intervals of
equal length. The case keeps the time step of the source; an adapter makes
the means and sums that its model needs. A value that a file of the user
gives for a moment counts as the value of the interval with its stamp.

The clock. A time stamp does not say which clock it comes from, nor whether
its interval begins or ends there. The configuration says both for a file,
``utc_offset_hours`` and ``stamp``, and neither has a default. What it says
is tested with the sun: the shortwave of a record cannot be above the
radiation at the top of the atmosphere in the same interval (sun.py). A
clear day that is read an hour late or early breaks this at sunrise or at
sunset. Above CLOCK_LIMIT the build stops, unless ``on_clock_problem`` says
``report``.

Values. A record that is missing and a value outside the range of its
variable stop the build, because a model reads -999 as a number. Gaps of up
to ``fill_gaps_up_to`` records are filled on request, by a straight line in
time, and counted; the shortwave follows the sun (fill_shortwave). What a
sensor reads just outside the range, a little below 0 at night or a little
over saturation, is set to the limit and counted (JUST_BELOW, JUST_ABOVE).

A wrong unit can leave every number inside its range where 0 is in it, such
as a share that is taken for percent. So the build prints the mean of every
variable over the period, with a note where it is unlikely for any basin
(LIKELY). Both are kept in the case.

The place. The elevation of a station is kept as the user gave it; the build
says so when the DEM differs from it by more than ELEVATION_NOTE. It also
says how far a station lies from the grid of the case, above FAR. Of a grid
the case holds the cells that are the nearest one to at least one cell of the
basin. A basin that no cell center lies in gets the cells around it.
"""

from dataclasses import dataclass
from datetime import datetime, timedelta, timezone

import netCDF4
import numpy as np
import pyproj
from pyproj.exceptions import CRSError as ProjError
from rasterio.crs import CRS
from rasterio.errors import CRSError

from forktail import aorc, nldas2, prism
from forktail.standard_case import (FORCING_FORMS, FORCING_VALUES, GROUND,
                                    Forcing, file_source, forcing_limits)
from forktail.sun import sky_radiation
from forktail.units import converted, known_unit, unit_problem

AORC, NLDAS2 = FETCHED = "aorc", "nldas2"    # are fetched and then are a grid
# The share of the records with shortwave that may lie above the top of the
# atmosphere. Read rightly, the clear-sky series of tests/test_forcing.py has
# none of them, and one hour off it has 9% (docs/plan/PLAN.md 2.5).
CLOCK_LIMIT = 0.02
# W/m2; below it a record does not count as one with shortwave. A sensor
# reads a few W/m2 at night and before sunrise.
LIGHT = 10.0
# W/m2 at the top of the atmosphere. With less, the sun stands less than 4
# degrees high, and the share that comes through says little of the day.
DAYLIGHT = 100.0
# How far outside its range a number may be, in the unit of the variable.
JUST_BELOW = {
    # at night a pyranometer reads below 0; ISO 9060:1990 allows one of the
    # first class an offset of 15 W/m2
    "shortwave": 15.0,
    # files that store whole numbers with a scale miss 0 by their rounding
    "precipitation": 0.01,
}
# In wet air capacitive sensors come to read too high, such as 100% at 95%
# (WMO-No. 8, 2018, part I, 4.2.5).
JUST_ABOVE = {"relative_humidity": 5.0}
# The least and the greatest mean over the period that a basin is likely to
# have. They are a choice, and wide: a note is given outside of them, and
# nothing stops. The shortwave is judged by its share of what reaches the top
# of the atmosphere, in %, and the precipitation by its rate in mm a year, up
# to 50 mm a day, if the period has RAIN_DAYS or more.
LIKELY = {
    "air_temperature": (-40.0, 40.0),
    "wind_speed": (0.1, 20.0),
    "relative_humidity": (5.0, 100.0),
    "shortwave": (5.0, 90.0),
    "longwave": (100.0, 500.0),
    "precipitation": (10.0, 18250.0),
}
RAIN_DAYS = 30
ELEVATION_NOTE = 100.0      # m
FAR = 50e3                  # m
MISSING = ("", "na", "n/a", "nan", "null")      # texts of a table, any case
LISTED = 12                 # lines of a message with many

_DEGREES = "EPSG:4326"
_DIRECTIONS = {
    "x": ("x", "longitude", "projection_x_coordinate", "degrees_east",
          "degree_east", "lon", "easting"),
    "y": ("y", "latitude", "projection_y_coordinate", "degrees_north",
          "degree_north", "lat", "northing"),
}


class ForcingError(Exception):
    """The forcing of a case cannot be made; the message says why."""


def _moved(source, target, x, y):
    """Places in another coordinate system, as (x, y); infinite where it has
    no place for them."""
    x, y = pyproj.Transformer.from_crs(source, target, always_xy=True
                                       ).transform(x, y)
    return np.asarray(x), np.asarray(y)


# ----------------------------- time ------------------------------------
@dataclass(frozen=True)
class _Cut:
    """What the period takes of a series: ``count`` intervals of ``step``
    seconds, and ``pad`` more on each side for the gaps that begin or end
    there. The records ``records`` of the series go into the rows ``rows`` of
    an array of ``size`` rows."""

    step: int
    count: int
    pad: int
    records: slice
    rows: np.ndarray

    @property
    def size(self):
        return self.count + 2 * self.pad

    @property
    def period(self):
        return slice(self.pad, self.pad + self.count)


def _say(moment):
    """A moment for a message, such as 2016-06-01 05:00."""
    return str(np.datetime64(moment, "m")).replace("T", " ")


def _seconds(number):
    """A number of seconds, or an array of them, as a length of time."""
    return np.asarray(number).astype("timedelta64[s]")


def clock_name(offset):
    """A clock for a message: UTC, UTC-5 or UTC+5:30."""
    minutes = round(offset.total_seconds() / 60)
    if not minutes:
        return "UTC"
    hours, rest = divmod(abs(minutes), 60)
    return f"UTC{'-' if minutes < 0 else '+'}{hours}" + (
        f":{rest:02d}" if rest else "")


def _cut(stamps, options, period, path):
    """Find the period in the time stamps of a series (datetime64, as they
    are written); return a _Cut."""
    if not len(stamps):
        raise ForcingError(f"{path}: holds no record")
    if len(stamps) == 1:
        raise ForcingError(f"{path}: holds 1 record; the length of an "
                           "interval is the time from one to the next")
    gaps = np.diff(stamps).astype("int64")
    if (gaps <= 0).any():
        i = int(np.argmax(gaps <= 0))
        raise ForcingError(
            f"{path}: the time stamps do not rise: {_say(stamps[i + 1])} "
            f"follows {_say(stamps[i])}. A clock with summer time does this "
            "in autumn; the stamps must be on one clock all year")
    steps, counts = np.unique(gaps, return_counts=True)
    step = int(steps[counts.argmax()])
    index, rest = np.divmod((stamps - stamps[0]).astype("int64"), step)
    if rest.any():
        i = int(np.argmax(rest != 0))
        raise ForcingError(
            f"{path}: the time from one record to the next is mostly "
            f"{step / 60:g} minutes, and the record of {_say(stamps[i])} "
            "does not fit into that")

    # from here on the start of the intervals, in s since 1970 UTC
    first = int(stamps[0].astype("int64")) - int(
        options.utc_offset.total_seconds()) - (
            step if options.stamp == "end" else 0)
    last = first + (int(index[-1]) + 1) * step
    start, end = int(period.start.timestamp()), int(period.end.timestamp())
    model = int(period.timestep.total_seconds())
    if step > model:
        raise ForcingError(f"{path}: a record is for {step / 60:g} minutes, "
                           "longer than the time step of the period, "
                           f"{model / 60:g}")
    if model % step:
        raise ForcingError(f"{path}: the time step of the period, "
                           f"{model / 60:g} minutes, is not a whole number "
                           f"of its intervals of {step / 60:g} minutes")

    def say(seconds):
        return _say(np.datetime64(seconds, "s"))
    if first > start:
        raise ForcingError(f"{path}: begins at {say(first)} UTC, after the "
                           f"period does, at {say(start)}")
    if (start - first) % step:
        raise ForcingError(f"{path}: no interval of the forcing begins at "
                           f"{say(start)} UTC, where the period does")
    if last < end:
        raise ForcingError(f"{path}: ends at {say(last)} UTC, before the "
                           f"period does, at {say(end)}")
    count = (end - start) // step
    pad = options.longest_gap + 1 if options.longest_gap else 0
    rows = index - (start - first) // step + pad
    low, high = np.searchsorted(rows, (0, count + 2 * pad))
    return _Cut(step, count, pad, slice(int(low), int(high)), rows[low:high])


# ----------------------------- a table ---------------------------------
def read_table(path, columns, header_lines=0):
    """The records of a station table: their time stamps, as they are
    written, and {variable: numbers in the unit of its column}.

    ``columns`` says of each column what it holds, as (what, how): ("time",
    a form for strptime), (a variable, its unit) or ("skip", ""). Several
    columns with the time are read together, with a blank between them.

    A line is cut at its commas, or at its blanks where it has no comma.
    Quotes around a field are taken off. An empty line and one that begins
    with # are passed over. A field that is empty, or says NaN or NA, is a
    missing value.
    """
    form = " ".join(how for what, how in columns if what == "time")
    try:
        lines = path.read_text(encoding="utf-8-sig").splitlines()
    except (OSError, UnicodeDecodeError) as exc:
        raise ForcingError(f"{path}: cannot be read: {exc}") from exc
    stamps, rows = [], []
    for number, line in enumerate(lines, start=1):
        line = line.strip()
        if number <= header_lines or not line or line.startswith("#"):
            continue
        fields = [text.strip().strip('"') for text in line.split(
            "," if "," in line else None)]
        if len(fields) != len(columns):
            raise ForcingError(f"{path}: line {number} has {len(fields)} "
                               f"fields, and columns names {len(columns)}")
        when = " ".join(text for text, (what, _) in zip(fields, columns)
                        if what == "time")
        try:
            stamps.append(datetime.strptime(when, form))
        except ValueError:
            raise ForcingError(f"{path}: line {number}: {when!r} is no time "
                               f"of the form {form}") from None
        row = []
        for text, (what, _) in zip(fields, columns):
            if what not in ("time", "skip"):
                try:
                    row.append(np.nan if text.lower() in MISSING
                               else float(text))
                except ValueError:
                    raise ForcingError(f"{path}: line {number}: {text!r} is "
                                       f"no number ({what})") from None
        rows.append(row)
    names = [what for what, _ in columns if what not in ("time", "skip")]
    values = np.array(rows, "float64").reshape(len(rows), len(names))
    return (np.array(stamps, "datetime64[s]"),
            {name: values[:, i] for i, name in enumerate(names)})


def _stations(case, options, period, most):
    """Read the tables of the stations."""
    names = tuple(station.name for station in options.stations)
    if most is not None and len(names) > most:
        raise ForcingError(f"the forcing has {_count(names, 'station')}, and "
                           f"{most:,} is the most that can be written")
    x, y, elevation = (np.array([getattr(s, key) for s in options.stations],
                                "float64") for key in ("x", "y", "elevation"))
    lons, lats = _moved(case.grid.crs, _DEGREES, x, y)
    for name, lon, lat in zip(names, lons, lats):
        if not np.isfinite([lon, lat]).all():
            raise ForcingError(f"station {name} lies nowhere on the earth in "
                               f"{case.grid.crs.to_string()}; check its x "
                               "and y")
    cut, tables = None, []
    units = dict(options.columns)
    for station in options.stations:
        stamps, values = read_table(station.path, options.columns,
                                    options.header_lines)
        found = _cut(stamps, options, period, station.path)
        if cut is not None and found.step != cut.step:
            raise ForcingError(
                f"{station.path}: its intervals have {found.step / 60:g} "
                f"minutes and those of {options.stations[0].path.name} "
                f"{cut.step / 60:g}; all stations need the same")
        cut = found
        table = {}
        for name, numbers in values.items():
            table[name] = np.full(cut.size, np.nan)
            table[name][cut.rows] = converted(
                numbers[cut.records], name, units[name], cut.step)
        tables.append(table)
    values, record, notes = _usable(
        lambda name: np.stack([table[name] for table in tables], axis=1),
        names, lats, lons, cut, options, period)
    notes = [f"forcing: {_count(names, 'station')}, {', '.join(names)}; "
             + _timing_note(cut, options)] + notes
    notes += _sun_notes(names, lats, lons, values, period, cut, options,
                        record)
    notes += _mean_notes(names, lats, lons, values, period, cut, record)
    notes += _place_notes(case, options.stations)
    sources = {f"forcing_{s.name}": file_source(s.path, s.described)
               for s in options.stations}
    settings = {"columns": [{what: how} for what, how in options.columns],
                "header_lines": options.header_lines}
    return (dict(values=values, elevation=elevation, x=x, y=y, names=names),
            cut, sources, settings, record, notes)


def _place_notes(case, stations):
    """A line for each station that lies far from the grid of the case, or
    on it where the DEM is far from the elevation that the user gave."""
    grid, dem = case.grid, case.fields["elevation"].values
    notes = []
    for station in stations:
        row = int(np.floor((grid.north - station.y) / grid.dy))
        col = int(np.floor((station.x - grid.west) / grid.dx))
        if not (0 <= row < grid.rows and 0 <= col < grid.cols):
            away = np.hypot(
                max(-col, col + 1 - grid.cols, 0) * grid.dx,
                max(-row, row + 1 - grid.rows, 0) * grid.dy)
            if away > FAR:
                notes.append(f"note: {station.name} lies {away / 1000:,.0f} "
                             "km from the grid of the case; check its x and "
                             "y if that is not so")
            continue
        if abs(dem[row, col] - station.elevation) > ELEVATION_NOTE:
            notes.append(
                f"note: elevation of {station.name}: {station.elevation:g} m "
                f"in the configuration, {dem[row, col]:.0f} m in the DEM at "
                "its position; the case keeps that of the configuration")
    return notes


# ----------------------------- a grid ----------------------------------
def series_of(variable, records, rows, cols):
    """The numbers of a variable (time, y, x) in the cells at ``rows`` and
    ``cols``, for a slice of its records, as (record, cell); NaN where the
    file has none."""
    top, left = rows.min(), cols.min()
    window = np.s_[top:rows.max() + 1, left:cols.max() + 1]
    out = np.empty((records.stop - records.start, len(rows)))
    for i in range(records.start, records.stop, 1000):
        block = slice(i, min(i + 1000, records.stop))
        out[i - records.start:block.stop - records.start] = _plain_numbers(
            variable[(block, *window)])[:, rows - top, cols - left]
    return out


def _plain_numbers(values):
    """Numbers of a NetCDF variable as float64, with NaN for no value."""
    return np.ma.filled(np.ma.asarray(values).astype("float64"), np.nan)


def needed_cells(basin, cells, has):
    """For each place of ``basin`` the nearest of the ``cells`` that ``has``
    data: its index, and its distance. Places are given as (x, y) in m.

    The places are worked through in blocks. The nearest cell of any place
    in a block is not farther from the middle of the block than the cell
    nearest to the middle, by more than twice the radius of the block; only
    such cells are compared.
    """
    index = np.zeros(len(basin), dtype=int)
    distance = np.full(len(basin), np.inf)
    usable = np.flatnonzero(has)
    if not len(usable):
        return index, distance
    points = cells[usable]
    low, high = basin.min(axis=0), basin.max(axis=0)
    size = max((high - low).max(), 1.0) / max(1.0, (len(basin) / 500) ** 0.5)
    block = np.floor((basin - low) / size).astype(int)
    block = block[:, 0] * (block[:, 1].max() + 1) + block[:, 1]
    order = np.argsort(block, kind="stable")
    for group in np.split(order, np.flatnonzero(np.diff(block[order])) + 1):
        here = basin[group]
        middle = (here.min(axis=0) + here.max(axis=0)) / 2
        far = np.hypot(*(points - middle).T)
        radius = np.hypot(*(here - middle).T).max()
        near = np.flatnonzero(far <= (far.min() + 2 * radius) * (1 + 1e-9))
        between = np.hypot(here[:, :1] - points[near, 0],
                           here[:, 1:] - points[near, 1])
        best = between.argmin(axis=1)
        index[group] = usable[near[best]]
        distance[group] = between[np.arange(len(group)), best]
    return index, distance


class _File:
    """A NetCDF file with the forcing on a grid: the variables, the unit of
    each, the grid and the time stamps. aorc.Weather is read in the same
    way."""

    def __init__(self, nc, options):
        self.path, self.described = options.path, options.described
        self.options = options
        self.title = f"the grid in {options.path.name}"
        self.variables, self.units = {}, {}
        for name, (own, unit) in options.variables.items():
            variable = nc.variables.get(own)
            if variable is None:
                self.stop(f"has no variable {own}; it has "
                          + ", ".join(nc.variables))
            unit = unit or str(getattr(variable, "units", "")).strip()
            if not unit:
                self.stop(f"{own} has no units; give them in the "
                          f"configuration as {{name: {own}, units: ...}}")
            self.units[name] = known_unit(name, unit)
            if self.units[name] is None:
                self.stop(f"{own}: " + unit_problem(name, unit))
            self.variables[name] = variable
        self._read_axes(nc, options)
        self.crs = options.crs or self._own_crs(nc)

    def stop(self, text):
        _stop(self, text)

    def elevation(self, window):
        return _plain_numbers(self.variables["elevation"][window])

    def record(self, name, number, window):
        """A record of a variable in a window of the cells."""
        return _plain_numbers(self.variables[name][(number, *window)])

    def series(self, name, records, rows, cols):
        """A slice of the records in some cells, as (record, cell)."""
        return series_of(self.variables[name], records, rows, cols)

    def rain(self, first, last, rows, cols):
        """The precipitation of the intervals that end at ``first`` and at
        ``last``, in UTC, and of those between them, as (interval, cell); NaN
        where the file has none."""
        step = np.timedelta64(self.step, "s")
        ends = self.stamps - np.timedelta64(self.options.utc_offset, "s")
        if self.options.stamp == "start":
            ends = ends + step
        out = np.full(((last - first) // step + 1, len(rows)), np.nan)
        low = np.searchsorted(ends, first)
        high = np.searchsorted(ends, last, "right")
        if low < high:
            out[(ends[low:high] - first) // step] = self.series(
                "precipitation", slice(int(low), int(high)), rows, cols)
        return out

    def sources(self):
        return {"forcing": file_source(self.path, self.described)}

    def settings(self):
        return {"variables": {name: {"name": variable.name,
                                     "units": self.units[name]}
                              for name, variable in self.variables.items()}}

    def notes(self, rows, cols):
        return []

    def _read_axes(self, nc, options):
        first = self.variables[next(iter(FORCING_VALUES))]
        axes = first.dimensions
        for name in FORCING_VALUES:
            variable = self.variables[name]
            if len(axes) != 3 or variable.dimensions != axes:
                self.stop(f"{variable.name} has the dimensions "
                          f"({', '.join(variable.dimensions)}); the six "
                          "variables need the same three: time, y, x")
        for axis in axes:
            if axis not in nc.variables or nc[axis].dimensions != (axis,):
                self.stop(f"has no coordinate variable {axis}({axis}). A "
                          "grid needs one x for each column and one y for "
                          "each row")
        if self._direction(nc[axes[1]]) == "x" or self._direction(
                nc[axes[2]]) == "y":
            self.stop(f"{first.name} is ({', '.join(axes)}); the variables "
                      "must be ordered time, y, x")
        self.y, self.x = (_plain_numbers(nc[axis][:]) for axis in axes[1:])
        if min(len(self.x), len(self.y)) < 2:
            self.stop("needs at least two rows and two columns: the size of "
                      "a cell is the distance between them")
        for axis, values in zip(axes[1:], (self.y, self.x)):
            widths = np.diff(values)
            if not (np.abs(widths - widths.mean())
                    < 0.01 * abs(widths.mean())).all():
                self.stop(f"the values of {axis} are not evenly spaced")
        ground = self.variables["elevation"]
        if ground.dimensions != axes[1:]:
            self.stop(f"{ground.name} has the dimensions "
                      f"({', '.join(ground.dimensions)}); the elevation of "
                      f"the cells needs ({', '.join(axes[1:])})")
        self.stamps = self._time(nc, nc[axes[0]], options)
        self.axis_units = {str(getattr(nc[axis], "units", "")).strip()
                           for axis in axes[1:]} - {""}

    @staticmethod
    def _direction(variable):
        """Where a coordinate runs, "x" or "y", from its attributes, or
        else from its name; None if neither says so."""
        said = [str(getattr(variable, key, "")).lower()
                for key in ("axis", "standard_name", "units")]
        for words in (said, [variable.name.lower()]):
            for direction, known in _DIRECTIONS.items():
                if set(words) & set(known):
                    return direction
        return None

    def _time(self, nc, variable, options):
        units = str(getattr(variable, "units", ""))
        calendar = str(getattr(variable, "calendar", "standard")).lower()
        if " since " not in units:
            self.stop(f"{variable.name} has no units such as hours since "
                      "2016-01-01")
        if calendar not in ("standard", "gregorian", "proleptic_gregorian"):
            self.stop(f"{variable.name} has the calendar {calendar}, which "
                      "is not that of real days")
        numbers = _plain_numbers(variable[:])
        if not np.isfinite(numbers).all():
            self.stop(f"{variable.name} has records without a time")
        bounds = nc.variables.get(str(getattr(variable, "bounds", "")))
        if bounds is not None and bounds.shape == (len(numbers), 2):
            bounds = _plain_numbers(bounds[:])
            side = bounds[:, 1 if options.stamp == "end" else 0]
            if not (np.abs(side - numbers)
                    <= 0.01 * np.abs(bounds[:, 1] - bounds[:, 0])).all():
                self.stop(f"by its time bounds a stamp is not at the "
                          f"{options.stamp} of its interval; check "
                          "forcing.stamp")
        moments = netCDF4.num2date(
            numbers, units, calendar, only_use_cftime_datetimes=False,
            only_use_python_datetimes=True)
        return (np.array(moments, "datetime64[ms]")
                + np.timedelta64(500, "ms")).astype("datetime64[s]")

    def _own_crs(self, nc):
        """The coordinate system that the file names, as CF does it."""
        variable = self.variables[next(iter(FORCING_VALUES))]
        name = str(getattr(variable, "grid_mapping", "")).split(":")[0]
        mapping = nc.variables.get(name.strip())
        if mapping is not None:
            said = {key: mapping.getncattr(key) for key in mapping.ncattrs()}
            try:
                return CRS.from_wkt(pyproj.CRS.from_cf(said).to_wkt())
            except (ProjError, CRSError, KeyError, ValueError) as exc:
                self.stop(f"the coordinate system in {mapping.name} cannot "
                          f"be read: {exc}. Give it as forcing.crs")
        self.stop("names no coordinate system (CF grid_mapping); give it as "
                  "forcing.crs, such as EPSG:4326 for degrees")

    def check_axis_units(self):
        """Stop where the coordinates are not in the unit of the coordinate
        system, or that is not m."""
        if self.crs.is_projected and self.crs.linear_units_factor[1] != 1:
            self.stop("its coordinate system is not in m")
        for unit in self.axis_units:
            degrees = unit.lower().startswith("degree")
            if degrees != self.crs.is_geographic or not (
                    degrees or known_unit("elevation", unit)):
                self.stop(f"its coordinates are in {unit}, and the "
                          f"coordinate system {self.crs.to_string()[:60]} "
                          "is in " + ("degrees" if self.crs.is_geographic
                                      else "m"))


def _stop(source, text):
    raise ForcingError(f"{source.path}: {text}")


def _grid(case, options, period, most, months):
    """Read the cells of a grid that the basin needs."""
    try:
        with netCDF4.Dataset(options.path) as nc:
            file = _File(nc, options)
            file.check_axis_units()
            cut = _cut(file.stamps, options, period, file.path)
            file.step = cut.step
            found = _cells_of_basin(
                file, case, options,
                lambda window: _has_data(file, window, cut.records))
            _check_number(file, found[0], most)
            return _cells(file, *found, cut, options, period, months)
    except (OSError, RuntimeError) as exc:
        raise ForcingError(f"{options.path}: cannot be read as NetCDF: "
                           f"{exc}") from exc


def _aorc(case, options, period, most, dem, cache, say, months):
    """Fetch the cells of AORC that the basin needs, and read them as a grid.
    What can stop the build is looked at before that: the number of cells
    and the DEM under them without fetching anything, and which cells have
    data in the first days alone."""
    whole, moments = aorc.cells(), aorc.moments(period)
    cut = _cut(aorc.stamps(moments), options, period, whole.path)
    looked = []

    def weather(moments, window):
        return aorc.Weather(moments, window, dem, cache, say)

    def has_data(window):
        if rows.min() - window[0].start > aorc.FAR:
            _stop(whole, "a part of the basin is more than 30 cells, about "
                  "20 km, away from the next cell that has data. Is the "
                  "basin in the conterminous United States?")
        looked.append(window)
        first = moments[:aorc.PIECE[0]]
        return _has_data(weather(first, window), window,
                         slice(0, len(first) - 1))

    def check(rows, cols):
        _check_number(whole, rows, most)
        aorc.check_dem(dem, rows, cols)
    rows, cols, _ = _cells_of_basin(
        whole, case, options, lambda window: np.ones(
            [part.stop - part.start for part in window], dtype=bool))
    check(rows, cols)
    rows, cols, filled = _cells_of_basin(whole, case, options, has_data)
    check(rows, cols)
    # the cells alone, where that takes fewer files; else what is there
    window = min(looked[-1], tuple(
        slice(int(v.min()), int(v.max()) + 1) for v in (rows, cols)),
        key=aorc.pieces)
    return _cells(weather(moments, window), rows, cols, filled, cut, options,
                  period, months)


def _nldas2(case, options, period, most, cache, say, months):
    """Fetch the cells of NLDAS-2 that the basin needs, and read them as a
    grid. Their number is looked at before anything is fetched. Which of them
    have data says the map of their heights, and at last what comes."""
    whole, moments = nldas2.cells(), nldas2.moments(period)
    cut = _cut(aorc.stamps(moments), options, period, whole.path)
    *own, _ = _cells_of_basin(whole, case, options, lambda window: np.ones(
        [part.stop - part.start for part in window], dtype=bool))
    _check_number(whole, own[0], most)
    ground = nldas2.heights(cache)
    has = np.isfinite(ground[0])

    def has_data(window):
        if any(at.min() - part.start > nldas2.FAR
               or part.stop - 1 - at.max() > nldas2.FAR
               for at, part in zip(own, window)):
            _stop(whole, "a part of the basin is more than one and a half "
                  "cells, about 15 km, away from the next cell that has "
                  "data. Is the basin in the conterminous United States, or "
                  "close to it?")
        return has[window]
    while True:
        rows, cols, filled = _cells_of_basin(whole, case, options, has_data)
        weather = nldas2.Weather(moments, rows, cols, ground, cache, say)
        empty = weather.empty(rows, cols)
        if not empty.any():
            break
        has[rows[empty], cols[empty]] = False
    return _cells(weather, rows, cols,
                  _height_notes(case, weather, rows, cols) + filled, cut,
                  options, period, months)


def _height_notes(case, file, rows, cols):
    """A note where the basin is far from the heights that the numbers of a
    coarse grid are for: its temperature then hangs on the lapse rate."""
    inside = case.fields["basin_mask"].values == 1
    nearest, _ = needed_cells(
        np.stack(case.grid.centers(*np.nonzero(inside)), axis=1),
        np.stack(_moved(file.crs, case.grid.crs, file.x[cols], file.y[rows]),
                 axis=1), np.ones(len(rows), dtype=bool))
    land = case.fields["elevation"].values[inside].mean(dtype="float64")
    off = land - file.heights[rows, cols][nearest].mean()
    return [] if abs(off) <= ELEVATION_NOTE else [
        f"note: the basin lies at {land:,.0f} m in the mean, {abs(off):,.0f} "
        f"m {'above' if off > 0 else 'below'} the heights that the numbers of "
        f"{file.title} are for. A model brings the temperature there by its "
        f"lapse rate: each degC/km of that is {abs(off) / 1000:.1f} degC in "
        "the basin"]


def _check_number(source, rows, most):
    if most is not None and len(rows) > most:
        _stop(source, f"the basin needs {_count(rows, 'cell')} of the grid, "
              f"and {most:,} is the most that can be written. A coarser grid "
              "needs fewer; joining cells is not supported yet")


def _cells(file, rows, cols, filled, cut, options, period, months):
    """Read these cells of a grid, a _File or the Weather of aorc.py or
    nldas2.py. ``filled`` are notes on the cells, and ``months`` the sums that
    the precipitation is brought to, or None."""
    months = months and months()
    many = _count(rows, "cell")
    top, left = int(rows.min()), int(cols.min())
    shape = int(rows.max()) - top + 1, int(cols.max()) - left + 1
    at = rows - top, cols - left
    names = tuple(f"cell_{row}_{col}" for row, col in zip(*at))

    def series(name):
        out = np.full((cut.size, len(rows)), np.nan)
        out[cut.rows] = converted(
            file.series(name, cut.records, rows, cols), name,
            file.units[name], cut.step)
        return out
    x, y = file.x[left:left + shape[1]], file.y[top:top + shape[0]]
    lons, lats = _moved(file.crs, _DEGREES, x[at[1]], y[at[0]])
    values, record, notes = _usable(series, names, lats, lons, cut, options,
                                    period)
    settings, more = {"missing_in_basin": options.missing_in_basin}, {}
    if months is not None:
        settings["monthly_precipitation"] = options.monthly_precipitation
        record["monthly_precipitation"], said = _to_months(
            months, file, values["precipitation"], rows, cols, cut, options)
        notes, more = notes + said, months.sources()
    notes = [f"forcing: {many} of {file.title} "
             f"serve{'s' if len(rows) == 1 else ''} the basin; "
             + _timing_note(cut, options), *file.notes(rows, cols),
             *filled, *notes]
    notes += _sun_notes(names, lats, lons, values, period, cut, options,
                        record)
    notes += _mean_notes(names, lats, lons, values, period, cut, record)
    needed = np.zeros(shape, dtype=bool)
    needed[at] = True
    whole = {}
    for name in list(values):
        whole[name] = np.full((cut.count, *shape), np.nan,
                              dtype=values[name].dtype)
        whole[name][:, *at] = values.pop(name)
    elevation = file.elevation(np.s_[top:top + shape[0],
                                     left:left + shape[1]])
    return (dict(values=whole, elevation=elevation, x=x, y=y, crs=file.crs,
                 needed=needed), cut, {**file.sources(), **more},
            {**file.settings(), **settings}, record, notes)


def _to_months(months, file, rain, rows, cols, cut, options):
    """Bring the precipitation in these cells of a grid to the monthly sums
    ``months``, a prism.Totals, in place; return what was done and notes."""
    name = "precipitation"

    def beyond(first, last):
        numbers = converted(file.rain(first, last, rows, cols), name,
                            file.units[name], cut.step)
        numbers[_outside(name, numbers, cut.step)[1]] = np.nan
        _fill(numbers, options.longest_gap)
        return numbers
    cells = np.stack(_moved(file.crs, months.crs, file.x[cols], file.y[rows]),
                     axis=1)
    index, _ = needed_cells(np.stack([months.x, months.y], axis=1), cells,
                            np.ones(len(rows), dtype=bool))
    most = forcing_limits(name, timedelta(seconds=cut.step))[1]
    try:
        return months.bring(rain, cut.step, beyond, index, most, file.title)
    except prism.MonthError as exc:
        _stop(file, str(exc))


def _cells_of_basin(file, case, options, has_data):
    """The cells of the grid that are the nearest to a cell of the basin, as
    rows and columns, and notes. Only the part of the grid around the basin
    is looked at; the file may cover a continent. ``has_data(window)`` says
    which cells of a window can be taken."""
    x, y = case.grid.centers(*np.nonzero(
        case.fields["basin_mask"].values == 1))
    basin = np.stack([x, y], axis=1)
    gx, gy = _moved(case.grid.crs, file.crs, x, y)
    if not np.isfinite([gx, gy]).all():
        _stop(file, "its coordinate system has no place for the basin; check "
              "it")
    if file.crs.is_geographic:      # longitudes may run from 0 to 360
        middle = (file.x[0] + file.x[-1]) / 2
        gx += 360 * np.round((middle - gx) / 360)
    # the cell that each cell of the basin lies in
    shape = np.array([len(file.y), len(file.x)])
    dy, dx = np.diff(file.y).mean(), np.diff(file.x).mean()
    place = np.floor(np.stack([(gy - file.y[0]) / dy, (gx - file.x[0]) / dx],
                              axis=1) + 0.5).astype(int)
    # the shorter side of a cell in m, at the basin
    corner = np.stack(_moved(
        file.crs, case.grid.crs, gx[0] + np.array([0, dx, 0]),
        gy[0] + np.array([0, 0, dy])), axis=1)
    side = np.hypot(*(corner[1:] - corner[0]).T).min()
    margin = 2
    while True:
        low = np.clip(place.min(axis=0) - margin, 0, shape)
        high = np.clip(place.max(axis=0) + margin + 1, 0, shape)
        whole = (low == 0).all() and (high == shape).all()
        if (low < high).all():
            window = tuple(slice(*map(int, v)) for v in zip(low, high))
            has = has_data(window)
            inside = ((place >= low) & (place < high)).all(axis=1)
            served = np.zeros(len(basin), dtype=bool)
            served[inside] = has[tuple((place[inside] - low).T)]
            missing = int((~served).sum())
            if missing and options.missing_in_basin == "stop":
                break
            rows, cols = (v.ravel() for v in np.meshgrid(
                *(np.arange(s.start, s.stop) for s in window),
                indexing="ij"))
            cells = np.stack(_moved(file.crs, case.grid.crs, file.x[cols],
                                    file.y[rows]), axis=1)
            nearest, distance = needed_cells(basin, cells, has.ravel())
            # no cell outside the window is nearer than its margin
            if whole or distance.max() <= (margin - 0.5) * side:
                break
        elif options.missing_in_basin == "stop":
            missing = len(basin)
            break
        margin *= 4
    if missing and (options.missing_in_basin == "stop"
                    or not np.isfinite(distance).all()):
        _stop(file, f"{missing} cells of the basin, "
              f"{missing / len(basin):.1%} of it, lie where the grid has no "
              "data: outside of it, or in a cell without a value of every "
              "variable and an elevation. Set forcing.missing_in_basin to "
              "nearest to give them the series of the nearest cell that has "
              "data")
    used = np.unique(nearest)
    notes = [] if not missing else [
        f"note: {missing} cells of the basin lie where the grid has no data "
        "and take the series of the nearest cell that has, up to "
        f"{distance[~served].max() / 1000:,.1f} km away"]
    return rows[used], cols[used], notes


def _has_data(file, window, records):
    """Which cells in the window have an elevation and numbers in every
    variable. Three of the records, a slice, are looked at: a gap in time is
    found later."""
    low, high = GROUND
    ground = file.elevation(window)
    has = (ground >= low) & (ground <= high)
    first, last = records.start, records.stop - 1
    for name in FORCING_VALUES:
        has &= np.any([np.isfinite(file.record(name, record, window))
                       for record in sorted({first, (first + last) // 2,
                                             last})], axis=0)
    return has


# ----------------------------- values ----------------------------------
def _usable(series, names, lats, lons, cut, options, period):
    """Check the series of every variable, fill short gaps on request, and
    stop where a value is missing. ``series(name)`` gives the numbers of a
    variable as (row of the cut, place). Returns the values of the period in
    the types of the standard case, the record and notes."""
    values, problems = {}, []
    filled = {name: {} for name in names}
    moved = {name: {} for name in names}
    start = np.datetime64(period.start.replace(tzinfo=None), "s")
    for variable, known in FORCING_VALUES.items():
        numbers = series(variable)
        low, high = forcing_limits(variable, timedelta(seconds=cut.step))
        near, bad = _outside(variable, numbers, cut.step)
        was = numbers[cut.period].copy() if bad.any() else None
        numbers[bad] = np.nan
        done = _fill(numbers, options.longest_gap)
        if variable == "shortwave":
            fill_shortwave(
                numbers, done,
                start + _seconds((np.arange(cut.size) - cut.pad) * cut.step),
                timedelta(seconds=cut.step), lats, lons)
        inside = numbers[cut.period]
        for i in np.flatnonzero(near[cut.period].any(axis=0)):
            moved[names[i]][variable] = int(near[cut.period][:, i].sum())
        for i in np.flatnonzero(done[cut.period].any(axis=0)):
            filled[names[i]][variable] = int(done[cut.period][:, i].sum())
        for i in np.flatnonzero(np.isnan(inside).any(axis=0)):
            open_ = np.isnan(inside[:, i])
            first = int(np.argmax(open_))
            odd = was[open_, i][np.isfinite(was[open_, i])]
            problems.append(
                f"{names[i]}: {variable}: {_count(open_.sum(), 'record')} "
                f"missing or outside {low:g} to {high:g} {known.units}"
                + (f", such as {odd[0]:g}" if len(odd) else "")
                + f"; the first at {_say(start + _seconds(first * cut.step))}"
                f" UTC, the longest gap is of "
                f"{_count(_longest(open_), 'record')}")
        values[variable] = inside.astype(known.dtype)
    if problems:
        raise ForcingError(
            "the forcing has gaps:\n" + _listed(problems)
            + "\nforcing.fill_gaps_up_to: N fills gaps of up to N records "
            "between two good ones by a straight line in time")
    record = {key: {place: counts for place, counts in found.items()
                    if counts}
              for key, found in (("filled", filled),
                                 ("set_to_the_limit", moved))}
    line = "records filled by a straight line in time"
    if "shortwave" in _sums(record["filled"]):
        line += (", for the shortwave by one of its share of what reaches the "
                 "top of the atmosphere")
    return values, record, [
        f"note: {said}: " + ", ".join(
            f"{variable} {count}" for variable, count in _sums(
                record[key]).items())
        + ("" if len(names) == 1 else
           f"; at {len(record[key])} of {len(names)} places")
        for key, said in (
            ("filled", line),
            ("set_to_the_limit", "records just outside the range, set to its "
             "limit")) if record[key]]


def _outside(variable, numbers, step):
    """Set what lies just outside the range of a variable to its limit, in
    place. Returns where that was, and where a number is missing or farther
    outside."""
    low, high = forcing_limits(variable, timedelta(seconds=step))
    with np.errstate(invalid="ignore"):
        near = ((numbers < low)
                & (numbers >= low - JUST_BELOW.get(variable, 0))
                | (numbers > high)
                & (numbers <= high + JUST_ABOVE.get(variable, 0)))
        numbers[near] = np.clip(numbers[near], low, high)
        return near, ~((numbers >= low) & (numbers <= high))


def _sums(counts):
    """Counts of each place, {place: {variable: count}}, added up."""
    out = {}
    for found in counts.values():
        for variable, count in found.items():
            out[variable] = out.get(variable, 0) + count
    return out


def _fill(numbers, longest):
    """Fill, in place, each gap of at most ``longest`` rows that has a number
    on both sides; return where."""
    gaps = np.isnan(numbers)
    if not longest or not gaps.any():
        return np.zeros_like(gaps)
    rows = np.arange(len(numbers))[:, None]
    before = np.maximum.accumulate(np.where(gaps, -1, rows), axis=0)
    after = np.minimum.accumulate(
        np.where(gaps, len(numbers), rows)[::-1], axis=0)[::-1]
    take = gaps & (before >= 0) & (after < len(numbers)) & (
        after - before - 1 <= longest)
    row, place = np.nonzero(take)
    low, high = before[take], after[take]
    one, other = numbers[low, place], numbers[high, place]
    numbers[take] = one + (other - one) * (row - low) / (high - low)
    return take


def fill_shortwave(light, gaps, starts, step, lats, lons):
    """Give the records ``gaps`` of the shortwave a value, in place. Both are
    (interval, place), and the intervals are those of sky_radiation().

    A straight line from one side of a gap to the other would light a night
    in it and take the noon from a day. What goes in a straight line here is
    the share of the radiation at the top of the atmosphere that comes
    through, between the nearest records with DAYLIGHT on both sides, or on
    the one that has any. Where no record has, a gap in which the sun is up
    stays open.
    """
    for i in np.flatnonzero(gaps.any(axis=0)):
        sky = sky_radiation(starts, step, [lats[i]], [lons[i]])[:, 0]
        known = np.flatnonzero((sky > DAYLIGHT) & ~gaps[:, i]
                               & np.isfinite(light[:, i]))
        rows = np.flatnonzero(gaps[:, i])
        share = np.nan if not len(known) else np.interp(
            rows, known, np.minimum(light[known, i] / sky[known], 1))
        light[rows, i] = np.where(sky[rows] > 0, share * sky[rows], 0)


def _longest(gaps):
    """The length of the longest run of True."""
    edges = np.flatnonzero(np.diff(np.r_[False, gaps, False]))
    return int((edges[1::2] - edges[::2]).max())


# ----------------------------- the sun ---------------------------------
def above_the_sky(starts, step, shortwave, lats, lons):
    """The share of the records with shortwave, for each place, that hold
    more of it than reaches the top of the atmosphere in the same interval.

    ``starts`` are the starts of the intervals in UTC, ``step`` is their
    length, and ``shortwave`` holds their means in W/m2 as (interval,
    place). A record of LIGHT or less does not count as one with shortwave.
    """
    share = np.zeros(len(lats))
    for i, (lat, lon) in enumerate(zip(lats, lons)):
        lit = shortwave[:, i] > LIGHT
        if lit.any():
            sky = sky_radiation(starts[lit], step, [lat], [lon])[:, 0]
            share[i] = (shortwave[lit, i] > sky).mean()
    return share


def _starts(period, cut):
    """Where the intervals of the period begin, in UTC."""
    return (np.datetime64(period.start.replace(tzinfo=None), "s")
            + _seconds(np.arange(cut.count) * cut.step))


def _sun_notes(names, lats, lons, values, period, cut, options, record):
    """Test the clock with the sun: stop, or give the lines to print."""
    step, starts = timedelta(seconds=cut.step), _starts(period, cut)
    light = values["shortwave"]
    share = above_the_sky(starts, step, light, lats, lons)
    lit = (light > LIGHT).any(axis=0)
    record["above_the_sky"] = {
        name: float(part) if any_ else None
        for name, part, any_ in zip(names, share, lit)}
    worst = int(share.argmax())
    said = (f"{share[worst]:.1%} of the records with shortwave"
            + (f" at {names[worst]}" if len(names) > 1 else "")
            + " lie above the top of the atmosphere")
    notes = [f"forcing: {said}" if lit.any() else
             f"forcing: no record has more than {LIGHT:g} W m-2 of "
             "shortwave, so the sun cannot show whether the clock is right"]
    warmest = _warmest(starts, cut.step, values["air_temperature"], lons)
    if warmest is not None:
        low, high = f"{warmest.min():.0f}", f"{warmest.max():.0f}"
        notes[0] += "; the mean day is warmest at " + (
            low if low == high else f"{low} to {high}") + " h solar time"
        record["warmest_hour"] = dict(zip(names, warmest.tolist()))
    if share[worst] > CLOCK_LIMIT:
        # the shift of the clock that would bring the fewest
        one = light[:, [worst]], [lats[worst]], [lons[worst]]
        shifts = sorted(range(-12, 13), key=abs)
        shares = [above_the_sky(starts + _seconds(hours * 3600), step,
                                *one)[0] for hours in shifts]
        hours = shifts[int(np.argmin(shares))]
        said = (
            f"{said}, and {CLOCK_LIMIT:.0%} are allowed. The stamps were "
            f"read as the {options.stamp} of an interval on a clock of "
            f"{clock_name(options.utc_offset)}, at "
            f"{_place(lats[worst], 'NS')}, "
            f"{_place((lons[worst] + 180) % 360 - 180, 'EW')}")
        check = "Check forcing.utc_offset_hours, forcing.stamp and the place"
        if min(shares) < share[worst] / 2:
            text = (f"the clock of the forcing looks wrong: {said}; with "
                    f"every interval {abs(hours)} h "
                    f"{'later' if hours > 0 else 'earlier'} it would be "
                    f"{min(shares):.1%}")
            if min(shares) > CLOCK_LIMIT:
                text += (", still too many: the hours alone do not mend it, "
                         "as where a series was made from daily values with "
                         "a sun of its own")
        else:
            text = (f"the shortwave of the forcing does not fit the sun: "
                    f"{said}; no other shift by whole hours halves it")
            check += (", and the unit of the shortwave; a series made from "
                      "daily values can also have a sun of its own")
        if options.on_clock_problem == "stop":
            raise ForcingError(
                f"{text}. {check}. forcing.on_clock_problem: report goes on "
                "with this clock")
        notes.append(f"note: {text}")
    return notes


def _warmest(starts, step, temperature, lons):
    """The hour of the mean day at which it is warmest, in the solar time of
    each place: the middle of the interval. None for a series of less than a
    day, or with intervals that do not show a day."""
    day = 86400
    if step > day // 4 or day % step or len(starts) * step < day:
        return None
    slot = (starts - starts.astype("datetime64[D]")).astype(int)
    slots = np.unique(slot)
    mean = np.array([temperature[slot == v].mean(axis=0) for v in slots])
    middle = (slots[mean.argmax(axis=0)] + step / 2) / 3600
    return (middle + np.asarray(lons) / 15) % 24


# ----------------------- means over the period -------------------------
def _mean_notes(names, lats, lons, values, period, cut, record):
    """The mean of every variable over the period, of the precipitation the
    amount, as the lines to print: a table for the user to look at, and a
    note for each that is not LIKELY. ``values`` are (interval, place)."""
    seen = {name: values[name].mean(axis=0, dtype="float64")
            for name in FORCING_VALUES}
    seen["precipitation"] *= cut.count
    judged = {name: (numbers, FORCING_VALUES[name].units)
              for name, numbers in seen.items()}
    days = cut.count * cut.step / 86400
    judged["precipitation"] = None if days < RAIN_DAYS else (
        seen["precipitation"] / days * 365.25, "mm a year")
    # the places lie close together, so that one has the sky of all
    sky = sky_radiation(_starts(period, cut), timedelta(seconds=cut.step),
                        [np.mean(lats)], lons[:1]).mean()
    judged["shortwave"] = None if sky < LIGHT else (
        100 * seen["shortwave"] / sky,
        "% of what reaches the top of the atmosphere")

    lines = [f"forcing: means over the period, {_short(days)} "
             f"day{'' if days == 1 else 's'}"]
    notes, unlikely = [], {}
    for name, numbers in seen.items():
        label, unit = name.replace("_", " "), FORCING_VALUES[name].units
        line = f"  {label}: {_span(numbers)} {unit}"
        if name == "precipitation":
            line += " in all"
        if judged[name] is not None:
            if judged[name][1] != unit:
                line += f", {_span(judged[name][0])} {judged[name][1]}"
            low, high = LIKELY[name]
            off = np.maximum(low - judged[name][0], judged[name][0] - high)
            if (off > 0).any():
                unlikely[name] = [names[i] for i in np.flatnonzero(off > 0)]
                notes.append(_unlikely(name, *judged[name], off, names))
        lines.append(line)
    record["over_the_period"] = {
        name: [float(numbers.min()), float(numbers.max())]
        for name, numbers in seen.items()}
    record["unlikely"] = unlikely
    return lines + notes


def _unlikely(name, numbers, unit, off, names):
    """The note for means that are outside of LIKELY by ``off``."""
    worst, others = int(off.argmax()), int((off > 0).sum()) - 1
    what = name.replace("_", " ")
    if unit == FORCING_VALUES[name].units:
        what = f"a mean {what}"
    where = "" if len(names) == 1 else f" at {names[worst]}" + (
        f" and {others} other place{'s' * (others > 1)}" if others else "")
    low, high = LIKELY[name]
    return (f"note: {what} of {_short(numbers[worst])} {unit}{where} is "
            f"unlikely, {low:g} to {high:,.0f} is expected. Is it in another "
            "unit, or did the sensor fail?")


def _short(number):
    """A number for the user: three digits, or all before the point."""
    return f"{number:,.0f}" if abs(number) >= 100 else f"{number:.3g}"


def _span(numbers):
    """The least and the greatest of some numbers, once if they are the
    same for the user."""
    low, high = _short(numbers.min()), _short(numbers.max())
    return low if low == high else f"{low} to {high}"


# ----------------------------- the case --------------------------------
def add_forcing(case, options, period, most=None, dem=None, cache=None,
                say=print):
    """Give ``case`` its forcing from the checked options of the
    configuration (config.ForcingOptions) for its ``period``; return notes
    for the user. ``most`` is the number of stations or grid cells that a
    model of the case can take; more of them stop the build, before any
    series is read.

    AORC needs the last three: the file with the DEM of the case, the folder in
    which downloads are kept, and what is called with a line on how far a
    download is. NLDAS-2 and PRISM need the last two."""
    form, months = options.form, None
    if options.monthly_precipitation == prism.NAME:
        # called once the source of the hours is known to have the period
        def months():
            return prism.Totals(
                *(np.datetime64(v.replace(tzinfo=None), "s")
                  for v in (period.start, period.end)),
                *case.grid.centers(*np.nonzero(
                    case.fields["basin_mask"].values == 1)), case.grid.crs,
                options.missing_in_basin == "nearest", cache, say)
    if form == FORCING_FORMS[0]:
        found = _stations(case, options, period, most)
    elif form == AORC:
        form = FORCING_FORMS[1]
        found = _aorc(case, options, period, most, dem, cache, say, months)
    elif form == NLDAS2:
        form = FORCING_FORMS[1]
        found = _nldas2(case, options, period, most, cache, say, months)
    else:
        found = _grid(case, options, period, most, months)
    parts, cut, sources, settings, record, notes = found
    settings = {
        "utc_offset_hours": options.utc_offset.total_seconds() / 3600,
        "stamp": options.stamp, **settings,
        "fill_gaps_up_to": options.longest_gap,
        "on_clock_problem": options.on_clock_problem,
        "wind_height_m": options.wind_height}
    # nothing of the case is touched before all of it can be made
    case.sources.update(sources)
    case.forcing = Forcing(
        form=form, start=period.start.astimezone(timezone.utc),
        step=timedelta(seconds=cut.step), sources=tuple(sources),
        interpolation=options.interpolation, settings=settings,
        record=record, **parts)
    return notes


def _timing_note(cut, options):
    return (f"{cut.count} intervals of {cut.step / 60:g} minutes, stamped "
            f"with the {options.stamp} of the interval on a clock of "
            f"{clock_name(options.utc_offset)}")


def _place(degrees, sides):
    """A latitude or a longitude for a message, such as 35.18 N."""
    return f"{abs(degrees):.2f} {sides[0 if degrees >= 0 else 1]}"


def _count(what, noun):
    """A number, or how many there are of something, with its noun."""
    number = len(what) if hasattr(what, "__len__") else int(what)
    return f"{number:,} {noun}{'' if number == 1 else 's'}"


def _listed(lines):
    """Lines of a message under each other, the first LISTED of them."""
    more = len(lines) - LISTED
    return "\n".join([f"  - {line}" for line in lines[:LISTED]] + (
        [f"  - and {more} more"] if more > 0 else []))
