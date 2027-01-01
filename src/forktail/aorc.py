"""The weather of AORC, fetched for the cells that a basin needs.

AORC, the Analysis of Record for Calibration, is the hourly weather from
February 1979 on that NOAA's Office of Water Prediction calibrates the
National Water Model with. It covers the conterminous United States and the
land in Canada and Mexico that drains there, in cells of 30 arc seconds:

    Fall, G., Kitzmiller, D., Pavlovic, S., Zhang, Z., Patrick, N.,
    St. Laurent, M., Trypaluk, C., Wu, W., Miller, D. (2023): The Office of
    Water Prediction's Analysis of Record for Calibration, version 1.1:
    Dataset description and precipitation evaluation. JAWRA Journal of the
    American Water Resources Association 59(6), 1246-1272,
    doi:10.1111/1752-1688.13143.

NOAA keeps it in a public storage bucket, a Zarr store for each year. A
variable is cut there into pieces of 144 hours, 128 rows and 256 columns. The
pieces under the basin are fetched whole, checked against the checksum that
the bucket has of them, and only the cells around the basin are kept
(downloads.py): one folder for the eight variables of 144 hours. So a
download that breaks off goes on from there, and another period of the same
basin fetches only what it does not share.

The hours. Rain is the sum of the hour that ends at the stamp. Temperature is
the value at the moment of the stamp (section 5.1 of the methods, below), and
so are the others, which the store does not say. For the shortwave the sun
does: in 24 days of each of nine years from 1979 to 2025, at most 1% of the
records lie above the top of the atmosphere at that moment, and 6 to 10% if
they are read as the mean of the hour before it
(docs/audit/aorc_2026_12_27.md). An hour of the case holds

    precipitation       the number at its end
    shortwave           the mean of the numbers at its two ends, times what
                        the curve of the sun between them makes of such a
                        mean; without this an hour with sunrise in it has
                        more than reaches the top of the atmosphere. None
                        where the sun is up at neither end
    all others          the mean of the numbers at its two ends. The wind
                        speed and the relative humidity are made for each
                        end first

    https://www.weather.gov/media/owp/operations/aorc_v1_1_methods.pdf

Relative humidity is over liquid water, by the formula of WMO-No. 8 (2018),
annex 4.B, from specific humidity, pressure and temperature. The three come
from different places, and together they can lie above saturation. Such a
moment counts as saturated, and the build says how many there are.

The place. The axes of the store count in steps of 0.008333 degrees, which is
30 arc seconds rounded; at the far end of a row that is 0.0028 degrees short,
about 200 m. Here the cells are at whole multiples of 30 arc seconds.

The elevation. AORC does not say which elevation its temperature is for. By
the methods (section 4.2.1) that is the average height of the terrain in the
area of a cell, so a cell has here the mean of the user's DEM over it. The
pressure shows how right this is, because its mean belongs to a height. Until
2015 the two agree; in steep land they are 16 to 34 m apart (standard
deviation). From 2016 on AORC comes from a grid of 2.5 km, of which the
terrain is smoother, and in the same land they are 136 to 234 m apart. In a
basin with snow that moves the melt in time; the same record says by how much
in DHSVM. The numbers of AORC are not changed for it. The build measures it
for every basin and tells it where it is large.
"""

import hashlib
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import timedelta
from pathlib import Path
from threading import Lock

import netCDF4
import numpy as np
import rasterio
import zstandard
from pyproj import Transformer
from rasterio.crs import CRS

from forktail.downloads import (DownloadError, NotThereError, bucket_file,
                                is_kept, kept)
from forktail.standard_case import Source
from forktail.sun import curve_of_the_sun
from forktail.terrain import HIGHEST, LOWEST, InputError

ADDRESS = "https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com"
VERSION = "v1.1"
TITLE = f"AORC {VERSION}"
LICENCE = ("open to the public for any use; NOAA asks to be named (NOAA Open "
           "Data Dissemination)")
FIRST = np.datetime64("1979-02-01T00", "h")     # its first record
SOUTH, WEST, PER_DEGREE = 20, -130, 120         # centre of the first cell
SHAPE = (4201, 8401)
PIECE = (144, 128, 256)         # hours, rows, columns
NO_VALUE = -32767
WIND_HEIGHT = 10.0              # m
KEPT = "aorc.nc"
LOT = 16            # rows and columns are kept in whole lots of so many
FAR = 32            # cells, up to which a basin may be from the next data
AT_ONCE = 8         # folders that are fetched side by side
MB = 17             # what the variables of a piece have together, about
POINTS = 40         # along each side of a cell, where the DEM is looked at
APART = 100         # m; heights further apart than this are told
# m; in a cell whose mean elevation is above this, places at exactly 0 m are
# taken for places where the DEM has no data
HIGH = 100
# The unit that the store names, and the size of a step of its whole numbers
VARIABLES = {
    "TMP_2maboveground": ("K", 0.1),
    "SPFH_2maboveground": ("kg/kg", 1e-4),
    "PRES_surface": ("Pa", 10.0),
    "UGRD_10maboveground": ("m/s", 0.1),
    "VGRD_10maboveground": ("m/s", 0.1),
    "DSWRF_surface": ("W/m^2", 0.1),
    "DLWRF_surface": ("W/m^2", 0.1),
    "APCP_surface": ("kg/m^2", 0.1)}
# What each variable of the case is made of, for its manifest
MADE_OF = {
    "air_temperature": "TMP_2maboveground, mean of the two ends of an hour",
    "wind_speed": "UGRD_10maboveground and VGRD_10maboveground, mean of the "
                  "speeds at the two ends",
    "relative_humidity": "SPFH_2maboveground, PRES_surface and "
                         "TMP_2maboveground, over liquid water (WMO-No. 8, "
                         "annex 4.B), at most 100%, mean of the two ends",
    "shortwave": "DSWRF_surface, mean of the two ends, with the curve of the "
                 "sun between them",
    "longwave": "DLWRF_surface, mean of the two ends",
    "precipitation": "APCP_surface, sum of the hour that ends at the stamp"}
_AXES = {"time": "seconds since 1970-01-01", "latitude": "degrees_north",
         "longitude": "degrees_east"}
OFF = 0.003         # degrees; the axes of the store are rounded
RECORDS = 1000      # that are worked on together
_HOUR = np.timedelta64(1, "h")
_NETCDF = Lock()    # the NetCDF library takes one thread at a time


class NoYearError(DownloadError):
    """AORC does not have a year."""


@dataclass(frozen=True)
class Cells:
    """The cells of the whole product, as forcing.py looks at a grid."""

    path: str
    crs: CRS
    y: np.ndarray
    x: np.ndarray


def cells():
    return Cells(TITLE, CRS.from_epsg(4326),
                 SOUTH + np.arange(SHAPE[0]) / PER_DEGREE,
                 WEST + np.arange(SHAPE[1]) / PER_DEGREE)


def moments(period, first=FIRST, title=TITLE):
    """The moments whose records a period needs: whole hours, from the one at
    or before its start to the one at or after its end. AORC has them from
    FIRST on, another product ``title`` from ``first`` on."""
    start = np.datetime64(period.start.replace(tzinfo=None), "h")
    end = np.datetime64(period.end.replace(tzinfo=None), "s")
    end = -((-end.astype(int)) // 3600) * _HOUR + np.datetime64(0, "h")
    if start < first:
        raise DownloadError(f"{title} begins at {_say(first)}, after the "
                            f"period does, at {_say(start)}")
    return np.arange(start, end + _HOUR, _HOUR)


def stamps(moments):
    """The ends of the hours between these moments."""
    return moments[1:].astype("datetime64[s]")


def _say(moment):
    return str(np.datetime64(moment, "m")).replace("T", " ") + " UTC"


# ----------------------------- the bucket ------------------------------
@dataclass(frozen=True)
class _Year:
    """The store of a year: its first record, and how many it has."""

    year: int

    @property
    def address(self):
        return f"{ADDRESS}/{self.year}.zarr"

    @property
    def first(self):
        return max(np.datetime64(f"{self.year}-01-01T00", "h"), FIRST)

    @property
    def hours(self):
        return int((np.datetime64(f"{self.year + 1}-01-01T00", "h")
                    - self.first) / _HOUR)


@dataclass(frozen=True)
class _Part:
    """The hours ``first`` to ``last`` (not with it) of a year, which are one
    piece of its time axis."""

    of: _Year
    first: int
    last: int

    @property
    def start(self):
        return self.of.first + self.first * _HOUR


def _parts(start, end):
    """The parts that hold the records from ``start`` to ``end``, both
    included."""
    parts = []
    for year in range(start.astype(object).year, end.astype(object).year + 1):
        of, size = _Year(year), PIECE[0]
        low = max(0, int((start - of.first) / _HOUR))
        high = min(of.hours - 1, int((end - of.first) / _HOUR))
        parts += [_Part(of, number * size, min((number + 1) * size, of.hours))
                  for number in range(low // size, high // size + 1)]
    return parts


def _look_at(of, window):
    """Look at how the store of a year is laid out and where the cells in
    ``window`` lie, and stop if that is not as known here: its numbers would
    be read wrongly. Returns the size of the pieces of its time axis."""
    try:
        answer, _ = bucket_file(f"{of.address}/.zmetadata")
    except NotThereError as exc:
        raise NoYearError(
            f"{TITLE} has no year {of.year} ({exc}). The last hour of a "
            "period needs the record at its end, so a period can end at "
            f"{_say(of.first - _HOUR)}, if the year before is there") from exc
    try:
        said = json.loads(answer)["metadata"]
        arrays = {name: (dict(said[f"{name}/.zarray"]),
                         dict(said[f"{name}/.zattrs"]))
                  for name in (*VARIABLES, *_AXES)}
    except (ValueError, KeyError, TypeError) as exc:
        raise DownloadError(f"{of.address}/.zmetadata: cannot be read: "
                            f"{type(exc).__name__}: {exc}") from exc
    sizes = {}
    for name, (array, words) in arrays.items():
        known = {"dtype": "<f8", "filters": None, "order": "C",
                 "zarr_format": 2, "dimension_separator": "."}
        named = {"_ARRAY_DIMENSIONS": [name], "units": _AXES.get(name)}
        length = dict(zip(_AXES, (of.hours, *SHAPE)))
        if name in VARIABLES:
            unit, step = VARIABLES[name]
            known |= {"dtype": "<i2", "chunks": list(PIECE),
                      "shape": list(length.values())}
            named = {"_ARRAY_DIMENSIONS": list(_AXES), "units": unit,
                     "missing_value": NO_VALUE, "add_offset": 0,
                     "aorc_version": VERSION}
            scale = words.get("scale_factor")
            if not (isinstance(scale, float) and abs(scale / step - 1) < 1e-6):
                _another_layout(of, name, "scale_factor", scale, step)
        else:
            known["shape"] = [length[name]]
        array = {"dimension_separator": ".", **array}
        words = {"add_offset": 0, **words}
        for found, wanted in ((array, known), (words, named)):
            for key, value in wanted.items():
                if found.get(key) != value:
                    _another_layout(of, name, key, found.get(key), value)
        packing = array.get("compressor")
        if not isinstance(packing, dict) or packing.get("id") != "zstd":
            _another_layout(of, name, "compressor", packing, "zstd")
        if name in _AXES:
            sizes[name], = array["chunks"]
    whole = cells()
    for name, axis, centres in zip(("latitude", "longitude"), window,
                                   (whole.y, whole.x)):
        _check_axis(of, name, sizes[name], axis.start,
                    centres[axis.start:axis.stop], OFF)
    return sizes["time"]


def _another_layout(of, name, what, found, wanted):
    raise DownloadError(
        f"{of.address}/{name} is not laid out as this version of Forktail "
        f"knows it: {what} is {found!r}, not {wanted!r}")


def _check_axis(of, name, size, first, wanted, off):
    """Stop where an axis does not have the numbers ``wanted`` from its
    number ``first`` on."""
    last, found = first + len(wanted), []
    for number in range(first // size, (last - 1) // size + 1):
        address = f"{of.address}/{name}/{number}"
        found.append(_unpacked(bucket_file(address)[0], "<f8", size, address))
    found = np.concatenate(found)[first % size:][:len(wanted)]
    wrong = ~(np.abs(found - wanted) <= off)
    if wrong.any():
        i = int(wrong.argmax())
        _another_layout(of, name, f"number {first + i}", float(found[i]),
                        float(wanted[i]))


def _unpacked(content, dtype, size, address):
    """The ``size`` numbers of a piece."""
    wanted = size * np.dtype(dtype).itemsize
    try:
        data = zstandard.ZstdDecompressor().decompress(
            content, max_output_size=wanted)
    except zstandard.ZstdError as exc:
        raise DownloadError(f"{address}: cannot be unpacked: {exc}") from exc
    if len(data) != wanted:
        raise DownloadError(f"{address}: has {len(data):,} bytes when it is "
                            f"unpacked, not {wanted:,}")
    return np.frombuffer(data, dtype)


# ----------------------------- the download ----------------------------
def pieces(window):
    """How many pieces of a variable lie under a window of the cells, for
    each part of the time."""
    rows, cols = (len({v // size for v in axis})
                  for axis, size in zip(_lots(window), PIECE[1:]))
    return rows * cols


def _lots(window):
    """The rows and the columns that are kept for a window, two ranges. They
    never reach into another piece than the window does."""
    return [range(axis.start // LOT * LOT,
                  min(-(-axis.stop // LOT) * LOT, size))
            for axis, size in zip(window, SHAPE)]


def fetch(first, last, window, folder, say, names=tuple(VARIABLES)):
    """Have the records from the moment ``first`` to ``last`` of the cells in
    ``window``, a slice of the rows and one of the columns, in the cache
    ``folder``; what is not there yet is fetched. ``say`` is told how much
    that is, and how far it is. ``names`` are the variables that are needed;
    a part that is there with all of them is taken too.

    Returns [(part, what is kept of it)] in the order of time, and the rows
    and the columns that are kept, two ranges."""
    window, parts = _lots(window), _parts(first, last)

    def request(part, variables):
        return {
            "address": ADDRESS, "version": VERSION, "year": part.of.year,
            "hours": [part.first, part.last],
            "rows": [window[0].start, window[0].stop],
            "columns": [window[1].start, window[1].stop],
            "variables": sorted(variables)}
    requests = {part: request(part, VARIABLES) for part in parts}
    for part, whole in requests.items():
        if not is_kept(folder, "aorc", whole):
            requests[part] = request(part, names)
    missing = [part for part in parts
               if not is_kept(folder, "aorc", requests[part])]
    sizes = {of: _look_at(of, window) for of in sorted(
        {part.of for part in missing}, key=lambda of: of.year)}
    files = len(missing) * len(names) * pieces(window)
    if files:
        size = files / len(VARIABLES) * MB
        say(f"{TITLE}: fetching {files:,} files, about "
            + (f"{size:,.0f} MB" if size < 1000 else f"{size / 1000:,.1f} GB")
            + f", for {_say(first)} to {_say(last)}")

    def have(part):
        return kept(folder, "aorc", requests[part], lambda draft: _fetch(
            part, window, sizes[part.of], draft, names))
    with ThreadPoolExecutor(AT_ONCE) as pool:
        jobs = [pool.submit(have, part) for part in missing]
        try:
            for done, job in enumerate(as_completed(jobs), start=1):
                job.result()
                tenth = 10 * done // len(jobs)
                if tenth > 10 * (done - 1) // len(jobs):
                    say(f"{TITLE}: {tenth * 10}% fetched")
        except BaseException:
            pool.shutdown(wait=True, cancel_futures=True)
            raise
    return [(part, have(part)) for part in parts], window


def _blocks(axis, size):
    """The pieces that cover the range ``axis``: the number of each, what is
    needed of it, and where that goes."""
    for number in range(axis.start // size, (axis.stop - 1) // size + 1):
        low = max(axis.start, number * size)
        high = min(axis.stop, (number + 1) * size)
        yield (number, slice(low - number * size, high - number * size),
               slice(low - axis.start, high - axis.start))


def _fetch(part, window, size, folder, names):
    """Fetch the pieces of a part for the variables ``names`` and write what
    lies in ``window`` into ``folder``; return what the bucket says of each.
    The time axis is cut into pieces of ``size``."""
    values, said = {}, {}
    hours, number = part.last - part.first, part.first // PIECE[0]
    _check_axis(part.of, "time", size, part.first, 3600.0 * (
        part.start.astype(int) + np.arange(hours)), 0)
    for name in names:
        values[name] = np.empty((hours, *map(len, window)), "<i2")
        for row, rows, to_rows in _blocks(window[0], PIECE[1]):
            for col, cols, to_cols in _blocks(window[1], PIECE[2]):
                file = f"{name}/{number}.{row}.{col}"
                address = f"{part.of.address}/{file}"
                content, said[file] = bucket_file(address)
                piece = _unpacked(content, "<i2", int(np.prod(PIECE)),
                                  address).reshape(PIECE)
                values[name][:, to_rows, to_cols] = piece[:hours, rows, cols]
    with _NETCDF:
        _write(folder / KEPT, part, window, values)
    return said


def _write(path, part, window, values):
    whole = cells()
    axes = {"time": part.start.astype(int) + np.arange(part.last - part.first),
            "latitude": whole.y[window[0].start:window[0].stop],
            "longitude": whole.x[window[1].start:window[1].stop]}
    with netCDF4.Dataset(path, "w") as nc:
        nc.title = f"A part of {TITLE}, as whole numbers from {ADDRESS}"
        for name, numbers in axes.items():
            nc.createDimension(name, len(numbers))
            axis = nc.createVariable(name, "f8", (name,))
            axis.units = {"time": "hours since 1970-01-01 00:00:00"}.get(
                name, _AXES[name])
            axis[:] = numbers
        for name, numbers in values.items():
            out = nc.createVariable(
                name, "i2", tuple(axes), fill_value=NO_VALUE, zlib=True,
                complevel=1, chunksizes=numbers.shape)
            out.units, out.scale_factor = VARIABLES[name]
            out.set_auto_maskandscale(False)
            out[:] = numbers


def _numbers(parts, first, count, name, rows, cols):
    """What the ``parts`` of fetch() have of a variable at ``count`` moments
    from ``first`` on, as (moment, cell); NaN where AORC has no value.
    ``rows`` and ``cols`` are counted from the first that are kept."""
    top, left = rows.min(), cols.min()
    window = np.s_[top:rows.max() + 1, left:cols.max() + 1]
    out = np.empty((count, len(rows)))
    # the moments that a part has, counted from the first that is needed
    start = int((parts[0][0].start - first) / _HOUR)
    for part, found in parts:
        stop = start + part.last - part.first
        low, high = max(0, start), min(count, stop)
        if low < high:
            with netCDF4.Dataset(found.folder / KEPT) as nc:
                variable = nc[name]
                variable.set_auto_maskandscale(False)
                block = variable[(slice(low - start, high - start),
                                  *window)][:, rows - top, cols - left]
            out[low:high] = np.where(
                block == NO_VALUE, np.nan, block * VARIABLES[name][1])
        start = stop
    return out


def rain(first, last, window, rows, cols, folder, say):
    """The precipitation of the hours that end at ``first`` and at ``last``
    and of those between them, as (hour, cell), and the parts of fetch() that
    hold it. NaN where AORC has none, as before FIRST and after its last year.
    Nothing but the precipitation is fetched for it."""
    out, found = np.full((int((last - first) / _HOUR) + 1, len(rows)),
                         np.nan), []
    for year in range(first.astype(object).year, last.astype(object).year + 1):
        of = _Year(year)
        low = max(first, of.first)
        high = min(last, of.first + (of.hours - 1) * _HOUR)
        if low > high:
            continue
        try:
            parts, (top, left) = fetch(low, high, window, folder, say,
                                       ("APCP_surface",))
        except NoYearError:
            continue
        at, count = (int(v / _HOUR) for v in (low - first, high - low))
        out[at:at + count + 1] = _numbers(
            parts, low, count + 1, "APCP_surface", rows - top.start,
            cols - left.start)
        found += parts
    return out, found


# ----------------------------- the weather -----------------------------
def relative_humidity(specific, pressure, temperature):
    """Over liquid water, in %, from kg/kg, Pa and degC (WMO-No. 8, 2018,
    annex 4.B); above 100 in air above saturation."""
    vapour = specific * pressure / (0.62198 + 0.37802 * specific)
    return 100 * vapour / (611.2 * np.exp(17.62 * temperature
                                          / (243.12 + temperature)))


class Weather:
    """The hours between some moments in a window of the cells, fetched where
    the cache does not have them, as the grid that forcing.py reads. Record i
    is the hour from moment i to moment i + 1. Rows and columns are those of
    the whole product."""

    path = title = TITLE
    units = {"air_temperature": "degC", "wind_speed": "m s-1",
             "relative_humidity": "%", "shortwave": "W m-2",
             "longwave": "W m-2", "precipitation": "mm"}

    def __init__(self, moments, window, dem, folder, say):
        whole = cells()
        self.crs, self.y, self.x = whole.crs, whole.y, whole.x
        self.moments, self.window = moments, window
        self.parts, kept_cells = fetch(moments[0], moments[-1], window,
                                       folder, say)
        self.around = []        # parts with the rain before and after
        self.folder, self.say = folder, say
        self.top, self.left = (axis.start for axis in kept_cells)
        self.dem = dem
        self.heights, self.covered, self.zeros, _ = mean_elevation(
            dem, self.y[window[0]], self.x[window[1]])
        self.wet = 0, 0, 0.0

    def elevation(self, window):
        return self.heights[tuple(
            slice(part.start - own.start, part.stop - own.start)
            for part, own in zip(window, self.window))]

    def record(self, name, number, window):
        """A record of a variable of the case in a window of the cells."""
        rows, cols = np.mgrid[window]
        return self._made(name, number, number + 1, rows.ravel(),
                          cols.ravel()).reshape(rows.shape)

    def series(self, name, records, rows, cols):
        """A slice of the records in the cells at ``rows`` and ``cols``, as
        (record, cell)."""
        out = np.empty((records.stop - records.start, len(rows)))
        for low in range(records.start, records.stop, RECORDS):
            high = min(low + RECORDS, records.stop)
            out[low - records.start:high - records.start] = self._made(
                name, low, high, rows, cols)
        return out

    def rain(self, first, last, rows, cols):
        """The precipitation of other hours in these cells; see rain()."""
        out, parts = rain(first, last, self.window, rows, cols, self.folder,
                          self.say)
        self.around += parts
        return out

    def _made(self, name, low, high, rows, cols):
        """The records ``low`` to ``high`` (not with it) of a variable of the
        case."""
        def moments(own, first=low):
            return self._moments(own, first, high + 1, rows, cols)
        if name == "precipitation":
            return moments("APCP_surface", low + 1)
        if name == "wind_speed":
            values = np.hypot(moments("UGRD_10maboveground"),
                              moments("VGRD_10maboveground"))
        elif name == "relative_humidity":
            values = relative_humidity(
                moments("SPFH_2maboveground"), moments("PRES_surface"),
                moments("TMP_2maboveground") - 273.15)
            self._count_wet(values[1:])
            values = np.minimum(values, 100)
        else:
            values = moments({"air_temperature": "TMP_2maboveground",
                              "shortwave": "DSWRF_surface",
                              "longwave": "DLWRF_surface"}[name])
            if name == "air_temperature":
                values -= 273.15
        mean = (values[:-1] + values[1:]) / 2
        if name == "shortwave":
            mean *= curve_of_the_sun(
                self.moments[low:high], timedelta(hours=1), self.y[rows],
                self.x[cols])
        return mean

    def _moments(self, name, low, high, rows, cols):
        """What AORC has of a variable at the moments ``low`` to ``high`` (not
        with it), as (moment, cell); NaN where it has no value."""
        return _numbers(self.parts, self.moments[low], high - low, name,
                        rows - self.top, cols - self.left)

    def _heights_by_pressure(self, rows, cols):
        """The height that the mean pressure of each cell belongs to, in m
        above the level of 1013.25 hPa: dry air, which is warmer below by
        6.5 degC for each km."""
        level, count = np.zeros((2, len(rows)))
        warmth = []
        for low in range(0, len(self.moments), RECORDS):
            high = min(low + RECORDS, len(self.moments))
            pressure = self._moments("PRES_surface", low, high, rows, cols)
            level += np.nansum(np.log(101325 / pressure), axis=0)
            count += np.isfinite(pressure).sum(axis=0)
            warmth.append(np.nanmean(self._moments(
                "TMP_2maboveground", low, high, rows, cols)))
        level *= 287.05 / 9.80665 / count
        return np.mean(warmth) * level / (1 - 0.0065 / 2 * level)

    def _count_wet(self, humidity):
        above, count, highest = self.wet
        has = humidity[np.isfinite(humidity)]
        self.wet = (above + int((has > 100).sum()), count + has.size,
                    max(highest, has.max(initial=0)))

    def sources(self):
        """The Source of each year, by its name in the case."""
        years, sources = {}, {}
        for part, found in {found.folder: (part, found) for part, found in
                            self.parts + self.around}.values():
            years.setdefault(part.of, []).append(found)
        for of, found in sorted(years.items(), key=lambda item: item[0].year):
            sums = "".join(f"{item.record['files'][KEPT]}\n"
                           for item in found)
            sources[f"aorc_{of.year}"] = Source(
                f"AORC (NOAA): the weather of {of.year}", VERSION, LICENCE,
                of.address, max(item.day for item in found),
                hashlib.sha256(sums.encode()).hexdigest())
        return sources

    def settings(self):
        return {"product": TITLE, "variables": MADE_OF,
                "elevation": "mean of the DEM over the cell"}

    def notes(self, rows, cols):
        """What is to be said of the cells that serve the basin, after their
        series were read."""
        days = sorted({found.day for _, found in self.parts})
        folder = Path(self.parts[0][1].folder).parent
        at = rows - self.window[0].start, cols - self.window[1].start
        heights = self.heights[at]
        low, high = f"{heights.min():,.0f}", f"{heights.max():,.0f}"
        notes = [
            f"forcing: {TITLE}, fetched on " + " to ".join(
                dict.fromkeys((days[0], days[-1])))
            + f" and kept in {folder}; AORC names no elevation, and a cell "
            "has the mean of the DEM over it, " + (
                low if low == high else f"{low} to {high}") + " m"]
        zeros = self.zeros[at]
        some = zeros > 0
        if some.any():
            low, high = (f"{v:,.0f}" for v in (heights[some].min(),
                                               heights[some].max()))
            notes.append(
                f"note: {self.dem}: in {int(some.sum())} of the {len(rows)} "
                "cells of AORC that serve the basin the elevation is exactly "
                f"0 m in places, in up to {zeros.max():.0%} of the cell, "
                "where the rest of it lies at "
                + (low if low == high else f"{low} to {high}") + " m. That "
                "looks like a value for missing data that the file does not "
                "declare. The mean of the cell leaves these places out, but "
                "the routing takes them for land. Declare the value in the "
                "file if they are none")
        covered = self.covered[at]
        some = covered < 1
        if some.any():
            notes.append(
                f"note: the DEM covers {int(some.sum())} of the {len(rows)} "
                f"cells of AORC only in part, down to {covered.min():.0%}; "
                "such a cell has the mean elevation of that part. A DEM that "
                "reaches 1 km beyond the basin covers them whole")
        away = self._heights_by_pressure(rows, cols) - heights
        away -= away.mean()         # which the weather moves
        spread, most = away.std(), np.abs(away).max()
        if spread > APART:
            notes.append(
                "note: the terrain of AORC is not that of the DEM: by its "
                f"pressure, the heights of the cells differ by {spread:.0f} m "
                f"(standard deviation), up to {most:.0f} m. "
                "From 2016 on AORC comes from a grid of 2.5 km, with a "
                "smoother terrain. Where the land is lower than that, in a "
                "valley, the temperature is too low, and on a ridge it is too "
                "high, by 0.3 to 0.7 degC for each 100 m. No number is "
                "changed for it")
        return notes + self._wet_notes("AORC")

    def _wet_notes(self, name):
        above, count, highest = self.wet
        return [] if not above else [
            f"note: {_percent(above / count)} of the humidity of {name} lies "
            f"above saturation at the temperature and the pressure that {name}"
            f" gives, up to {highest:.0f}%; it counts as 100%"]


def _percent(share):
    return f"{share:.1%}" if share >= 0.0005 else "less than 0.1%"


def check_dem(path, rows, cols):
    """Stop where the DEM has numbers under these cells of AORC that cannot
    be elevations. The cells reach beyond the basin, for which terrain.py
    looks at them."""
    whole, top, left = cells(), rows.min(), cols.min()
    *_, wrong = mean_elevation(path, whole.y[top:rows.max() + 1],
                               whole.x[left:cols.max() + 1])
    found = wrong[rows - top, cols - left]
    found = found[found != 0]
    if found.size:
        raise InputError(
            f"{path}: beside the basin, in {found.size} of the {len(rows)} "
            "cells of AORC that serve it, this DEM has elevations such as "
            f"{found[np.abs(found).argmax()]:g}, which cannot be metres. "
            "Does the file declare its value for missing data, and is its "
            "unit the metre?")


def mean_elevation(path, y, x):
    """What a DEM has over the cells of AORC with these centres, each as
    (row, column): the mean elevation; the share of the cell that counts in
    it; the share that is exactly 0 m amid land above HIGH and does not count;
    and the number farthest off that cannot be an elevation, 0 where there is
    none. The DEM is looked at in POINTS by POINTS places of a cell."""
    steps = ((np.arange(POINTS) + 0.5) / POINTS - 0.5) / PER_DEGREE
    lon = (x[:, None] + steps).ravel()
    total, count, zeros, wrong = np.zeros((4, len(y), len(x)))
    with rasterio.open(path) as src:
        move = Transformer.from_crs(4326, src.crs, always_xy=True).transform
        for i, middle in enumerate(y):
            values = _values_at(src, *move(*np.meshgrid(lon, middle + steps)))
            values = values.reshape(POINTS, len(x), POINTS)
            has = (values >= LOWEST) & (values <= HIGHEST)
            total[i] = np.where(has, values, 0).sum(axis=(0, 2))
            zeros[i] = (values == 0).sum(axis=(0, 2))
            count[i] = has.sum(axis=(0, 2)) - zeros[i]
            odd = np.where(has | np.isnan(values), 0, values)
            low, high = odd.min(axis=(0, 2)), odd.max(axis=(0, 2))
            wrong[i] = np.where(-low > high, low, high)
    left_out = np.where(total > HIGH * count, zeros, 0)
    count += zeros - left_out
    return (np.divide(total, count, out=np.full(count.shape, np.nan),
                      where=count > 0), count / POINTS ** 2,
            left_out / POINTS ** 2, wrong)


def _values_at(src, x, y):
    """The numbers of an open raster at places in its own coordinate system;
    NaN outside of it and where it has none."""
    out = np.full(x.shape, np.nan)
    to = ~src.transform
    cols, rows = to.a * x + to.b * y + to.c, to.d * x + to.e * y + to.f
    inside = ((rows >= 0) & (rows < src.height)
              & (cols >= 0) & (cols < src.width))
    if inside.any():
        rows, cols = rows[inside].astype(int), cols[inside].astype(int)
        top, left = rows.min(), cols.min()
        block = src.read(1, masked=True, window=(
            (top, rows.max() + 1), (left, cols.max() + 1)))
        out[inside] = block.astype("float64").filled(np.nan)[
            rows - top, cols - left]
    return out
