"""The weather of NLDAS-2, fetched for the cells that a basin needs.

NLDAS-2, the second phase of the North American Land Data Assimilation
System, is the hourly weather from January 1979 on that NASA and NOAA drive
four land surface models with. It covers 25 to 53 degrees north and 125 to 67
degrees west in cells of 1/8 degree, about 12 km:

    Xia, Y., Mitchell, K., Ek, M., Sheffield, J., Cosgrove, B., Wood, E.,
    Luo, L., Alonge, C., Wei, H., Meng, J., Livneh, B., Lettenmaier, D.,
    Koren, V., Duan, Q., Mo, K., Fan, Y., Mocko, D. (2012):
    Continental-scale water and energy flux analysis and validation for the
    North American Land Data Assimilation System project phase 2 (NLDAS-2):
    1. Intercomparison and application of model products. Journal of
    Geophysical Research: Atmospheres 117, D03109,
    doi:10.1029/2011JD016048.

This is its primary forcing, File A, in version 2.0 (NLDAS_FORA0125_H,
doi:10.5067/THUF4J1RLSYG). NASA keeps a file for each hour, which holds the
continent; a basin needs one to a few cells of 400,000 of them. So the cells
come from NASA's service for series, which sends one variable of one cell as
text. It is asked for up to YEARS years at once, and every calendar year of
an answer is kept in a folder of its own (downloads.py): a download that
breaks off goes on from there, and another period or another basin fetches
only what it does not share.

Who asks. NASA gives the data to everybody who signs in. Here a token does
that, which the user makes on NASA's page and puts into the environment
variable TOKEN. It is read when something has to be fetched, and goes into the
head of the requests to that service and nowhere else: into no message, no
record and no case. What the cache has needs no token.

The hours. Rain is the sum of the hour that ends at the stamp, and all others
are for the moment of the stamp (NASA's README of NLDAS-2.0, tables 3 and 8).
They come from a reanalysis of every three hours, NARR, and how they go
between those shows in the numbers (docs/audit/nldas2_2027_01_01.md):
temperature, humidity, pressure and wind in a straight line, the shortwave
with the sun, and the longwave stands still for the three hours that begin at
00, 03, 06 ... UTC, whose mean it is in NARR. So an hour of the case is made
as with AORC (aorc.py), but for the longwave:

    precipitation       the number at its end
    longwave            the number at its start
    shortwave           the mean of the numbers at its two ends, with the
                        curve of the sun between them
    all others          the mean of the numbers at its two ends

The place and the elevation. NASA brought temperature, pressure, humidity and
longwave from the terrain of NARR to that of NLDAS-2, by 6.5 degC for each km
and with the relative humidity as it was, and it gives the map of that
terrain: the mean height of each cell. The case keeps the numbers as they are
and these heights with them, not the mean of the user's DEM as with AORC. A
basin is often hundreds of metres off the mean of its cell, and a model that
is told the height of the numbers brings the temperature from there to each of
its own cells by its lapse rate. With another height for the cell, the whole
basin would be warmer or colder by 0.65 degC for each 100 m.

The rain is made from the gauges of each day with an adjustment for the
terrain after the climate of PRISM, and it is not changed for the height of
the basin in its cell. Two things in how it is made changed within the
record, and the build tells a period that goes over such a day (CHANGES). In
two months of 2007 it lies on the wrong days, and the build tells that too
(FAULTS).
"""

import hashlib
import os
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import lru_cache
from pathlib import Path
from urllib.parse import urlencode

import netCDF4
import numpy as np
from rasterio.crs import CRS

from forktail import aorc
from forktail.downloads import (DownloadError, NotThereError, RefusedError,
                                fetched, is_kept, kept)
from forktail.standard_case import Source

ADDRESS = "https://api.giovanni.earthdata.nasa.gov/timeseries"
HEIGHTS = ("https://ldas.gsfc.nasa.gov/sites/default/files/ldas/nldas/"
           "NLDAS_elevation.nc4")
SIGN_IN = "https://urs.earthdata.nasa.gov"
TOKEN = "EARTHDATA_TOKEN"       # the environment variable
TITLE = "NLDAS-2"
GROUND = f"{TITLE} (NASA): the mean height of the cells"    # of a source
VERSION = "2.0"
PRODUCT = f"NLDAS_FORA0125_H.{VERSION}"
LICENCE = ("open to the public for any use; NASA asks to be named, with "
           "doi:10.5067/THUF4J1RLSYG")
FIRST = np.datetime64("1979-01-01T13", "h")     # its first record
SOUTH, WEST, PER_DEGREE = 25.0625, -124.9375, 8     # centre of the first cell
SHAPE = (224, 464)
NO_VALUE = -9999
WIND_HEIGHT = 10.0              # m
KEPT = "series.csv"
FAR = 4             # cells; data are not looked for further from the basin
YEARS = 10          # in one answer; the service refuses more than about 20
AT_ONCE = 4         # answers that are waited for side by side
LINE = 24           # bytes of a record, about
TABLES = 8          # years of a variable that are held in memory
# The variables of File A with their units, by the names that aorc.Weather
# asks for: what it makes of the two ends of an hour holds here too
VARIABLES = {
    "TMP_2maboveground": ("Tair", "K"),
    "SPFH_2maboveground": ("Qair", "kg kg-1"),
    "PRES_surface": ("PSurf", "Pa"),
    "UGRD_10maboveground": ("Wind_E", "m s-1"),
    "VGRD_10maboveground": ("Wind_N", "m s-1"),
    "DSWRF_surface": ("SWdown", "W m-2"),
    "DLWRF_surface": ("LWdown", "W m-2"),
    "APCP_surface": ("Rainf", "kg m-2")}
RAIN = "Rainf"
# What each variable of the case is made of, for its manifest
MADE_OF = {
    "air_temperature": "Tair, mean of the two ends of an hour",
    "wind_speed": "Wind_E and Wind_N, mean of the speeds at the two ends",
    "relative_humidity": "Qair, PSurf and Tair, over liquid water (WMO-No. "
                         "8, annex 4.B), at most 100%, mean of the two ends",
    "shortwave": "SWdown, mean of the two ends, with the curve of the sun "
                 "between them",
    "longwave": "LWdown, at the start of the hour; it stands still for three "
                "hours from 00, 03, ... UTC on",
    "precipitation": "Rainf, sum of the hour that ends at the stamp"}
# From when on the rain is made in another way, and what that means
CHANGES = (
    (np.datetime64("1996-07-01T00", "h"),
     f"before July 1996 the rain of a day of {TITLE} is split into its hours "
     "mostly by gauges on a grid of 2 by 2.5 degrees, and later by radar. The "
     "sums of the days are not touched by it, but do not compare the rain of "
     "single hours, or floods, before and after"),
    (np.datetime64("2012-01-01T00", "h"),
     f"from 2012 on the rain of the days of {TITLE} comes from another "
     "analysis of the gauges. NASA names the mountains of the West, the "
     "coasts and the land along the border with Mexico as places where the "
     "two differ. Do not compare the years before and after there"))
# Weeks in which the rain is wrong, and how. Fall et al. (2023), doi:10.1111/
# 1752-1688.13143, found the four days; that no other month since 1979 has
# such a fault was looked up at 48 stations (docs/audit/nldas2_2027_01_01.md)
FAULTS = (
    (np.datetime64("2007-11-02T00", "h"), np.datetime64("2008-01-01T12", "h"),
     f"from November 2 to December 31, 2007 the rain of {TITLE} comes four "
     "days late in the whole country, and some of it is missing, such as the "
     "storm that flooded western Washington on December 3. Do not compare "
     "days of the flow in these weeks. AORC has this rain on its days"),)
_HEADER = "Timestamp (UTC),Data"
_HOUR = np.timedelta64(1, "h")


def cells():
    return aorc.Cells(TITLE, CRS.from_epsg(4326),
                      SOUTH + np.arange(SHAPE[0]) / PER_DEGREE,
                      WEST + np.arange(SHAPE[1]) / PER_DEGREE)


def moments(period):
    """The moments whose records a period needs, as with AORC."""
    return aorc.moments(period, FIRST, TITLE)


def _say(moment):
    return str(np.datetime64(moment, "m")).replace("T", " ") + " UTC"


# ----------------------------- the heights -----------------------------
def heights(folder):
    """The mean height of every cell, in m, NaN where the map has none, and
    what the cache ``folder`` keeps of it."""
    found = kept(folder, "nldas2-heights", {"address": HEIGHTS}, _fetch_map)
    path = found.folder / "heights.nc4"
    whole = cells()
    with netCDF4.Dataset(path) as nc:
        try:
            values = nc["NLDAS_elev"]
            layout = (values.dimensions, values.shape, values.units)
            axes = [np.asarray(nc[name][:]) for name in ("lat", "lon")]
            values = np.ma.filled(values[0].astype("float64"), np.nan)
        except (IndexError, KeyError, AttributeError) as exc:
            raise DownloadError(f"{path}: is not laid out as this version of "
                                f"Forktail knows it: {exc}") from exc
    wanted = ("time", "lat", "lon"), (1, *SHAPE), "m"
    if layout != wanted or not all(
            len(a) == len(b) and np.allclose(a, b, rtol=0, atol=1e-4)
            for a, b in zip(axes, (whole.y, whole.x))):
        raise DownloadError(f"{path}: is not laid out as this version of "
                            f"Forktail knows it: {layout}, not {wanted}, or "
                            "with other cells")
    return values, found


def _fetch_map(folder):
    content = fetched(HEIGHTS)
    (folder / "heights.nc4").write_bytes(content)
    return {"bytes": len(content)}


# ----------------------------- the series ------------------------------
def _years(first, last):
    """The calendar years from the moment ``first`` to ``last``, as the first
    and the last record of each. A year begins with its first record, so that
    another period finds it in the cache. It ends with its last one or with
    ``last``, because those after it may not be there yet."""
    years = range(first.astype(object).year, last.astype(object).year + 1)
    return [(max(np.datetime64(f"{year}-01-01T00", "h"), FIRST),
             min(np.datetime64(f"{year}-12-31T23", "h"), last))
            for year in years]


def _wanted(name, place, year):
    """The request for a year of a variable in a cell."""
    whole = cells()
    return {"address": ADDRESS, "product": PRODUCT, "variable": name,
            "latitude": float(whole.y[place[0]]),
            "longitude": float(whole.x[place[1]]),
            "first": str(year[0]), "last": str(year[1])}


def fetch(first, last, places, names, folder, say):
    """Have the records from the moment ``first`` to ``last``, both included,
    of the variables ``names`` in the cells ``places``, each a row and a
    column, in the cache ``folder``; what is not there yet is fetched. ``say``
    is told how much that is, and how far it is.

    Returns {name: [(first record of a year, last one, what is kept of it in
    each cell)]}."""
    years = _years(first, last)
    requests = {(name, place): [_wanted(name, place, year) for year in years]
                for name in names for place in places}
    missing = []        # lists of requests for years that follow each other
    for series in requests.values():
        goes_on = False
        for request in series:
            if is_kept(folder, "nldas2", request):
                goes_on = False
                continue
            if not goes_on or len(missing[-1]) == YEARS:
                missing.append([])
            missing[-1].append(request)
            goes_on = True
    if missing:
        token = _token()
        size = sum(LINE * ((np.datetime64(request["last"])
                            - np.datetime64(request["first"])) / _HOUR + 1)
                   for job in missing for request in job) / 1e6
        say(f"{TITLE}: fetching {len(missing):,} series in "
            f"{len(places):,} cell{'' if len(places) == 1 else 's'}, about "
            f"{size:,.0f} MB, for {_say(first)} to {_say(last)}")
        _fetch_all(missing, token, folder, say)
    return {name: [(*year, [kept(folder, "nldas2", requests[name, place][i],
                                 None) for place in places])
                   for i, year in enumerate(years)] for name in names}


def _token():
    """What signs the requests in."""
    how = (f"Sign in at {SIGN_IN}, make a token there (Generate Token) and "
           f"set the variable {TOKEN} to it in the terminal of the build; "
           "write it into no file. What the cache has needs none, and "
           "neither does forcing.form: aorc")
    token = os.environ.get(TOKEN, "").strip()
    if not token:
        raise DownloadError(
            f"{TITLE}: NASA gives these data to everybody who signs in, and "
            f"the environment variable {TOKEN} has no token. {how}")
    # with another character in it, a line break for one, the request would
    # not go out, and the message of Python would repeat the token
    if not re.fullmatch(r"[A-Za-z0-9._~+/=-]+", token):
        raise DownloadError(
            f"{TITLE}: what the environment variable {TOKEN} has is no token: "
            "there is a character in it that none has, such as a space or a "
            f"quotation mark. {how}")
    return token


def _fetch_all(missing, token, folder, say):
    with ThreadPoolExecutor(AT_ONCE) as pool:
        jobs = [pool.submit(_fetch, job, token, folder) for job in missing]
        try:
            for done, job in enumerate(as_completed(jobs), start=1):
                job.result()
                tenth = 10 * done // len(jobs)
                if tenth > 10 * (done - 1) // len(jobs):
                    say(f"{TITLE}: {tenth * 10}% fetched")
        except BaseException:
            pool.shutdown(wait=True, cancel_futures=True)
            raise


def _fetch(job, token, folder):
    """Fetch the years of a list of requests in one answer, and keep each in
    its own folder."""
    first, last = (np.datetime64(job[i][key], "h")
                   for i, key in ((0, "first"), (-1, "last")))
    request = job[0]
    address = ADDRESS + "?" + urlencode({
        "data": f"{PRODUCT.replace('.', '_')}_{request['variable']}",
        "location": f"[{request['latitude']},{request['longitude']}]",
        "time": f"{first}:00:00/{last}:00:00"})
    try:
        content = fetched(address, _whole, token)
    except RefusedError as exc:
        raise DownloadError(
            f"{TITLE}: NASA's service turns the request down. {exc}. Where "
            f"this is about the token in the environment variable {TOKEN}: it "
            f"ends after 60 days, and a new one is made at {SIGN_IN} "
            "(Generate Token)") from exc
    except NotThereError as exc:
        raise DownloadError(
            f"{TITLE}: NASA's service has no record from {_say(first)} to "
            f"{_say(last)}. {exc}. It gets the newest weeks late and bit by "
            "bit. End the period earlier, or build again in some weeks"
            ) from exc
    if content.lstrip()[:1] in (b"<", b"{"):    # a page or a message
        raise DownloadError(
            f"{TITLE}: NASA's service sends no data but a page or a message, "
            "as it may for a token that it does not know. The one in the "
            f"environment variable {TOKEN} ends after 60 days, and a new one "
            f"is made at {SIGN_IN} (Generate Token). The answer begins with "
            f"{content.decode('utf-8', 'replace').split(chr(10))[0][:200]!r}")
    lines = _records(content, request, first, last)
    for request in job:
        low, high = (int((np.datetime64(request[key], "h") - first) / _HOUR)
                     for key in ("first", "last"))

        def write(draft):
            (draft / KEPT).write_text("\n".join(
                [f"Timestamp (UTC),{request['variable']}",
                 *lines[low:high + 1]]) + "\n", encoding="utf-8")
            return {"asked_for": [str(first), str(last)],
                    "bytes": len(content)}
        kept(folder, "nldas2", request, write)


def _whole(_, content):
    """Whether an answer goes to the last record that it names itself."""
    ends = re.search(rb"^end_time,(.{16})", content, re.MULTILINE)
    return ends is None or content.rstrip().rpartition(b"\n")[2].startswith(
        ends[1])


def _records(content, request, first, last):
    """The lines of the records from ``first`` to ``last`` in an answer, after
    a look at whether it is what was asked for."""
    what = (f"{request['variable']} at {request['latitude']} N, "
            f"{request['longitude']} E")

    def other(found, wanted):
        raise DownloadError(
            f"{TITLE}: {what}: the answer of {ADDRESS} is not laid out as "
            f"this version of Forktail knows it: {found!r}, not {wanted!r}")
    lines = content.decode("utf-8", "replace").splitlines()
    if _HEADER not in lines:
        other(lines[:1], _HEADER)
    top = lines.index(_HEADER)
    said = dict(line.split(",", 1) for line in lines[:top] if "," in line)
    units = dict(VARIABLES.values())
    for key, wanted in (
            ("prod_name", PRODUCT), ("param_short_name", request["variable"]),
            ("unit", units[request["variable"]]), ("undef", str(NO_VALUE))):
        if said.get(key) != wanted:
            other(f"{key},{said.get(key)}", f"{key},{wanted}")
    for key in ("lat", "lon"):
        wanted = request[{"lat": "latitude", "lon": "longitude"}[key]]
        if not re.fullmatch(r"-?[0-9.]+", said.get(key, "")) or abs(
                float(said[key]) - wanted) > 1e-4:
            other(f"{key},{said.get(key)}", f"{key},{wanted}")
    records = [line for line in lines[top + 1:] if line]
    number = re.compile(r"[0-9: -]{16},-?[0-9.]+(e[+-]?[0-9]+)?", re.I)
    for line in records:
        if not number.fullmatch(line):
            other(line, "2017-01-01 00:00,0.5")
    wanted = [str(moment).replace("T", " ") for moment in np.arange(
        first, last + _HOUR, _HOUR).astype("datetime64[m]")]
    found = [line[:16] for line in records]
    if found != wanted:
        _stop_at_gaps(what, found, wanted)
    return records


def _stop_at_gaps(what, found, wanted):
    """Stop where the service does not have every hour. It gets the newest
    days bit by bit, so what is missing now may be there later; nothing of
    such an answer is kept."""
    missing = sorted(set(wanted) - set(found))
    if not found or not missing or not set(found) <= set(wanted):
        raise DownloadError(f"{TITLE}: {what}: the answer of {ADDRESS} has "
                            "other records than those that were asked for, "
                            "or has them in another order")
    if missing[0] > found[-1]:
        raise DownloadError(
            f"{TITLE}: {what}: the records of NASA's service end at "
            f"{found[-1]} UTC so far, and the period needs them up to "
            f"{wanted[-1]} UTC. End the period earlier, or build again in "
            "some weeks")
    raise DownloadError(
        f"{TITLE}: {what}: NASA's service does not have {len(missing):,} of "
        f"the hours yet, the first at {missing[0]} UTC. It gets the newest "
        "weeks late and bit by bit. End the period before that hour, or "
        "build again in some weeks")


def _read(files):
    """The numbers of some kept files, each a cell, as (record, cell); NaN
    where there is none."""
    columns = [[line.rpartition(",")[2]
                for line in path.read_text(encoding="utf-8").splitlines()[1:]]
               for path in files]
    values = np.array(columns, dtype="float64").T
    values[values == NO_VALUE] = np.nan
    return values


# ----------------------------- the weather -----------------------------
class Weather(aorc.Weather):
    """The hours between some moments in some cells, fetched where the cache
    does not have them, as the grid that forcing.py reads. Record i is the
    hour from moment i to moment i + 1. Rows and columns are those of the
    whole product. ``ground`` is what heights() returns."""

    path = title = TITLE

    def __init__(self, moments, rows, cols, ground, folder, say):
        whole = cells()
        self.crs, self.y, self.x = whole.crs, whole.y, whole.x
        self.moments, self.folder, self.say = moments, folder, say
        self.heights, self.map = ground
        self.table = lru_cache(maxsize=TABLES)(_read)
        self.wet = 0, 0, 0.0
        self.places = _places(rows, cols)
        self.years = fetch(moments[0], moments[-1], self.places,
                           [name for name, _ in VARIABLES.values()], folder,
                           say)

    def elevation(self, window):
        return self.heights[window]

    def empty(self, rows, cols):
        """Which of these cells have no value at all in the first year. The
        map has a height at a few capes and islands where the weather has
        none."""
        _, _, found = self.years["Tair"][0]
        return np.isnan(self._table(found)).all(axis=0)[self._at(rows, cols)]

    def rain(self, first, last, rows, cols):
        """The rain of the hours that end at the moments ``first`` to
        ``last``, both included, in mm, as (hour, cell); NaN where there is
        none, as before the first record of all. Nothing but the rain is
        fetched, and the hours may lie outside of those of the case."""
        places = _places(rows, cols)
        out = np.full((int((last - first) / _HOUR) + 1, len(places)), np.nan)
        begins = max(first, FIRST)
        for start, _, found in fetch(begins, last, places, [RAIN],
                                     self.folder, self.say)[RAIN]:
            table = self._table(found)[max(0, int((first - start) / _HOUR)):]
            to = max(0, int((start - first) / _HOUR))
            out[to:to + len(table)] = table
        return out

    def _made(self, name, low, high, rows, cols):
        if name == "longwave":
            return self._moments("DLWRF_surface", low, high, rows, cols)
        return super()._made(name, low, high, rows, cols)

    def _moments(self, name, low, high, rows, cols):
        """What NLDAS-2 has of a variable, by its name in AORC, at the moments
        ``low`` to ``high`` (not with it), as (moment, cell)."""
        at = self._at(rows, cols)
        out = np.empty((high - low, len(at)))
        for start, end, found in self.years[VARIABLES[name][0]]:
            # the records of this year, counted as the moments are
            begins, stops = (int((moment - self.moments[0]) / _HOUR)
                             for moment in (start, end + _HOUR))
            first, last = max(low, begins), min(high, stops)
            if first < last:
                out[first - low:last - low] = self._table(found)[
                    first - begins:last - begins][:, at]
        return out

    def _table(self, found):
        return self.table(tuple(item.folder / KEPT for item in found))

    def _at(self, rows, cols):
        """Where these cells are among those that were fetched."""
        return [self.places.index(place) for place in _places(rows, cols)]

    def sources(self):
        """The Source of each year and of the heights, by its name in the
        case."""
        sources = {}
        series = list(self.years.values())
        for i, (start, *_) in enumerate(series[0]):
            year = start.astype(object).year
            found = [item for years in series for item in years[i][2]]
            sums = "".join(f"{item.record['files'][KEPT]}\n"
                           for item in found)
            sources[f"nldas2_{year}"] = Source(
                f"{TITLE} (NASA): the weather of {year}", VERSION, LICENCE,
                ADDRESS, max(item.day for item in found),
                hashlib.sha256(sums.encode()).hexdigest())
        sources["nldas2_heights"] = Source(
            GROUND, "", LICENCE, HEIGHTS, self.map.day,
            self.map.record["files"]["heights.nc4"])
        return sources

    def settings(self):
        return {"product": f"{TITLE}, File A, version {VERSION}",
                "variables": MADE_OF,
                "elevation": "mean height of the cell in NLDAS-2"}

    def notes(self, rows, cols):
        """What is to be said of the cells that serve the basin, after their
        series were read."""
        found = [item for years in self.years.values()
                 for *_, year in years for item in year]
        days = sorted({item.day for item in found})
        ground = self.heights[rows, cols]
        low, high = f"{ground.min():,.0f}", f"{ground.max():,.0f}"
        notes = [
            f"forcing: {TITLE}, File A, version {VERSION}, fetched on "
            + " to ".join(dict.fromkeys((days[0], days[-1])))
            + f" and kept in {Path(found[0].folder).parent}; its numbers are "
            "for the mean height of a cell, which NASA gives, "
            + (low if low == high else f"{low} to {high}") + " m"]
        first, last = self.moments[0], self.moments[-1]
        notes += [f"note: {text}" for when, text in CHANGES
                  if first < when < last]
        notes += [f"note: {text}" for begins, ends, text in FAULTS
                  if first < ends and begins < last]
        return notes + self._wet_notes(TITLE)


def _places(rows, cols):
    """Cells as pairs of a row and a column."""
    return list(zip(np.asarray(rows).tolist(), np.asarray(cols).tolist()))
