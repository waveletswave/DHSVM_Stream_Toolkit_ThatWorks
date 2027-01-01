"""The monthly precipitation of PRISM, and the hours of another source that
are brought to it.

PRISM, of the PRISM Group at Oregon State University, has the precipitation
of every month since 1895 for the conterminous United States, in cells of 30
arc seconds. It is made from gauges, and between them from the mean of thirty
years, which follows the shape of the land, and since 2002 east of the Rocky
Mountains from radar too:

    Daly, C., Halbleib, M., Smith, J. I., Gibson, W. P., Doggett, M. K.,
    Taylor, G. H., Curtis, J., Pasteris, P. P. (2008): Physiographically
    sensitive mapping of climatological temperature and precipitation across
    the conterminous United States. International Journal of Climatology 28,
    2031-2064, doi:10.1002/joc.1688.

``forcing.monthly_precipitation: prism`` multiplies the hours of a month in a
cell of the source by one number, so that they add up to the month of PRISM.
How much falls in a month is then from PRISM, and when it falls in that month
from the source. Nothing but the precipitation is changed.

The months. A day of PRISM is the 24 hours that end at 12 UTC on it, and so
its January ends on January 31 at 12 UTC. The hours are added up over just
that time, also where a part of it lies before or after the period of the
case. With the months of a calendar in UTC a storm in the last night of a
month would be in one sum and not in the other. And an hour gets the same
number whatever period the case has.

The cells. A cell of the source gets the mean of PRISM over those cells of
the basin that take their weather from it. So the basin as a whole has the
sum of PRISM, whether the cells of the source are as small as those of PRISM,
as in AORC, or a hundred times as large.

What one number for a month cannot do. Where the source has no precipitation
in a month, there is no hour to put that of PRISM in: the cell stays dry. And
where the source has very little of it, a few hours would have to take all of
it, so no hour is multiplied by more than MOST. The build tells how much the
basin lacks for both.

Which of the two is closer to the truth this module cannot say. Most sources
were made with PRISM in the first place, and PRISM is made from most of the
gauges there are (docs/audit/prism_2027_01_01.md).
"""

import hashlib
import io
import zlib
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import numpy as np
from pyproj import Transformer
from rasterio.crs import CRS
from rasterio.errors import RasterioError
from rasterio.io import MemoryFile
from rasterio.windows import Window

from forktail.downloads import (DownloadError, NotThereError, fetched, is_kept,
                                kept)
from forktail.standard_case import Source

AS_IS, NAME = CHOICES = ("as_is", "prism")      # in the configuration
TITLE = "PRISM"
ADDRESS = "https://services.nacse.org/prism/data/get/us/800m/ppt"
LICENCE = ("free to use and to pass on; the PRISM Group at Oregon State "
           "University asks to be named with its address and the day of "
           "access (prism.oregonstate.edu/terms)")
DEGREES = CRS.from_epsg(4269)
PER_DEGREE = 120    # cells
NO_VALUE = -9999
MB = 60             # that the file of a month has, about
TRIES = 2           # so often PRISM sends a file to an address in 24 hours
# PRISM makes the map of a month anew in each of the six months after it
FINAL = 7           # months
MOST = 10           # an hour is multiplied by no more than this
# Hours at either end of a period. So many of a month the source may lack,
# which count as dry then; and where a month cannot be compared at all, so many
# hours of the period stay as the source has them. More stop the build.
EDGE = 24
FAR = 32            # cells, up to which the next one with a number may be
# The thirty years of the mean that a version of the maps rests on
MEANS = {"an81": "1981-2010", "an91": "1991-2020"}
_HALF_A_DAY = np.timedelta64(12, "h")
_MONTH = np.timedelta64(1, "M")


class MonthError(Exception):
    """Hours that cannot be brought to a month; the message says why."""


def month_of(moment):
    """The month of PRISM that a moment in UTC, or each of them, lies in."""
    return (moment + _HALF_A_DAY).astype("datetime64[M]")


def begins(month):
    """Where a month of PRISM begins, in UTC; the one before ends there."""
    return month.astype("datetime64[D]").astype("datetime64[h]") - _HALF_A_DAY


# ----------------------------- the download ----------------------------
def request(month):
    return {"address": ADDRESS, "month": str(month)}


def fetch(months, folder, say):
    """Have the maps of these months in the cache ``folder``: {month: what is
    kept of it}, without those that PRISM does not have. A map is kept whole,
    as PRISM sends it, because it sends it twice in 24 hours and then no more:
    so the next basin does not need it again."""
    missing = [month for month in months
               if not is_kept(folder, NAME, request(month))]
    if missing:
        many = len(missing)
        say(f"{TITLE}: fetching the precipitation of {many} "
            f"month{'' if many == 1 else 's'}, {missing[0]} to {missing[-1]}, "
            f"about {many * MB:,} MB")
    found = {}
    for month in months:
        try:
            found[month] = kept(folder, NAME, request(month),
                                lambda draft, month=month: _fetch(month,
                                                                  draft))
        except NotThereError:
            continue
        if month in missing:
            done = missing.index(month) + 1
            tenth = 10 * done // len(missing)
            if tenth > 10 * (done - 1) // len(missing):
                say(f"{TITLE}: {tenth * 10}% fetched")
    return found


def _fetch(month, folder):
    """Write the file of a month into ``folder``, as it came; return what it
    says of itself."""
    address = f"{ADDRESS}/{str(month).replace('-', '')}"
    content = fetched(address, tries=TRIES)
    if not content.startswith(b"PK"):
        # a refusal comes as a page, with the status of a success
        text = " ".join(content[:400].decode("utf-8", "replace").split())
        if text.startswith("Invalid date"):
            raise NotThereError(f"{address}: {text}")
        raise DownloadError(
            f"{address}: {TITLE} sent no map, but says: {text}\n{TITLE} sends "
            f"a file {TRIES} times in 24 hours to an address on the internet, "
            "which everyone behind it shares, and then no more until they are "
            "over. What came so far is kept. Build again tomorrow; or copy "
            f"the folders {NAME}-* from the cache of someone who has built a "
            "case with these months")
    try:
        with ZipFile(io.BytesIO(content)) as archive:
            broken = archive.testzip()
            name = _inside(archive, ".tif", address)
            said = archive.read(_inside(archive, ".info.txt", address))
    except (BadZipFile, zlib.error) as exc:
        broken = exc
    if broken:
        raise DownloadError(f"{address}: came damaged: {broken}")
    (folder / f"{Path(name).stem}.zip").write_bytes(content)
    return {f"{Path(name).stem}.zip": {"bytes": len(content), **_words(said)}}


def _inside(archive, ending, address):
    """The name of the one file in the archive that ends like this."""
    found = [name for name in archive.namelist() if name.endswith(ending)]
    if len(found) != 1:
        raise DownloadError(f"{address}: holds {len(found)} files *{ending}, "
                            "not one")
    return found[0]


def _words(said):
    """What a file of PRISM says of itself: its version, and when it was
    made."""
    lines = dict(line.split(": ", 1) for line in said.decode(
        "utf-8", "replace").splitlines() if ": " in line)
    return {name: lines.get(f"PRISM_DATASET_{key}", "").strip()
            for name, key in (("type", "TYPE"), ("version", "VERSION"),
                              ("created", "CREATE_DATE"))}


# ------------------------------ the maps -------------------------------
def _map(found, rows, cols):
    """The precipitation of a month in mm, from a folder of the cache: the
    part of the map from the last of ``rows`` to the first and from the first
    of ``cols`` to the last. The centres of the cells lie at whole multiples
    of 1 / 120 degree, and ``rows`` and ``cols`` count these, to the north and
    to the east. NaN where PRISM has no number."""
    name, = found.record["files"]
    path = found.folder / name
    try:
        with ZipFile(path) as archive:
            content = archive.read(_inside(archive, ".tif", path))
        with MemoryFile(content) as memory, memory.open() as src:
            north, west = _first_cell(src, path)
            start = np.array([north - rows.max(), cols.min() - west])
            shape = np.array([np.ptp(rows), np.ptp(cols)]) + 1
            low, high = np.clip([start, start + shape], 0, src.shape)
            out = np.full(shape, np.nan)
            if (low < high).all():
                part = src.read(1, window=Window.from_slices(
                    *zip(low.tolist(), high.tolist())))
                out[tuple(map(slice, low - start, high - start))] = np.where(
                    part == NO_VALUE, np.nan, part)
    except (BadZipFile, RasterioError) as exc:
        raise DownloadError(f"{path}: cannot be read: {exc}") from exc
    if (out < 0).any():
        raise DownloadError(f"{path}: has precipitation below 0")
    return out


def _first_cell(src, path):
    """Where the first cell of a map lies, in cells north of the equator and
    east of Greenwich; stop where the map is not as it is known here."""
    place = src.transform
    size = np.array([place.a, -place.e]) * PER_DEGREE
    first = np.array([place.f + place.e / 2, place.c + place.a / 2
                      ]) * PER_DEGREE
    if (src.crs != DEGREES or src.count != 1 or src.nodata != NO_VALUE
            or place.b or place.d or (abs(size - 1) > 1e-6).any()
            or (abs(first - first.round()) > 0.01).any()):
        raise DownloadError(
            f"{path}: is not laid out as this version of Forktail knows it, "
            f"one map in cells of 1/{PER_DEGREE} degree of {DEGREES}")
    return first.round().astype(int)


def _next(part, row, col, north):
    """The number of the cell with one that is the nearest to a cell of a part
    of a map, which has FAR more on each side."""
    near = part[row - FAR:row + FAR + 1, col - FAR:col + FAR + 1]
    # a cell is narrower than it is high
    up, along = np.ogrid[-FAR:FAR + 1, -FAR:FAR + 1]
    away = np.hypot(up, along * np.cos(np.radians(north / PER_DEGREE)))
    return near.flat[np.where(np.isnan(near), np.inf, away).argmin()]


# ----------------------------- the months ------------------------------
class Totals:
    """The precipitation of PRISM over a basin, for every month that a period
    touches, fetched where the cache does not have it.

    ``start`` and ``end`` of the period are in UTC, ``x`` and ``y`` the
    centres of the cells of the basin in ``crs``. Where PRISM has no number
    for one of them the build stops or, with ``nearest``, that cell takes the
    next one that has."""

    def __init__(self, start, end, x, y, crs, nearest, folder, say):
        self.start, self.end = (v.astype("datetime64[s]") for v in (start,
                                                                    end))
        self.x, self.y, self.crs = x, y, crs
        self.months = np.arange(month_of(self.start), month_of(
            self.end - np.timedelta64(1, "s")) + _MONTH)
        self.found = fetch(self.months, folder, say)
        for month in self.months:
            if month not in self.found and self.hours_in(month) > EDGE:
                raise DownloadError(
                    f"{TITLE} does not have the precipitation of {month} (it "
                    "has the months since January 1895, each some days after "
                    f"its end), and the period has {self.hours_in(month):g} "
                    "hours of it, from "
                    f"{_say(max(self.start, begins(month)))} on. End the "
                    "period there, or leave forcing.monthly_precipitation "
                    f"{AS_IS}")
        places = Transformer.from_crs(crs, DEGREES, always_xy=True).transform(
            x, y)
        cells, self.of = np.unique(
            np.round(np.stack(places[::-1]) * PER_DEGREE).astype(int),
            axis=1, return_inverse=True)
        self.of = self.of.ravel()
        self.folder, self.notes = folder, []
        self.mm = np.full((len(self.months), cells.shape[1]), np.nan)
        for number, month in enumerate(self.months):
            if month in self.found:
                self.mm[number] = self._over(month, cells, nearest)

    def hours_in(self, month):
        """How much of a month lies in the period."""
        inside = (min(self.end, begins(month + _MONTH))
                  - max(self.start, begins(month)))
        return inside / np.timedelta64(1, "h")

    def _over(self, month, cells, nearest):
        """The precipitation of a month in these cells, (north, east)."""
        rows, cols = cells
        around = FAR if nearest else 0
        top, left = rows.max() + around, cols.min() - around
        part = _map(self.found[month], np.array([rows.min() - around, top]),
                    np.array([left, cols.max() + around]))
        at = top - rows, cols - left
        values = part[at]
        none = np.isnan(values)
        if none.any():
            share = none[self.of].mean()
            for i in np.flatnonzero(none) if nearest else ():
                values[i] = _next(part, at[0][i], at[1][i], rows[i])
            if np.isnan(values).any():
                raise DownloadError(
                    f"{TITLE} has no precipitation for {share:.1%} of the "
                    "basin. It covers the land of the conterminous United "
                    "States. Set forcing.missing_in_basin to nearest to give "
                    "such cells that of the next one which has it, up to "
                    f"{FAR} cells of 30 arc seconds away")
            note = (f"note: {share:.1%} of the basin lies where {TITLE} has "
                    "no precipitation and takes that of the next cell which "
                    "has it")
            self.notes += [note] * (note not in self.notes)
        return values

    def bring(self, rain, step, beyond, index, most, title):
        """Bring the precipitation of the period to the months, in place.

        ``rain`` is (interval, cell of the source) in mm, for intervals of
        ``step`` seconds from the start of the period on. ``beyond(first,
        last)`` gives those that end at the two moments and between them,
        before or after the period, NaN where the source has none. ``index``
        is the cell of the source from which each cell of the basin takes its
        weather, and ``most`` what an interval can have at most. ``title`` is
        the name of the source for a message.

        Returns what was done in each month, for the record of the case, and
        notes."""
        step = np.timedelta64(step, "s")
        cells = np.bincount(index, minlength=rain.shape[1])
        wanted = np.stack([np.bincount(index, mm[self.of], len(cells))
                           for mm in self.mm]) / cells
        weight = cells / cells.sum()
        month = month_of(self.start + np.arange(len(rain)) * step + step // 2)
        was = weight @ rain.sum(axis=0)
        done, left, lacks, change = {}, {}, {}, {}
        for number, this in enumerate(self.months):
            low, high = (int(np.searchsorted(month, this, side))
                         for side in ("left", "right"))
            part = rain[low:high]
            if not len(part):       # no interval has its middle in it
                continue
            parts = [part]
            if this in self.found:
                parts += [beyond(*ends) for ends in self._around(
                    this, step, low == 0, high == len(rain))]
            gone = float(np.sum([np.isnan(some).sum(axis=0) for some in parts],
                                axis=0).max() * step / np.timedelta64(1, "h"))
            if this not in self.found or gone > EDGE:
                hours = len(part) * step / np.timedelta64(1, "h")
                if hours > EDGE:
                    raise MonthError(
                        f"lacks {gone:g} hours of {this} as {TITLE} counts it"
                        f", from {_say(begins(this))} to "
                        f"{_say(begins(this + _MONTH))}. To be brought to the "
                        "sum of a month a source needs the whole month, also "
                        "where the period has only a part of it. Gaps in it "
                        "can be filled: forcing.fill_gaps_up_to")
                left[str(this)] = hours
                continue
            if gone:
                lacks[str(this)] = gone
            have = np.sum([np.nansum(some, axis=0) for some in parts], axis=0)
            wet = have > 0
            with np.errstate(divide="ignore", invalid="ignore"):
                times = np.where(wet, wanted[number] / have, 1)
                times = np.minimum(times, np.minimum(
                    MOST, most / part.max(axis=0)))
            had = weight @ part.sum(axis=0)
            part *= times
            change[str(this)] = abs(weight @ part.sum(axis=0) - had)
            done[str(this)] = {
                "source_mm": float(weight @ have),
                "prism_mm": float(weight @ wanted[number]),
                "case_mm": float(weight @ (have * times)),
                "times": [float(times[wet].min()), float(times[wet].max())]
                if wet.any() else None}
        record = {"months": done, "left_as_they_are": left,
                  "hours_that_the_source_lacks": lacks}
        return record, self._said(record, was, weight @ rain.sum(axis=0),
                                  change, title)

    def _around(self, month, step, first, last):
        """The intervals of a month before and after the period, where it has
        the ``first`` or the ``last`` one of the period, each as the ends of
        the first and the last of them."""
        found = []
        if first:
            many = (self.start - begins(month) + step // 2) // step
            if many > 0:
                found.append((self.start - (many - 1) * step, self.start))
        if last:
            many = -((self.end - begins(month + _MONTH) + step // 2) // step)
            if many > 0:
                found.append((self.end + step, self.end + many * step))
        return [tuple(map(_whole, ends)) for ends in found]

    def _said(self, record, was, now, change, title):
        """What the user is told: the sum over the period before and after,
        the month with the largest ``change`` in the period, and everything
        that is not as one number for a month makes it."""
        done = record["months"]
        days = sorted({found.day for found in self.found.values()})
        most = max(change, default=None, key=change.get)
        notes = [
            f"forcing: the precipitation of {title} is brought to the "
            f"monthly sums of {TITLE}: {was:,.1f} mm over the period become "
            f"{now:,.1f} in the mean of the basin"
            + (f" ({now / was - 1:+.1%})" if was else "")
            + (f", and the month that changes most is {most}, from "
               f"{done[most]['source_mm']:,.1f} to "
               f"{done[most]['case_mm']:,.1f} mm" if len(done) > 1 else "")
            + f"; {_many(len(self.found), 'map')} of {TITLE}, fetched on "
            + " to ".join(dict.fromkeys((days[0], days[-1])))
            + f" and kept in {self.folder}"] if days else []
        notes += self.notes
        under = {month: item["prism_mm"] - item["case_mm"]
                 for month, item in done.items()}
        lack = sum(under.values())
        if lack >= 0.05:
            worst = max(under, key=under.get)
            notes.append(
                f"note: in some cells and months {title} has no precipitation"
                f", or less than 1/{MOST} of that of {TITLE}. Dry hours "
                f"stay dry, and no hour is multiplied by more than {MOST}. So "
                f"the basin stays {lack:,.1f} mm below {TITLE} over these "
                f"months, {under[worst]:,.1f} mm of it in {worst}")
        for month, hours in record["left_as_they_are"].items():
            notes.append(
                f"note: {hours:g} hours of the period lie in {month} as "
                f"{TITLE} counts it, from 12 UTC on the last day of the month "
                "before. "
                + (f"{title} does not have all of that month" if np.datetime64(
                    month) in self.found else f"{TITLE} does not have it")
                + f", so they stay as {title} has them")
        for month, hours in record["hours_that_the_source_lacks"].items():
            notes.append(
                f"note: {title} lacks up to {hours:g} hours of {month} as "
                f"{TITLE} counts it, outside of the period; they count as dry "
                "in the sum of the month")
        return notes + self._maps()

    def _maps(self):
        """What there is to say about the maps themselves."""
        notes, early, made = [], [], {}
        for month, found in self.found.items():
            fetched_in = np.datetime64(found.day, "M")
            if fetched_in - month < np.timedelta64(FINAL, "M"):
                early.append(str(month))
            said, = found.record["server"].values()
            made.setdefault(said["type"].partition("/")[0], []).append(month)
        if early:
            notes.append(
                f"note: {TITLE} makes the map of a month anew for six months. "
                f"Those of {early[0]} to {early[-1]} were fetched before the "
                "last time, so they can still change. To fetch a map again, "
                "delete its folder in the cache")
        if len(made) > 1:
            notes.append(
                f"note: {TITLE} made the maps of this period in "
                f"{len(made)} ways: " + ", ".join(
                    f"{name} from {months[0]}" + (
                        f", which follows the mean of {MEANS[name]}"
                        if name in MEANS else "")
                    for name, months in made.items())
                + ". So a step between the years before and after can be one "
                f"of {TITLE}")
        return notes

    def sources(self):
        """The Source of the maps of each year, by its name in the case."""
        years, sources = {}, {}
        for month, found in self.found.items():
            years.setdefault(str(month)[:4], []).append(found)
        for year, found in years.items():
            sums = "".join(f"{sha256}  {name}\n" for item in found
                           for name, sha256 in item.record["files"].items())
            kinds = dict.fromkeys(
                f"{said['type']} {said['version']}" for item in found
                for said in item.record["server"].values())
            sources[f"{NAME}_{year}"] = Source(
                f"{TITLE}: the precipitation of the months of {year}",
                ", ".join(kinds), LICENCE, ADDRESS,
                max(item.day for item in found),
                hashlib.sha256(sums.encode()).hexdigest())
        return sources


def _whole(moment):
    """A moment in hours, as the sources of hours count them, if it is one."""
    hour = moment.astype("datetime64[h]")
    return hour if hour == moment else moment


def _say(moment):
    return str(moment.astype("datetime64[m]")).replace("T", " ") + " UTC"


def _many(number, noun):
    return f"{number:,} {noun}{'' if number == 1 else 's'}"
