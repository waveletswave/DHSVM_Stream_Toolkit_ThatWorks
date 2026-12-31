"""The elevation map of the U.S. Geological Survey, fetched around a basin.

The 3D Elevation Program (3DEP) has maps of the whole United States without
gaps between its surveys. This takes the one with cells of 1/3 arc-second,
about 10 m:

    U.S. Geological Survey: 1/3 arc-second Digital Elevation Models (DEMs),
    USGS National Map 3DEP Downloadable Data Collection.
    https://data.usgs.gov/datacatalog/data/USGS:3a81321b-c153-416f-98b7-cc8e5f0e17c3

Elevations are in m, above NAVD 88 in the conterminous United States, at
longitudes and latitudes of NAD 83. The map lies in a public bucket in tiles
of one degree, about 0.4 GB each, and only the part around the basin is read
and kept in the cache folder (downloads.py).

What was found in the tiles (docs/audit/dem_2026_12_31.md):

- A tile gets a new file whenever a new survey is in it, half of them in
  2026. The folder ``historical`` keeps the older files too, each with its day
  in its name: n36w084/USGS_13_n36w084_20220725.tif. The folder ``current``
  has one file for each tile, which changes under the same name. So this reads
  those of ``historical``.
- A tile has 6 cells more than its degree on every side. Most neighbours
  agree there to the mm. Some are metres apart, nearly all of them of
  different days, and that leaves a step in the terrain. How far two tiles
  are apart is kept with the map.
- The map with cells of 1 arc-second, about 30 m, is no mean of this one: in
  most tiles it is moved by a third of its cell or more, up to 16 m from
  where 1 m maps have the land. So this one is taken for larger cells too.
- The sea is 0 m near the coast, and has no value farther out.
"""

import re
from dataclasses import dataclass
from functools import partial
from pathlib import Path

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.transform import Affine
from rasterio.windows import Window, transform

from casewright.downloads import (DownloadError, bucket_list, is_kept,
                                  kept, raster)
from casewright.grid import RegularGrid, window_under
from casewright.standard_case import Source

ADDRESS = "https://prd-tnm.s3.amazonaws.com/"
FOLDER = "StagedProducts/Elevation/13/TIFF/historical/"
TITLE = "3DEP of USGS, 1/3 arc-second: elevation"
LICENCE = ("public domain; USGS asks to be named as the source of what is "
           "made from it")

# How the map is laid out: rows from 90 N to the equator, columns from 180 W
# to Greenwich, and a tile of it.
PER_DEGREE = 10800
MAP_CRS = CRS.from_epsg(4269)
MAP = Affine(1 / PER_DEGREE, 0, -180, 0, -1 / PER_DEGREE, 90)
SHAPE = (90 * PER_DEGREE, 180 * PER_DEGREE)
BEYOND = 6                  # cells of a tile on every side of its degree
NEAR = 0.01                 # cells, by which the edges of a tile may be off
NO_VALUE = -999999.0

MARGIN = 2000.0             # m of the map around a basin, if not given
MOST = 400_000_000          # cells that are read: 6 GB of memory, 3 minutes
LONG = 50_000_000           # cells that take half a minute or more
EDGE = 100                  # parts of an edge of a box, to find its place
KEPT, SEAMS = "elevation.tif", "seams.npy"
OWN = "Give a DEM of your own, with dem.map: file"


@dataclass(frozen=True)
class Elevation:
    """The map around a basin."""

    path: Path              # a raster of elevations, m
    source: Source
    days: dict              # {tile: the day of its file}
    # for every cell that another tile has too, once for each: longitude and
    # latitude of its middle, and how much higher the cell is there, m
    beside: np.ndarray


def elevation(bounds, crs, cache, as_of=None, say=None):
    """The map in a box with the edges ``bounds`` (west, south, east, north,
    m) in the coordinate system ``crs``. What is not in the folder ``cache``
    yet is fetched into it.

    ``as_of`` is a day such as 2026-12-18. Of every tile this takes the
    newest file up to that day, and without it the newest one that there is.
    A map that was fetched without a day serves for that of its newest file
    too: this is the day that gives the same map again, as the build says.
    ``say`` is told of a large part before it is fetched.
    """
    west, south, east, north = bounds
    window = window_under(
        RegularGrid(crs, west, north, (east - west) / EDGE,
                    (north - south) / EDGE, EDGE, EDGE), MAP_CRS, MAP, SHAPE)
    if window is None or (window.height, window.width) == SHAPE:
        raise DownloadError("the basin does not lie on the map of 3DEP, which "
                            f"covers the United States. {OWN}")
    cells = window.height * window.width
    if cells > MOST:
        raise DownloadError(
            f"the box around the basin has {cells / 1e6:,.0f} million cells "
            f"of 3DEP, and at most {MOST / 1e6:.0f} million are read. {OWN}, "
            "with larger cells")
    rows, cols = window.toslices()

    def asked(day):
        return cache, "3dep", {
            "address": ADDRESS + FOLDER, "as_of": day,
            "rows": [rows.start, rows.stop],
            "columns": [cols.start, cols.stop]}
    day = as_of
    if as_of and not is_kept(*asked(as_of)) and is_kept(*asked(None)):
        newest = kept(*asked(None), None).record["server"].values()
        if max(said["day"] for said in newest) == as_of:
            day = None
    found = kept(*asked(day), lambda folder: _fetch(rows, cols, day, folder,
                                                    say))
    files = found.record["server"]
    days = {said["tile"]: said["day"] for said in files.values()}
    return Elevation(
        found.folder / KEPT,
        Source(TITLE, " to ".join(sorted({min(days.values()),
                                          max(days.values())})),
               LICENCE, ADDRESS + FOLDER, found.day,
               found.record["files"][KEPT],
               {name: f"etag:{said['etag']}" for name, said
                in files.items()}),
        days, np.load(found.folder / SEAMS))


def _fetch(rows, cols, as_of, folder, say):
    """Read these rows and columns of the map from the tiles that they are in
    into ``folder``; return what the server says about each file."""
    tiles = {f"n{90 - row:02}w{180 - col:03}": (row, col)
             for row in range(rows.start // PER_DEGREE,
                              (rows.stop - 1) // PER_DEGREE + 1)
             for col in range(cols.start // PER_DEGREE,
                              (cols.stop - 1) // PER_DEGREE + 1)}
    files = {tile: found for tile in tiles
             if (found := _file(tile, as_of)) is not None}
    if not files:
        raise DownloadError(
            "3DEP has no elevations there: its server has no tile "
            f"{' or '.join(tiles)}. It covers the United States. {OWN}")

    shape = rows.stop - rows.start, cols.stop - cols.start
    cells = shape[0] * shape[1]
    if say is not None and cells > LONG:
        each = (np.mean([said["bytes"] for _, said in files.values()])
                / (PER_DEGREE + 2 * BEYOND) ** 2)
        say(f"3DEP: fetching {cells / 1e6:,.0f} million cells from "
            f"{len(files)} tile{'s' * (len(files) > 1)}, about "
            f"{each * cells / 1e9:.1f} GB")
    values = np.full(shape, NO_VALUE, "float32")

    def here(block):
        """Where a block of the map lies in ``values``."""
        return tuple(slice(part.start - first, part.stop - first)
                     for part, first in zip(block, (rows.start, cols.start)))
    others = []
    for tile, (name, _) in files.items():
        own, whole = (tuple(_part(axis, degree, more) for axis, degree
                            in zip((rows, cols), tiles[tile]))
                      for more in (0, BEYOND))
        found = raster(ADDRESS + name, partial(_read, tiles[tile], whole))

        def there(block):
            return tuple(slice(part.start - first.start,
                               part.stop - first.start)
                         for part, first in zip(block, whole))
        values[here(own)] = found[there(own)]
        others += [(block, found[there(block)].copy())
                   for block in _around(own, whole)]
    np.save(folder / SEAMS, np.concatenate(
        [np.empty((0, 3))] + [_beside(block, other, values[here(block)])
                              for block, other in others]))
    with rasterio.open(
            folder / KEPT, "w", driver="GTiff", count=1,
            height=values.shape[0], width=values.shape[1], dtype="float32",
            nodata=NO_VALUE, crs=MAP_CRS,
            transform=transform(Window.from_slices(rows, cols), MAP),
            tiled=True, blockxsize=512, blockysize=512, compress="deflate",
            predictor=3) as out:
        out.write(values, 1)
        out.set_band_description(1, "elevation, m")
    return {name.rpartition("/")[2]: {"tile": tile, **said}
            for tile, (name, said) in files.items()}


def _file(tile, as_of):
    """The newest file of a tile up to a day: its name in the bucket, and its
    day with what the bucket says about it. None if there is no such tile."""
    files = {}
    for name, said in bucket_list(ADDRESS, f"{FOLDER}{tile}/").items():
        day = re.fullmatch(rf".*/USGS_13_{tile}_(\d{{4}})(\d\d)(\d\d)\.tif",
                           name)
        if day:
            day = "-".join(day.groups())
            files[day] = name, {"day": day, **said}
    if not files:
        return None
    days = [day for day in files if as_of is None or day <= as_of]
    if not days:
        raise DownloadError(
            f"3DEP has no file of the tile {tile} up to {as_of}; the first "
            f"one is of {min(files)}. Give that day or a later one as "
            "dem.as_of")
    return files[max(days)]


def _part(axis, degree, more):
    """The rows or columns of ``axis`` that lie in a degree, or up to
    ``more`` cells beside it."""
    return slice(max(axis.start, degree * PER_DEGREE - more),
                 min(axis.stop, (degree + 1) * PER_DEGREE + more))


def _around(own, whole):
    """The cells of the block ``whole`` that are not in ``own``, as four
    blocks. Some of them may be empty."""
    (rows, cols), (tall, wide) = own, whole
    return ((slice(tall.start, rows.start), wide),
            (slice(rows.stop, tall.stop), wide),
            (rows, slice(wide.start, cols.start)),
            (rows, slice(cols.stop, wide.stop)))


def _read(place, block, src):
    """A block of the map from the open file of a tile, ``place`` being the
    row and the column of its degree."""
    top, left = (degree * PER_DEGREE - BEYOND for degree in place)
    size = PER_DEGREE + 2 * BEYOND
    to = src.transform
    west, north = (180 + to.c) * PER_DEGREE, (90 - to.f) * PER_DEGREE
    edges = (west, north, west + src.width * to.a * PER_DEGREE,
             north - src.height * to.e * PER_DEGREE)
    if (src.crs and src.crs.to_epsg(), src.shape, src.dtypes, src.nodata,
            to.b, to.d) != (MAP_CRS.to_epsg(), (size, size), ("float32",),
                            NO_VALUE, 0, 0) or not np.allclose(
            edges, (left, top, left + size, top + size), rtol=0, atol=NEAR):
        raise DownloadError("is not laid out as the tiles of 3DEP are")
    rows, cols = block
    return src.read(1, window=Window(
        cols.start - left, rows.start - top, cols.stop - cols.start,
        rows.stop - rows.start))


def _beside(block, other, taken):
    """The cells of a block that have a value in two tiles, as Elevation
    keeps them: ``taken`` is of the tile in whose degree they lie."""
    rows, cols = np.mgrid[block]
    both = (other != NO_VALUE) & (taken != NO_VALUE)
    return np.column_stack([
        (cols[both] + 0.5) / PER_DEGREE - 180,
        90 - (rows[both] + 0.5) / PER_DEGREE,
        other[both].astype("float64") - taken[both]])
