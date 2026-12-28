"""GeoTIFF files in the one form that EF5 reads: 4-byte floats, one band, in
strips.

EF5 takes any other for a file that is not there (TifGrid.cpp:95-110 at
ac5b513). A forcing is then 0, with a warning in the log, and the run goes on;
a parameter ends the run without a result, with status 0. It compares a grid
with the DEM by the number of rows and columns alone (Grid.h:28-31), so every
grid of a case lies on the cells of the DEM. Outside the basin it has no
data.
"""

import struct
from dataclasses import dataclass

import numpy as np
import rasterio
from rasterio.errors import RasterioError, RasterioIOError

NODATA = -9999
TILE_WIDTH = 322                # the tag that a TIFF file in tiles has
SHIFT = 0.1                     # cells that a grid may lie off the DEM


@dataclass(frozen=True)
class Cells:
    """The place of the DEM and the cells of the basin in it."""

    west: float
    north: float
    size: float                 # m
    inside: np.ndarray


def cells_of(case):
    grid = case.grid
    return Cells(grid.west, grid.north, grid.dx,
                 case.fields["basin_mask"].values == 1)


class Writer:
    """Writes grids for the cells of the basin of a case."""

    def __init__(self, case):
        self.mask = case.fields["basin_mask"].values == 1
        grid = case.grid
        self.profile = dict(
            driver="GTiff", dtype="float32", count=1, height=grid.rows,
            width=grid.cols, crs=grid.crs, transform=grid.transform,
            nodata=NODATA, compress="deflate")

    def write(self, path, values):
        """Write ``values``, one for each cell of the basin, row by row."""
        whole = np.full(self.mask.shape, NODATA, dtype="float32")
        whole[self.mask] = values
        with rasterio.open(path, "w", **self.profile) as dst:
            dst.write(whole, 1)


def fault(path, cells, lost, nought=None, geotiff=True):
    """What is wrong with the file of a grid that has to have a number, 0 or
    above, in every cell of the basin, as (a word for it, the text), or None.

    ``lost`` says what EF5 does in a cell without a value, and ``nought`` what
    it does with a 0 where that is not a 0 for it.
    """
    if not path.is_file():
        return "missing", "is missing"
    try:
        # the file alone, as EF5 reads it: what lies beside it could give it
        # another place, and in a folder with thousands takes long to look for
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"), \
                rasterio.open(path) as src:
            place, values = src.transform, src.read(1)
            count, kind, nodata = src.count, src.dtypes[0], src.nodata
    except (RasterioError, RasterioIOError) as exc:
        return "unreadable", f"cannot be read: {exc}"
    if geotiff and (count, kind) != (1, "float32"):
        return "form", (f"has {count} band{'s' * (count > 1)} of {kind}. EF5 "
                        "takes anything but one band of float32 for a "
                        "missing file")
    if geotiff and in_tiles(path):
        return "form", ("is in tiles. EF5 reads strips only and takes this "
                        "for a missing file")
    return _misplaced(place, values.shape, cells) or _unusable(
        values[cells.inside], nodata, lost, nought)


def _misplaced(place, shape, cells):
    if shape != cells.inside.shape:
        return "shape", ("has {} rows and {} columns, and the DEM has {} and "
                         "{}".format(*shape, *cells.inside.shape))
    if max(abs(place.a - cells.size) * shape[1],
           abs(-place.e - cells.size) * shape[0]) > SHIFT * cells.size:
        return "cells", (f"has cells of {place.a:g} by {-place.e:g} m, and "
                         f"those of the DEM have {cells.size:g} m")
    off = np.hypot(place.c - cells.west, place.f - cells.north) / cells.size
    if off > SHIFT:
        return "place", (f"lies {off:.3g} cells away from the place of the "
                         "DEM. EF5 compares the numbers of rows and columns "
                         "alone")
    return None


def _unusable(values, nodata, lost, nought):
    empty = ~np.isfinite(values) | (values == nodata)
    for there, word, text in (
            (empty, "empty", ("has no value, ", "have no value, ", lost)),
            (values < 0, "below 0", ("is below 0", "are below 0", "")),
            (values == 0 if nought else empty, "nought",
             ("is 0, ", "are 0, ", nought))):
        count = int(there.sum())
        if count:
            return word, (f"{count} cell{'s' * (count > 1)} of the basin "
                          f"{text[count > 1]}{text[2]}")
    return None


def in_tiles(path):
    """Whether a TIFF file is in tiles and not in strips. Rasterio does not
    tell them apart where a strip is as large as a tile."""
    with open(path, "rb") as file:
        head = file.read(16)
        order = "<" if head[:2] == b"II" else ">"
        big = struct.unpack_from(f"{order}H", head, 2)[0] == 43     # BigTIFF
        file.seek(struct.unpack_from(f"{order}{'Q' if big else 'I'}", head,
                                     8 if big else 4)[0])
        count, = struct.unpack(f"{order}{'Q' if big else 'H'}",
                               file.read(8 if big else 2))
        size = 20 if big else 12
        entries = file.read(size * count)
    return any(struct.unpack_from(f"{order}H", entries, at)[0] == TILE_WIDTH
               for at in range(0, size * count, size))
