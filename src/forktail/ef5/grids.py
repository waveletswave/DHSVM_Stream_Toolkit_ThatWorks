"""GeoTIFF files in the one form that EF5 reads: one band of 4-byte floats, in
strips.

EF5 takes numbers of another kind and tiles for a file that is not there
(TifGrid.cpp:95-110 at ac5b513). A forcing is then 0, with a warning in the
log, and the run goes on; a parameter ends the run without a result, with
status 0.

It says nothing at all where it cannot read the rows of a file, because it
turns the messages of libtiff off (TifGrid.cpp:37): every cell of such a row
has no data then (171-177). That is so in every file with PlanarConfiguration
2, where each band stands by itself, because EF5 asks for the second band of
one. Rasterio writes that with `interleave="band"`, which a copied profile
has. And it would be so with a compression that the libtiff of EF5 does not
know.

It compares a grid with the DEM by the number of rows and columns alone
(Grid.h:28-31), so every grid of a case lies on the cells of the DEM. Outside
the basin it has no data.
"""

import struct
from dataclasses import dataclass

import numpy as np
import rasterio
from rasterio.errors import RasterioError, RasterioIOError

NODATA = -9999
NOT_NEGATIVE = 0, np.inf        # what most grids may have in the basin
SHIFT = 0.1                     # cells that a grid may lie off the DEM
# Tags of a TIFF file, and the compressions that every libtiff knows: none,
# LZW, deflate by either of its numbers, and PackBits.
COMPRESSION, PLANAR_CONFIGURATION, TILE_WIDTH = 259, 284, 322
KNOWN_TO_ALL = (1, 5, 8, 32773, 32946)


class Fault(Exception):
    """What is wrong with the file of a grid. ``word`` is the same for all
    files with this fault."""

    def __init__(self, word, text):
        super().__init__(text)
        self.word = word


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


def basin_values(path, cells, lost, naught=None, geotiff=True,
                 span=NOT_NEGATIVE):
    """The numbers of a grid in the cells of the basin, each of which has to
    be there and in ``span``; else a Fault is raised.

    ``lost`` says what EF5 does in a cell without a value, and ``naught`` what
    it does with a 0 where that is not a 0 for it.
    """
    if not path.is_file():
        raise Fault("missing", "is missing")
    try:
        # the file alone, as EF5 reads it: what lies beside it could give it
        # another place, and in a folder with thousands takes long to look for
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"), \
                rasterio.open(path) as src:
            place, values = src.transform, src.read(1)
            count, kind, nodata = src.count, src.dtypes[0], src.nodata
    except (RasterioError, RasterioIOError) as exc:
        raise Fault("unreadable", f"cannot be read: {exc}") from exc
    if geotiff:
        _check_form(path, count, kind)
    _check_place(place, values.shape, cells)
    values = values[cells.inside]
    _check_values(values, nodata, lost, naught, span)
    return values


def _check_form(path, count, kind):
    if (count, kind) != (1, "float32"):
        raise Fault("form", f"has {count} band{'s' * (count > 1)} of {kind}. "
                    "EF5 takes anything but one band of float32 for a "
                    "missing file")
    tags = tiff_tags(path)
    if TILE_WIDTH in tags:
        raise Fault("tiles", "is in tiles. EF5 reads strips only and takes "
                             "this for a missing file")
    if tags.get(PLANAR_CONFIGURATION, 1) != 1:
        raise Fault("bands apart", "has PlanarConfiguration 2, each band by "
                    "itself, as rasterio writes it with interleave=\"band\"."
                    " EF5 finds no value in such a file and does not say so")
    if tags.get(COMPRESSION, 1) not in KNOWN_TO_ALL:
        raise Fault("compression", "has a compression that not every EF5 can "
                    f"read ({tags[COMPRESSION]}), and one that cannot finds "
                    "no value and does not say so. Take deflate or LZW")


def _check_place(place, shape, cells):
    if shape != cells.inside.shape:
        raise Fault("shape", "has {} rows and {} columns, and the DEM has {} "
                    "and {}".format(*shape, *cells.inside.shape))
    if max(abs(place.a - cells.size) * shape[1],
           abs(-place.e - cells.size) * shape[0]) > SHIFT * cells.size:
        raise Fault("cells", f"has cells of {place.a:g} by {-place.e:g} m, "
                    f"and those of the DEM have {cells.size:g} m")
    off = np.hypot(place.c - cells.west, place.f - cells.north) / cells.size
    if off > SHIFT:
        off = f"{off:.3g}"
        raise Fault("place", f"lies {off} cell{'s' * (off != '1')} away from "
                    "the place of the DEM. EF5 compares the numbers of rows "
                    "and columns alone")


def _check_values(values, nodata, lost, naught, span):
    empty = ~np.isfinite(values) | (values == nodata)
    low, high = (f"{limit:g}" for limit in span)
    for there, word, one, many, what in (
            (empty, "empty", "has no value", "have no value", f", {lost}"),
            (values < span[0], "low", f"is below {low}", f"are below {low}",
             ""),
            (values > span[1], "high", f"is above {high}",
             f"are above {high}", ""),
            ((values == 0) & (naught is not None), "naught", "is 0", "are 0",
             f", {naught}")):
        count = int(there.sum())
        if count:
            raise Fault(word, f"{count} cell{'s' * (count > 1)} of the basin "
                              f"{one if count == 1 else many}{what}")


def tiff_tags(path):
    """The tags of a TIFF file, {number: the first value of its field}, where
    that is a whole number that stands there and not elsewhere in the file.
    GDAL tells neither tiles from strips where they are of one size, nor the
    two PlanarConfigurations of one band."""
    with open(path, "rb") as file:
        head = file.read(16)
        order = "<" if head[:2] == b"II" else ">"
        big = struct.unpack_from(f"{order}H", head, 2)[0] == 43     # BigTIFF
        file.seek(struct.unpack_from(f"{order}{'Q' if big else 'I'}", head,
                                     8 if big else 4)[0])
        count, = struct.unpack(f"{order}{'Q' if big else 'H'}",
                               file.read(8 if big else 2))
        size, field = (20, 12) if big else (12, 8)
        entries = file.read(size * count)
    found = {}
    for at in range(0, size * count, size):
        tag, kind = struct.unpack_from(f"{order}2H", entries, at)
        found[tag] = struct.unpack_from(
            f"{order}{'H' if kind == 3 else 'I'}", entries, at + field)[0]
    return found
