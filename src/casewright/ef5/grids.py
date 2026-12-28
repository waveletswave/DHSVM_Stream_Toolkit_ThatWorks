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

import numpy as np
import rasterio

NODATA = -9999
TILE_WIDTH = 322                # the tag that a TIFF file in tiles has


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
