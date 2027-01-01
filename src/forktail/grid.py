"""The spatial discretization of a case.

Everything that knows how cells are laid out is here. Other code asks the
grid for shapes, areas and coordinates and does not work them out itself, so
that another kind of discretization can be added next to this one.

v0.1 has one kind: a regular grid, north up, in projected meters, with the
same cells for the land surface and for routing. The kinds that the format
leaves room for are named here and refused.
"""

import math
from dataclasses import dataclass

import numpy as np
from rasterio.crs import CRS
from rasterio.io import MemoryFile
from rasterio.transform import Affine
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform
from rasterio.windows import Window

REGULAR = "regular_grid"
RESERVED = {
    "unstructured_mesh": "unstructured meshes",
}
SAME_RESOLUTION = "same_as_land_surface"
PLACE = 1e-9            # cells of a raster, by which a place may be off


class UnsupportedOption(ValueError):
    """A request the format has room for and this version cannot serve."""


def check_discretization(kind):
    """Stop unless ``kind`` is the discretization this version has."""
    if kind == REGULAR:
        return
    if isinstance(kind, str) and kind in RESERVED:
        raise UnsupportedOption(f"discretization {kind!r}: {RESERVED[kind]} "
                                "are not supported yet")
    raise ValueError(f"unknown discretization {kind!r}; expected {REGULAR}")


def check_routing_resolution(value):
    """Stop unless routing uses the cells of the land surface."""
    if value != SAME_RESOLUTION:
        raise UnsupportedOption(
            f"routing resolution {value!r}: a routing grid that differs from "
            f"the land surface is not supported yet; expected "
            f"{SAME_RESOLUTION!r}")


def crs_problem(crs):
    """Return why a coordinate system cannot be used, or None."""
    if not crs.is_projected:
        return ("is not projected; longitude/latitude grids are not "
                "supported yet")
    unit, factor = crs.linear_units_factor
    if factor != 1.0:
        return f"is in {unit}; only meters are supported yet"
    return None


@dataclass(frozen=True)
class RegularGrid:
    """Rows from north to south, columns from west to east.

    ``west`` and ``north`` are the outer edges of the first cell; ``dx`` and
    ``dy`` are positive, in meters.
    """

    crs: CRS
    west: float
    north: float
    dx: float
    dy: float
    rows: int
    cols: int

    def __post_init__(self):
        problem = crs_problem(self.crs)
        if problem:
            raise UnsupportedOption(f"{self.crs.to_string()} {problem}")
        if not all(math.isfinite(v) for v in (self.west, self.north,
                                              self.dx, self.dy)):
            raise ValueError("grid origin and cell size must be finite")
        if self.dx <= 0 or self.dy <= 0:
            raise ValueError(f"cell size must be positive, got {self.dx} by "
                             f"{self.dy}")
        if self.rows < 1 or self.cols < 1:
            raise ValueError(f"grid has no cells: {self.rows} rows by "
                             f"{self.cols} columns")

    @classmethod
    def from_transform(cls, crs, transform, shape):
        """The grid of a raster; a rotated or south-up raster is refused."""
        if transform.b or transform.d or transform.a <= 0 or transform.e >= 0:
            raise ValueError("the raster is rotated or not north up: "
                             f"{tuple(transform)[:6]}")
        return cls(crs, transform.c, transform.f, transform.a, -transform.e,
                   *shape)

    @property
    def shape(self):
        return self.rows, self.cols

    @property
    def transform(self):
        return Affine(self.dx, 0.0, self.west, 0.0, -self.dy, self.north)

    def cell_areas(self):
        """Area of every cell in m2, as an array of the grid's shape."""
        return np.full(self.shape, self.dx * self.dy)

    def centers(self, rows, cols):
        """x and y of cell centers."""
        return (self.west + (np.asarray(cols) + 0.5) * self.dx,
                self.north - (np.asarray(rows) + 0.5) * self.dy)

    def middle(self, inside, crs):
        """x and y of the middle of the cells that are True in ``inside``, in
        another coordinate system."""
        x, y = self.centers(*np.nonzero(inside))
        (x,), (y,) = transform(self.crs, crs, [float(x.mean())],
                               [float(y.mean())])
        return x, y


def window_under(grid, crs, where, shape):
    """The part of a raster that lies under ``grid``, and two cells around it;
    None if the grid lies beside the raster.

    The raster has the coordinate system ``crs``, the transform ``where`` and
    ``shape`` rows and columns. A grid that has no place in ``crs`` gets the
    whole raster.
    """
    # the corners of the cells along the edge of the grid, as rows and
    # columns of the raster
    x = grid.west + grid.dx * np.arange(grid.cols + 1)
    y = grid.north - grid.dy * np.arange(grid.rows + 1)
    x, y = map(np.array, transform(
        grid.crs, crs, np.r_[x, x, 0 * y + x[0], 0 * y + x[-1]],
        np.r_[0 * x + y[0], 0 * x + y[-1], y, y]))
    to = ~where
    edge = np.array([to.d * x + to.e * y + to.f, to.a * x + to.b * y + to.c])
    first, last = np.zeros(2, dtype=int), np.array(shape)
    if np.isfinite(edge).all():
        first, last = (np.clip(limit, 0, shape).astype(int) for limit in (
            np.floor(edge.min(axis=1)) - 2, np.ceil(edge.max(axis=1)) + 2))
    if (first >= last).any():
        return None
    return Window.from_slices(*zip(first.tolist(), last.tolist()))


def resampled(values, where, crs, grid, resampling):
    """``values`` of a raster on the cells of ``grid``; NaN is no value, on
    both sides."""
    return warped(np.asarray(values, "float64"), where, crs, grid.shape,
                  grid.transform, grid.crs, resampling, np.nan)


def warped(values, where, crs, shape, to, to_crs, resampling, beside,
           scale=None):
    """``values`` of a raster with the transform ``where`` in ``crs`` on
    ``shape`` cells with the transform ``to`` in ``to_crs``. A cell without
    a value of the raster gets ``beside``; so does the raster's own.

    The place of every cell is computed. By default GDAL interpolates it
    between the ends of a row and may be an eighth of a cell of the raster
    off, and some cells take the value of the next one. rasterio's reproject
    has a tolerance for that from version 1.5 on, which needs Python 3.12;
    before, it drops the argument without a word. A WarpedVRT has it in every
    version.

    ``scale`` is how many of the new cells one of the raster is wide and high.
    From it follows how many cells of the raster a new one is made of, where
    it is larger. By default GDAL counts the cells of the two rasters for it,
    and a cell then changes with the size of the raster around it.
    """
    wide = {} if scale is None else dict(zip(("XSCALE", "YSCALE"), scale))
    with MemoryFile() as file:
        with file.open(driver="GTiff", count=1, height=values.shape[0],
                       width=values.shape[1], dtype=values.dtype,
                       transform=where, nodata=beside) as out:
            out.write(values, 1)
        with file.open() as source, WarpedVRT(
                source, src_crs=crs, crs=to_crs, transform=to,
                height=shape[0], width=shape[1], resampling=resampling,
                tolerance=PLACE, **wide) as seen:
            return seen.read(1)
