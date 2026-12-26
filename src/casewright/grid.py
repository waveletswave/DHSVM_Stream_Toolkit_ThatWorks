"""The spatial discretization of a case.

Everything that knows how cells are laid out is here. Other code asks the
grid for shapes, areas and coordinates and does not work them out itself, so
that another kind of discretization can be added next to this one.

v0.1 has one kind: a regular grid, north up, in projected metres, with the
same cells for the land surface and for routing. The kinds that the format
leaves room for are named here and refused.
"""

import math
from dataclasses import dataclass

import numpy as np
from rasterio.crs import CRS
from rasterio.transform import Affine

REGULAR = "regular_grid"
RESERVED = {
    "unstructured_mesh": "unstructured meshes",
}
SAME_RESOLUTION = "same_as_land_surface"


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
        return f"is in {unit}; only metres are supported yet"
    return None


@dataclass(frozen=True)
class RegularGrid:
    """Rows from north to south, columns from west to east.

    ``west`` and ``north`` are the outer edges of the first cell; ``dx`` and
    ``dy`` are positive, in metres.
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

    def centres(self, rows, cols):
        """x and y of cell centres."""
        return (self.west + (np.asarray(cols) + 0.5) * self.dx,
                self.north - (np.asarray(rows) + 0.5) * self.dy)
