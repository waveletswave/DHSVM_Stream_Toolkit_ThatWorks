"""From a polygon to a basin, and the rule for its outlets.

The polygon only picks the outlet; the flow directions define the basin. If
the polygon itself were the basin, a boundary that is off by one cell could
cut the main stem in two (docs/plan/PLAN.md, section 3.2).
"""

from dataclasses import dataclass

import numpy as np
from rasterio.features import geometry_mask

from casewright.routing import drainage_area, flow_graph
from casewright.standard_case import Check

# Smallest overlap of the derived basin and the polygon, as intersection over
# union of their areas. Equal areas do not show that it is the right river:
# where two rivers of similar size meet, the wrong one can have the same area
# and no overlap (docs/audit/routing_2026_12_26.md).
MIN_OVERLAP = 0.90
# Drainage area of all outlets but the largest, as a share of the basin.
# A choice, not a measurement (PLAN.md, section 2.3).
OTHER_OUTLETS_LIMIT = 0.01
# Farthest outlet from the lowest place of the polygon, in cells. Polygons
# moved by up to two cells gave at most 2; the wrong outlet of a clipped DEM
# was 15 cells away (docs/audit/routing_2026_12_26.md).
MAX_OUTLET_DISTANCE = 3


class BasinError(Exception):
    """No basin could be derived that fits the polygon."""


class OutletError(Exception):
    """The channel network breaks the outlet rule."""


@dataclass(frozen=True)
class Basin:
    """The cells upstream of an outlet, and the areas behind the choice."""

    mask: np.ndarray            # bool
    outlet: tuple               # row, col
    area: float                 # m2
    polygon_area: float         # m2, of the cells whose centre is inside
    overlap: float              # with the polygon, see derive_basin
    touches_edge: bool          # no terrain beyond the basin on some side


def polygon_cells(geometries, grid):
    """Cells whose centre lies in the polygon (geometries in the grid's
    coordinate system)."""
    return geometry_mask(geometries, out_shape=grid.shape,
                         transform=grid.transform, invert=True)


def derive_basin(flow, inside, grid, min_overlap=MIN_OVERLAP):
    """Find the outlet that fits the polygon; return every cell upstream.

    The outlet is the cell in the polygon whose upstream area overlaps the
    polygon best, as intersection over union. A polygon that is off by a
    cell may touch a larger river below the mouth, or a neighbouring one;
    what they drain does not overlap it.
    The best overlap must reach ``min_overlap``.
    """
    areas = grid.cell_areas()
    polygon_area = float(areas[inside].sum())
    if not (inside & ~np.isnan(flow.drainage_area)).any():
        raise BasinError("the polygon does not cover any cell of the DEM "
                         "that has data")
    shared = drainage_area(flow.direction, np.where(inside, areas, 0.0))
    overlap = shared / (flow.drainage_area + polygon_area - shared)
    overlap[~inside] = np.nan
    row, col = np.unravel_index(np.nanargmax(overlap), grid.shape)
    area, best = float(flow.drainage_area[row, col]), float(overlap[row, col])
    if best < min_overlap:
        x, y = grid.centres(row, col)
        largest = float(np.nanmax(flow.drainage_area[inside]))
        raise BasinError(
            f"no river drains the polygon's {polygon_area / 1e6:.2f} km2. "
            f"The best cell, row {row} column {col} (x {x:.1f} y {y:.1f}), "
            f"drains {area / 1e6:.2f} km2, which overlaps the polygon by "
            f"{best:.1%}; {min_overlap:.0%} is asked for. The largest "
            f"drainage area in the polygon is {largest / 1e6:.2f} km2. "
            "Check that the polygon is a whole basin, that it fits the DEM "
            "and that the DEM reaches beyond it")
    index = np.array([row * grid.cols + col])
    mask = flow_graph(flow.direction).basins(
        idxs=index, ids=np.array([1], dtype="uint32")) == 1
    missing = np.isnan(flow.drainage_area)
    near = np.pad(missing, 1, constant_values=True)
    edge = np.zeros_like(mask)
    for i in range(3):
        for j in range(3):
            edge |= near[i:i + grid.rows, j:j + grid.cols]
    return Basin(mask, (int(row), int(col)), area, polygon_area, best,
                 bool((mask & edge).any()))


def outlet_problems(outlets, elevation, mask, basin_area,
                    limit=OTHER_OUTLETS_LIMIT):
    """Return what breaks the outlet rule; ``outlets`` is the table of the
    standard case. An empty list means the rule holds.

    - The largest outlet lies at the lowest elevation of the basin; cells
      that share that elevation all count. ``elevation`` is the DEM with its
      depressions filled: a quarry or a lake bed may lie below the outlet of
      a correct network.
    - The other outlets together drain no more than ``limit`` of the basin.

    The number of outlets alone would not do: a network that runs backwards
    has one outlet too, at a headwater.
    """
    found = []
    order = outlets.sort_values("drainage_area", ascending=False,
                                kind="stable")
    main = order.iloc[0]
    row, col = int(main.row), int(main.col)
    here = float(elevation[row, col])
    lowest = float(np.nanmin(np.where(mask, elevation, np.nan)))
    if here > lowest:
        r, c = np.argwhere(mask & (elevation == lowest))[0]
        found.append(
            f"the largest outlet, row {row} column {col}, is at {here:.2f} m "
            f"and not at the lowest place of the basin: row {r} column {c} "
            f"is at {lowest:.2f} m")
    others = float(order.drainage_area.iloc[1:].sum())
    if others > limit * basin_area:
        found.append(
            f"{len(order) - 1} other outlets drain {others / basin_area:.1%} "
            f"of the basin, more than {limit:.0%}")
    return found


def outlet_distance(outlet, inside, elevation):
    """Cells from ``outlet`` to the lowest place of the polygon ``inside``,
    diagonal steps counting as one, and that place (row, col). Of several
    cells at the lowest elevation the nearest counts. ``elevation`` is the
    filled DEM, as in outlet_problems."""
    values = np.where(inside, elevation, np.nan)
    places = np.argwhere(values == np.nanmin(values))
    distance = np.abs(places - np.array(outlet)).max(axis=1)
    nearest = distance.argmin()
    return int(distance[nearest]), tuple(int(v) for v in places[nearest])


def distance_problems(outlet, inside, elevation, limit=MAX_OUTLET_DISTANCE):
    """Return what is wrong with the place of the outlet in the polygon.

    The derived basin cannot show this: all of it drains down to its outlet,
    wherever that is. On a DEM clipped to the basin a river that touches the
    edge may be led out there, far above the mouth.
    """
    cells, (row, col) = outlet_distance(outlet, inside, elevation)
    if cells <= limit:
        return []
    higher = float(elevation[outlet]) - float(elevation[row, col])
    return [f"the outlet, row {outlet[0]} column {outlet[1]}, is {cells} "
            f"cells from the lowest place of the polygon, row {row} column "
            f"{col}, and {higher:.2f} m higher; {limit} cells are allowed. "
            "Is the DEM clipped to the basin? Use one that reaches beyond "
            "it. If the polygon is off by more than that, as it may be on "
            "fine cells, raise routing.max_outlet_distance"]


def looked_at(basin, outlets, inside, elevation):
    """What the rules of this module compare with their limits, as checks of
    the case. ``elevation`` is the filled DEM, as in outlet_problems."""
    areas = outlets.drainage_area.sort_values(ascending=False).to_numpy()
    main = outlets.loc[outlets.drainage_area.idxmax()]
    return {
        "basin.outline": Check(
            "whether the basin, every cell upstream of the outlet, is the "
            "one of the polygon. The overlap is the area that both have, as "
            "a share of the area that one of them has",
            {"basin_area": "m2", "polygon_area": "m2", "overlap": "1",
             "touches_the_edge_of_the_dem": ""},
            {"basin_area": basin.area, "polygon_area": basin.polygon_area,
             "overlap": basin.overlap,
             "touches_the_edge_of_the_dem": basin.touches_edge}),
        "basin.outlets": Check(
            "whether the largest outlet is at the lowest place of the basin "
            "and near that of the polygon, and what the others drain, as a "
            "share of the basin",
            {"above_the_lowest_place": "m",
             "cells_from_the_lowest_place_of_the_polygon": "cells",
             "share_of_the_others": "1"},
            {"above_the_lowest_place": float(
                elevation[int(main.row), int(main.col)]
                - np.nanmin(np.where(basin.mask, elevation, np.nan))),
             "cells_from_the_lowest_place_of_the_polygon": outlet_distance(
                 basin.outlet, inside, elevation)[0],
             "share_of_the_others": float(areas[1:].sum()) / basin.area})}


def describe_outlets(outlets, grid):
    """One line per outlet with its cell, map position and area."""
    lines = []
    for item in outlets.itertuples():
        x, y = grid.centres(item.row, item.col)
        lines.append(f"outlet of reach {item.reach_id}: row {item.row} "
                     f"column {item.col}, x {x:.1f} y {y:.1f}, "
                     f"{item.elevation:.2f} m, "
                     f"{item.drainage_area / 1e6:.3f} km2")
    return lines
