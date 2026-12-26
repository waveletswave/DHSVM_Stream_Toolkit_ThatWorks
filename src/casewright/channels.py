"""Slope, width, depth and cut depth of channel reaches.

Slope is drop over length. Width and bank height are the bankfull width and
depth of regional regressions on drainage area, y = a x A^b with y in m and A
in km2:

    Bieger, K., Rathjens, H., Allen, P.M., Arnold, J.G. (2015): Development
    and evaluation of bankfull hydraulic geometry relationships for the
    physiographic regions of the United States. Journal of the American Water
    Resources Association 51(3), 842-858, doi:10.1111/jawr.12282. Table 3
    (coefficients) and Table 2 (range of drainage areas).

The cut depth is another quantity: how far below the surface a channel cell
can drain the soil. It is not taken from the bank height.
"""

from dataclasses import dataclass

import numpy as np

CITATION = "Bieger et al. (2015), doi:10.1111/jawr.12282, Table 3"

# Part of the soil depth that a channel cuts. PNNL's Chiwawa network has this
# value in 85% of its channel cells, and DHSVM puts it in place of a cut
# depth that exceeds the soil depth (channel_grid.c:298-300 at e6f333d).
CUT_FRACTION = 0.95


@dataclass(frozen=True)
class HydraulicGeometry:
    """Width = a A^b and depth = a A^b, A in km2, results in m."""

    width: tuple
    depth: tuple
    areas: tuple = (0.0, np.inf)    # km2, range of the data behind it
    source: str = CITATION

    def width_at(self, area):
        return _power(self.width, area)

    def depth_at(self, area):
        return _power(self.depth, area)


def _power(coefficients, area):
    a, b = coefficients
    return a * (np.asarray(area, dtype="float64") / 1e6) ** b


# Laurentian Upland and Interior Highlands are left out: 6 and 7 sites, too
# few for a relation in the authors' own words.
REGIONS = {
    "conterminous_us": HydraulicGeometry(
        (2.70, 0.352), (0.30, 0.213), (0.2, 155213)),
    "atlantic_plain": HydraulicGeometry(
        (2.22, 0.363), (0.24, 0.323), (0.8, 2815)),
    "appalachian_highlands": HydraulicGeometry(
        (3.12, 0.415), (0.26, 0.287), (0.2, 2435)),
    "interior_plains": HydraulicGeometry(
        (2.56, 0.351), (0.38, 0.191), (0.5, 155213)),
    "rocky_mountain_system": HydraulicGeometry(
        (1.24, 0.435), (0.23, 0.225), (0.4, 25201)),
    "intermontane_plateau": HydraulicGeometry(
        (1.11, 0.415), (0.07, 0.329), (9.4, 19632)),
    "pacific_mountain_system": HydraulicGeometry(
        (2.76, 0.399), (0.23, 0.294), (16, 20927)),
}


def reach_slopes(network, elevation, downstream, min_slope):
    """Drop over length of every reach, at least ``min_slope``.

    The drop runs from the first cell to the cell the last one drains to,
    which the length includes too. ``downstream(row, col)`` gives that cell,
    or None where the flow ends; the drop then ends at the last cell and the
    last step is left out of the length, unless the reach is a single cell.
    ``elevation`` is the original DEM: a reach whose end lies higher than its
    start, because of a pit or a bank in the DEM, gets ``min_slope``.
    """
    slopes = []
    cells = network.channel_cells.groupby("reach_id")
    for reach in network.reaches.itertuples():
        part = cells.get_group(reach.reach_id).sort_values("sequence")
        first, last = part.iloc[0], part.iloc[-1]
        start = float(elevation[int(first.row), int(first.col)])
        end = downstream(int(last.row), int(last.col))
        length = reach.length
        if end is None:
            end = int(last.row), int(last.col)
            if len(part) > 1:
                length -= last.length
        slopes.append((start - float(elevation[end])) / length)
    return np.maximum(np.nan_to_num(slopes, nan=0.0), min_slope)


def cut_depths(network, soil_depth, fraction=CUT_FRACTION):
    """Cut depth of every channel cell: a part of the soil depth there."""
    if not 0 < fraction <= 1:
        raise ValueError(f"the cut depth must be a part of the soil depth, "
                         f"above 0 and at most 1; got {fraction}")
    cells = network.channel_cells
    depth = soil_depth[cells.row, cells.col].astype("float64")
    if not (depth > 0).all():
        raise ValueError(f"{int((~(depth > 0)).sum())} channel cells have no "
                         "soil depth")
    return fraction * depth


def bank_cut_depths(network, soil_depth, limit=CUT_FRACTION):
    """The other choice: the bank height of the reach, at most ``limit``
    times the soil depth of the cell."""
    bank = network.reaches.set_index("reach_id").bank_height
    return np.minimum(
        network.channel_cells.reach_id.map(bank).to_numpy(),
        cut_depths(network, soil_depth, limit))
