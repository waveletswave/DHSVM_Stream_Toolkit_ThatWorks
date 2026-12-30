"""Lower a DEM where the water of the basin finds no way down.

    python lower_dem.py my_basin.yaml data/dem_lowered.tif

A build for DHSVM stops where water would stay on the ground: on level ground,
in a pond, behind the embankment of a road, in a valley that is narrower than
a cell. This follows the water of every cell of the basin to the outlet, by
the flow directions of the case, and lowers each cell on the way that is not
below the one before it, by as little as it takes. So the water passes a dam
at the height of the pond. Nothing changes outside the basin, and the DEM of
the configuration stays as it is. The new one is on the grid of the case.
"""

import sys

import numpy as np
import rasterio

from casewright.config import load_config
from casewright.routing import flow_graph
from casewright.terrain import terrain_case

STEP = 0.001    # m, how far a cell lies below the one before it


def lowered(case):
    """The elevation of ``case`` with a way down from every basin cell."""
    dem = case.fields["elevation"].values
    inside = case.fields["basin_mask"].values.ravel() == 1
    graph = flow_graph(case.fields["flow_direction"].values)
    height = dem.astype("float64").ravel()
    for cell in graph.idxs_seq[::-1]:       # from the ridges to the outlet
        below = graph.idxs_ds[cell]
        if inside[cell] and inside[below] and below != cell:
            height[below] = min(height[below], height[cell] - STEP)
    return height.reshape(dem.shape).astype("float32")


def main(configuration, path):
    case, _ = terrain_case(load_config(configuration), crop=False)
    grid, dem = case.grid, case.fields["elevation"].values
    height = lowered(case)
    with rasterio.open(path, "w", driver="GTiff", dtype="float32", count=1,
                       height=grid.rows, width=grid.cols, crs=grid.crs,
                       transform=grid.transform, nodata=np.nan) as out:
        out.write(height, 1)
    fall = np.nan_to_num(dem - height)
    print(f"lowered {(fall > 0).sum()} cells, {(fall > 1).sum()} of them by "
          "more than 1 m. Look at the deepest places on a map:")
    for place in fall.argsort(axis=None)[:-6:-1]:
        x, y = grid.centres(*np.unravel_index(place, fall.shape))
        print(f"  {fall.flat[place]:.2f} m at x {x:.1f} y {y:.1f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
