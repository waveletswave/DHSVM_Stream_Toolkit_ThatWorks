"""How docs/examples/cane_creek.geojson was made (T24).

    TILES=https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current
    rio merge --bounds "-79.32 35.94 -79.10 36.10" \\
        $TILES/n36w080/USGS_13_n36w080.tif \\
        $TILES/n37w080/USGS_13_n37w080.tif fine.tif
    python scripts/acceptance/t24_boundary.py fine.tif 32617 10 \\
        -79.20611 35.98722 19.53 "Cane Creek above USGS 02096846" \\
        cane_creek.geojson

The quick start needs a boundary as a user would bring it, not one that comes
from the grid of the case. This one is the basin above gauge 02096846 of the
U.S. Geological Survey, Cane Creek near Orange Grove, on the 1/3 arc-second
DEM of 3DEP in cells of 10 m. The numbers are the EPSG code and the cell in m,
the longitude and the latitude of the gauge, and the 7.54 square miles that the
Survey publishes for it, in km2. The gauge is put on the cell within 400 m
whose drainage area comes nearest to that. The outline of all cells that drain
there is smoothed by 20 m and written in longitude and latitude.
"""

import sys

import geopandas as gpd
import numpy as np
from pyproj import Transformer
from rasterio.crs import CRS
from rasterio.features import shapes
from shapely.geometry import shape

from casewright.routing import flow_graph, route
from casewright.terrain import read_dem

NEAR = 400          # m, how far the gauge may be moved
SMOOTH = 20         # m
CHANNEL = 50000.0   # m2; route() asks for it, and nothing here depends on it


def main(dem, epsg, cell, lon, lat, wanted, name, out):
    crs, cell = CRS.from_epsg(int(epsg)), float(cell)
    height, grid, _ = read_dem(dem, crs, cell)
    flow = route(height, grid, CHANNEL, "pyflwdir")
    x, y = Transformer.from_crs(4326, crs, always_xy=True).transform(
        float(lon), float(lat))
    row, col = int((grid.north - y) / cell), int((x - grid.west) / cell)
    reach = int(NEAR / cell)
    top, left = row - reach, col - reach
    near = flow.drainage_area[top:row + reach + 1, left:col + reach + 1] / 1e6
    i, j = np.unravel_index(np.nanargmin(abs(near - float(wanted))),
                            near.shape)
    gauge = (top + i) * grid.cols + left + j
    inside = flow_graph(flow.direction).basins(
        idxs=np.array([gauge]), ids=np.array([1], dtype="uint32")) == 1
    basin = gpd.GeoSeries(
        [shape(part) for part, value in shapes(
            inside.astype("uint8"), inside, transform=grid.transform)
         if value == 1], crs=crs).union_all()
    basin = basin.buffer(SMOOTH).buffer(-SMOOTH).simplify(SMOOTH)
    gpd.GeoDataFrame({"name": [name]}, geometry=[basin], crs=crs).to_crs(
        4326).to_file(out, driver="GeoJSON", COORDINATE_PRECISION=5)
    print(f"the gauge was moved by {np.hypot(i - reach, j - reach) * cell:.0f}"
          f" m; {inside.sum() * cell ** 2 / 1e6:.2f} km2 drain there, and the "
          f"outline has {basin.area / 1e6:.2f} km2")


if __name__ == "__main__":
    main(*sys.argv[1:])
