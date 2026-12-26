# =====================================================================
# basin_edge.py  -  is "route first, clip afterwards" enough?
#
# Two tests on Chiwawa, where the main stem runs along the basin edge
# 2.4 km above the mouth. Each lists where channels (0.405 km2 and more)
# leave the basin; one exit, at the mouth, is right.
#
# margin   the DEM keeps 0, 1, 2, ... cells around the basin; the rest is
#          NoData; routing by GRASS (the pipeline's step) and pyflwdir
# shift    routing on the whole DEM, but the basin polygon does not fit
#          the DEM: it is moved by one or two cells. Two ways to get the
#          basin from it:
#            clip      the polygon itself is the basin
#            upstream  the basin is every cell that drains to the cell
#                      with the largest accumulation in the polygon
#
# Output: $CHI_WORK/results/{edge_margin,edge_shift}.csv
#
# Run after build_networks.py:  python basin_edge.py
# =====================================================================
import csv

import numpy as np
import pyflwdir
import rasterio
from scipy.ndimage import binary_dilation

from build_networks import GRASS, NODATA, ROUTING, TRANSFORM, must, pyflwdir_whole_dem
from common import EPSG, ESRI_TO_GRASS, KM2, NCOLS, NROWS, OFFSET, RESULTS, SOURCE_CELLS, WORK, grid

MARGINS = (0, 1, 2, 3, 5, 10, 20)
SHIFTS = ((0, 0), (-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1),
          (-2, 0), (2, 0), (0, -2), (0, 2))
STEP = {code: OFFSET[esri] for esri, code in ESRI_TO_GRASS.items()}


def grass(dem, name):
    """The pipeline's GRASS step on a DEM; the four routing rasters."""
    out = WORK / "edge" / name
    out.mkdir(parents=True, exist_ok=True)
    profile = dict(driver="GTiff", height=NROWS, width=NCOLS, count=1, dtype="float32",
                   crs=f"EPSG:{EPSG}", transform=TRANSFORM, nodata=NODATA)
    with rasterio.open(out / "dem.tif", "w", **profile) as dst:
        dst.write(dem.astype("float32"), 1)
    must(["bash", "run_hydrology_grass.sh", str(out / "dem.tif"), str(out), GRASS,
          str(SOURCE_CELLS)], out)
    rasters = {}
    for raster in ROUTING:
        with rasterio.open(out / f"{raster}.tif") as src:
            data = src.read(1)
            if raster == "stream_raster" and src.nodata is not None:
                data = np.where(data == src.nodata, 65535, data)
        rasters[raster] = data
    return rasters


def exits(rasters, mask):
    """Channel cells whose next cell is not in the basin, or that have none:
    [(accumulation in the cell in km2, row, col)], largest first."""
    stream = mask & (rasters["stream_raster"] != 65535) & (rasters["stream_raster"] != 0)
    found = []
    for row, col in np.argwhere(stream):
        code = abs(int(np.nan_to_num(rasters["stream_dir"][row, col])))
        r, c = (row + STEP[code][0], col + STEP[code][1]) if code in STEP else (-1, -1)
        if not (0 <= r < NROWS and 0 <= c < NCOLS and mask[r, c]):
            found.append((abs(float(rasters["flow_acc"][row, col])) * KM2, int(row), int(col)))
    return sorted(found, reverse=True)


def describe(found, **labels):
    """One line of a table: the number of exits and the three largest."""
    line = dict(labels, exits=len(found))
    for i in range(3):
        km2, row, col = found[i] if i < len(found) else ("", "", "")
        line[f"exit_{i + 1}"] = f"({row}, {col}) {km2:.1f} km2" if km2 != "" else ""
    print(line, flush=True)
    return line


def moved(mask, rows, cols):
    """The mask moved by whole cells."""
    out = np.zeros_like(mask)
    r, c = np.nonzero(mask)
    r, c = r + rows, c + cols
    keep = (r >= 0) & (r < NROWS) & (c >= 0) & (c < NCOLS)
    out[r[keep], c[keep]] = True
    return out


def write(name, lines):
    with open(RESULTS / f"{name}.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(lines[0]))
        writer.writeheader()
        writer.writerows(lines)


def main():
    dem, mask = grid("dem.bin", "<f4"), grid("mask.bin", "u1") > 0

    lines = []
    for width in MARGINS:
        keep = binary_dilation(mask, np.ones((3, 3)), width) if width else mask
        margin = np.where(keep, dem, NODATA)
        lines.append(describe(exits(grass(margin, f"margin_{width}"), mask),
                              margin_cells=width, engine="GRASS"))
        lines.append(describe(exits(pyflwdir_whole_dem(margin), mask),
                              margin_cells=width, engine="pyflwdir"))
    write("edge_margin", lines)

    routed = {"GRASS": grass(dem, "whole"), "pyflwdir": pyflwdir_whole_dem(dem)}
    flow = pyflwdir.from_dem(data=dem.astype("float64"), nodata=NODATA, transform=TRANSFORM,
                             latlon=False)
    area = routed["pyflwdir"]["flow_acc"]
    lines = []
    for rows, cols in SHIFTS:
        polygon = moved(mask, rows, cols)
        mouth = np.unravel_index(np.argmax(np.where(polygon, area, 0)), area.shape)
        idx = np.array([mouth[0] * NCOLS + mouth[1]])
        basin = flow.basins(idxs=idx, ids=np.array([1], dtype=np.uint32)) == 1
        overlap = 100 * (basin & mask).sum() / (basin | mask).sum()
        reach = 100 * (basin & polygon).sum() / polygon.sum()
        labels = dict(rows_down=rows, cols_right=cols)
        lines.append(describe(exits(routed["GRASS"], polygon), **labels, basin="clip",
                              engine="GRASS", basin_km2=round(polygon.sum() * KM2, 1),
                              cells_to_mouth_pct="", same_as_pnnl_pct=""))
        lines.append(describe(exits(routed["pyflwdir"], polygon), **labels, basin="clip",
                              engine="pyflwdir", basin_km2=round(polygon.sum() * KM2, 1),
                              cells_to_mouth_pct=round(float(reach), 2), same_as_pnnl_pct=""))
        lines.append(describe(exits(routed["pyflwdir"], basin), **labels, basin="upstream",
                              engine="pyflwdir", basin_km2=round(basin.sum() * KM2, 1),
                              cells_to_mouth_pct=100.0,
                              same_as_pnnl_pct=round(float(overlap), 1)))
    write("edge_shift", lines)


if __name__ == "__main__":
    main()
