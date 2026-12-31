"""docs/examples/lower_dem.py on 64 basins in 16 landscapes (T24).

    python scripts/acceptance/t24_landscapes.py WORK [REGION ...]
        [--engine grass] [--cell 10] [--channel 500000] [--count]
        [--write FOLDER]

The program changes the user's own data, so it has to do no more than it says
in any land, not only in the two basins of the quick start. The 16 squares of
0.3 degrees are those that the review of pull request #85 chose for this. In
each the script takes the DEM of 1 arc-second of 3DEP, for cells of 30 m, and
the four largest basins of at most 60 km2 that it finds in it and that do not
hold each other. The edge of the square cuts off a part of most of them, which
makes no difference to these questions; `draw_basins` can leave them out. With
--cell 10 it takes that of 1/3 arc-second for cells of 10 m.
On flat land the two engines draw other basins. A channel begins where 0.1 km2
drain to it, as in the quick start, or --channel, in m2; the basins stay the
same. It needs the network, 5 MB for a region and 45 MB with --cell 10, and
keeps the DEMs in WORK. For every basin it asks:

1. After one run of the program the check of `casewright build` finds no water
   that stays, on the case that a build makes of the new DEM.
2. No cell is higher than before, and none is lower but on the ways from the
   places that the program names.
3. Or the program says that the river takes another way on the lower DEM, so
   that no build could go on with it, and writes nothing.

landscapes_ENGINE_CELL.csv, with --channel also its area, has a row for each
basin: the share of the cells whose water stays without the repair, the places,
those that came when these were open, the cells that are lower, those of them
with a channel, how much the deepest is lower, and the volume. Then it prints
for the hills and mountains and for the other land how many basins have more of
such cells than the program takes for a sign. With --count it repairs nothing,
and the table has only the cells whose water stays and the places. Exit status
1 if a basin fails. On 4 cores 2 minutes, 6 with GRASS, and 40 with --cell 10,
or 7 if it only counts.
"""

import argparse
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import yaml
from rasterio.crs import CRS
from rasterio.features import shapes
from rasterio.merge import merge
from scipy.ndimage import binary_dilation

from casewright.config import load_config, template_text
from casewright.dhsvm.directions import (StrandedWaterError,
                                         check_stranded_water)
from casewright.routing import flow_graph, route
from casewright.terrain import read_dem, terrain_case

sys.path.insert(0, str(Path(__file__).parents[2] / "docs" / "examples"))
import lower_dem  # noqa: E402

TILES = ("https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/{1}/TIFF/"
         "current/{0}/USGS_{1}_{0}.tif")
PRODUCT = {30: "1", 10: "13"}   # of 3DEP, for the size of a cell in m
HILLS = {       # hills and mountains: longitude and latitude of the middle
    "basinrange_nv": (-116.90, 39.40), "mining_wv": (-81.75, 37.95),
    "palouse_wa": (-117.20, 46.80), "piedmont_ga": (-83.60, 33.85),
    "quarry_pa": (-75.75, 40.70), "sierra_ca": (-119.20, 37.35),
    "vail_co": (-106.25, 39.58)}
OTHERS = {      # plains, dunes, lakes and karst
    "coastal_nc": (-77.60, 35.05), "delta_la": (-91.35, 30.95),
    "farm_ia": (-93.60, 42.10), "karst_fl": (-82.45, 29.75),
    "karst_ky": (-86.35, 37.05), "lakes_me": (-69.70, 45.45),
    "lakes_mn": (-93.55, 47.25), "potholes_nd": (-99.30, 47.20),
    "sandhills_ne": (-101.40, 42.00)}
HALF = 0.15                 # degrees, half the side of a region
CHANNEL = 100000            # m2, as in the quick start
SMALL, LARGE = 25e6, 60e6   # m2
BASINS = 4                  # in each region


def fetch(folder, lon, lat, cell):
    """The DEM of a region, from the tiles that hold its corners."""
    path = folder / f"dem_{cell}m.tif"
    if path.exists():
        return path
    box = lon - HALF, lat - HALF, lon + HALF, lat + HALF
    tiles = {f"n{math.ceil(y):02d}w{math.ceil(-x):03d}"
             for x in box[::2] for y in box[1::2]}
    files = [rasterio.open(TILES.format(tile, PRODUCT[cell]))
             for tile in sorted(tiles)]
    values, transform = merge(files, bounds=box)
    folder.mkdir(parents=True, exist_ok=True)
    with rasterio.open(path, "w", driver="GTiff", dtype="float32", count=1,
                       height=values.shape[1], width=values.shape[2],
                       crs=files[0].crs, transform=transform,
                       nodata=files[0].nodata) as out:
        out.write(values)
    return path


def draw_basins(dem, crs, engine, cell, whole=False):
    """The boundaries of the largest basins in the DEM; with ``whole`` only of
    those that its edge does not cut. A cell at the edge drains out of the
    DEM, so a basin that is cut ends one cell before the edge."""
    height, grid, _ = read_dem(dem, crs, float(cell))
    flow = route(height, grid, CHANNEL, engine)
    graph = flow_graph(flow.direction)
    area = np.nan_to_num(flow.drainage_area)
    taken = np.pad(np.isfinite(height[1:-1, 1:-1]), 1) == 0     # the edge
    if whole:
        taken = binary_dilation(taken, np.ones((3, 3), dtype=bool))
        area[graph.accuflux(np.where(np.isfinite(height), taken, 0.0)) > 0] = 0
    found = []
    for outlet in np.argsort(-np.where(area < LARGE, area, 0), axis=None):
        if len(found) == BASINS or area.flat[outlet] < SMALL:
            break
        if taken.flat[outlet]:
            continue
        basin = graph.basins(idxs=np.array([outlet]),
                             ids=np.array([1], dtype="uint32")) == 1
        if not (basin & taken).any():
            found.append([
                part for part, value in shapes(basin.astype("uint8"), basin,
                                               transform=grid.transform)])
        taken |= basin
    return found


def configurations(work, region, name, engine, cell, channel, whole=False):
    lon, lat = {**HILLS, **OTHERS}[region]
    folder = work / region
    dem = fetch(folder, lon, lat, cell)
    crs = CRS.from_epsg(32600 + math.ceil((lon + 180) / 6))
    for number, basin in enumerate(
            draw_basins(dem, crs, engine, cell, whole), 1):
        path = folder / f"{number}_{name}.yaml"
        outline = path.with_suffix(".geojson")
        outline.write_text(json.dumps({
            "type": "FeatureCollection", "crs": {"type": "name", "properties":
                                                 {"name": crs.to_string()}},
            "features": [{"type": "Feature", "properties": {},
                          "geometry": part} for part in basin]}))
        data = yaml.safe_load(template_text())
        data["case"]["name"] = f"{region}_{number}"
        data["basin"]["polygon"] = outline.name
        data["dem"]["path"] = dem.name
        data["grid"].update(crs=crs.to_string(), resolution=cell)
        data["routing"].update(channel_area_m2=channel, engine=engine)
        path.write_text(yaml.safe_dump(data, sort_keys=False))
        yield path


def count(path):
    """The cells of one basin whose water stays; their row of the table."""
    config = load_config(path)
    case, _ = terrain_case(config, crop=False)
    found = lower_dem.stuck(case)[2]
    return {
        "basin": config.name, "basin_cells": found["basin_cells"],
        "stays_pct": round(100 * found["stranded_share"], 2),
        "places": len(found["places"]), "ok": True, "says": ""}


def look(path):
    """Run the program on one basin; its row of the table."""
    config = load_config(path)
    try:
        grid, before, after, first, _, places = lower_dem.lowered(config)
    except SystemExit as stop:
        return {"basin": config.name, "ok": "another way" in str(stop),
                "says": str(stop)}
    new = path.with_suffix(".tif")
    lower_dem.write(new, grid, after)
    fall = np.nan_to_num(before - after)
    lower = fall > 0
    case, _ = terrain_case(replace(config, dem_path=new), crop=False)
    built, _ = terrain_case(replace(config, dem_path=new))  # as in a build
    try:
        check_stranded_water(built, 0)
        fine = bool((fall >= 0).all()) and sum(
            place["lowered"] for place in places) >= lower.sum()
    except StrandedWaterError:
        fine = False
    cells = case.network.channel_cells
    return {
        "basin": config.name, "basin_cells": first["basin_cells"],
        "stays_pct": round(100 * first["stranded_share"], 2),
        "places": len(first["places"]),
        "later": len(places) - len(first["places"]),
        "lowered": int(lower.sum()),
        "with_a_channel": int(lower[cells.row, cells.col].sum()),
        "deepest_m": round(float(fall.max()), 2),
        "volume_m3": round(float(fall.sum(dtype=float)) * grid.dx * grid.dy),
        "ok": fine, "says": ""}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("work", type=Path)
    parser.add_argument("regions", nargs="*", metavar="REGION")
    parser.add_argument("--engine", default="pyflwdir")
    parser.add_argument("--cell", type=int, default=30, choices=PRODUCT)
    parser.add_argument("--channel", type=int, default=CHANNEL)
    parser.add_argument("--count", action="store_true")
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    name = f"{args.engine}_{args.cell}m" + (
        f"_{args.channel}" if args.channel != CHANNEL else "")
    paths = [path for region in args.regions or sorted({**HILLS, **OTHERS})
             for path in configurations(args.work.resolve(), region, name,
                                        args.engine, args.cell, args.channel)]
    with ProcessPoolExecutor(4) as pool:
        table = pd.DataFrame(pool.map(count if args.count else look, paths))
    for stopped in table[table.says != ""].itertuples():
        print(f"{stopped.basin}: {stopped.says}")
    table = table.drop(columns="says").convert_dtypes()
    print(table.to_string(index=False))
    if args.write:
        table.to_csv(args.write / f"landscapes_{name}.csv", index=False,
                     lineterminator="\n")
    _, many = lower_dem.usual(args.cell, args.channel)
    for land, regions in (("hills and mountains", HILLS),
                          ("plains, dunes, lakes and karst", OTHERS)):
        share = table.stays_pct[table.basin.str.rsplit("_", n=1).str[0].isin(
            regions)].dropna()
        if len(share):
            print(f"{land}: {len(share)} basins, {(share > 100 * many).sum()} "
                  f"with more than {many:.0%}, median {share.median():.2f}%, "
                  f"at most {share.max():.2f}%")
    print("ok" if table.ok.all() else "FAILED")
    return 0 if table.ok.all() else 1


if __name__ == "__main__":
    sys.exit(main())
