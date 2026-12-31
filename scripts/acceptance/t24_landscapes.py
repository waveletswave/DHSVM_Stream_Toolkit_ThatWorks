"""docs/examples/lower_dem.py on 64 basins in 16 landscapes (T24, T26).

    python scripts/acceptance/t24_landscapes.py WORK [REGION ...]
        [--engine grass] [--cell 10] [--channel 500000] [--count]
        [--write FOLDER]

The program changes the user's own data, so it has to do no more than it says
in any land, not only in the two basins of the quick start. The middles of the
16 squares are those that the review of pull request #85 chose for this. In
each the script takes the four largest basins of at most 60 km2 that lie whole
in it and do not hold each other. On flat land the two engines draw other
basins. A channel begins where 0.1 km2 drain to it, as in the quick start, or
--channel, in m2; the basins stay the same. It needs the network and keeps what
it gets in WORK, 120 MB for a region and 10 MB for a basin.

The configuration of a basin names its boundary and no DEM, so the package gets
the elevations from 3DEP, as they were on the day AS_OF, for cells of 30 m, or
of --cell 10. Before T26 the script gave it a DEM, for cells of 30 m that of 1
arc-second, and with it basins that the edge of a smaller square cut. For every
basin it asks:

1. The build goes through from the boundary alone, up to the check for water
   that stays. On land with many hollows it may stop, because the basin is
   another one if the map ends elsewhere.
2. After one run of the program that check finds none, on the case that a build
   makes of the new DEM.
3. No cell is higher than before, and none is lower but on the ways from the
   places that the program names.
4. Or the program says that the river takes another way on the lower DEM, so
   that no build could go on with it, and writes nothing.

landscapes_ENGINE_CELL.csv, with --channel also its area, has a row for each
basin: how much of it and of the polygon is in both, how far two tiles of 3DEP
are apart in it, the share of the cells whose water stays without the repair,
the places, those that came when these were open, the cells that are lower,
those of them with a channel, how much the deepest is lower, and the volume.
Then it prints for the hills and mountains and for the other land how many
basins have more of such cells than the program takes for a sign. With --count
it repairs nothing, and the table ends with the places. Exit status 1 if a
basin fails. On 4 cores 3 minutes, 7 with GRASS, and 40 with --cell 10, or 7 if
it only counts.
"""

import argparse
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from rasterio.crs import CRS
from rasterio.features import shapes
from rasterio.warp import transform_bounds
from scipy.ndimage import binary_erosion

from casewright.basin import BasinError, OutletError
from casewright.config import load_config, template_text
from casewright.dhsvm.directions import (StrandedWaterError,
                                         check_stranded_water)
from casewright.downloads import DownloadError
from casewright.routing import flow_graph, route
from casewright.terrain import InputError, read_dem, terrain_case
from casewright.threedep import MAP_CRS, elevation

sys.path.insert(0, str(Path(__file__).parents[2] / "docs" / "examples"))
import lower_dem  # noqa: E402

AS_OF = "2026-12-31"        # later files of 3DEP are not taken
CELLS = 30, 10              # m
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
HALF = 0.25                 # degrees, half the side of a region
CHANNEL = 100000            # m2, as in the quick start
SMALL, LARGE = 25e6, 60e6   # m2
BASINS = 4                  # in each region


def draw_basins(dem, crs, engine, cell):
    """The boundaries of the largest basins that are whole in the DEM."""
    height, grid, _ = read_dem(dem, crs, float(cell))
    flow = route(height, grid, CHANNEL, engine)
    graph = flow_graph(flow.direction)
    area = np.nan_to_num(flow.drainage_area)
    # what lies at the edge can go on beyond it
    taken = ~binary_erosion(np.isfinite(height), np.ones((3, 3)))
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


def configurations(work, region, name, engine, cell, channel):
    """The configurations of the basins of a region."""
    lon, lat = {**HILLS, **OTHERS}[region]
    paths = []
    folder = work / region
    folder.mkdir(parents=True, exist_ok=True)
    crs = CRS.from_epsg(32600 + math.ceil((lon + 180) / 6))
    dem = elevation(transform_bounds(
        MAP_CRS, crs, lon - HALF, lat - HALF, lon + HALF, lat + HALF), crs,
        work / "cache", AS_OF).path
    for number, basin in enumerate(draw_basins(dem, crs, engine, cell), 1):
        path = folder / f"{number}_{name}.yaml"
        outline = path.with_suffix(".geojson")
        outline.write_text(json.dumps({
            "type": "FeatureCollection", "crs": {"type": "name", "properties":
                                                 {"name": crs.to_string()}},
            "features": [{"type": "Feature", "properties": {},
                          "geometry": part} for part in basin]}))
        data = yaml.safe_load(template_text())
        data["case"].update(name=f"{region}_{number}",
                            cache_dir=str(work / "cache"))
        data["basin"]["polygon"] = outline.name
        data["dem"] = {"map": "3dep", "as_of": AS_OF}
        data["grid"].update(crs=crs.to_string(), resolution=cell)
        data["routing"].update(channel_area_m2=channel, engine=engine)
        path.write_text(yaml.safe_dump(data, sort_keys=False))
        paths.append(path)
    return paths


def count(path):
    """The cells of one basin whose water stays; their row of the table."""
    config = load_config(path)
    try:
        case, _ = terrain_case(config, crop=False)
    except (BasinError, DownloadError, InputError, OutletError) as stop:
        return {"basin": config.name, "ok": False, "says": str(stop)}
    found = lower_dem.stuck(case)[2]
    return {
        "basin": config.name, "basin_cells": found["basin_cells"],
        "overlap_pct": round(
            100 * case.checks["basin.outline"].found["overlap"], 1),
        "tiles_apart_m": round(case.checks["dem.tiles"].found["largest"], 3),
        "stays_pct": round(100 * found["stranded_share"], 2),
        "places": len(found["places"]), "ok": True, "says": ""}


def look(path):
    """Run the program on one basin; its row of the table."""
    config, row = load_config(path), count(path)
    if not row["ok"]:
        return row
    try:
        grid, before, after, first, _, places = lower_dem.lowered(config)
    except SystemExit as stop:
        return row | {"ok": "another way" in str(stop), "says": str(stop)}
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
    return row | {
        "later": len(places) - len(first["places"]),
        "lowered": int(lower.sum()),
        "with_a_channel": int(lower[cells.row, cells.col].sum()),
        "deepest_m": round(float(fall.max()), 2),
        "volume_m3": round(float(fall.sum(dtype=float)) * grid.dx * grid.dy),
        "ok": fine}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("work", type=Path)
    parser.add_argument("regions", nargs="*", metavar="REGION")
    parser.add_argument("--engine", default="pyflwdir")
    parser.add_argument("--cell", type=int, default=30, choices=CELLS)
    parser.add_argument("--channel", type=int, default=CHANNEL)
    parser.add_argument("--count", action="store_true")
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    name = f"{args.engine}_{args.cell}m" + (
        f"_{args.channel}" if args.channel != CHANNEL else "")
    with ProcessPoolExecutor(4) as pool:
        paths = sum(pool.map(partial(
            configurations, args.work.resolve(), name=name,
            engine=args.engine, cell=args.cell, channel=args.channel),
            args.regions or sorted({**HILLS, **OTHERS})), [])
        table = pd.DataFrame(pool.map(count if args.count else look, paths))
    for stopped in table[table.says != ""].itertuples():
        print(f"{stopped.basin}: {stopped.says}")
    table = table.drop(columns="says").convert_dtypes()
    table.insert(len(table.columns) - 1, "ok", table.pop("ok"))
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
