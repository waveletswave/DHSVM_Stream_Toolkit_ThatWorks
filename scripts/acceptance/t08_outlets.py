"""Acceptance of T08: outlets and basins on Chiwawa and Camp Branch.

    python scripts/acceptance/t08_outlets.py CHIWAWA [--write FOLDER]

CHIWAWA is the folder TestCase/Chiwawa/input of pnnl/DHSVM-PNNL at e6f333d,
which is not distributed here; wader's cases/chiwawa/fetch.py gets it. GRASS
must be installed. Takes about a minute. Rows and columns count from 0; on
Camp Branch they are those of the clipped 74 x 82 grid.

outlets.csv     both basins, both engines, with the polygon as it is, moved
                by one or two cells, and one cell larger and smaller
neighbours.csv  tributaries of the Chiwawa: the polygon is the tributary's
                true basin plus one cell of another river next to its mouth,
                one line for each such cell, so a reach can have several.
                Compared: the largest drainage area in the polygon (the
                first idea), the same with a limit of 5% on the difference
                in area, and the best overlap (what derive_basin does)

Exit status 1 if an acceptance criterion is not met.
"""

import argparse
import csv
from pathlib import Path

import geopandas as gpd
import numpy as np
from rasterio.crs import CRS
from scipy.ndimage import binary_dilation, binary_erosion

from casewright.basin import (BasinError, derive_basin, distance_problems,
                              outlet_distance, outlet_problems,
                              polygon_cells)
from casewright.grid import RegularGrid
from casewright.network import build_network
from casewright.routing import ENGINES, flow_graph, route
from casewright.terrain import read_dem

CAMP_BRANCH = (Path(__file__).resolve().parents[2] / "tests" / "fixtures"
               / "camp_branch")
MARGIN = 20             # of the unclipped Camp Branch DEM
MOVES = [(r, c) for r in (-1, 0, 1) for c in (-1, 0, 1)] + [
    (-2, 0), (2, 0), (0, -2), (0, 2)]


def chiwawa(folder):
    grid = RegularGrid(CRS.from_epsg(32610), 651368.575710976,
                       5338622.09046602, 90.0, 90.0, 425, 300)
    dem = np.fromfile(folder / "dem.bin", "<f4").reshape(grid.shape)
    mask = np.fromfile(folder / "mask.bin", "u1").reshape(grid.shape) > 0
    return dem, grid, mask, 405000.0


def camp_branch():
    dem, grid, _ = read_dem(CAMP_BRANCH / "dem.tif", CRS.from_epsg(32617),
                            28.15774)
    polygon = gpd.read_file(CAMP_BRANCH / "basin.geojson").geometry
    return dem, grid, polygon_cells(polygon, grid), 47571.5


def moved(mask, rows, cols):
    out = np.zeros_like(mask)
    r, c = np.nonzero(mask)
    r, c = r + rows, c + cols
    keep = (r >= 0) & (r < mask.shape[0]) & (c >= 0) & (c < mask.shape[1])
    out[r[keep], c[keep]] = True
    return out


def overlap(a, b):
    return (a & b).sum() / (a | b).sum()


def outlet_lines(name, dem, grid, mask, threshold, margin):
    block = np.ones((3, 3))
    polygons = {f"moved {r:+d} {c:+d}": moved(mask, r, c) for r, c in MOVES}
    polygons["one cell larger"] = binary_dilation(mask, block)
    polygons["one cell smaller"] = binary_erosion(mask, block)
    for engine in ENGINES:
        flow = route(dem, grid, threshold, engine)
        for label, polygon in polygons.items():
            line = dict(basin=name, engine=flow.engine, polygon=label)
            try:
                basin = derive_basin(flow, polygon, grid)
            except BasinError:
                yield dict(line, result="stopped")
                continue
            network = build_network(flow, basin.mask, dem, grid, ("dem",))
            broken = outlet_problems(network.outlets, flow.filled,
                                     basin.mask, basin.area)
            broken += distance_problems(basin.outlet, polygon, flow.filled)
            row, col = basin.outlet
            yield dict(
                line, result="outlet rule broken" if broken else "ok",
                outlet_row=row - margin, outlet_col=col - margin,
                outlets=len(network.outlets), reaches=len(network.reaches),
                km2=f"{basin.area / 1e6:.2f}",
                cells_from_lowest_place=outlet_distance(
                    basin.outlet, polygon, flow.filled)[0],
                overlap_with_polygon=f"{basin.overlap:.3f}",
                overlap_with_true_mask=f"{overlap(basin.mask, mask):.4f}")


def basin_of(graph, cell, shape):
    index = np.array([cell[0] * shape[1] + cell[1]])
    return graph.basins(idxs=index, ids=np.array([1], dtype="uint32")) == 1


def neighbour_lines(dem, grid, threshold, smallest=2e6):
    """Every reach of 2 km2 and more just above a confluence, with each
    foreign cell of 2 km2 and more that touches its mouth."""
    cell_area = grid.dx * grid.dy
    for engine in ENGINES:
        flow = route(dem, grid, threshold, engine)
        graph = flow_graph(flow.direction)
        area = flow.drainage_area
        network = build_network(flow, np.ones(grid.shape, bool), dem, grid,
                                ("dem",))
        cells = network.channel_cells
        tails = cells.groupby("reach_id").last()
        for item in network.reaches.itertuples():
            mouth = tuple(int(v) for v in tails.loc[item.reach_id,
                                                    ["row", "col"]])
            if item.downstream_id == 0 or area[mouth] < smallest:
                continue
            true = basin_of(graph, mouth, grid.shape)
            for r, c in MOVES[:9]:
                other = mouth[0] + r, mouth[1] + c
                if (not all(0 <= v < n for v, n in zip(other, grid.shape))
                        or true[other] or area[other] < smallest):
                    continue
                polygon = true.copy()
                polygon[other] = True
                inside = np.where(polygon, area, 0)
                largest = np.unravel_index(inside.argmax(), grid.shape)
                difference = area[largest] / (polygon.sum() * cell_area) - 1
                line = dict(engine=flow.engine, mouth_row=mouth[0],
                            mouth_col=mouth[1], other_row=other[0],
                            other_col=other[1],
                            km2=f"{area[mouth] / 1e6:.2f}",
                            other_km2=f"{area[other] / 1e6:.2f}")
                right = overlap(basin_of(graph, largest, grid.shape),
                                true) > 0.9
                line["largest_area"] = "right" if right else "wrong"
                line["with_5pct_limit"] = (
                    "stopped" if abs(difference) > 0.05 else
                    "right" if right else "wrong")
                try:
                    found = derive_basin(flow, polygon, grid)
                    line["best_overlap"] = ("right" if overlap(
                        found.mask, true) > 0.9 else "wrong")
                except BasinError:
                    line["best_overlap"] = "stopped"
                yield line


def write(folder, name, lines):
    keys = max(lines, key=len).keys()
    with open(folder / name, "w", newline="") as f:
        writer = csv.DictWriter(f, keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(lines)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("chiwawa", type=Path)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    dem, grid, mask, threshold = chiwawa(args.chiwawa)
    lines = [*outlet_lines("Chiwawa", dem, grid, mask, threshold, 0),
             *outlet_lines("Camp Branch", *camp_branch(), MARGIN)]
    for line in lines:
        print(", ".join(f"{k} {v}" for k, v in line.items()))
    neighbours = list(neighbour_lines(dem, grid, threshold))
    for engine in sorted({n["engine"] for n in neighbours}):
        part = [n for n in neighbours if n["engine"] == engine]
        mouths = {(n["mouth_row"], n["mouth_col"]) for n in part}
        print(f"neighbours, {engine}: {len(part)} polygons at {len(mouths)} "
              "reaches")
        for rule in ("largest_area", "with_5pct_limit", "best_overlap"):
            counts = {k: sum(n[rule] == k for n in part)
                      for k in ("right", "stopped", "wrong")}
            print(f"neighbours, {engine}, {rule}: {counts}")
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        write(args.write, "outlets.csv", lines)
        write(args.write, "neighbours.csv", neighbours)

    expected = {("Chiwawa", "moved +0 +0"): (418, 262),
                ("Chiwawa", "moved -1 +0"): (418, 262),
                ("Camp Branch", "moved +0 +0"): (68, 68)}
    failed = [n for n in lines if (n["basin"], n["polygon"]) in expected and (
        n["result"] != "ok" or n["outlets"] != 1
        or (n["outlet_row"], n["outlet_col"])
        != expected[n["basin"], n["polygon"]])]
    failed += [n for n in lines if n["result"] == "outlet rule broken"]
    failed += [n for n in neighbours if n["best_overlap"] == "wrong"]
    for line in failed:
        print("NOT ACCEPTED:", line)
    raise SystemExit(bool(failed))


if __name__ == "__main__":
    main()
