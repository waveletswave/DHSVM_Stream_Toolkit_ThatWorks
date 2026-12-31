"""The constant drop test of the check report: beside TauDEM, and in 62 basins
(T27).

    python scripts/acceptance/t27_constant_drop.py WORK [CONFIG ...]
        [--taudem BIN] [--cells] [--write FOLDER]

The report says whether the area at which channels begin passes the constant
drop test, and which one the test suggests (src/casewright/constant_drop.py).
This script takes these cases:

- `camp_branch`, of tests/fixtures, with the cells and the area of the present
  case, with both routing engines, so it needs GRASS;
- 62 basins of 25 to 60 km2, with cells of 30 m and with pyflwdir: the largest
  ones, four at most, in each of 17 squares of 0.3 degrees, around the 16
  places of t24_landscapes.py and around Camp Branch. The edge of the square
  cuts none of them. The DEMs come from 3DEP, 5 MB for each square, and stay in
  WORK;
- each CONFIG, a configuration file of casewright. For the record these are
  the one of Cane Creek, which section 7 of docs/quick_start.md had at 7d90b28,
  with the DEM of 1 arc-second that it fetched there, and the two of Chiwawa,
  which t19_report.py leaves in its folder.

With --taudem, the folder of the programs of TauDEM 5.3.8, it runs `aread8`
and `dropanalysis` on the directions and the elevation of each case. At 60
areas from 5 to 500 cells the package has to find

1. the same number of streams in both groups,
2. the same mean drops within 0.01 m, and
3. the same t within 0.001.

TauDEM leaves out the areas at which a group has fewer than two streams. And
it does not raise the order of a stream where four meet in one cell, two of
one order and two of the next higher one, if it looks at the two lower ones
first. It goes round a cell from the east over the north, so the script knows
these areas (`lower_pair_first`), and only there may the streams be others.
What TauDEM writes for camp_branch with pyflwdir, for 60 areas from 5 to 300
cells, has to be the table of tests/fixtures/taudem.

The tables:

- taudem.csv: how many areas were compared, and the largest differences;
- areas.csv: the test at every area that the report tries, and t on the
  elevation of the source, with nothing filled (`t_source`);
- basins.csv: the test at the area of the case, the least area that is
  suggested (the smallest one that was tried, if that passes already), how
  many areas are on the wrong side of it, the largest area that was tried, and
  t at four areas;
- small_basins.csv: the same for the basins of 2 to 4 and of 8 to 16 km2 that
  lie inside one of the 62;
- grass.csv: with GRASS, the test of the channels that it draws at every area,
  beside that of the channels where so much drains along its flow directions;
- old_script.csv: what standalone_CA/diagnostics/drop_analysis.py finds on its
  Camp Branch, and what is left as its faults are taken away one by one;
- cells.csv, with --cells: the least area for the basins of six squares with
  cells of 10, 30 and 90 m. For this it takes the DEMs of 1/3 arc-second too,
  42 MB for each square.

Exit status 1 if a number is not that of TauDEM. About 2 minutes on 4 cores,
and 2 more with --cells.
"""

import argparse
import csv
import importlib.util
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import partial
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyflwdir
import rasterio
import yaml
from rasterio.crs import CRS
from rasterio.features import shapes
from rasterio.merge import merge
from scipy.ndimage import binary_dilation
from scipy.stats import ttest_ind
from shapely.geometry import Point

from casewright import constant_drop
from casewright.config import load_config, template_text
from casewright.constant_drop import LIMIT, Drops, divide, drop_test, of_areas
from casewright.routing import flow_graph, route
from casewright.standard_case import ESRI_STEPS
from casewright.terrain import read_dem, terrain_case

sys.path.insert(0, str(Path(__file__).parent))
import t24_landscapes as t24  # noqa: E402

REPO = Path(__file__).parents[2]
CAMP = REPO / "tests" / "fixtures" / "camp_branch"
TABLE = REPO / "tests" / "fixtures" / "taudem" / "camp_branch.txt"
OLD = REPO / "standalone_CA"
HOME = "camp_branch_nc"             # the square around Camp Branch
t24.OTHERS[HOME] = -83.55, 35.18
TILES = ("https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/{1}/TIFF/"
         "current/{0}/USGS_{1}_{0}.tif")
PRODUCT = {30: "1", 10: "13"}       # of 3DEP, for the size of a cell in m
HALF = 0.15                         # degrees, half the side of a square
KM2 = 1e6
DEFAULT = 0.05                      # km2, that of routing.channel_area_m2
AREAS = DEFAULT, 0.1, 0.2, 0.3      # km2
SMALL = (2, 4), (8, 16)             # km2
CELLS = 10, 30, 90                  # m, in these squares:
IN = HOME, "delta_la", "mining_wv", "piedmont_ga", "sierra_ca", "vail_co"
CLEAR = 3                           # of |t|: the whole basin fails clearly
CODES = {1: 1, 128: 2, 64: 3, 32: 4, 16: 5, 8: 6, 4: 7, 2: 8}   # ESRI: TauDEM
#                             from the east over the north, as TauDEM goes
TRIED = 5, 500, 60, 0       # cells, how many, 0 for steps of a power
KEPT = 5, 300, 60, 1        # and 1 for even ones: the table of the tests
MOST = 0.01, 0.001          # m of the means, and of t


# -------------------------------- cases --------------------------------
def camp_branch(work):
    """The configurations of the fixture, one with each engine."""
    data = yaml.safe_load(template_text())
    data["case"]["name"] = "camp_branch"
    data["basin"]["polygon"] = str(CAMP / "basin.geojson")
    data["dem"] = {"path": str(CAMP / "dem.tif")}
    data["grid"].update(crs="EPSG:32617", resolution=28.158)
    for engine in ("pyflwdir", "grass"):
        data["routing"].update(engine=engine, channel_area_m2=47571.5)
        path = work / f"camp_branch_{engine}.yaml"
        path.write_text(yaml.safe_dump(data, sort_keys=False))
        yield path


def fetch(work, region, cell):
    """The DEM of a square, from the tiles that hold its corners."""
    path = work / region / f"dem_{cell}m.tif"
    if path.exists():
        return path
    lon, lat = {**t24.HILLS, **t24.OTHERS}[region]
    box = lon - HALF, lat - HALF, lon + HALF, lat + HALF
    tiles = {f"n{math.ceil(y):02d}w{math.ceil(-x):03d}"
             for x in box[::2] for y in box[1::2]}
    files = [rasterio.open(TILES.format(tile, PRODUCT[cell]))
             for tile in sorted(tiles)]
    values, transform = merge(files, bounds=box)
    path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(path, "w", driver="GTiff", dtype="float32", count=1,
                       height=values.shape[1], width=values.shape[2],
                       crs=files[0].crs, transform=transform,
                       nodata=files[0].nodata) as out:
        out.write(values)
    return path


def draw_basins(dem, crs):
    """The boundaries of the largest basins that the edge of the DEM does not
    cut. A cell at the edge drains out of the DEM, so a basin that is cut ends
    one cell before the edge."""
    height, grid, _ = read_dem(dem, crs, 30.0)
    flow = route(height, grid, t24.CHANNEL, "pyflwdir")
    graph = flow_graph(flow.direction)
    area = np.nan_to_num(flow.drainage_area)
    there = np.isfinite(height)
    taken = binary_dilation(np.pad(there[1:-1, 1:-1], 1) == 0,
                            np.ones((3, 3), dtype=bool))
    area[graph.accuflux(np.where(there, taken, 0.0)) > 0] = 0
    found = []
    for outlet in np.argsort(-np.where(area < t24.LARGE, area, 0), axis=None):
        if len(found) == t24.BASINS or area.flat[outlet] < t24.SMALL:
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


def landscape(work, region):
    """The configurations of the largest basins that lie whole in a square."""
    lon, _ = {**t24.HILLS, **t24.OTHERS}[region]
    crs = CRS.from_epsg(32600 + math.ceil((lon + 180) / 6))
    dem, paths = fetch(work, region, 30), []
    for number, basin in enumerate(draw_basins(dem, crs), 1):
        path = work / region / f"{number}_t27.yaml"
        outline = path.with_suffix(".geojson")
        outline.write_text(json.dumps({
            "type": "FeatureCollection", "crs": {"type": "name", "properties":
                                                 {"name": crs.to_string()}},
            "features": [{"type": "Feature", "properties": {},
                          "geometry": part} for part in basin]}))
        data = yaml.safe_load(template_text())
        data["case"]["name"] = f"{region}_{number}"
        data["basin"]["polygon"] = outline.name
        data["dem"] = {"path": dem.name}
        data["grid"].update(crs=crs.to_string(), resolution=30)
        data["routing"].update(channel_area_m2=round(DEFAULT * KM2),
                               engine="pyflwdir")
        path.write_text(yaml.safe_dump(data, sort_keys=False))
        paths.append(path)
    return paths


def grids(case):
    """What constant_drop takes: where each cell drains to, how much drains
    through it, and how high it is, filled and as the source has it."""
    fields = case.fields
    inside = fields["basin_mask"].values == 1
    source = fields["elevation"].values.astype(float).ravel()
    return (constant_drop.downstream(fields["flow_direction"].values, inside),
            np.where(inside, fields["drainage_area"].values, 0.0).ravel(),
            fields["elevation_routing"].values.astype(float).ravel()
            if "elevation_routing" in fields else source, source)


# -------------------------------- TauDEM -------------------------------
def written(case, folder):
    """The directions, the elevation and the outlet of a case for TauDEM."""
    folder.mkdir(parents=True, exist_ok=True)
    grid, inside = case.grid, case.fields["basin_mask"].values == 1
    _, drains, height, _ = grids(case)
    codes = np.full(grid.shape, -1)
    for code, other in CODES.items():
        codes[inside & (case.fields["flow_direction"].values == code)] = other
    height = np.where(inside, height.reshape(grid.shape), -9999)
    for name, values, kind, nodata in (("p", codes, "int16", -1),
                                       ("fel", height, "float32", -9999)):
        with rasterio.open(folder / f"{name}.tif", "w", driver="GTiff",
                           dtype=kind, count=1, height=grid.shape[0],
                           width=grid.shape[1], crs=grid.crs,
                           transform=grid.transform, nodata=nodata) as file:
            file.write(values.astype(kind), 1)
    x, y = grid.centres(*np.unravel_index(np.argmax(drains), grid.shape))
    gpd.GeoDataFrame({"id": [1]}, geometry=[Point(float(x), float(y))],
                     crs=grid.crs).to_file(folder / "outlet.shp")


def asked(folder, programs, tried):
    """The table that dropanalysis writes there for these areas."""
    share = programs.parent / "share"
    known = dict(os.environ, PATH=f"{programs}:{os.environ['PATH']}")
    if (share / "gdal").exists():       # its own, beside its programs
        known.update(GDAL_DATA=str(share / "gdal"),
                     PROJ_LIB=str(share / "proj"))
    for command in (
            "aread8 -p p.tif -ad8 ad8.tif -o outlet.shp -nc",
            "dropanalysis -ad8 ad8.tif -p p.tif -fel fel.tif -ssa ad8.tif -o "
            "outlet.shp -drp drops.txt -par " + " ".join(map(str, tried))):
        done = subprocess.run(command.split(), cwd=folder, env=known,
                              capture_output=True, text=True)
        if done.returncode:
            sys.exit(f"{command}: {done.stdout[-500:]}{done.stderr[-500:]}")
    return (folder / "drops.txt").read_text()


def beside(case, text):
    """How far the package is from a table of TauDEM."""
    to, drains, height, _ = grids(case)
    cells = np.rint(drains / (case.grid.dx * case.grid.dy))
    rows = [list(map(float, row))
            for row in list(csv.reader(text.splitlines()))[1:-1]]
    other = pairs = strange = 0
    far = [0.0, 0.0]
    for area, _, ones, others, mean, mean_of_others, *_, t in rows:
        channels = cells >= area
        test = drop_test(to, cells, height, channels, area)
        known = lower_pair_first(to, cells, channels, case.grid.shape[1])
        pairs += known
        if test.streams != (ones, others):
            other += 1
            strange += not known
            continue
        far = [max(far[0], abs(test.means[0] - mean),
                   abs(test.means[1] - mean_of_others)),
               max(far[1], abs(test.t - t))]
    return {"areas": len(rows), "other_streams": other,
            "lower_pair_first": pairs, "strange": strange,
            "most_m": float(f"{far[0]:.2g}"),
            "most_of_t": float(f"{far[1]:.2g}")}


def lower_pair_first(to, cells, channels, wide):
    """Whether there is a cell in which two streams of one order meet two of
    the next higher one, and TauDEM comes upon the two lower ones first."""
    meet = np.bincount(to[channels & (to >= 0)], minlength=to.size) > 3
    if not (meet & channels).any():
        return False
    order, above = {}, {}       # by cell: its order, and those that run in
    around = [down * wide + right for down, right in map(
        ESRI_STEPS.get, CODES)]
    here = np.flatnonzero(channels)
    for cell in here[np.argsort(cells[here], kind="stable")].tolist():
        orders = above.get(cell, [])
        most = max(orders, default=1)
        order[cell] = most + (orders.count(most) > 1)
        above.setdefault(to[cell], []).append(order[cell])
        if orders.count(most) > 1 and orders.count(most - 1) > 1:
            comes = [order[cell + step] for step in around
                     if cell + step in order and to[cell + step] == cell]
            if comes[:comes.index(most)].count(most - 1) > 1:
                return True
    return False


# ------------------------------ the tables -----------------------------
def numbers(test):
    """The columns of a test."""
    (ones, others), (first, higher) = test.streams, test.means
    return {"streams_1": ones, "streams_higher": others,
            "mean_1_m": first, "mean_higher_m": higher, "t": test.t}


def suggested(tests):
    """The columns of what the tests at every area suggest."""
    drops = Drops(None, tests, divide([test.passes for test in tests]))
    t = {test.area: test.t for test in tests}
    return {"least_km2": tests[drops.begins].area / KM2
            if drops.begins < len(tests) else None,
            "wrong_side": sum(map(len, drops.odd)),
            "last_km2": tests[-1].area / KM2 if tests else None,
            **{f"t_{area:g}": t.get(area * KM2) for area in AREAS}}


def basins_inside(to, drains, low, high):
    """The cells of each basin of ``low`` to ``high`` km2 that is not a part
    of another such one."""
    label, many = np.zeros(len(to) + 1, int), 0     # the last for no cell
    for cell in np.argsort(-drains)[:np.count_nonzero(drains)].tolist():
        down = to[cell]
        label[cell] = label[down]
        if not label[cell] and low <= drains[cell] / KM2 <= high:
            many += 1
            label[cell] = many
    for number in range(1, many + 1):
        yield np.flatnonzero(label[:-1] == number)


def small_ones(name, to, drains, height, cell):
    """Their rows, and the test at every area in each of them."""
    for low, high in SMALL:
        for cells in basins_inside(to, drains, low, high):
            place = np.full(len(to) + 1, -1)
            place[cells] = np.arange(len(cells))
            tests = tuple(of_areas(place[to[cells]], drains[cells],
                                   height[cells], cell))
            yield {"inside": name, "size": f"{low} to {high}",
                   "km2": round(drains[cells].max() / KM2, 2),
                   **suggested(tests)}, tests


def drawn(config, to, drains, height, cell):
    """What GRASS draws at each area, beside what the drainage area gives."""
    for test in of_areas(to, drains, height, cell):
        case, _ = terrain_case(replace(config, routing=replace(
            config.routing, channel_area=test.area)))
        own = constant_drop.of_case(case).own
        yield {"area_km2": test.area / KM2,
               **{f"drawn_{key}": value for key, value in numbers(
                   own).items()},
               **{f"by_area_{key}": value for key, value in numbers(
                   test).items()}}


def look(work, programs, path):
    """The rows of one case, as {table: rows}."""
    config = load_config(path)
    case, _ = terrain_case(config)
    to, drains, height, source = every = grids(case)
    cell = case.grid.dx * case.grid.dy
    drops = constant_drop.of_case(case)
    case_ = {"case": config.name, "engine": config.routing.engine}
    tables = {"areas": [
        {**case_, "area_km2": test.area / KM2, **numbers(test),
         "t_source": drop_test(to, drains, source, drains >= test.area,
                               test.area).t}
        for test in drops.others]}
    tables["basins"] = [{
        **case_, "km2": round(drains.max() / KM2, 2),
        "own_km2": drops.own.area / KM2, **numbers(drops.own),
        **suggested(drops.others)}]
    if not drops.known:
        tables["grass"] = [{**case_, **row} for row in drawn(
            config, to, drains, height, cell)]
    if path.parent.parent == work:                          # one of the 62
        found = list(small_ones(config.name, *every[:3], cell))
        tables["small_basins"] = [row for row, _ in found]
        tables["tests"] = [
            {"case": config.name, "area_km2": test.area / KM2,
             "higher": test.streams[1], "passes": test.passes}
            for _, tests in found for test in tests]
    if programs:
        folder = work / "taudem" / f"{config.name}_{config.routing.engine}"
        written(case, folder)
        tables["taudem"] = [{**case_, "cells": len(np.flatnonzero(drains)),
                             **beside(case, asked(folder, programs, TRIED))}]
    return tables


def with_cells(work, size, path):
    """What the test suggests for a basin with cells of another size."""
    data = yaml.safe_load(path.read_text())
    data["grid"]["resolution"] = size
    # on other cells the river leaves the polygon at another place
    data["routing"]["on_outlet_problem"] = "report"
    if size == CELLS[0]:
        data["dem"]["path"] = fetch(work, path.parent.name, size).name
    other = path.with_name(f"{path.stem}_{size}m.yaml")
    other.write_text(yaml.safe_dump(data, sort_keys=False))
    case, _ = terrain_case(load_config(other))
    drops = constant_drop.of_case(case)
    return {"case": data["case"]["name"], "cell_m": size,
            "km2": round(grids(case)[1].max() / KM2, 2),
            "first_km2": drops.others[0].area / KM2,
            **suggested(drops.others)}


# ----------------------------- the old script --------------------------
def old_script():
    """Its |t| for a row of areas, and what is left of it when one fault
    after the other is taken away."""
    spec = importlib.util.spec_from_file_location(
        "old", OLD / "diagnostics" / "drop_analysis.py")
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    dem, nodata, transform, cell = old.load_dem(
        OLD / "tests" / "fixtures" / "CA_28m" / "elev_clipped.tif")
    flow = old.build_flow(dem, nodata, transform)
    cells = np.asarray(flow.upstream_area(unit="cell"))
    drains = np.where(np.isfinite(dem) & (dem != nodata), cells, 0).ravel()
    to = np.where(flow.idxs_ds == np.arange(dem.size), -1, flow.idxs_ds)
    filled = pyflwdir.dem.fill_depressions(dem, nodata=nodata)[0]
    height, filled = dem.ravel(), np.asarray(filled, float).ravel()

    def row_of(name, rows, one_variance=False):
        ones, others = ([drop for order, drop in rows if (order == 1) is one]
                        for one in (True, False))
        t = ttest_ind(ones, others, equal_var=one_variance)[0] \
            if min(len(ones), len(others)) > 1 else math.nan
        return {f"{name}_streams": f"{len(ones)} and {len(others)}",
                f"{name}_t": round(abs(t), 2)}

    for area in (*range(10, 121, 10), 150, 200, 300, 600):
        mask = cells > area                         # so the script has it
        links = old.stream_drops(flow, dem, mask,
                                 old.strahler_order(flow, mask))
        drops = old.drops_from_coords(links, dem, transform)
        whole = constant_drop.streams(to, drains, mask.ravel())
        last = np.argmax(drains)
        yield {
            "cells": area, "area_km2": round(area * cell / KM2, 4),
            **row_of("script", drops),
            **row_of("with_length", [
                drop for drop, (_, first, end) in zip(drops, links)
                if first != end]),
            **row_of("whole", [
                (order, height[first] - height[end if end >= 0 else last])
                for order, first, end in whole]),
            **row_of("ended", [(order, height[first] - height[end])
                               for order, first, end in whole if end >= 0]),
            **row_of("one_variance", [
                (order, height[first] - height[end])
                for order, first, end in whole if end >= 0], True),
            **row_of("filled", [
                (order, filled[first] - filled[end])
                for order, first, end in whole if end >= 0], True)}


# ------------------------------- all of it -----------------------------
def spread(values, digits=2):
    return " / ".join(f"{value:.{digits}f}"
                      for value in values.quantile([0.1, 0.5, 0.9]))


def told(tables):
    """What the record says of the 62 basins; spreads are 10 / 50 / 90%."""
    many = tables["basins"]
    many = many[many.case.isin(tables["small_basins"].inside)]
    home = many.case.str.startswith(HOME)
    for name, some in (("in 16 landscapes", many[~home]),
                       ("around Camp Branch", many[home])):
        wrong = some.wrong_side.value_counts().sort_index()
        print(f"{len(some)} basins {name}: {some.km2.min()} to "
              f"{some.km2.max()} km2; least area "
              f"{spread(some.least_km2)} km2, none in "
              f"{some.least_km2.isna().sum()}; areas on the wrong side: "
              + ", ".join(f"{n} in {k}" for n, k in wrong.items()))
        print("   passes with " + ", ".join(
            f"{area:g} km2 in {(some[f't_{area:g}'].abs() < LIMIT).sum()}"
            for area in AREAS))
        good = tables["areas"][tables["areas"].t.abs() < LIMIT]
        alone = some.case.map(good.groupby("case").area_km2.min())
        print(f"   an area below the least one passes in "
              f"{(alone < some.least_km2.fillna(math.inf)).sum()}")
    own = f"t_{DEFAULT:g}"
    clear = many[many[own].abs() >= CLEAR].case
    print(f"|t| is {CLEAR} or more at {DEFAULT} km2 in {len(clear)} of "
          f"{len(many)}. Inside these:")
    small = tables["small_basins"]
    for size, some in small[small.inside.isin(clear)].groupby(
            "size", sort=False):
        known = some[own].dropna()
        print(f"   {size} km2: {len(some)} basins, {len(known)} with enough "
              f"streams at {DEFAULT} km2, {(known.abs() < LIMIT).sum()} of "
              "them pass")
    whole = small.inside.map(many.set_index("case").least_km2)
    for size, share in (small.least_km2 / whole).groupby(small["size"]):
        print(f"   least area of one of {size} km2 / that around it: "
              f"{spread(share.dropna())}")
    areas = tables["areas"]
    areas = areas[areas.case.isin(many.case)]
    tests = tables["tests"].merge(areas[["case", "area_km2", "t"]])
    tests = tests[tests.t.abs() >= CLEAR]
    print(f"   passes at an area where |t| of the whole is {CLEAR} or more, "
          "by the streams of higher orders:")
    for low, high in ((5, 9), (10, 19), (20, 29), (30, 49), (50, 99),
                      (100, 999)):
        some = tests[tests.higher.between(low, high)]
        print(f"      {low} to {high}: {some.passes.mean():.0%} of "
              f"{len(some)}")
    fails = areas[areas.t.abs() >= LIMIT]
    print("where a whole basin fails, higher orders drop more by "
          f"{spread(100 * (fails.mean_higher_m / fails.mean_1_m - 1), 0)}%")
    other = (areas.t.abs() < LIMIT) != (areas.t_source.abs() < LIMIT)
    apart = (areas.t - areas.t_source).abs()
    print(f"with nothing filled: another verdict in {other.sum()} of "
          f"{len(areas)} tests, t apart by {apart.median():.3f} in the "
          f"median and {apart.max():.1f} at most")
    if "cells" in tables:
        least = tables["cells"].pivot(index="case", columns="cell_m",
                                      values="least_km2")
        print(f"cells: {len(least)} basins; least area, with cells of " +
              "; ".join(f"{size} m: {spread(least[size])} km2, none in "
                        f"{least[size].isna().sum()}" for size in CELLS))
        known = least.dropna()
        far = known.max(axis=1) / known.min(axis=1)
        print(f"   it is there with each size in {len(known)}: the largest / "
              f"the smallest is up to {far.quantile(0.5):.2g} in half of "
              f"them, up to 2 in {(far < 2.01).sum()}, {far.max():.2g} at "
              "most")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("work", type=Path)
    parser.add_argument("configs", type=Path, nargs="*", metavar="CONFIG")
    parser.add_argument("--taudem", type=Path)
    parser.add_argument("--cells", action="store_true")
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    programs = args.taudem and args.taudem.resolve()
    ours = list(camp_branch(work))
    with ProcessPoolExecutor(4) as pool:
        paths = [path for some in pool.map(
            partial(landscape, work), sorted({**t24.HILLS, **t24.OTHERS}))
            for path in some]
        found = list(pool.map(partial(look, work, programs), [
            *ours, *(path.resolve() for path in args.configs), *paths]))
        some = [path for path in paths if path.parent.name in IN]
        if args.cells:
            list(pool.map(partial(fetch, work, cell=CELLS[0]), IN))
            cells = pd.DataFrame(pool.map(
                partial(with_cells, work), CELLS * len(some),
                [path for path in some for _ in CELLS]))
    tables = {"old_script": pd.DataFrame(old_script())}
    for name in ("taudem", "areas", "basins", "small_basins", "grass",
                 "tests"):
        tables[name] = pd.DataFrame(
            [row for one in found for row in one.get(name, ())])
    for name in ("old_script", "grass"):
        print(f"{name}:\n{tables[name].to_string(index=False)}")
    if args.cells:
        tables["cells"] = cells
        print(f"cells:\n{cells.to_string(index=False)}")
    first = tables["basins"].head(len(ours) + len(args.configs))
    print(f"basins:\n{first.to_string(index=False)}")
    told(tables)
    good = True
    if programs:
        table = tables["taudem"]
        print(f"TauDEM: {len(table)} cases, {table.areas.sum()} areas, "
              f"{table.other_streams.sum()} with other streams, and "
              f"{table.lower_pair_first.sum()} where it comes upon the lower "
              f"pair first, {table.strange.sum()} of those not among these; "
              f"else the means are apart by at most {table.most_m.max():g} m "
              f"and t by at most {table.most_of_t.max():g}")
        same = asked(work / "taudem" / "camp_branch_pyflwdir", programs,
                     KEPT) == TABLE.read_text()
        print(f"the table of the tests comes out again: {same}")
        good = same and not table.strange.any() and (
            table.most_m <= MOST[0]).all() and (
            table.most_of_t <= MOST[1]).all()
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        for name, table in tables.items():
            if name != "tests" and len(table):
                table.to_csv(args.write / f"{name}.csv", index=False,
                             float_format="%.6g", lineterminator="\n")
    print("ok" if good else "FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
