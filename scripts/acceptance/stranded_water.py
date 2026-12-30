"""What `casewright build` says about water that reaches no channel in DHSVM
(issue #58).

    python scripts/acceptance/stranded_water.py CHIWAWA [--write FOLDER]

CHIWAWA is the folder TestCase/Chiwawa/input of pnnl/DHSVM-PNNL at e6f333d,
which is not distributed here; wader's cases/chiwawa/fetch.py gets it. GRASS
must be installed. Takes about 15 seconds.

The command is run as a user runs it, for DHSVM, on two basins with both
routing engines:

    chiwawa       PNNL's DEM (dem.bin) as a GeoTIFF, the outline of PNNL's
                  mask as the basin polygon, channels from 405,000 m2
    camp_branch   the test fixture, channels from 47,571.5 m2, as in
                  t09_camp_branch_flows.py

Each case is built with the limits LIMITS of routing.max_stranded_share in
turn, from the default, 0, to 0.02, until the build goes on. Where a build
stopped, the share that its message names is tried too, and one that is
0.0001 less. In the files of a written case the cells are counted again by
the second version of DHSVM's rule, the one of tests/test_dhsvm_directions.py
that works out one cell at a time.

The basin is the one the build derives from the polygon, and the channels
are those inside it. The flow runs of t11_chiwawa_flows.py keep PNNL's mask
instead, so their counts (standing_water.csv) differ by a few cells.

build_check.csv      one line for each build: the limit, its exit status,
                     whether a case was written, and what it said: the cells
                     without a way to a channel, their share of the basin and
                     the places where their water would stay. For a written
                     case also what its manifest has of them
places.csv           every place in the manifests, with the same place in the
                     count by the second version of the rule
build_messages.txt   the lines each build gave about it, as they are

Exit status 1 if an acceptance criterion is not met: a build goes on if and
only if the share that it says is not above the limit; one that stops writes
nothing and names the key and a share that is enough, and 0.0001 less is not
enough; the written case has the limit, and the cells, the share and the
places of the count by the second version; Camp Branch has no such cell, and
its manifest says so; on Chiwawa the limit 0.005 is enough for the network of
pyflwdir and not for that of GRASS, and 0.02 is enough for both.
"""

import argparse
import contextlib
import csv
import io
import itertools
import json
import re
import sys
import tempfile
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
import yaml
from pyogrio import set_gdal_config_options
from rasterio.features import shapes
from shapely.geometry import shape
from shapely.ops import unary_union

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "tests")]

from t08_outlets import CAMP_BRANCH, chiwawa  # noqa: E402
from test_dhsvm_directions import places_as_in_the_source  # noqa: E402

from casewright.basin import polygon_cells  # noqa: E402
from casewright.cli import main as casewright  # noqa: E402
from casewright.routing import ENGINES  # noqa: E402
from casewright.standard_case import read_case  # noqa: E402

SAID = re.compile(r"from (\d+) of the (\d+) basin cells \((.+?)\) .* in "
                  r"(\d+) places?")
NONE = ("dhsvm: its own flow directions lead from every basin cell to a "
        "channel cell")
KEY = "routing.max_stranded_share"
ENOUGH = re.compile(rf"raise {KEY} from (\S+) to (\S+) or more to go on")
LIMITS = ("default", 0.005, 0.02)
STEP = 0.0001           # of the share that a message names
# what is enough on each basin
FIRST = {("chiwawa", "pyflwdir"): 0.005, ("chiwawa", "grass"): 0.02,
         ("camp_branch", "pyflwdir"): "default",
         ("camp_branch", "grass"): "default"}
# the build makes no forcing yet, so any period will do
PERIOD = {"start": "2016-01-01", "end": "2018-12-31", "timestep_minutes": 60}


def outline(mask, grid, path):
    """Write the outline of a mask as one polygon; return the path. The file
    says when it was written, and that is always the same day here, so that
    its checksum is the same each time."""
    found = unary_union([shape(part) for part, _ in shapes(
        mask.astype("uint8"), mask=mask, transform=grid.transform)])
    if not (polygon_cells([found], grid) == mask).all():
        raise SystemExit("the outline does not give the mask back")
    set_gdal_config_options({"OGR_CURRENT_DATE": "2026-12-29T00:00:00.000Z"})
    try:
        gpd.GeoDataFrame(geometry=[found], crs=grid.crs).to_file(
            path, driver="GPKG")
    finally:
        set_gdal_config_options({"OGR_CURRENT_DATE": None})
    return str(path)


def chiwawa_files(source, folder):
    """PNNL's DEM as a GeoTIFF and the outline of its mask as a polygon."""
    dem, grid, mask, threshold = chiwawa(source)
    with rasterio.open(folder / "dem.tif", "w", driver="GTiff",
                       dtype="float32", count=1, crs=grid.crs,
                       transform=grid.transform, height=grid.rows,
                       width=grid.cols) as dst:
        dst.write(dem, 1)
    return {
        "basin": {"polygon": outline(mask, grid, folder / "basin.gpkg")},
        "grid": {"crs": grid.crs.to_string(), "resolution": grid.dx},
        "dem": {"path": str(folder / "dem.tif"),
                "source": "pnnl/DHSVM-PNNL, TestCase/Chiwawa/input/dem.bin",
                "version": "e6f333d"},
        "routing": {"channel_area_m2": threshold},
        "channels": {"hydraulic_geometry": "pacific_mountain_system"}}


def camp_branch_files():
    """As configuration() of t09_camp_branch_flows.py."""
    return {
        "basin": {"polygon": str(CAMP_BRANCH / "basin.geojson")},
        "grid": {"crs": "EPSG:32617", "resolution": 28.15774009521518},
        "dem": {"path": str(CAMP_BRANCH / "dem.tif"), "source": "3DEP",
                "version": "2022-07-25", "licence": "public domain"},
        "routing": {"channel_area_m2": 47571.5},
        "channels": {"hydraulic_geometry": "appalachian_highlands"}}


def build(folder, name, parts, engine, limit):
    """Run `casewright build`; return its exit status, what it printed and
    the folder of the case."""
    out = folder / f"{name}_{engine}_{limit}"
    routing = {**parts["routing"], "engine": engine}
    if limit != "default":
        routing["max_stranded_share"] = limit
    path = folder / f"{out.name}.yaml"
    path.write_text(yaml.safe_dump({
        "schema_version": 1, **parts, "routing": routing,
        "case": {"name": name, "output_dir": str(out)},
        "period": PERIOD, "models": ["dhsvm"]}))
    said, problem = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(said), contextlib.redirect_stderr(
            problem):
        status = casewright(["build", str(path)])
    return status, said.getvalue(), problem.getvalue(), out / "standard_case"


def about_it(notes):
    """The lines among a build's notes that are about this check."""
    lines = notes.splitlines()
    for first, line in enumerate(lines):
        if line.startswith(("stranded water, within", "dhsvm:")):
            return [line, *itertools.takewhile(
                lambda text: text.startswith("  "), lines[first + 1:])]
    return []


def in_the_case(folder):
    """What the manifest of a written case has about it, and the places as
    the second version of the rule finds them in the files of the case. A
    place is the same in both where the cell that the manifest names is in
    the loop."""
    manifest = json.loads((folder / "manifest.json").read_text())
    found = manifest["checks"]["dhsvm.stranded_water"]["found"]
    case = read_case(folder)
    mask = case.fields["basin_mask"].values == 1
    cells = case.network.channel_cells
    channels = np.zeros(mask.shape, bool)
    channels[cells.row, cells.col] = True
    behind = places_as_in_the_source(
        case.fields["elevation"].values, mask, channels, case.grid.dx)
    where = {}
    for loop, count in behind.items():
        for row, col in zip(*np.unravel_index(sorted(loop), mask.shape)):
            x, y = case.grid.centres(row, col)
            where[f"{x:.1f} {y:.1f}"] = loop, count
    places = []
    for number, place in enumerate(found["places"], start=1):
        loop, count = where.get(f"{place['x']:.1f} {place['y']:.1f}",
                                ((), 0))
        places.append({"place": number, **place, "counted_cells": count,
                       "counted_cells_in_the_loop": len(loop)})
    agrees = (
        found["basin_cells"] == mask.sum()
        and found["stranded_cells"] == sum(behind.values())
        and found["stranded_share"] == sum(behind.values()) / mask.sum()
        and len(places) == len(behind)
        and all(p["cells"] == p["counted_cells"]
                and p["cells_in_the_loop"] == p["counted_cells_in_the_loop"]
                for p in places))
    return {"basin_cells": found["basin_cells"],
            "limit_in_case": manifest["parameters"][KEY]["value"],
            "channel_cells": len(cells),
            "recorded_cells": found["stranded_cells"],
            "recorded_share": round(found["stranded_share"], 6),
            "recorded_places": len(places),
            "cells_in_loops": sum(p["cells_in_the_loop"] for p in places),
            "as_counted": "yes" if agrees else "no"}, places


def check(name, parts, engine, folder):
    """Build one case with rising limits until it is written, then with the
    least share that is enough and with less; return the lines of both
    tables, the messages and what is wrong."""
    lines, places, messages, wrong = [], [], [], []
    limits, least = list(LIMITS), None
    while limits:
        limit = limits.pop(0)
        status, notes, problem, case = build(folder, name, parts, engine,
                                             limit)
        about = problem.splitlines() if status else about_it(notes)
        label = f"{name}, {engine}, {KEY}: {limit}"
        messages += [f"== {label}; exit status {status}", *about, ""]
        found = SAID.search("\n".join(about))
        cells, total = map(int, found.group(1, 2)) if found else (0, None)
        lines.append({
            "basin": name, "engine": engine, "max_stranded_share": limit,
            "exit_status": status,
            "case_written": "yes" if case.exists() else "no",
            "basin_cells": total, "said_cells": cells,
            "said_share": found[3] if found else "0%",
            "said_places": int(found[4]) if found else 0})
        allowed = 0 if limit == "default" else limit
        if bool(status) != bool(cells and cells / total > allowed):
            wrong.append(f"{label}: exit status {status} with {cells} cells")
        if status:
            named = ENOUGH.search(problem)
            if not named or float(named[1]) != allowed:
                raise SystemExit(f"{label}: the build stopped for another "
                                 f"reason:\n{problem}")
            if case.exists():
                wrong.append(f"{label}: stopped and wrote a case")
            least = float(named[2])
            continue
        if not found and about != [NONE]:
            wrong.append(f"{label}: says nothing about the check")
        kept, listed = in_the_case(case)
        lines[-1].update(kept)
        if kept["as_counted"] == "no" or kept["recorded_cells"] != cells:
            wrong.append(f"{label}: the manifest has other cells or places "
                         "than the written case")
        if kept["limit_in_case"] != allowed:
            wrong.append(f"{label}: the case does not keep the limit")
        if limit in LIMITS:         # the first that is enough
            if limit != FIRST[name, engine]:
                wrong.append(f"{label}: the first limit that is enough")
            places = [{"basin": name, "engine": engine, **p} for p in listed]
            limits = [] if least is None else [round(least - STEP, 4), least]
        elif limit != least:
            wrong.append(f"{label}: enough, but {least} was named")
        elif listed != [{k: v for k, v in p.items()
                         if k not in ("basin", "engine")} for p in places]:
            wrong.append(f"{label}: other places than with a larger limit")
    if lines[-1]["exit_status"]:
        wrong.append(f"{name}, {engine}: no limit was enough")
    return lines, places, messages, wrong


def table(path, lines):
    names = list(max(lines, key=len))
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, names, restval="", lineterminator="\n")
        writer.writeheader()
        writer.writerows(lines)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("chiwawa", type=Path, metavar="CHIWAWA")
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    lines, places, messages, wrong = [], [], [], []
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        basins = {"chiwawa": chiwawa_files(args.chiwawa, work),
                  "camp_branch": camp_branch_files()}
        for name, parts in basins.items():
            for engine in ENGINES:
                for kept, found in zip((lines, places, messages, wrong),
                                       check(name, parts, engine, work)):
                    kept += found
    for line in lines:
        none = line["said_cells"] == line["said_places"] == 0
        if none != (line["basin"] == "camp_branch"):
            wrong.append(f"{line['basin']}: {line['said_cells']} cells "
                         "without a way to a channel")
    print("\n".join(messages))
    for line in lines:
        print(", ".join(f"{k} {v}" for k, v in line.items()))
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        table(args.write / "build_check.csv", lines)
        table(args.write / "places.csv", places)
        (args.write / "build_messages.txt").write_text("\n".join(messages))
    print("\n".join(wrong) or "all criteria met")
    raise SystemExit(bool(wrong))


if __name__ == "__main__":
    main()
