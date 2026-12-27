"""What `casewright build` says about water that reaches no channel in DHSVM
(issue #58).

    python scripts/acceptance/stranded_water.py CHIWAWA [--write FOLDER]

CHIWAWA is the folder TestCase/Chiwawa/input of pnnl/DHSVM-PNNL at e6f333d,
which is not distributed here; wader's cases/chiwawa/fetch.py gets it. GRASS
must be installed. Takes a few seconds.

The command is run as a user runs it, for DHSVM, on two basins with both
routing engines:

    chiwawa       PNNL's DEM (dem.bin) as a GeoTIFF, the outline of PNNL's
                  mask as the basin polygon, channels from 405,000 m2
    camp_branch   the test fixture, channels from 47,571.5 m2, as in
                  t09_camp_branch_flows.py

Each case is built as it is. Where the build stops for such water, it is
built again with routing.on_stranded_water: report. The cells are then
counted again in the files of the written case.

The basin is the one the build derives from the polygon, and the channels
are those inside it. The flow runs of t11_chiwawa_flows.py keep PNNL's mask
instead, so their counts (standing_water.csv) differ by a few cells.

build_check.csv      one line for each build: its exit status, whether a
                     case was written, and what it said: the cells without a
                     way to a channel, their share of the basin and the
                     places where their water would stay; then the same
                     cells counted in the written case, with the cells of
                     its loops
build_messages.txt   the lines each build gave about it, as they are

Exit status 1 if an acceptance criterion is not met: a build that stops
writes nothing and names the key; the build with report writes the case and
gives the same lines; the count in the written case is the one in the
message; Camp Branch has no such cell.
"""

import argparse
import contextlib
import csv
import io
import itertools
import re
import sys
import tempfile
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
import yaml
from rasterio.features import shapes
from shapely.geometry import shape
from shapely.ops import unary_union

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from t08_outlets import CAMP_BRANCH, chiwawa  # noqa: E402

from casewright.basin import polygon_cells  # noqa: E402
from casewright.cli import main as casewright  # noqa: E402
from casewright.dhsvm.directions import (dhsvm_targets,  # noqa: E402
                                         stranded)
from casewright.routing import ENGINES  # noqa: E402
from casewright.standard_case import read_case  # noqa: E402

SAID = re.compile(r"from (\d+) of the (\d+) basin cells \((.+?)\) .* in "
                  r"(\d+) places?")
FINDING = re.compile(r"(from \d+ of the \d+ basin cells .*"
                     r"|x -?[\d.]+ y -?[\d.]+: .*)$")
NONE = ("dhsvm: its own flow directions lead from every basin cell to a "
        "channel cell")
KEY = "routing.on_stranded_water"
# the build makes no forcing yet, so any period will do
PERIOD = {"start": "2016-01-01", "end": "2018-12-31", "timestep_minutes": 60}


def chiwawa_files(source, folder):
    """PNNL's DEM as a GeoTIFF and the outline of its mask as a polygon."""
    dem, grid, mask, threshold = chiwawa(source)
    with rasterio.open(folder / "dem.tif", "w", driver="GTiff",
                       dtype="float32", count=1, crs=grid.crs,
                       transform=grid.transform, height=grid.rows,
                       width=grid.cols) as dst:
        dst.write(dem, 1)
    outline = unary_union([shape(part) for part, _ in shapes(
        mask.astype("uint8"), mask=mask, transform=grid.transform)])
    if not (polygon_cells([outline], grid) == mask).all():
        raise SystemExit("the outline does not give PNNL's mask back")
    gpd.GeoDataFrame(geometry=[outline], crs=grid.crs).to_file(
        folder / "basin.gpkg", driver="GPKG")
    return {
        "basin": {"polygon": str(folder / "basin.gpkg")},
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


def build(folder, name, parts, engine, choice):
    """Run `casewright build`; return its exit status, what it printed and
    the folder of the case."""
    out = folder / f"{name}_{engine}_{choice}"
    routing = {**parts["routing"], "engine": engine}
    if choice != "default":
        routing["on_stranded_water"] = choice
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


def counted(folder):
    """The cells without a way to a channel in a written case."""
    case = read_case(folder)
    mask = case.fields["basin_mask"].values == 1
    cells = case.network.channel_cells
    channels = np.zeros(mask.shape, bool)
    channels[cells.row, cells.col] = True
    place, loop = stranded(
        dhsvm_targets(case.fields["elevation"].values, mask, case.grid.dx),
        channels, mask)
    return {"basin_cells": int(mask.sum()), "channel_cells": len(cells),
            "counted_cells": int((place > 0).sum()),
            "counted_places": int(place.max()),
            "cells_in_loops": int(loop.sum()),
            "choice_in_case": case.parameters[KEY].value}


def about_it(notes):
    """The lines among a build's notes that are about this check."""
    lines = notes.splitlines()
    for first, line in enumerate(lines):
        if line.startswith(("stranded water, allowed:", "dhsvm:")):
            return [line, *itertools.takewhile(
                lambda text: text.startswith("  "), lines[first + 1:])]
    return []


def findings(lines):
    """The count and the places in the lines of a build, without what
    stands before them."""
    return [found[1] for found in map(FINDING.search, lines) if found]


def check(name, parts, engine, folder):
    """Build one case as it is and, where that stops, with report; return
    the lines of the table, the messages and what is wrong."""
    lines, messages, wrong = [], [], []
    stopped = None
    for choice in ("default", "report"):
        status, notes, problem, case = build(folder, name, parts, engine,
                                             choice)
        about = problem.splitlines() if status else about_it(notes)
        messages += [f"== {name}, {engine}, {KEY}: {choice}; exit status "
                     f"{status}", *about, ""]
        found = SAID.search("\n".join(about))
        line = {"basin": name, "engine": engine, "on_stranded_water": choice,
                "exit_status": status,
                "case_written": "yes" if case.exists() else "no",
                "said_cells": int(found[1]) if found else 0,
                "said_share": found[3] if found else "0%",
                "said_places": int(found[4]) if found else 0}
        lines.append(line)
        label = f"{name}, {engine}, {choice}"
        if status:
            if not found or KEY not in problem:
                raise SystemExit(f"{label}: the build stopped for another "
                                 f"reason:\n{problem}")
            if case.exists():
                wrong.append(f"{label}: stopped and wrote a case")
            stopped = findings(about)
            continue
        line.update(counted(case))
        if not found and about != [NONE]:
            wrong.append(f"{label}: says nothing about the check")
        if (line["counted_cells"], line["counted_places"]) != (
                line["said_cells"], line["said_places"]):
            wrong.append(f"{label}: the written case has "
                         f"{line['counted_cells']} such cells in "
                         f"{line['counted_places']} places")
        if line["choice_in_case"] != ("report" if stopped else "stop"):
            wrong.append(f"{label}: the case does not keep the choice")
        if stopped and findings(about) != stopped:
            wrong.append(f"{label}: other lines than the build that stopped")
        break
    return lines, messages, wrong


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("chiwawa", type=Path, metavar="CHIWAWA")
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    lines, messages, wrong = [], [], []
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        basins = {"chiwawa": chiwawa_files(args.chiwawa, work),
                  "camp_branch": camp_branch_files()}
        for name, parts in basins.items():
            for engine in ENGINES:
                found = check(name, parts, engine, work)
                lines += found[0]
                messages += found[1]
                wrong += found[2]
    if any(line["said_cells"] for line in lines
           if line["basin"] == "camp_branch"):
        wrong.append("camp_branch: water that reaches no channel")
    if not all(line["said_cells"] for line in lines
               if line["basin"] == "chiwawa"):
        wrong.append("chiwawa: no water that reaches no channel")
    print("\n".join(messages))
    names = list(max(lines, key=len))
    for line in lines:
        print(", ".join(f"{k} {line.get(k, '')}" for k in names))
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        with open(args.write / "build_check.csv", "w", newline="") as f:
            writer = csv.DictWriter(f, names, restval="")
            writer.writeheader()
            writer.writerows(lines)
        (args.write / "build_messages.txt").write_text("\n".join(messages))
    print("\n".join(wrong) or "all criteria met")
    raise SystemExit(bool(wrong))


if __name__ == "__main__":
    main()
