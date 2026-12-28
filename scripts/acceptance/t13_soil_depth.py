"""Soil depth and cut depths on Chiwawa and Camp Branch (T13).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    python scripts/diagnostics/chiwawa_ef5/build_networks.py     # once
    python scripts/acceptance/t13_soil_depth.py [--write FOLDER]

Every map of this package is made here with a least depth of 2.0 m and a
greatest of 6.0 m, the numbers of the earlier pipeline
(standalone_CA/pipeline/soildepth.py), and PNNL's other numbers. That
pipeline computes the same formula with the slope of GRASS on a DEM that is
cut to the basin; build_networks.py runs it on Chiwawa.

Part 1, the maps, cell by cell against the earlier pipeline's:

    chiwawa      formula   on PNNL's DEM, which goes on beyond the basin
    camp_branch  clipped   on the DEM of the earlier pipeline, which ends at
                           the basin
    camp_branch  build     what `casewright build` writes from the DEM of
                           tests/fixtures/camp_branch, another cut of 3DEP
                           that goes on beyond the basin; with each engine

A cell inside the basin has all eight neighbours in it. With the DEM of the
earlier pipeline it must have the earlier depth within 0.01 m. The cells at
the edge of the basin are counted and their differences reported: the
earlier pipeline had no slope there and took the mean slope of the
neighbours.

The map that each case has now is also given to the package as a raster
(`map: file`), with its -9999 outside the basin declared as missing. Every
basin cell must come back with the number it had.

Part 2, the slope where a neighbour is missing. The terrain outside each
basin is hidden, the slope of the cells at the edge is estimated in four
ways, and each is compared with the slope from the whole DEM.

Part 3, DHSVM. Each case keeps all it has; only the soil depth map and the
stream files change:

    chiwawa      pnnl      PNNL's case
                 file      with its own soil depth map through `map: file`
                 earlier   with the soil depth map of the earlier pipeline
                 map       with the map of this package
                 map_cut   the same, and the cut depths of PNNL's network
                           set to 0.95 x that soil depth
                 pyflwdir  that map, and this package's network with its
                 grass     cut depths, for each engine
    camp_branch  earlier   the case as t09_camp_branch_flows.py sets it up
                           with this package's network: the earlier map and
                           0.95 x its depth
                 file      the same, the map through `map: file`
                 build     with the map and the cut depths that `casewright
                           build` writes; all three with each engine

wader checks the input of the runs. With a map of this package
DHSVM-MAP-003 must pass. The rules for the network must find what
wader_rules.py expects and nothing else for this package's networks, and with
PNNL's network they must say what they say of PNNL's case. No cut depth may
exceed the soil depth of its cell, in the files and as DHSVM reads them: it
prints a line for each one it replaces (channel_grid.c:297-301 at e6f333d). A
run `file` must leave the output files of the case, byte for byte.

`pnnl`, `map_cut` and the runs of Camp Branch run three times over the whole
time: from the state of the case, from their own state after a year, and
from that after two (AGENTS.md: runs that differ in soil values start each
from its own state). The others run once, from the state of the case, and
are compared with runs from that state. Flows are compared without the first
five days, for the whole time and for November to March; on Chiwawa at three
interior reaches too. The first month of `pnnl` must be the 10.19 m3/s of
docs/audit/chiwawa_ef5_2026_12_25.md; it is given with its first five days
and its other days apart, because a state file can hold water that leaves in
the first days.

25 runs of DHSVM, four at a time, about 18 minutes on four cores. Exit
status 1 if a criterion fails; the script stops if a run does not end.
"""

import argparse
import hashlib
import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path

for needed in ("CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK"):
    if needed not in os.environ:
        raise SystemExit(f"set {needed}; see the head of this file")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
import yaml  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))
sys.path.insert(0, str(HERE))

import t09_camp_branch_flows as cb  # noqa: E402
import t11_chiwawa_flows as chi  # noqa: E402
import t12_soil as t12  # noqa: E402
import wader_rules  # noqa: E402
from common import (CASE, CHI, KM2, WORK, map_columns,  # noqa: E402
                    set_cut_depth, streamflow)
from t08_outlets import chiwawa  # noqa: E402

from casewright.channels import CUT_FRACTION  # noqa: E402
from casewright.cli import main as casewright  # noqa: E402
from casewright.config import load_config, template_text  # noqa: E402
from casewright.dhsvm.soil import write_soil_depth_map  # noqa: E402
from casewright.dhsvm.streams import write_streams  # noqa: E402
from casewright.routing import ENGINES  # noqa: E402
from casewright.soil import add_soil  # noqa: E402
from casewright.soil_depth import (Formula, add_cut_depths,  # noqa: E402
                                   add_soil_depth, horn_slope,
                                   terrain_depth)
from casewright.standard_case import (Field, Source,  # noqa: E402
                                      StandardCase, read_case)

LEAST, GREATEST = 2.0, 6.0      # m, standalone_CA/pipeline/soildepth.py
DEPTH = {"map": "formula", "least_m": LEAST, "greatest_m": GREATEST}
FORMULA = Formula(LEAST, GREATEST)
LIMIT = 0.01                    # m, for the cells inside a basin
MISSING = -9999.0               # outside the basin in the maps of the cases
OVERRIDE = "warning overriding cut depths"      # channel_grid.c:299
OCTOBER = 31 * 8                # steps of the first month on Chiwawa
FIRST_MONTH = 10.19             # m3/s, chiwawa_ef5_2026_12_25.md
FIRST = ("first_month_m3_s", "its_first_five_days_m3_s",
         "its_other_days_m3_s")
STARTS = {"a": "the state of the case", "b": "its own state after a year",
          "c": "its own state after two years"}
AROUND = [(row, col) for row in (-1, 0, 1) for col in (-1, 0, 1)]
PLANE_WEIGHTS = np.array([[1.0, 2.0, 1.0], [2.0, 4.0, 2.0], [1.0, 2.0, 1.0]])


# ----------------------------- the two cases ---------------------------
class Chiwawa(t12.Chiwawa):
    """PNNL's case; the runs of this script are named cw_t13_<run>."""

    def __init__(self):
        super().__init__()
        self.threshold = chiwawa(CHI / "input")[3]
        self.folder = chi.OUT / "t13"
        self.label = "chiwawa"
        self.earlier = WORK / "asis" / "DHSVM_input_binaries" / "soildepth.bin"
        if not self.earlier.is_file():
            raise SystemExit(f"{self.earlier} is missing; see the head of "
                             "this file")
        self.soil = t12.soils(self)[0]["present"]

    def folder_of(self, run):
        return CASE / "run" / f"cw_t13_{run}"

    def run(self, run, text):
        folder = chi.OUT / f"t13_{run}"
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "INPUT").write_text(text)
        return self._run(folder.name)

    def log(self, run):
        return (self.folder_of(run) / "dhsvm.stdout.log").read_text(
            errors="replace")

    def _flows(self, run):
        stamps, flows = streamflow(self.folder_of(run).name)
        flows["outlet"] = flows["Chiwawa" if "Chiwawa" in flows
                                else "outlet_1"]
        index = pd.to_datetime(stamps, format="%m.%d.%Y-%H:%M:%S")
        return pd.DataFrame({point: flows[point] for point in self.points},
                            index=index)

    def flow(self, run):
        """m3 in each time step at the outlet and three interior reaches,
        without the first five days."""
        return self._flows(run).iloc[chi.SKIP:]

    def first_month(self, run):
        """Mean flow at the outlet in the first month, m3/s, as a run of
        one month gives it, and of its first five days and of the days
        after them."""
        flow = self._flows(run)["outlet"]
        step = (flow.index[1] - flow.index[0]).total_seconds()
        return {name: round(float(part.mean()) / step, 2)
                for name, part in zip(FIRST, (flow.iloc[:OCTOBER],
                                              flow.iloc[:chi.SKIP],
                                              flow.iloc[chi.SKIP:OCTOBER]))}


class CampBranch(t12.CampBranch):
    """Camp Branch with this package's network of one engine, as
    t09_camp_branch_flows.py sets up its runs `new_soil` and `grass_soil`;
    the runs of this script are named t13_<engine>_<run>."""

    references = {"pyflwdir": "new_soil", "grass": "grass_soil"}

    def __init__(self, engine):
        self.engine = engine
        self.reference = self.references[engine]
        super().__init__()
        self.folder = cb.WORK / "t13" / engine
        self.label = f"camp_branch, {engine}"
        self.earlier = cb.BINS / "soildepth.bin"
        self.soil = t12.soils(self)[0]["present"]

    def folder_of(self, run):
        name = (self.reference if run == "reference"
                else f"t13_{self.engine}_{run}")
        return cb.WORK / "runs" / name

    def log(self, run):
        return (self.folder_of(run) / "log").read_text(errors="replace")

    def first_month(self, run):
        return dict.fromkeys(FIRST, "")


# ----------------------------- the maps --------------------------------
def formula_case(basin, name, elevation, network=None, depth=DEPTH):
    """The soil depth of the `soil.depth` section of a configuration on the
    grid of the DHSVM case, as `casewright build` makes it, and with a
    network the cut depths of its channel cells. The map is written for
    DHSVM."""
    folder = basin.folder / name
    folder.mkdir(parents=True, exist_ok=True)
    data = yaml.safe_load(template_text())
    data["models"] = ["dhsvm"]      # no settings: the standard case alone
    data["soil"] = {**basin.soil, "depth": depth}
    (folder / "case.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
    config = load_config(folder / "case.yaml")
    sources = ("input", *(network.sources if network else ()))
    case = StandardCase(basin.name, basin.grid, {
        "basin_mask": Field(basin.mask.astype("uint8"), ("input",)),
        "elevation": Field(elevation.astype("float32"), ("input",))},
        {source: Source("the DHSVM input of the case", "", "")
         for source in sources}, network)
    notes = add_soil(case, config.soil)
    notes += add_soil_depth(case, config.soil.depth)
    if network is not None:
        notes += add_cut_depths(case, config.channels)
    wrong = case.problems()
    if wrong:
        raise SystemExit(f"{basin.label}, {name}: {wrong[0]}")
    write_soil_depth_map(case, folder / "soildepth.bin")
    print(f"[{basin.label}, {name}] " + "\n    ".join(notes))
    return case


def present_row(basin, present, elevation):
    """The soil depth map that a case has now, given to this package as a
    raster with its missing value declared. The map is written for DHSVM;
    the row says what came back."""
    folder = basin.folder / "file"
    folder.mkdir(parents=True, exist_ok=True)
    before = np.fromfile(present, "<f4").reshape(basin.mask.shape)
    with rasterio.open(folder / "present.tif", "w", driver="GTiff",
                       height=before.shape[0], width=before.shape[1],
                       count=1, dtype="float32", crs=basin.grid.crs,
                       transform=basin.grid.transform,
                       nodata=MISSING) as raster:
        raster.write(before, 1)
    formula_case(basin, "file", elevation, depth={
        "map": "file", "path": str(folder / "present.tif")})
    after = np.fromfile(folder / "soildepth.bin", "<f4").reshape(before.shape)
    inside = basin.mask
    return {"basin": basin.name, "basin_cells": int(inside.sum()),
            "with_the_number_they_had": int((after[inside]
                                             == before[inside]).sum()),
            "cells_outside_the_basin": int((~inside).sum()),
            "missing_there_in_the_case": int((before[~inside]
                                              == MISSING).sum()),
            "with_a_depth_there_now": int((after[~inside] > 0).sum())}


def built_case(basin):
    """What `casewright build` writes for Camp Branch, set on the grid of
    the DHSVM case: the case as it was written, the same on that grid, and
    the cells of that grid that lacked a neighbour for their slope. The
    soil depth map and the stream files are written for DHSVM."""
    folder = basin.folder / "build"
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    data = cb.configuration(folder, basin.engine)
    data["soil"] = {**basin.soil, "depth": DEPTH}
    (folder / "case.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
    print(f"[{basin.label}, build]")
    if casewright(["build", str(folder / "case.yaml")]):
        raise SystemExit(f"{basin.label}: casewright build failed")
    built = read_case(folder / "case" / "standard_case")

    grid, old = built.grid, basin.grid
    top = round((grid.north - old.north) / grid.dy)
    left = round((old.west - grid.west) / grid.dx)
    if not (abs(grid.north - top * grid.dy - old.north) < 1e-3 * grid.dy
            and abs(grid.west + left * grid.dx - old.west) < 1e-3 * grid.dx
            and top >= 0 and left >= 0 and top + old.rows <= grid.rows
            and left + old.cols <= grid.cols):
        raise SystemExit(f"{basin.label}: the grid of the DHSVM case does "
                         "not lie in the case that was built")
    rows = slice(top, top + old.rows)
    cols = slice(left, left + old.cols)
    lacking = horn_slope(built.fields["elevation"].values, grid.dx,
                         grid.dy)[1][rows, cols]
    fields = {name: Field(item.values[rows, cols].copy(), item.sources,
                          item.method) for name, item in built.fields.items()}
    fields["basin_mask"] = Field(basin.mask.astype("uint8"),
                                 fields["basin_mask"].sources,
                                 "the mask of the DHSVM case")
    case = replace(read_case(folder / "case" / "standard_case"), grid=old,
                   fields=fields)
    for table in (case.network.channel_cells, case.network.outlets):
        table["row"] -= top
        table["col"] -= left
    wrong = case.problems()     # channel cells outside the mask are one
    if wrong:
        raise SystemExit(f"{basin.label}, build: {wrong[0]}")
    write_soil_depth_map(case, folder / "soildepth.bin")
    limited = write_streams(case.network, case.fields["soil_depth"].values,
                            cb.CELL**2, folder)
    if limited:                 # the record is for channels as they are
        raise SystemExit(f"{basin.label}: {limited[0]}")
    if not same_network(folder, basin.folder_of("reference")):
        raise SystemExit(f"{basin.label}: the network that was built is not "
                         f"that of the run {basin.reference}")
    return built, case, lacking


def same_network(new, old):
    """Whether two folders hold the same stream files but for the cut depth
    of the channel cells and the names of the reaches to save."""
    def fields(path, kept):
        return [[line[i] for i in kept] for line in cb.data_lines(path)]
    return ((new / "stream.class.dat").read_bytes()
            == (old / "stream.class.dat").read_bytes()
            and all(fields(new / name, kept) == fields(old / name, kept)
                    for name, kept in (
                        ("stream.network.dat", range(6)),
                        ("stream.map.dat", (0, 1, 2, 3, 5, 6)))))


def inside_and_edge(mask):
    """The cells of a basin with all eight neighbours in it, and the
    others."""
    around = np.pad(mask, 1)
    inside = mask.copy()
    for row, col in AROUND:
        inside &= around[1 + row:1 + row + mask.shape[0],
                         1 + col:1 + col + mask.shape[1]]
    return inside, mask & ~inside


def map_row(basin, name, mask, depth, described=None):
    """A soil depth map in the basin of its case; and what this package
    counted while it made the map."""
    inside = depth[mask]
    counted = described.basin if described else {}
    shares = counted.get("share_at_the_maximum", {})
    return {
        "basin": basin, "map": name, "basin_cells": inside.size,
        "depth_min_m": f"{inside.min():.4f}",
        "depth_median_m": f"{np.median(inside):.4f}",
        "depth_max_m": f"{inside.max():.4f}",
        "depths": np.unique(inside).size,
        **{f"at_or_above_{most}_pct": f"{100 * shares[term]:.2f}"
           if term in shares else ""
           for term, most in (("slope", "30_degrees"),
                              ("elevation", "1500_m"))},
        "a_neighbour_without_elevation": counted.get(
            "cells_with_a_neighbour_without_elevation", ""),
        "cells_without_elevation": described.filled[0] if described else ""}


def agreement_rows(basin, name, new, old, mask, lacking):
    """How a map differs from the earlier pipeline's in the cells of the
    basin of the DHSVM case: inside it and at its edge."""
    inside, edge = inside_and_edge(mask)
    rows = []
    for cells, where in (
            ("inside the basin", inside),
            ("at the edge, every neighbour has an elevation",
             edge & ~lacking),
            ("at the edge, a neighbour has no elevation", edge & lacking)):
        if not where.any():
            continue
        change = new[where].astype("float64") - old[where]
        size = np.abs(change)
        rows.append({
            "basin": basin, "map": name, "cells": cells,
            "count": change.size, "mean_m": f"{change.mean():+.4f}",
            "median_m": f"{np.median(change):+.4f}",
            "min_m": f"{change.min():+.4f}", "max_m": f"{change.max():+.4f}",
            "largest_m": f"{size.max():.2g}",
            **{f"above_{limit}_m": int((size > limit).sum())
               for limit in (0.01, 0.1, 0.5)}})
    return rows


def elevation_row(basin, name, new, old, mask):
    """How the DEM behind a map differs from that of the earlier pipeline
    in the basin."""
    change = np.abs(new[mask].astype("float64") - old[mask])
    return {"basin": basin, "map": name, "basin_cells": change.size,
            "other_elevation": int((change > 0).sum()),
            "mean_difference_m": f"{change.mean():.3f}",
            "largest_difference_m": f"{change.max():.3f}"}


# ----------------------------- the slope at an edge --------------------
def neighbours(values):
    """Every cell and its eight neighbours, {(row step, column step): the
    values}; NaN beyond the edge."""
    around = np.pad(values, 1, constant_values=np.nan)
    rows, cols = values.shape
    return {(row, col): around[1 + row:1 + row + rows, 1 + col:1 + col + cols]
            for row, col in AROUND}


def horn(near, dx, dy):
    """Horn's slope in degrees from the nine cells; NaN where one is
    missing."""
    east = ((near[-1, 1] + 2 * near[0, 1] + near[1, 1])
            - (near[-1, -1] + 2 * near[0, -1] + near[1, -1])) / (8 * dx)
    south = ((near[1, -1] + 2 * near[1, 0] + near[1, 1])
             - (near[-1, -1] + 2 * near[-1, 0] + near[-1, 1])) / (8 * dy)
    return np.degrees(np.arctan(np.hypot(east, south)))


def mean_of_the_neighbours(elevation, dx, dy, rounds=8):
    """The earlier pipeline (slope_fill.py): a cell without a slope takes
    the mean slope of the neighbours that have one."""
    slope = horn(neighbours(elevation), dx, dy)
    left = np.isfinite(elevation) & np.isnan(slope)
    for _ in range(rounds):
        if not left.any():
            break
        near = neighbours(slope)
        around = np.stack([near[step] for step in AROUND if step != (0, 0)])
        count = np.isfinite(around).sum(axis=0)
        fill = left & (count > 0)
        slope = np.where(fill, np.nansum(around, axis=0)
                         / np.maximum(count, 1), slope)
        left &= ~fill
    return slope


def opposite_neighbour(elevation, dx, dy):
    """A missing neighbour lies on the line from the opposite neighbour
    through the cell; where that one is missing too, as high as the cell."""
    near = neighbours(elevation)
    cell = near[0, 0]
    filled = {}
    for (row, col), values in near.items():
        opposite = near[-row, -col]
        guess = np.where(np.isnan(opposite), cell, 2 * cell - opposite)
        filled[row, col] = np.where(np.isnan(values), guess, values)
    return horn(filled, dx, dy)


def plane(elevation, dx, dy):
    """The plane that fits the cells that are there best, with the weights
    of Horn's formula, which is that plane where all nine are there."""
    near = neighbours(elevation)
    slope = horn(near, dx, dy)
    rows, cols = np.nonzero(np.isfinite(elevation) & np.isnan(slope))
    normal = np.zeros((rows.size, 3, 3))
    right = np.zeros((rows.size, 3))
    for row, col in AROUND:
        values = near[row, col][rows, cols]
        there = np.isfinite(values)
        weight = PLANE_WEIGHTS[row + 1, col + 1] * there
        basis = np.array([1.0, col * dx, -row * dy])
        normal += weight[:, None, None] * np.outer(basis, basis)
        right += (weight * np.where(there, values, 0.0))[:, None] * basis
    fits = np.abs(np.linalg.det(normal)) > 1e-9 * (dx * dy)**2
    found = np.linalg.solve(normal[fits], right[fits][..., None])[..., 0]
    slope[rows[fits], cols[fits]] = np.degrees(np.arctan(np.hypot(
        found[:, 1], found[:, 2])))
    return slope


RULES = {
    "as high as the cell (this package)":
        lambda *given: horn_slope(*given)[0],
    "the mean slope of the neighbours (the earlier pipeline)":
        mean_of_the_neighbours,
    "on the line from the opposite neighbour": opposite_neighbour,
    "the plane through the cells that are there": plane}


def edge_rows(basin, elevation, mask, dx, dy):
    """The slope of the basin cells at the edge when the terrain outside
    the basin is hidden, by each rule, against the slope from the whole
    DEM; and what the difference does to the soil depth."""
    elevation = elevation.astype("float64")
    truth = horn(neighbours(elevation), dx, dy)
    hidden = np.where(mask, elevation, np.nan)
    cells = mask & np.isfinite(truth) & np.isnan(
        horn(neighbours(hidden), dx, dy))
    depth = terrain_depth(FORMULA, truth, elevation)[0]
    rows = []
    for rule, estimate in RULES.items():
        slope = estimate(hidden, dx, dy)
        known = cells & np.isfinite(slope)
        error = (slope - truth)[known]
        deeper = (terrain_depth(FORMULA, slope, elevation)[0] - depth)[known]
        rows.append({
            "basin": basin, "rule": rule, "cells": int(cells.sum()),
            "without_an_estimate": int((cells & ~known).sum()),
            "true_slope_mean_deg": f"{truth[cells].mean():.2f}",
            "slope_error_mean_deg": f"{error.mean():+.2f}",
            "slope_error_rms_deg": f"{np.sqrt((error**2).mean()):.2f}",
            "depth_error_mean_m": f"{deeper.mean():+.3f}",
            "depth_error_rms_m": f"{np.sqrt((deeper**2).mean()):.3f}",
            "depth_error_largest_m": f"{np.abs(deeper).max():.3f}"})
    return rows


# ----------------------------- the variants ----------------------------
def variant(basin, name, network, text, depth, stream_map, starts="a"):
    """One input set for DHSVM: the INPUT file, the soil depth map and the
    stream map that it names, and the states to start from."""
    return {"basin": basin, "name": name, "network": network, "text": text,
            "depth": Path(depth), "stream_map": Path(stream_map),
            "starts": starts}


def chiwawa_variants(basin, tables):
    case = formula_case(basin, "formula", basin.dem)
    new = basin.folder / "formula" / "soildepth.bin"
    depth = case.fields["soil_depth"].values
    earlier = np.fromfile(basin.earlier, "<f4").reshape(basin.mask.shape)
    pnnl = CHI / "input" / "soild.bin"
    lacking = horn_slope(basin.dem, basin.grid.dx, basin.grid.dy)[1]
    tables["maps"] += [
        map_row("chiwawa", "PNNL's", basin.mask,
                np.fromfile(pnnl, "<f4").reshape(basin.mask.shape)),
        map_row("chiwawa", "the earlier pipeline's", basin.mask, earlier),
        map_row("chiwawa", "formula", basin.mask, depth, case.soil.depth)]
    tables["map_agreement"] += agreement_rows(
        "chiwawa", "formula", depth, earlier, basin.mask, lacking)
    tables["edge_rule"] += edge_rows("chiwawa", basin.dem, basin.mask,
                                     basin.grid.dx, basin.grid.dy)
    tables["present_map"].append(present_row(basin, pnnl, basin.dem))
    file = basin.folder / "file" / "soildepth.bin"

    def with_depth(text, path):
        return t12.set_entry(text, "SOILS", "Soil Depth File", path)
    pnnl_map = CHI / "input" / "stream.map.dat"
    cut_map = basin.folder / "map_cut" / "stream.map.dat"
    cut_map.parent.mkdir(parents=True, exist_ok=True)
    set_cut_depth(pnnl_map, cut_map, CUT_FRACTION * depth.astype("float64"))
    found = [
        variant(basin, "pnnl", "PNNL's", basin.text, pnnl, pnnl_map, "abc"),
        variant(basin, "file", "PNNL's", with_depth(basin.text, file), file,
                pnnl_map),
        variant(basin, "map_cut", "PNNL's", t12.set_entry(
            with_depth(basin.text, new), "ROUTING", "Stream Map File",
            cut_map), new, cut_map, "abc"),
        variant(basin, "earlier", "PNNL's",
                with_depth(basin.text, basin.earlier), basin.earlier,
                pnnl_map),
        variant(basin, "map", "PNNL's", with_depth(basin.text, new), new,
                pnnl_map)]
    for engine in ENGINES:
        _, network, points = chi.package_network(
            engine, basin.dem, basin.grid, basin.mask, basin.threshold)
        own = formula_case(basin, engine, basin.dem, network)
        if (basin.folder / engine / "soildepth.bin").read_bytes() \
                != new.read_bytes():
            raise SystemExit(f"chiwawa, {engine}: another soil depth map")
        folder = chi.OUT / f"t13_{engine}"
        limited = write_streams(network, own.fields["soil_depth"].values,
                                KM2 * 1e6, folder, save=points)
        if limited:             # the record is for channels as they are
            raise SystemExit(f"chiwawa, {engine}: {limited[0]}")
        chi.write_input(folder.name, network)
        found.append(variant(
            basin, engine, engine,
            with_depth((folder / "INPUT").read_text(), new), new,
            folder / "stream.map.dat"))
    return found


def camp_branch_variants(basin, tables, first):
    earlier = np.fromfile(basin.earlier, "<f4").reshape(basin.mask.shape)
    with rasterio.open(cb.CLIPPED / "elev_clipped.tif") as src:
        clipped = src.read(1, masked=True).astype("float64").filled(np.nan)
    if first:           # what does not depend on the engine
        case = formula_case(basin, "clipped", clipped)
        tables["maps"] += [
            map_row("camp_branch", "the earlier pipeline's", basin.mask,
                    earlier),
            map_row("camp_branch", "clipped", basin.mask,
                    case.fields["soil_depth"].values, case.soil.depth)]
        tables["map_agreement"] += agreement_rows(
            "camp_branch", "clipped", case.fields["soil_depth"].values,
            earlier, basin.mask,
            horn_slope(clipped, basin.grid.dx, basin.grid.dy)[1])
        with rasterio.open(cb.FIXTURE / "dem.tif") as src:
            whole = src.read(1)
        mask = np.zeros(whole.shape, dtype=bool)
        mask[cb.MARGIN:cb.MARGIN + cb.SHAPE[0],
             cb.MARGIN:cb.MARGIN + cb.SHAPE[1]] = basin.mask
        tables["edge_rule"] += edge_rows("camp_branch", whole, mask,
                                         cb.CELL, cb.CELL)
    row = present_row(basin, basin.earlier, clipped)
    if first:
        tables["present_map"].append(row)
    built, case, lacking = built_case(basin)
    name = f"build, {basin.engine}"
    depth = case.fields["soil_depth"].values
    tables["maps"].append(map_row(
        "camp_branch", name, built.fields["basin_mask"].values == 1,
        built.fields["soil_depth"].values, built.soil.depth))
    tables["map_agreement"] += agreement_rows(
        "camp_branch", name, depth, earlier, basin.mask, lacking)
    tables["elevation"].append(elevation_row(
        "camp_branch", name, case.fields["elevation"].values, clipped,
        basin.mask))
    folder = basin.folder / "build"
    text = t12.set_entry(basin.text, "SOILS", "Soil Depth File",
                         folder / "soildepth.bin")
    text = t12.set_entry(text, "ROUTING", "Stream Map File",
                         folder / "stream.map.dat")
    file = basin.folder / "file" / "soildepth.bin"
    reference = basin.folder_of("reference") / "stream.map.dat"
    return [
        variant(basin, "earlier", basin.engine, basin.text, basin.earlier,
                reference, "abc"),
        variant(basin, "file", basin.engine, t12.set_entry(
            basin.text, "SOILS", "Soil Depth File", file), file, reference),
        variant(basin, "build", basin.engine, text,
                folder / "soildepth.bin", folder / "stream.map.dat", "abc")]


# ----------------------------- the runs --------------------------------
def runs_of(job):
    """Run a variant from the state of the case and, where it is asked for,
    from its own states; return the mass errors, mm."""
    basin, name, starts = job["basin"], job["name"], job["starts"]
    text = t12.set_entry(job["text"], "OUTPUT", "Number of Model States", 1)
    text = t12.set_entry(text, "OUTPUT", "State Date 1", basin.state_date)
    errors = [basin.run(f"{name}_a", text)]
    for last, run in zip(starts, starts[1:]):
        state = basin.folder / name / f"state_{run}"
        t12.own_state(basin, f"{name}_{last}", state)
        errors.append(basin.run(f"{name}_{run}", t12.set_entry(
            text, "OUTPUT", "Initial State Directory", f"{state}/")))
    return errors


def cut_row(job):
    """The cut depths of a variant against the soil depth of their cells,
    as DHSVM compares them: 4-byte floats."""
    basin = job["basin"]
    row, col, _, cut = map_columns(job["stream_map"])
    depth = np.fromfile(job["depth"], "<f4").reshape(basin.mask.shape)[
        row, col]
    return {"basin": basin.name, "network": job["network"],
            "variant": job["name"], "channel_cells": cut.size,
            "cut_min_m": f"{cut.min():.2f}",
            "cut_median_m": f"{np.median(cut):.2f}",
            "cut_max_m": f"{cut.max():.2f}",
            "largest_part_of_the_soil_depth": f"{(cut / depth).max():.3f}",
            "above_the_soil_depth": int((cut.astype("float32")
                                         > depth).sum()),
            "replaced_by_dhsvm": sum(basin.log(f"{job['name']}_{run}").count(
                OVERRIDE) for run in job["starts"])}


def wader_rows(job):
    return [{"basin": row.pop("basin"), "network": job["network"],
             "variant": job["name"], **row}
            for row in t12.wader(job["basin"], f"{job['name']}_a")]


def same_output(job, case):
    """Every output file of the run that has the map of the case through
    `map: file`, compared with that of the run `case`."""
    basin = job["basin"]
    old = basin.folder_of(f"{case}_a") / "output"
    new = basin.folder_of(f"{job['name']}_a") / "output"
    rows = []
    for path in sorted(old.iterdir()):
        other = new / path.name
        rows.append({"basin": basin.name, "network": job["network"],
                     "file": path.name, "bytes": path.stat().st_size,
                     "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                     "same": "yes" if other.is_file() and other.read_bytes()
                     == path.read_bytes() else "no"})
    return rows


def chiwawa_pairs():
    """The runs to compare on Chiwawa: (run, the run it is compared with,
    what differs)."""
    pairs = [
        ("earlier_a", "pnnl_a", "the soil depth map of the earlier "
         "pipeline"),
        ("map_a", "pnnl_a", "the soil depth map of this package"),
        ("map_a", "earlier_a", "the depths at the edge of the basin"),
        ("map_cut_a", "map_a", "the cut depths, 0.95 x the new soil depth")]
    pairs += [(f"map_cut_{run}", f"pnnl_{run}",
               "the soil depth map and the cut depths") for run in STARTS]
    pairs += [(f"{name}_{run}", f"{name}_{last}", "the state at the start")
              for name in ("pnnl", "map_cut")
              for last, run in (("a", "b"), ("b", "c"))]
    pairs += [(f"{engine}_a", "map_cut_a", "the network of this package, "
               "not PNNL's") for engine in ENGINES]
    return pairs


def camp_branch_pairs():
    pairs = [(f"build_{run}", f"earlier_{run}",
              "the soil depth map and the cut depths") for run in STARTS]
    pairs += [(f"{name}_{run}", f"{name}_{last}", "the state at the start")
              for name in ("earlier", "build")
              for last, run in (("a", "b"), ("b", "c"))]
    return pairs


def flow_rows(basin, jobs, pairs):
    """The pairs of runs of a basin compared; and the mean flow at the
    outlet of every run without its first five days, m3/s."""
    network = {f"{job['name']}_{run}": job["network"] for job in jobs
               for run in job["starts"]}
    flows = {run: basin.flow(run) for run in network}
    rows = [{"basin": basin.name, "network": network[new], "run": new,
             "against": old, "differs_in": what, "point": point,
             **t12.change(flows[new][point], flows[old][point])}
            for new, old, what in pairs for point in flows[new]]
    means = {}
    for run, flow in flows.items():
        step = (flow.index[1] - flow.index[0]).total_seconds()
        means[run] = round(float(flow["outlet"].mean()) / step, 4)
    return rows, means


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    tables = {name: [] for name in (
        "maps", "map_agreement", "elevation", "edge_rule", "present_map",
        "same_output", "cut_depths", "wader", "runs", "flow_change")}
    basins = [Chiwawa(), *(CampBranch(engine) for engine in ENGINES)]
    jobs = chiwawa_variants(basins[0], tables)      # the long runs first
    for basin in basins[1:]:
        jobs += camp_branch_variants(basin, tables, basin is basins[1])

    with ThreadPoolExecutor(4) as pool:
        for job, errors in zip(jobs, pool.map(runs_of, jobs)):
            job["errors"] = errors
            print(f"{job['basin'].label}, {job['name']}: mass error "
                  + ", ".join(f"{v:g}" for v in errors) + " mm", flush=True)
    for job in jobs:
        tables["cut_depths"].append(cut_row(job))
        tables["wader"] += wader_rows(job)
        if job["name"] == "file":
            tables["same_output"] += same_output(
                job, "pnnl" if job["basin"] is basins[0] else "earlier")
    for basin in basins:
        own = [job for job in jobs if job["basin"] is basin]
        rows, means = flow_rows(basin, own, chiwawa_pairs()
                                if basin is basins[0]
                                else camp_branch_pairs())
        tables["flow_change"] += rows
        tables["runs"] += [
            {"basin": basin.name, "network": job["network"],
             "run": f"{job['name']}_{run}", "started_from": STARTS[run],
             "mass_error_mm": error,
             **basin.first_month(f"{job['name']}_{run}"),
             "mean_after_five_days_m3_s": means[f"{job['name']}_{run}"]}
            for job in own for run, error in zip(job["starts"],
                                                 job["errors"])]

    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            t12.write(args.write / f"{name}.csv", rows)

    failed = [f"{row['basin']}, {row['map']}: a cell inside the basin "
              f"differs by {row['largest_m']} m from the earlier map"
              for row in tables["map_agreement"]
              if row["cells"] == "inside the basin"
              and row["map"] in ("formula", "clipped")
              and float(row["largest_m"]) > LIMIT]
    failed += [f"{row['basin']}: `map: file` changed the soil depth of "
               f"{row['basin_cells'] - row['with_the_number_they_had']} "
               "basin cells" for row in tables["present_map"]
               if row["with_the_number_they_had"] != row["basin_cells"]]
    failed += [f"{row['basin']}, {row['network']}: {row['file']} differs "
               "with the map of the case through `map: file`"
               for row in tables["same_output"] if row["same"] != "yes"]
    failed += [f"{row['basin']}, {row['network']}, {row['variant']}: "
               f"{row['above_the_soil_depth']} cut depths exceed the soil "
               f"depth, DHSVM replaced {row['replaced_by_dhsvm']}"
               for row in tables["cut_depths"]
               if row["above_the_soil_depth"] or row["replaced_by_dhsvm"]]
    said = {(row["basin"], row["network"], row["variant"], row["rule"]):
            (row["outcome"], row["errors"], row["warnings"])
            for row in tables["wader"]}
    for (basin, network, name, rule), result in said.items():
        ours = name not in ("pnnl", "earlier")
        if rule == "DHSVM-MAP-003" and ours:
            expected = ("pass", 0, 0)
        elif "-NET-" in rule and network != "PNNL's":
            findings = wader_rules.expected(basin, network).get(rule, (0, 0))
            expected = ("fail" if any(findings) else "pass", *findings)
        elif "-NET-" in rule and ours:
            expected = said[basin, network, "pnnl", rule]
        else:
            continue
        if result != expected:
            failed.append(f"{basin}, {network}, {name}: {rule} "
                          "{}, {} errors, {} warnings".format(*result))
    first = [row["first_month_m3_s"] for row in tables["runs"]
             if (row["basin"], row["run"]) == ("chiwawa", "pnnl_a")]
    if first != [FIRST_MONTH]:
        failed.append(f"chiwawa: the first month of PNNL's case has {first} "
                      f"m3/s, not {FIRST_MONTH}")
    print("\n" + ("\n".join(failed) or "all criteria are met"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
