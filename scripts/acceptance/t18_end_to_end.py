"""DHSVM from end to end on Chiwawa, Camp Branch and Arrowwood (T18).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    export AR_INPUT=/path/to/new_S4h.dhs      # these three are not in this
    export AR_CASE=/path/to/DEM_AR_tierE      # repository either
    export AR_MET=/path/to/met_file.txt
    export AR_WORK=~/arrowwood
    python scripts/acceptance/t18_end_to_end.py [BASIN ...] [--write FOLDER]

It takes all three basins, or those that are named: chiwawa, camp_branch,
arrowwood. Arrowwood alone needs CB_DHSVM and what begins with AR. The first
two need the network for the maps of SOLUS100 and Annual NLCD.

`casewright build` writes the whole input of DHSVM, from a boundary and a DEM
on, with each routing engine. wader checks it, DHSVM runs in the folder, in
which nothing is changed by hand, and the flow is compared with that of the
case as it is now. The settings, the limits and the errors of wader that are
expected are those of issue #69; wader_rules.py has the list of the last.

What this package makes, with each engine:

- `values`: with the soil, the vegetation and the constants of the case.
- `end`, on Chiwawa: the same with the stamps of PNNL's tables read as the end
  of the interval, which they are. `values` reads them as PNNL's case does,
  three hours late.
- `tables`, not on Arrowwood: with the soil of SOLUS100 and the vegetation of
  Annual NLCD, both with the values of this package, and the rest as in
  `values`.

The present cases, each with its own INPUT file, maps and network:

- `present`: the case as it is.
- `no_shadows`, Chiwawa: with `Shading = FALSE`, as this package writes it.
- `no_shadows_end`, Chiwawa: the same with the stamps of its tables moved
  three hours earlier.
- `no_old_snow`, Chiwawa: `no_shadows` once more, but PNNL's first state has 0
  for every number of the snow inside the basin. All else in it is as it was.
- `deep_cut`, Camp Branch and Arrowwood: with a cut depth of 0.95 x soil
  depth, the default of this package, for the 0.10 m that they have.

They run for the steps that the runs of this package have, one less than
their INPUT files say, and write their state at the end. Every run is made a
second time from the state at its own end, and this second pass is compared.
Those of Chiwawa that have a limit are made a third time, to see whether the
start still matters.

Criteria:

- A second build writes the same files, but for the time of writing.
- Every rule of wader has an outcome for every input, before DHSVM runs. The
  errors are those that are expected and no others. The places that it names
  for water that reaches no channel are those of the manifest.
- DHSVM ends with status 0 and has a record for every step and no number that
  is none. The mass error is at most 0.2 mm in the runs of this package that
  have a limit. For the case that they are compared with it is only given:
  mass_error.py shows that it is DHSVM's own rounding.
- The flow volume of `values` is within the limits of that of `no_shadows` on
  Chiwawa and of `present` on the two others: for the whole period, each year
  and November to March, at the outlet and inside, with both engines. The
  first five days are left out.

The other comparisons have no limit. For Chiwawa a table says how much of the
difference is snow that PNNL's state files hold, and how much is water that
stays on the ground; another one follows that snow from month to month. Of
Camp Branch and Arrowwood, whose station files are not in this repository, the
tables have differences in percent only, and nothing of what wader says of
those files but errors.

43 runs of DHSVM of one to three years, four at a time, in about half an hour.
No other script may use CB_WORK, CHI_WORK or AR_WORK meanwhile: each of them
writes the maps there again when it starts, and DHSVM would read one that is
not finished.

Exit status 1 if a criterion fails; the script stops if a build or a run does
not end well.
"""

import argparse
import json
import os
import re
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))
sys.path.insert(0, str(HERE))

import t09_camp_branch_flows as cb  # noqa: E402
import t11_chiwawa_flows as chi  # noqa: E402
import t12_soil as t12  # noqa: E402
import t12_solus100 as solus  # noqa: E402
import t15_forcing as t15  # noqa: E402
import t16_input_set as t16  # noqa: E402
import wader_rules  # noqa: E402
from common import CHI, INTERIOR, map_cells, records  # noqa: E402
from stranded_water import outline  # noqa: E402

from casewright.dhsvm.directions import dhsvm_targets  # noqa: E402
from casewright.grid import RegularGrid  # noqa: E402
from casewright.routing import ENGINES  # noqa: E402
from casewright.standard_case import read_case  # noqa: E402

LEFT_OUT = timedelta(days=5)
MASS_ERROR = 0.2            # mm
PASSES = ("first", "second", "third")
SECOND, THIRD = PASSES[1:]
STRANDED = "DHSVM-NET-014"
OUTSIDE = -9999             # in a map of a state, a cell outside the basin
ARROWWOOD = cb.ROOT / "tests" / "fixtures" / "arrowwood" / "dem.tif"


# ----------------------------- the cases -------------------------------
class CampBranch(t16.CampBranch):
    task = "t18"
    streams = cb.STREAMS            # its present network
    reaches = {"2.90 km2": 22, "1.22 km2": 19, "0.28 km2": 3}
    limits = {"outlet": 5, "2.90 km2": 5, "1.22 km2": 5, "0.28 km2": 10}
    years = "2016", "2017", "2018"
    land_cover = 2015               # the last map before the fire of 2016
    made = {"values": 2, "tables": 2}           # what, and how many passes
    compared = (                    # the limits hold for the first of these
        ("values", "present", SECOND), ("values", "deep_cut", SECOND),
        ("present", "deep_cut", SECOND), ("tables", "values", SECOND))

    def folder_of(self, run):
        return self.runs / f"t18_{run}"

    def present_cases(self):
        """{name: INPUT file, folder of its states, number of passes}. Both
        write the flow of every reach."""
        found = {}
        for name, run in (("present", "old"), ("deep_cut", "old_soil")):
            cb.set_up(run)
            folder = cb.WORK / "runs" / run
            found[name] = (folder / "INPUT").read_text(), folder / "state", 2
        return found

    def names(self):
        """The columns of the flow of a present case for each point. The
        present network has two outlets."""
        ends = [f"r{f[0]}" for _, f in records(
            self.streams / "stream.network.dat") if f[5] == "0"]
        return {"outlet": ends, **{point: [f"r{reach}"] for point, reach
                                   in self.reaches.items()}}


class Arrowwood(t16.Basin):
    """The case `new_S4h` of tier_e_network_orientation_2026_09_22.md. It has
    the form of Camp Branch's, and the same pipeline made its maps."""

    name, task = "arrowwood", "t18"
    # Taken from the maps, before any run: the reaches of ten cells or more
    # along which both new networks run in all cells but one at most, and above
    # which the area, by DHSVM's own directions, is within 3%.
    reaches = {"1.65 km2": 17, "0.71 km2": 15, "0.13 km2": 1}
    limits = {"outlet": 5, "1.65 km2": 5, "0.71 km2": 5, "0.13 km2": 10}
    years = CampBranch.years
    maps = CampBranch.maps
    made = {"values": 2}
    compared = (
        ("values", "present", SECOND), ("values", "deep_cut", SECOND),
        ("present", "deep_cut", SECOND))
    files = {("TERRAIN", "DEM File"): "dem.bin",
             ("TERRAIN", "Basin Mask File"): "mask.bin",
             ("SOILS", "Soil Map File"): "soil.bin",
             ("SOILS", "Soil Depth File"): "soildepth.bin",
             ("VEGETATION", "Vegetation Map File"): "veg.bin"}
    names, folder_of = CampBranch.names, CampBranch.folder_of
    tables = t15.CampBranch.tables

    def __init__(self):
        case, work = (Path(os.environ[name]).expanduser().resolve()
                      for name in ("AR_CASE", "AR_WORK"))
        self.runs, self.folder = work / "runs", work / self.task
        self.streams = case / "DHSVM_input_streams"
        self.states = case / "modelstate"
        maps = t16.empty(work / "maps")
        text = Path(os.environ["AR_INPUT"]).read_text()
        for (section, key), name in self.files.items():
            shutil.copy(case / "DHSVM_input_binaries" / name, maps)
            text = t12.set_entry(text, section, key, maps / name)
        self.text = t12.set_entry(text, "METEOROLOGY", "Station File 1",
                                  Path(os.environ["AR_MET"]).resolve())
        self.grid = self.present_grid()
        self.mask = np.fromfile(maps / "mask.bin", "u1").reshape(
            self.grid.shape) > 0
        self.dem = np.fromfile(maps / "dem.bin", "<f4").reshape(
            self.grid.shape)
        self.soil_map = maps / "soil.bin"
        self.depth_file = maps / "soildepth.bin"
        for name in ("soil.bin", "veg.bin"):    # as in cb.prepare()
            classes = np.fromfile(maps / name, "u1")
            classes[classes == 0] = 1
            classes.tofile(maps / name)
        self.prepare()

    def present_grid(self):
        """The grid of the case. The DEM of the fixture has it, with
        cb.MARGIN more cells on every side; INPUT gives fewer digits."""
        area = t12.entries(self.text, "AREA")
        rows, cols = (int(area[f"Number of {name}"])
                      for name in ("Rows", "Columns"))
        with rasterio.open(ARROWWOOD) as src:
            inside = [(cb.MARGIN, cb.MARGIN + size) for size in (rows, cols)]
            grid = RegularGrid.from_transform(
                src.crs, src.window_transform(inside), (rows, cols))
            around = src.shape == (rows + 2 * cb.MARGIN,
                                   cols + 2 * cb.MARGIN)
        told = [float(area[key]) for key in (
            "Extreme West", "Extreme North", "Grid spacing")]
        if not around or not np.allclose(
                [grid.west, grid.north, grid.dx], told, rtol=0, atol=0.01):
            raise SystemExit(f"{ARROWWOOD} does not lie on the grid of the "
                             "case")
        return grid

    def terrain(self, folder, engine="pyflwdir"):
        """As in cb.configuration(), with the outline of the mask."""
        found = {key: value for key, value in cb.configuration(
            folder, engine).items() if key in (
                "grid", "dem", "routing", "channels")}
        found["dem"]["path"] = str(ARROWWOOD)
        found["grid"]["resolution"] = self.grid.dx
        return {**found, "basin": {"polygon": outline(
            self.mask, self.grid, folder / "basin.gpkg")}}

    def present_cases(self):
        """As in CampBranch."""
        found = {}
        for name in ("present", "deep_cut"):
            folder, text = t16.empty(self.folder / name), self.text
            for kind in ("Map", "Network", "Class"):
                path = folder / f"stream.{kind.lower()}.dat"
                rows = cb.data_lines(self.streams / path.name)
                for row in rows:
                    if kind == "Network":       # every reach is written
                        row[6:] = "SAVE", f'"r{row[0]}"'
                    if kind == "Map" and name == "deep_cut":
                        soil = self.depth[int(row[1]), int(row[0])]
                        row[4] = f"{0.95 * soil:.4f}"
                path.write_text("".join(" ".join(row) + "\n"
                                        for row in rows))
                text = t12.set_entry(text, "ROUTING", f"Stream {kind} File",
                                     path)
            found[name] = text, self.states, 2
        return found


class Chiwawa(t16.Chiwawa):
    task = "t18"
    streams = CHI / "input"
    reaches = dict(zip(("259 km2", "113 km2", "30 km2"), INTERIOR))
    limits = dict(zip(("outlet", *reaches), chi.LIMITS.values()))
    years = ()                      # the period is one year
    land_cover = 1985               # the first map that there is
    made = {"values": 3, "end": 2, "tables": 2}
    compared = (
        ("values", "no_shadows", SECOND), ("values", "no_shadows", THIRD),
        ("values", "no_old_snow", SECOND),
        ("no_old_snow", "no_shadows", SECOND),
        ("values", "present", SECOND), ("end", "values", SECOND),
        ("end", "no_shadows_end", SECOND), ("tables", "values", SECOND))

    def folder_of(self, run):
        return self.runs / f"t18_{run}"

    def present_cases(self):
        """As in CampBranch; the points of chi.INTERIOR write their flow."""
        bare = t12.set_entry(self.text, "OPTIONS", "Shading", "FALSE")
        states = CHI / "modelstate"
        return {"present": (self.text, states, 2),
                "no_shadows": (bare, states, 3),
                "no_old_snow": (bare, self.without_snow(states), 2),
                "no_shadows_end": (t12.set_entry(
                    bare, "METEOROLOGY", "Met File Path",
                    f"{self.moved_tables()}/"), states, 2)}

    def without_snow(self, states):
        """PNNL's first state with no snow in the basin."""
        folder = t16.empty(self.folder / "no_old_snow")
        for path in states.glob(f"*.State.{self.tag(self.start)}*"):
            shutil.copy(path, folder)
        path, = folder.glob("Snow.State.*")
        maps = np.fromfile(path, "<f4").reshape(-1, *self.mask.shape)
        maps[:, self.mask > 0] = 0
        maps.tofile(path)
        return folder

    def moved_tables(self):
        """PNNL's tables with every stamp one step earlier, from the start of
        the run on."""
        folder = t16.empty(self.folder / "moved")
        for path in sorted((CHI / "LivnehForcing").iterdir()):
            lines = []
            for line in path.read_text().splitlines():
                stamp, numbers = line.split(maxsplit=1)
                time = datetime.strptime(stamp, "%m/%d/%Y-%H") - self.step
                if time >= self.start:
                    lines.append(f"{time:%m/%d/%Y-%H} {numbers}")
            (folder / path.name).write_text("\n".join(lines) + "\n")
        return folder

    def names(self):
        return {"outlet": ["Chiwawa"], **{
            point: [INTERIOR[reach]] for point, reach in self.reaches.items()}}


# ----------------------------- the runs --------------------------------
def present_runs(basin, name, text, states, passes):
    """Run a present case from its own state, and again from the state at the
    end of the run before; return {pass: its folder}."""
    start, end = t12.section(text, "OUTPUT")
    text = text[:start] + "\n".join([
        "Output Directory = output/", "Initial State Directory = state/",
        "Number of Output Pixels = 0", "Number of Model States = 1",
        f"State Date 1 = {basin.last:%m/%d/%Y-%H}",
        "Number of Map Variables = 0", "Number of Image Variables = 0",
        "Number of Graphics = 0", ""]) + text[end:]
    text = t12.set_entry(text, "TIME", "Model End",
                         f"{basin.last - basin.step:%m/%d/%Y-%H}")
    found, tag = {}, basin.tag(basin.start)
    for number in PASSES[:passes]:
        folder = t16.empty(basin.folder_of(f"{name}_{number}"))
        (folder / "output").mkdir()
        (folder / "state").mkdir()
        for path in states.glob(f"*.State.{tag}*"):
            shutil.copy(path, folder / "state" / path.name.replace(
                tag, basin.tag(basin.start)))
        (folder / "INPUT").write_text(text)
        found[number] = t16.finished(folder)
        states, tag = folder / "output", basin.tag(basin.last)
    return found


def configuration(basin, engine, what):
    """The configuration of a case that this package makes, and a folder for
    it."""
    folder, data = t16.from_the_start(basin, engine, f"{what}_first")
    data["models"]["dhsvm"]["output"] = {"streamflow": "all"}
    if what == "end":
        data["forcing"]["stamp"] = "end"
    if what == "tables":
        data["case"]["cache_dir"] = str(basin.folder / "cache")
        data["soil"] = {
            "map": "solus100", "missing_in_basin": "nearest",
            **{key: data["soil"][key] for key in ("layers_m", "depth")}}
        data["vegetation"] = {"map": "nlcd", "year": basin.land_cover}
    return folder, data


def made_runs(basin, engine, what, passes):
    """Build a case, ask wader and run DHSVM; and again from the state at the
    end of the run before. Returns {pass: folder of the run}, what wader says
    of each input, and how a second build compares with the first."""
    folder, data = configuration(basin, engine, what)
    found, said, before = {}, {}, None
    for number in PASSES[:passes]:
        if before:
            folder = t16.empty(basin.folder / f"{engine}_{what}_{number}")
            data["case"]["output_dir"] = str(folder / "out")
            data["models"]["dhsvm"]["start"] = {
                "folder": str(found[before] / "output"),
                "stamp": basin.tag(basin.last)}
        path = folder / "case.yaml"
        path.write_text(yaml.safe_dump(data))
        made, _ = t16.build(path)
        if not before:
            one = made.parent.rename(folder / "first_build")
            made, _ = t16.build(path)
            files = solus.compared(basin, one, made.parent)
        said[number] = wader_rules.results(made)
        found[number], before = t16.finished(made), number
    return found, said, files


# ----------------------------- the networks ----------------------------
def along(reference, cells):
    """The reach that runs along another one, as in chi.match(): that with
    the most of its cells within one cell; and how many these are."""
    reference = np.array(reference)
    near = {reach: int((np.abs(reference[:, None] - own[None]).max(-1).min(1)
                        <= 1).sum()) for reach, own in cells.items()}
    best = max(near, key=near.get)
    if near[best] < len(reference) / 2:
        raise SystemExit("no reach runs along one of the present network")
    return best, near[best]


def present_network(basin):
    """The cells of each reach of the present case, and the reach below it."""
    return map_cells(basin.streams / "stream.map.dat"), {
        int(f[0]): int(f[5]) for _, f in records(
            basin.streams / "stream.network.dat")}


def cells_above(dem, mask, spacing, cells, below, reaches):
    """The cells whose water comes to each of these reaches, {point: mask}:
    those that DHSVM's own directions lead to it or to a reach above it."""
    reach_at = {row * mask.shape[1] + col: reach
                for reach, places in cells.items() for row, col in places}
    target = dhsvm_targets(dem, mask, spacing)
    own = {}
    for cell in np.flatnonzero(mask):
        at, seen = cell, set()
        while at not in reach_at and at not in seen:
            seen.add(at)
            at = target[at]
        own.setdefault(reach_at.get(at), []).append(cell)
    found = {point: np.zeros(mask.shape, bool) for point in reaches}
    for reach in cells:
        at = reach
        while at in below:
            for point, wanted in reaches.items():
                if at == wanted:
                    found[point].flat[own.get(reach, [])] = True
            at = below[at]
    return found


def shift(basin, grid):
    """What the row and the column of a cell of this grid lack to those that
    it has in the grid of the present case."""
    return np.array([round((basin.grid.north - grid.north) / grid.dy),
                     round((grid.west - basin.grid.west) / grid.dx)])


def points_of(basin, folder, above):
    """The reaches of a built case at the compared points, {point: number},
    and rows that describe them. ``above`` has the cells above each point of
    the present case. Of a new reach the rows have the drainage area of its
    network and, of DHSVM's own directions, the area whose water comes to
    it."""
    case = read_case(folder.parent / "standard_case")
    network, grid = case.network, case.grid
    table = network.channel_cells
    cells = {reach: table.loc[own, ["row", "col"]].to_numpy() for reach, own
             in table.groupby("reach_id").groups.items()}
    present, _ = present_network(basin)
    found, near = {}, {}
    for point, reach in basin.reaches.items():
        found[point], near[point] = along(present[reach], {
            own: places + shift(basin, grid) for own, places
            in cells.items()})
    size = basin.grid.dx**2 / 1e6                   # km2 of a cell
    before = {point: mask.sum() * size for point, mask in above.items()}
    reaches = network.reaches.set_index("reach_id")
    outlet, = network.outlets.itertuples()
    after = {"outlet": outlet.drainage_area / 1e6, **{
        point: reaches.drainage_area[reach] / 1e6
        for point, reach in found.items()}}
    comes = {point: mask.sum() * size for point, mask in cells_above(
        case.fields["elevation"].values,
        case.fields["basin_mask"].values == 1, grid.dx, cells,
        reaches.downstream_id.to_dict(), found).items()}
    return found, [{
        "point": point, "present_reach": basin.reaches.get(point, ""),
        "its_cells": len(present[basin.reaches[point]]) if point in found
        else "", "new_reach": found.get(point, ""),
        "cells_along_the_new_one": near.get(point, ""),
        "present_km2": round(before[point], 3),
        "new_km2": round(after[point], 3),
        "difference_pct": t12.percent(after[point], before[point]),
        **({"new_by_dhsvm_km2": round(comes[point], 3),
            "by_dhsvm_pct": t12.percent(comes[point], before[point])}
           if point in found else {})}
        for point in basin.limits]


def case_row(basin, engine, folder):
    """The size of a built case and of the present one, the place of the
    outlet in the grid of the present one, and the water that reaches no
    channel."""
    case = read_case(folder.parent / "standard_case")
    lost = manifest(folder)["found"]
    outlet, = case.network.outlets.itertuples()
    row, col = (outlet.row, outlet.col) + shift(basin, case.grid)
    return {"basin": basin.name, "engine": engine,
            "basin_cells": lost["basin_cells"],
            "basin_cells_now": int(basin.mask.sum()),
            "reaches": len(case.network.reaches),
            "reaches_now": len(present_network(basin)[0]),
            "channel_cells": len(case.network.channel_cells),
            "outlets": len(case.network.outlets),
            "outlet_row": int(row), "outlet_col": int(col),
            "cells_without_a_channel": lost["stranded_cells"],
            "in_pct_of_the_basin": round(100 * lost["stranded_share"], 2),
            "places": len(lost["places"])}


def manifest(folder):
    """What the build found of water that reaches no channel."""
    path = folder.parent / "standard_case" / "manifest.json"
    return json.loads(path.read_text())["checks"]["dhsvm.stranded_water"]


# ----------------------------- wader -----------------------------------
def told_places(folder, said):
    """Whether wader and the manifest name the same places."""
    own = {(place["x"], place["y"], place["cells"],
            place["cells_in_the_loop"])
           for place in manifest(folder)["found"]["places"]}
    result, = (item for item in said if item["rule"]["id"] == STRANDED)
    return own == {(round(item["where"]["x"], 1), round(item["where"]["y"], 1),
                    item["values"]["water_of_cells"], item["values"]["cells"])
                   for item in result["findings"]}


def wader_rows(basin, engine, what, number, folder, said):
    """A row for the input of a run, rows for the rules that find something
    in it, and what is not as expected."""
    stamp = "end" if what == "end" else "start"
    rows = wader_rules.rows(basin.name, said)
    place = {"basin": basin.name, "run": f"{engine}_{what}", "pass": number}
    wrong = [f"{basin.name}, {engine}_{what}, {number} pass: {text}"
             for text in wader_rules.problems(rows, basin.name, engine,
                                              stamp)]
    if not told_places(folder, said):
        wrong.append(f"{basin.name}, {engine}_{what}, {number} pass: wader "
                     "names other places than the manifest")
    known = wader_rules.expected(basin.name, engine, stamp)
    line = {**place, "rules": len(rows),
            "errors": sum(row["errors"] for row in rows),
            "expected_errors": sum(errors for errors, _ in known.values()),
            "warnings_without_the_station_files": sum(
                row["warnings"] for row in rows
                if row["rule"] not in wader_rules.OF_THE_STATION_FILES)}
    return line, [{**place, **{key: row[key] for key in (
        "rule", "errors", "warnings", "summary")}} for row in rows
        if row["errors"] or row["warnings"] not in (
            0, wader_rules.NOT_GIVEN)], wrong


# ----------------------------- the results -----------------------------
def run_row(basin, run, number, folder):
    """How a run ended."""
    wanted = pd.date_range(basin.start, basin.last - basin.step,
                           freq=basin.step)
    output = folder / "output"
    steps = t16.records_of(output / "Mass.Balance", "%m/%d/%Y-%H:%M:%S", 1)
    return {"basin": basin.name, "run": run, "pass": number,
            "steps": len(steps),
            "from_the_first_to_the_last":
                "yes" if steps.equals(wanted) else "no",
            "files_with_nan": sum(bool(re.search(
                r"(?i)\b-?(nan|inf)\b", path.read_text()))
                for path in output.iterdir() if path.suffix != ".bin"),
            "mass_error_mm": balance(folder)["mass_error_mm"]}


def balance(folder):
    """The water balance of the run, mm."""
    text = (folder / "output" / "Mass.Final.Balance").read_text()
    return {column: float(re.search(
        rf"(?m)^\s*{re.escape(name)}\s*\.+\s+(\S+)", text)[1])
        for name, column in chi.BALANCE.items()}


def state_map(basin, folder, kind, layer, at_the_end):
    """A map of the state from which a run starts or that it writes at its
    end. The water of the snow is the third of the snow, and the water on the
    ground the last of the soil, both in m (source: StoreModelState.c:287,
    455)."""
    place, time = (("output", basin.last) if at_the_end
                   else ("state", basin.start))
    return np.fromfile(folder / place / f"{kind}.State.{basin.tag(time)}.bin",
                       "<f4").reshape(-1, *basin.mask.shape)[layer].astype(
                           float)


def balance_row(basin, run, number, folder):
    """The water balance of a run, and the snow that it starts with."""
    snow = state_map(basin, folder, "Snow", 2, False)
    return {"run": run, "pass": number, "initial_snow_mm": round(float(
        1000 * snow[snow != OUTSIDE].mean()), 3), **balance(folder)}


def flow_at(folder, names):
    """The flow at the compared points, m3 in each step; ``names`` has the
    columns that make up the flow of a point."""
    flow = t16.flow(folder)
    return pd.DataFrame({point: flow[columns].sum(axis=1)
                         for point, columns in names.items()})


def pairs(basin):
    """What is compared, as (run, against, pass, whether it has a limit), with
    each engine where a run is made by this package."""
    found = {}
    for i, (run, against, number) in enumerate(basin.compared):
        for engine in ENGINES:
            names = [f"{engine}_{name}" if name in basin.made else name
                     for name in (run, against)]
            found[*names, number] = i == 0
    return [(*pair, limited) for pair, limited in found.items()]


def flow_rows(basin, flows, folders):
    """The flow of one run against that of another in the same pass, % of the
    other."""
    rows = []
    for run, against, number, limited in pairs(basin):
        new, old = flows[run, number], flows[against, number]
        for point, limit in basin.limits.items():
            rows.append({
                "basin": basin.name, "run": run, "against": against,
                "pass": number, "point": point,
                "limit_pct": limit if limited else "",
                **t12.change(new[point], old[point]),
                **{f"{year}_pct": t12.percent(new[point][year].sum(),
                                              old[point][year].sum())
                   for year in basin.years},
                "evapotranspiration_pct": t12.percent(*(
                    balance(folders[name, number])["et_mm"]
                    for name in (run, against))) if point == "outlet"
                else ""})
    return rows


def month_rows(basin, flows):
    """The same for each month, for the runs with the values of the case."""
    rows = []
    for run, against, number, _ in pairs(basin):
        if run.endswith("_values"):
            new, old = (t16.monthly(flows[name, number], basin.step)
                        for name in (run, against))
            rows += [{"basin": basin.name, "run": run, "against": against,
                      "pass": number, "point": point, "month": month,
                      "difference_pct": t12.percent(new[point][month],
                                                    old[point][month])}
                     for point in basin.limits for month in new.index]
    return rows


def part_rows(basin, whole, folders, above):
    """What the difference from PNNL's case without shadows consists of, in
    mm over the cells above each point: snow that the state at the start of a
    run holds and that at its end does not, and water that stays on the
    ground. The time is that between the two states, with the first days."""
    def lost(run, number, *which):
        folder = folders[run, number]
        return (state_map(basin, folder, *which, False)
                - state_map(basin, folder, *which, True))
    rows = []
    for run, against, number, _ in pairs(basin):
        if against != "no_shadows":
            continue
        snow, ground = (lost(run, number, *which) - lost(
            against, number, *which) for which in (("Snow", 2), ("Soil", -1)))
        for point, cells in above.items():
            new, old = (1000 * whole[name, number][point].sum() / (
                cells.sum() * basin.grid.dx**2) for name in (run, against))
            parts = [1000 * part[cells].mean() for part in (snow, ground)]
            rest = new - old - sum(parts)
            rows.append({
                "run": run, "against": against, "pass": number,
                "point": point, "against_mm": round(old, 2),
                "difference_mm": round(new - old, 2),
                "snow_of_the_first_state_mm": round(parts[0], 2),
                "stays_on_the_ground_mm": round(parts[1], 2),
                "rest_mm": round(rest, 2),
                "rest_pct": round(100 * rest / old, 2)})
    return rows


def old_snow_rows(folders):
    """What PNNL's case without shadows has more than the same case without
    the snow of its first state, in mm over the basin: at the end of each
    month as snow, in the soil, and elsewhere (on the ground, on the canopy
    and on its way between the cells); and in each month as water that comes
    to the channels and that goes into the air."""
    rows = []
    for number in PASSES[:2]:
        with_it, without = (1000 * pd.read_csv(
            folders[run, number] / "output" / "Mass.Balance", sep=r"\s+",
            index_col=0) for run in ("no_shadows", "no_old_snow"))
        more = with_it - without
        months = more.groupby(pd.to_datetime(
            more.index, format="%m/%d/%Y-%H:%M:%S").strftime("%Y-%m"))
        end, total = months.last(), months.sum()
        rows += [{
            "pass": number, "month": month,
            "snow_mm": round(end.Swq[month], 2),
            "soil_mm": round(end.TotSoilMoist[month], 2),
            "elsewhere_mm": round(sum(end.loc[month, [
                "IExcess(m)", "CanopyInt", "SatFlow"]]), 2),
            "to_the_channels_mm": round(total.ChannelInt[month], 2),
            "to_the_air_mm": round(
                total.TotalET[month] - total.SnowVaporFlux[month]
                - total.CanopySnowVaporFlux[month], 2)}
            for month in end.index]
    return rows


def start_rows(basin, flows):
    """Each pass against the next one: whether the start still matters."""
    return [{"basin": basin.name, "run": run, "pass": number,
             "against": following, "point": point,
             **{key: value for key, value in t12.change(
                 flow[point], flows[run, following][point]).items()
                if key in ("all_pct", "nov_mar_pct")}}
            for (run, number), flow in flows.items()
            for following in PASSES[PASSES.index(number) + 1:][:1]
            if (run, following) in flows for point in basin.limits]


def failures(tables, wrong, basins):
    """The criteria that are not met."""
    failed = list(wrong)
    failed += [f"{row['basin']}, {row['run']}: {row['not_the_same']} of "
               f"{row['files']} files of a second build are not the same"
               for row in tables["second_build"]
               if not row["files"] or row["not_the_same"]]
    failed += [f"{row['basin']}, {row['run']}, {row['pass']} pass: "
               f"{row['steps']} steps, {row['files_with_nan']} files with "
               "nan" for row in tables["runs"]
               if row["from_the_first_to_the_last"] != "yes"
               or row["files_with_nan"]]
    limited = [row for row in tables["flow_change"] if row["limit_pct"]]
    held = {(row["basin"], row["run"]) for row in limited}
    failed += [f"{row['basin']}, {row['run']}, {row['pass']} pass: the mass "
               f"error is {row['mass_error_mm']} mm" for row in tables["runs"]
               if (row["basin"], row["run"]) in held
               and not abs(row["mass_error_mm"]) <= MASS_ERROR]
    failed += [f"{row['basin']}, {row['run']}, {row['point']}: {key} is "
               f"{value}, the limit {row['limit_pct']}" for row in limited
               for key, value in row.items()
               if re.fullmatch(r"(all|nov_mar|\d{4})_pct", key)
               and not abs(value) <= row["limit_pct"]]
    if len(limited) != sum(len(ENGINES) * len(basin.limits)
                           for basin in basins):
        failed.append(f"{len(limited)} places have a limit")
    return failed


def started(pool, basin):
    """Begin with every run of a basin; return {name of the run: its job}."""
    return {**{name: pool.submit(present_runs, basin, name, *case)
               for name, case in basin.present_cases().items()},
            **{f"{engine}_{what}": pool.submit(made_runs, basin, engine, what,
                                               passes)
               for what, passes in basin.made.items() for engine in ENGINES}}


def tables_of(basin, runs):
    """The tables of a basin from what its runs return, and what wader says
    that is not expected."""
    folders, whole, wrong = {}, {}, []
    tables = {name: [] for name in ("cases", "points", "second_build",
                                    "wader", "findings")}

    def add(run, found, names):
        for number, folder in found.items():
            folders[run, number] = folder
            whole[run, number] = flow_at(folder, names)
    above = {"outlet": basin.mask > 0, **cells_above(
        basin.dem, basin.mask > 0, basin.grid.dx, *present_network(basin),
        basin.reaches)}
    made = {f"{engine}_{what}" for engine in ENGINES for what in basin.made}
    for run, found in runs.items():
        if run not in made:
            add(run, found, basin.names())
    for engine in ENGINES:
        first = runs[f"{engine}_values"][0]["first"]
        reaches, rows = points_of(basin, first, above)
        tables["points"] += [{"basin": basin.name, "engine": engine, **row}
                             for row in rows]
        tables["cases"].append(case_row(basin, engine, first))
        names = {"outlet": ["outlet_1"], **{
            point: [f"reach_{reach}"] for point, reach in reaches.items()}}
        for what in basin.made:
            run = f"{engine}_{what}"
            found, said, files = runs[run]
            add(run, found, names)
            tables["second_build"].append({
                "basin": basin.name, "run": run, "files": len(files),
                "byte_for_byte": sum(
                    (row["same"], row["compared"]) == ("yes", "byte for byte")
                    for row in files),
                "not_the_same": sum(row["same"] != "yes" for row in files)})
            for number, folder in found.items():
                line, findings, unlike = wader_rows(
                    basin, engine, what, number, folder, said[number])
                tables["wader"].append(line)
                tables["findings"] += findings
                wrong += unlike
    tables["runs"] = [run_row(basin, *run, folder)
                      for run, folder in folders.items()]
    flows = {run: flow[basin.start + LEFT_OUT:]
             for run, flow in whole.items()}
    tables["flow_change"] = flow_rows(basin, flows, folders)
    tables["flow_change_monthly"] = month_rows(basin, flows)
    tables["starts"] = start_rows(basin, flows)
    if basin.name == "chiwawa":         # its forcing is public
        tables["flow_change_parts"] = part_rows(basin, whole, folders, above)
        tables["old_snow"] = old_snow_rows(folders)
        tables["water_balance"] = [
            balance_row(basin, *run, folder) for run, folder in
            folders.items()]
    return tables, wrong


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    known = {kind.name: kind                # the long runs first
             for kind in (Chiwawa, CampBranch, Arrowwood)}
    parser.add_argument("basins", nargs="*", metavar="BASIN",
                        help=f"one or more of {', '.join(known)}; all "
                        "without it")
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    if set(args.basins) - set(known):
        parser.error(f"the basins are {', '.join(known)}")

    basins = [kind() for name, kind in known.items()
              if name in (args.basins or known)]
    with ThreadPoolExecutor(4) as pool:
        jobs = [started(pool, basin) for basin in basins]
        done = [{run: job.result() for run, job in own.items()}
                for own in jobs]
    tables, wrong = {}, []
    for basin, runs in zip(basins, done):
        own, unlike = tables_of(basin, runs)
        wrong += unlike
        for name, rows in own.items():
            tables.setdefault(name, []).extend(rows)

    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).fillna("").to_string(
            index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(rows).to_csv(args.write / f"{name}.csv",
                                      index=False, lineterminator="\n")
    failed = failures(tables, wrong, basins)
    print("\n" + ("\n".join(failed) or "all criteria are met"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
