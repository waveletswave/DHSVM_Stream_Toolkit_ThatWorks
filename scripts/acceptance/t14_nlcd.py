"""Vegetation classes from Annual NLCD, on Camp Branch and Chiwawa (T14).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    python scripts/acceptance/t14_nlcd.py [--write FOLDER]

It needs the network: the maps of Annual NLCD are on www.mrlc.gov, and those
of SOLUS100, from which part 3 has its soil, on storage.googleapis.com.

Part 1, the values that the package has for the classes, on the soil layers
of both cases and of the example of `casewright init`. In every canopy layer
the roots add up to 1, no overstory is without leaves in a month, no leaf
area index is above 8, and each value has its source.

Part 2, the classes of the grids that DHSVM has now, in several years.

- Every cell of the grid has a class.
- In 2025 the shares of the basin are, to 0.1 percentage points, those that
  were measured for issue #54 on 2026-12-26 with other code.
- Every cell has the class that the map has at the centre of the cell, whose
  place is computed here point by point.
- The server has a second service, for looking at the map, which gives the
  class at a point. Asked for the centres of 250 cells spread over the grid,
  it names the class that the case has.

Part 3, both basins from the start with `casewright build`, as in
t12_solus100.py: the soil classes from SOLUS100 and the vegetation from Annual
NLCD of 2025, both with the values of the package where the case has none of
its own.

- None of wader's rules has a finding.
- A second build that finds no network writes the same case and the same
  input for DHSVM from what the first one kept. Without the land cover that
  was kept it stops.
- DHSVM runs to the end.

Part 4, the present DHSVM input with only the vegetation map and the section
[VEGETATION] from this package.

- `every_class`: the sixteen classes in turn, one cell after the other.
  DHSVM runs to the end, and wader's rules for the maps have no finding.
- The land cover of two years: for Camp Branch the last one before and the
  first one after the fire of 2016, for Chiwawa the first and the
  last one that there is. DHSVM runs to the end. The flows are compared with
  those of the present vegetation and reported without a limit, because the
  values differ on purpose. Each run starts once from the state of the case
  and once from its own state after a year, as in t14_vegetation.py.

Part 5, one value exchanged, to see how much of the difference is its work:
the least resistance of the grassland that the map of 2017 has on Camp
Branch, where that of 2015 has forest, and that of the evergreen forest of
Chiwawa. Reported without a limit.

Part 6, forests and herbs with the least resistance from one source, for
each of three sources, and the forests with the threshold of the soil
moisture that the case of Camp Branch has for its trees. On Camp Branch the
map of 2017 is compared with that of 2015, both with the same values, and on
Chiwawa that of 2025 with the present vegetation. Reported without a limit.

Parts 5 and 6 say what another map does to the flow, and that is not what the
fire of 2016 did. The map has grassland there, whatever the fire left: bare
soil, trees that lived on, sprouts. The burn classes of t14_vegetation.py are
for these.

32 runs of DHSVM, four at a time, about 25 minutes. Of Camp Branch, whose
station file is not in this repository, the tables have differences in
percent only.

Exit status 1 if a criterion fails; the script stops if a build or a run does
not end well.
"""

import argparse
import json
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

for needed in ("CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK"):
    if needed not in os.environ:
        raise SystemExit(f"set {needed}; see the head of this file")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
import yaml  # noqa: E402
from pyproj import Transformer  # noqa: E402
from rasterio.transform import rowcol  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))

import t12_soil as t12  # noqa: E402
import t12_solus100 as solus  # noqa: E402
import t14_vegetation as t14  # noqa: E402
import t16_input_set as t16  # noqa: E402

from casewright import nlcd  # noqa: E402
from casewright.config import template_text  # noqa: E402
from casewright.downloads import fetched  # noqa: E402
from casewright.standard_case import read_case  # noqa: E402

LATEST = 2025
# Percent of the basin of the present case in that year, as issue #54 has it
# for the largest classes; measured on 2026-12-26 with other code.
MEASURED = {
    "camp_branch": {"deciduous_forest": 78.5, "shrub": 12.5,
                    "mixed_forest": 9.0},
    "chiwawa": {"evergreen_forest": 71.6, "shrub": 13.6, "barren": 5.2,
                "grassland": 4.8, "woody_wetland": 2.9}}
YEARS = {"camp_branch": (2015, 2017), "chiwawa": (1985, LATEST)}
MARGIN = 0.1                # percentage points
LARGEST_LEAF_AREA = 8
POINTS = 250                # cells whose class the server is asked for
# Year, class, canopy layer and the values that are tried in the place of the
# table's (s/m). For grass: that of Noah's table; the mean over grassland
# whose fluxes were measured (Alfieri et al. 2008); that of all natural
# vegetation, trees among it (Kelliher et al. 1995); and that of the
# understory in PNNL's Chiwawa example. For evergreen forest: that of the
# trees of the same example.
TRIED = {"camp_branch": (2017, "grassland", "understory", (40, 96, 170, 200)),
         "chiwawa": (LATEST, "evergreen_forest", "overstory", (666,))}
# Part 6: a value, and what the classes have in the place of the table's.
FORESTS = "deciduous_forest", "evergreen_forest", "mixed_forest"
SETS = {
    "table": ("minimum_resistance", {}),
    # 6 mm/s, the mean of the largest conductance of a leaf in all natural
    # vegetation, trees and herbs together (Kelliher et al. 1995, page 8)
    "one_mean": ("minimum_resistance", dict.fromkeys(
        (*FORESTS, "woody_wetland", "grassland", "pasture",
         "herbaceous_wetland"), 170)),
    # the forests too with the means of the same paper by type of vegetation:
    # 4.6 mm/s in temperate deciduous forest and 5.7 in conifers (Table 1);
    # mixed forest has the mean of the two
    "by_type": ("minimum_resistance", {
        "deciduous_forest": 217, "evergreen_forest": 175,
        "mixed_forest": 194, "woody_wetland": 217}),
    # Zhou et al. (2006), a table for models of evaporation
    "zhou": ("minimum_resistance", {
        **dict.fromkeys(FORESTS, 150), "woody_wetland": 65,
        "grassland": 115, "pasture": 115, "herbaceous_wetland": 65,
        "crops": 90}),
    # the table, and the trees with the threshold of the case Camp Branch
    "threshold": ("moisture_threshold", dict.fromkeys(FORESTS, 0.15)),
}
# On Chiwawa the table has the threshold of the case already.
SETS_OF = {"camp_branch": tuple(SETS), "chiwawa": tuple(SETS)[:-1]}
PRESENT, FROM_THE_START = "the present one", "from the start"
VIEW = nlcd.ADDRESS.removesuffix("wcs") + "wms"
SEEN = 101                  # cells that the view of a point has, of 1 cm


class CampBranch(t16.CampBranch):
    task = "t14_nlcd"
    folder_of = t12.CampBranch.folder_of        # that of a run of part 4


class Chiwawa(t16.Chiwawa):
    task = "t14_nlcd"
    folder_of = t12.Chiwawa.folder_of
    points = t12.Chiwawa.points


# ----------------------------- the values ------------------------------
def value_rows(basins):
    """Every value of the table with its source. The roots are given for the
    soil layers of each case, the other values once."""
    soils = {"example": yaml.safe_load(template_text())["soil"]["layers_m"],
             **{basin.name: basin.soil["layers_m"] for basin in basins}}
    rows = []
    for case, layers in soils.items():
        for name, canopy in nlcd.table(layers).items():
            if not canopy and case == "example":
                rows.append({"class": name, "canopy_layer": "none",
                             **dict.fromkeys(("value", "soil_layers_m",
                                              "numbers", "source"), "")})
            rows += [{
                "class": name, "canopy_layer": layer, "value": value,
                "soil_layers_m": " ".join(map(str, layers))
                if value == "root_fraction" else "",
                "numbers": " ".join(map(str, np.atleast_1d(numbers))),
                "source": source}
                for layer, values in canopy.items()
                for value, (numbers, source) in values.items()
                if value == "root_fraction" or case == "example"]
    return rows


# ----------------------------- the classes -----------------------------
def share_rows(name, grid, year, case):
    """How many cells of the grid and of the basin each class has."""
    numbers = case.fields["vegetation_class"].values
    inside = numbers[case.fields["basin_mask"].values == 1]
    return [{"basin": name, "grid": grid, "year": year, "class": item.name,
             "canopy": " and ".join(item.canopy) or "none",
             "cells": int((numbers == i).sum()),
             "of_the_cells_of_the_grid": numbers.size,
             "basin_cells": int((inside == i).sum()),
             "of_the_basin_pct": round(100 * float((inside == i).mean()), 2)}
            for i, item in enumerate(case.vegetation.classes, start=1)]


def class_at(x, y, year):
    """The number of the class at a point of the map, as the server shows it.
    The view is a metre wide: the server may take the corner of the cell of
    the view for the point."""
    half = SEEN / 200
    address = f"{VIEW}?" + urlencode({
        "service": "WMS", "version": "1.1.1", "request": "GetFeatureInfo",
        "layers": nlcd.COVERAGE, "query_layers": nlcd.COVERAGE, "styles": "",
        "srs": "EPSG:5070", "width": SEEN, "height": SEEN,
        "bbox": f"{x - half},{y - half},{x + half},{y + half}",
        "x": SEEN // 2, "y": SEEN // 2, "info_format": "application/json",
        "time": f"{year}-01-01T00:00:00.000Z"})
    for pause in (1, 3, 9, 0):
        said = fetched(address)
        if said.lstrip().startswith(b"{"):
            number, = json.loads(said)["features"][0]["properties"].values()
            return number
        time.sleep(pause)       # now and then an empty answer
    raise SystemExit(f"{address}: no class, but {said[:300]}")


def point_row(basin, year, case, cache):
    """The class of every cell against the one of the map at the centre of
    the cell, and that of some cells against what the server shows there;
    and how many of these would differ, at least, if the map that was fetched
    lay one cell off."""
    grid = basin.grid
    x, y = Transformer.from_crs(
        grid.crs, nlcd.MAP_CRS, always_xy=True).transform(
        *(place.ravel() for place in grid.centres(*np.indices(grid.shape))))
    with rasterio.open(nlcd.land_cover(grid, year, cache).path) as src:
        values = src.read(1)
        row, col = map(np.array, rowcol(src.transform, x, y))
    some = np.linspace(0, x.size - 1, POINTS).astype(int)
    with ThreadPoolExecutor(4) as pool:
        shown = np.array(list(pool.map(
            lambda i: class_at(x[i], y[i], year), some)))
    names = np.array([item.name for item in case.vegetation.classes])
    ours = names[case.fields["vegetation_class"].values.ravel() - 1]
    named = np.vectorize(nlcd.CLASSES.get)
    return {"basin": basin.name, "year": year, "cells": x.size,
            "not_the_class_at_the_centre": int(
                (ours != named(values[row, col])).sum()),
            "points": POINTS,
            "that_differ": int((ours[some] != named(shown)).sum()),
            "that_would_one_cell_off": min(
                int((values[row[some] + down, col[some] + right]
                     != shown).sum())
                for down, right in ((-1, 0), (1, 0), (0, -1), (0, 1)))}


# ----------------------------- the runs --------------------------------
def every_class(basin):
    """A `vegetation` section that has all classes of the table in turn, one
    cell after the other, from a raster and with the values of the table."""
    table = nlcd.table(basin.soil["layers_m"])
    numbers = (np.arange(basin.mask.size) % len(table) + 1).astype("uint8")
    return {
        "map": "file", "path": t14.raster(
            basin.folder / "every_class" / "classes.tif", basin.grid,
            numbers.reshape(basin.grid.shape)),
        "numbers": dict(enumerate(table, start=1)),
        "classes": {name: {
            "source": "nlcd.table", "canopy": list(canopy),
            **{layer: {value: number for value, (number, _) in values.items()}
               for layer, values in canopy.items()}}
            for name, canopy in table.items()}}


def run_row(basin, given, vegetation, started, output, error):
    """What is said of a run; its files as text may hold a value that is no
    number although DHSVM ended well (T14)."""
    return {"basin": basin, "input": given, "vegetation": vegetation,
            "started_from": started, "mass_error_mm": error,
            "files_with_nan": sum(bool(re.search(
                r"(?i)\b-?(nan|inf)\b", path.read_text()))
                for path in output.iterdir() if path.suffix != ".bin")}


def wader_rows(given, vegetation, rows):
    return [{"basin": row["basin"], "input": given, "vegetation": vegetation,
             **{key: row[key] for key in ("rule", "outcome", "errors",
                                          "warnings", "summary")}}
            for row in rows]


def trials(basin):
    """The sections of part 5: Annual NLCD with one value exchanged."""
    year, name, layer, values = TRIED[basin.name]
    return {
        f"nlcd_{year}_{name}_{value}": {
            "map": "nlcd", "year": year, "classes": {name: {
                "source": "a value to try",
                layer: {"minimum_resistance": value}}}}
        for value in values}


def set_run(year, name):
    """The run with one of SETS."""
    return f"nlcd_{year}_{name if name != 'table' else 'a'}"


def sets(basin):
    """The sections of part 6: Annual NLCD with one of SETS."""
    years = {"camp_branch": YEARS["camp_branch"], "chiwawa": (LATEST,)}
    return {
        set_run(year, name): {
            "map": "nlcd", "year": year, "classes": {
                item: {"source": "a value to try",
                       "overstory" if nlcd.COVERS[item].forest
                       else "understory": {SETS[name][0]: value}}
                for item, value in SETS[name][1].items()}}
        for name in SETS_OF[basin.name] if name != "table"
        for year in years[basin.name]}


def runs_of(job):
    """Run a vegetation from the state of the case, and from its own state
    too where its flow over the years is looked at (part 4); return a row for
    each run."""
    basin, name, text = job
    compared = ("present", *(f"nlcd_{year}" for year in YEARS[basin.name]))
    errors = (t14.runs_of(job) if name in compared
              else {name: basin.run(name, text)})
    return [run_row(
        basin.name, PRESENT, name,
        t14.STARTS["b" if run.endswith("_b") else "a"],
        basin.folder_of(run) / "output", error)
        for run, error in errors.items()]


def flow_rows(basin):
    """The flow with the land cover of each year against that with the
    present vegetation from the same start, and that of the later year
    against that of the earlier one."""
    first, last = (f"nlcd_{year}" for year in YEARS[basin.name])
    flows = {(name, start): basin.flow(f"{name}_{start}")
             for name in ("present", first, last) for start in t14.STARTS}
    water = {(name, start): t14.balance(basin, f"{name}_{start}")[
        "evapotranspiration_mm"] for name, start in flows}
    return [{"basin": basin.name, "vegetation": name, "against": other,
             "started_from": started, "point": point,
             **t12.change(flows[name, start][point],
                          flows[other, start][point]),
             "evapotranspiration_pct": t12.percent(
                 water[name, start], water[other, start])
             if point == "outlet" else ""}
            for name, other in ((first, "present"), (last, "present"),
                                (last, first))
            for start, started in t14.STARTS.items()
            for point in flows[name, start]]


def resistance_rows(basin):
    """The flow with the table's value and with those of TRIED, each against
    the vegetation that it takes the place of: on Camp Branch that of 2015,
    on Chiwawa the present one."""
    year, name, layer, _ = TRIED[basin.name]
    other = {"camp_branch": "nlcd_2015", "chiwawa": "present"}[basin.name]
    of_the_table = nlcd.table(basin.soil["layers_m"])[name][layer][
        "minimum_resistance"][0]
    runs = {of_the_table: f"nlcd_{year}_a", **{
        section["classes"][name][layer]["minimum_resistance"]: run
        for run, section in trials(basin).items()}}
    before = basin.flow(f"{other}_a")["outlet"]
    water = t14.balance(basin, f"{other}_a")["evapotranspiration_mm"]
    return [{"basin": basin.name, "vegetation": f"nlcd_{year}",
             "class": name, "canopy_layer": layer,
             "minimum_resistance_s_per_m": value,
             "of_the_table": "yes" if value == of_the_table else "no",
             "against": other,
             **t12.change(basin.flow(run)["outlet"], before),
             "evapotranspiration_pct": t12.percent(
                 t14.balance(basin, run)["evapotranspiration_mm"], water)}
            for value, run in runs.items()]


def set_rows(basin):
    """The flow with each of SETS, from the state of the case: on Camp Branch
    the land cover of 2017 against that of 2015, and that of 2015 against the
    same with the table; on Chiwawa the land cover of 2025 against the
    present vegetation."""
    def row(name, run, other, vegetation, against):
        key, given = SETS[name]
        values = nlcd.table(basin.soil["layers_m"])

        def resistance(item, layer):
            if key == "minimum_resistance" and item in given:
                return given[item]
            return values[item][layer]["minimum_resistance"][0]
        return {"basin": basin.name, "set": name,
                **{f"{item}_s_per_m": resistance(item, layer)
                   for item, layer in (("deciduous_forest", "overstory"),
                                       ("evergreen_forest", "overstory"),
                                       ("mixed_forest", "overstory"),
                                       ("grassland", "understory"))},
                "threshold_of_the_forests": 0.15
                if key == "moisture_threshold" else 0.3,
                "vegetation": vegetation, "against": against,
                **t12.change(basin.flow(run)["outlet"],
                             basin.flow(other)["outlet"]),
                "evapotranspiration_pct": t12.percent(*(
                    t14.balance(basin, one)["evapotranspiration_mm"]
                    for one in (run, other)))}
    names = SETS_OF[basin.name]
    if basin.name == "chiwawa":
        return [row(name, set_run(LATEST, name), "present_a",
                    f"nlcd_{LATEST}", "present") for name in names]
    before, after = YEARS[basin.name]
    return [row(name, set_run(after, name), set_run(before, name),
                f"nlcd_{after}", f"nlcd_{before} with the same values")
            for name in names] + [
        row(name, set_run(before, name), set_run(before, "table"),
            f"nlcd_{before}", f"nlcd_{before} with the table")
        for name in names if name != "table"]


# ----------------------------- the script ------------------------------
def failures(tables, stopped):
    failed = []
    for row in tables["values"]:
        numbers = [float(v) for v in row["numbers"].split()]
        place = f"{row['class']}, {row['canopy_layer']} {row['value']}"
        if row["value"] == "root_fraction" and round(sum(numbers), 9) != 1:
            failed.append(f"{place}: the sum is {sum(numbers)}")
        if row["value"] == "lai" and (
                len(numbers) != 12 or max(numbers) > LARGEST_LEAF_AREA
                or (row["canopy_layer"] == "overstory"
                    and min(numbers) <= 0)):
            failed.append(f"{place}: {row['numbers']}")
        if numbers and not row["source"].strip():
            failed.append(f"{place}: no source")
    for (basin, grid, year), rows in pd.DataFrame(tables["shares"]).groupby(
            ["basin", "grid", "year"]):
        place, size = f"{basin}, {grid}, {year}", set(
            rows["of_the_cells_of_the_grid"])
        if {rows["cells"].sum()} != size:
            failed.append(f"{place}: {rows['cells'].sum()} of {size} cells "
                          "have a class")
        if (grid, year) == (PRESENT, LATEST):
            found = dict(zip(rows["class"], rows["of_the_basin_pct"]))
            failed += [f"{place}: {name} in {found.get(name, 0)}% of the "
                       f"basin, not {share}%" for name, share
                       in MEASURED[basin].items()
                       if round(abs(found.get(name, 0) - share), 2) > MARGIN]
    failed += [f"{row['basin']}, {row['year']}: "
               f"{row['not_the_class_at_the_centre']} cells do not have the "
               f"class at their centre, {row['that_differ']} not the one "
               "that the server shows" for row in tables["points"]
               if row["not_the_class_at_the_centre"] or row["that_differ"]]
    failed += [f"{row['basin']}, second build: {row['file']} is not the same"
               for row in tables["second_build"] if row["same"] != "yes"]
    failed += [f"{row['basin']}: with neither a network nor the land cover "
               f"that was kept the build ends with status "
               f"{row['exit_status']}, a case is written: "
               f"{row['case_written']}" for row in stopped
               if row["exit_status"] != 1 or row["case_written"] != "no"
               or row["files_kept"] or nlcd.ADDRESS not in row["said"]]
    # PNNL's own network file has a warning of wader (T12)
    failed += [f"{row['basin']}, {row['input']}: {row['rule']} "
               f"{row['outcome']}, {row['errors']} errors, "
               f"{row['warnings']} warnings" for row in tables["wader"]
               if (row["input"] == FROM_THE_START
                   or row["rule"] in solus.MAP_RULES)
               and (row["outcome"], row["errors"], row["warnings"])
               != ("pass", 0, 0)]
    rules = pd.DataFrame(tables["wader"]).groupby(
        ["basin", "input", "vegetation"]).size()
    failed += [f"{key}: {count} rules of wader, not 14"
               for key, count in rules.items() if count != 14]
    failed += [f"{row['basin']}, {row['input']}, {row['vegetation']}: DHSVM "
               "gave values that are no numbers" for row in tables["runs"]
               if row["files_with_nan"]
               or not np.isfinite(row["mass_error_mm"])]
    return failed


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    basins = Chiwawa(), CampBranch()        # the long runs first
    tables = {"values": value_rows(basins)}
    tables |= {name: [] for name in (
        "shares", "points", "second_build", "wader", "runs", "flow_change",
        "resistance", "sets")}
    jobs, starts, stopped = [], {}, []
    for basin in basins:
        cache = t16.empty(basin.folder / "cache")
        sections = {"present": basin.vegetation,
                    "every_class": every_class(basin),
                    **{f"nlcd_{year}": {"map": "nlcd", "year": year}
                       for year in sorted({*YEARS[basin.name], LATEST})},
                    **trials(basin), **sets(basin)}
        for name, section in sections.items():
            case, said = t14.build(basin, name, section, cache)
            print(f"\n[{basin.name}, {name}] " + "\n    ".join(said))
            year = section.get("year")
            if name == f"nlcd_{year}":
                tables["shares"] += share_rows(basin.name, PRESENT, year,
                                               case)
            if name == f"nlcd_{LATEST}":
                tables["points"].append(point_row(basin, year, case, cache))
            if year in (None, *YEARS[basin.name]):
                jobs.append((basin, name, t14.with_vegetation(
                    basin.text, case, basin.folder / name / "veg.bin")))

        first, second, said, without = solus.twice(
            basin, "annual_nlcd", vegetation={"map": "nlcd", "year": LATEST})
        print(f"\n[{basin.name}, from the start]\n" + said)
        print(f"[{basin.name}, with neither a network nor the land cover "
              f"that was kept] status {without['exit_status']}: "
              f"{without['said']}", flush=True)
        stopped.append(without)
        tables["second_build"] += solus.compared(basin, first, second)
        tables["shares"] += share_rows(
            basin.name, FROM_THE_START, LATEST,
            read_case(first / "standard_case"))
        starts[basin.name] = first / "dhsvm"
        tables["wader"] += wader_rows(
            FROM_THE_START, f"nlcd_{LATEST}",
            t16.wader(basin.name, "pyflwdir", starts[basin.name]))

    with ThreadPoolExecutor(4) as pool:
        whole = {name: pool.submit(t16.finished, folder)
                 for name, folder in starts.items()}
        for rows in pool.map(runs_of, jobs):
            tables["runs"] += rows
        for name, run in whole.items():
            row = t16.step_row(name, FROM_THE_START, run.result())
            if row["from_the_first_to_the_last"] != "yes":
                raise SystemExit(f"{name}, from the start: DHSVM left out "
                                 "steps")
            tables["runs"].append(run_row(
                name, FROM_THE_START, f"nlcd_{LATEST}", "a cold start",
                run.result() / "output", row["mass_error_mm"]))

    for basin in basins:
        tables["flow_change"] += flow_rows(basin)
        tables["resistance"] += resistance_rows(basin)
        tables["sets"] += set_rows(basin)
        for name in ("every_class", *(f"nlcd_{year}_a"
                                      for year in YEARS[basin.name])):
            tables["wader"] += wader_rows(PRESENT, name.removesuffix("_a"),
                                          t12.wader(basin, name))

    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            t12.write(args.write / f"{name}.csv", rows)
    failed = failures(tables, stopped)
    print("\n" + ("\n".join(failed) or "all criteria are met"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
