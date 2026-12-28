"""Soil classes on Camp Branch and Chiwawa (T12).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    python scripts/acceptance/t12_soil.py [--write FOLDER]

Each case keeps all it has: Camp Branch as t09_camp_branch_flows.py sets up
its run `new_soil`, Chiwawa as PNNL distributes it. Only the soil class map
and the class entries of [SOILS] come from this package. They are made from
the `soil` section of a configuration, as `casewright build` makes them, on
the grid and with the basin mask of the DHSVM input.

Part 1, the present soil. The configuration gives the values that the INPUT
file of the case has now. Then

- the numbers written for DHSVM are the present ones, as 4-byte floats;
- the map is the present one, also when it is read with `map: file` from a
  raster that has the class in the basin and no data outside it;
- wader's DHSVM-MAP-001 and DHSVM-MAP-002 pass without a finding;
- DHSVM writes the same output files, byte for byte.

Two classes, also part 1. A raster gives the western half of the grid one
class and the eastern half another. With the present values in both, DHSVM
writes the same output files as now. With the present soil in the west and
the table's sandy loam in the east it writes other files, and the same ones
when the two classes are numbered the other way round.

Part 2, other soils: loamy sand and sandy loam with the values of the
package's table. The eight values that no texture table gives stay those of
the case; where they differ from the package's defaults, sandy loam runs
with the defaults as well. No limit applies: the values differ on purpose.

Every soil runs three times over the whole time: from the state of the case,
from its own state, and from its own state once more. DHSVM changes a state
when it reads it: soil moisture below the wilting point is raised to it in
the root zones, and moisture below field capacity is raised to it under them
(InitModelState.c:318-337 at e6f333d). A soil with other values so starts
with another amount of water, and the first months show that and not the
soil. So each run writes its state one year after its start, and the next
run starts from that state. The third run shows how much one more year
changes.

Flows are compared without the first five days, for the whole time and for
November to March; on Chiwawa at three interior reaches too. 29 runs of
DHSVM, four at a time, about 18 minutes.

Exit status 1 if part 1 fails; the script stops if a run does not end.
"""

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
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
from common import CASE, CHI, streamflow  # noqa: E402
from t08_outlets import chiwawa  # noqa: E402

from casewright.config import load_config, template_text  # noqa: E402
from casewright.dhsvm.soil import (KEYS, soil_entries,  # noqa: E402
                                   write_soil_map)
from casewright.grid import RegularGrid  # noqa: E402
from casewright.soil import (EVERY_CLASS, TEXTURE_VALUES,  # noqa: E402
                             TEXTURES, add_soil, texture_values)
from casewright.standard_case import (SOIL_VALUES, Field,  # noqa: E402
                                      Source, StandardCase)

WINTER = (11, 12, 1, 2, 3)
OTHER = ("loamy_sand", "sandy_loam")
STARTS = {"a": "the state of the case", "b": "its own state after a year",
          "c": "its own state after two years"}
# Cases with two classes: the run to compare with, and whether DHSVM must
# write the same files.
TWO = {"two_same": ("reference", True), "two_ab": ("reference", False),
       "two_ba": ("two_ab", True)}


# ----------------------------- INPUT files -----------------------------
def section(text, name):
    """Where the entries of a section of an INPUT file start and end."""
    head = re.search(rf"(?m)^\[{name}\][^\n]*\n", text)
    if head is None:
        raise SystemExit(f"no section [{name}] in the INPUT file")
    following = re.search(r"(?m)^\[", text[head.end():])
    return head.end(), (head.end() + following.start() if following
                        else len(text))


def entries(text, name):
    """The entries of a section as DHSVM takes them: the first of each key,
    without comments; {key with single spaces: value}."""
    start, end = section(text, name)
    found = {}
    for line in text[start:end].splitlines():
        key, equals, value = line.partition("#")[0].partition("=")
        if equals:
            found.setdefault(" ".join(key.split()), value.strip())
    return found


def set_entry(text, name, key, value):
    """An INPUT file with one entry of a section set, or added to it."""
    start, end = section(text, name)
    words = r"\s+".join(re.escape(word) for word in key.split())
    body, count = re.subn(rf"(?m)^(\s*{words}\s*=)[^\n#]*",
                          lambda found: f"{found[1]} {value} ",
                          text[start:end], count=1)
    if not count:
        body = f"{key} = {value}\n{body}"
    return text[:start] + body + text[end:]


def present(text):
    """Soil class 1 of an INPUT file under the names of the standard case,
    and the root zones of vegetation class 1, which are its layers."""
    found = entries(text, "SOILS")
    plants = entries(text, "VEGETATION")
    if found["Number of Soil Types"] != "1" or \
            plants["Number of Vegetation Types"] != "1":
        raise SystemExit("this script is for cases with one soil class and "
                         "one vegetation class")
    values = {}
    for key, name in KEYS:
        numbers = [float(v) for v in found[f"{key} 1"].split()]
        if name is not None:
            values[name] = numbers if SOIL_VALUES[name][1] else numbers[0]
    zones = [float(v) for v in plants["Root Zone Depths 1"].split()]
    if len(zones) != int(found["Number of Soil Layers 1"]):
        raise SystemExit("the case has other soil layers than root zones")
    return values, zones


def as_dhsvm_reads(text):
    """The numbers of soil class 1 as DHSVM holds them, 4-byte floats, and
    as they are written."""
    found = entries(text, "SOILS")
    return {key: ([np.float32(float(v)) for v in found[f"{key} 1"].split()],
                  found[f"{key} 1"]) for key, _ in KEYS}


def with_soil(text, case, soil_map):
    """An INPUT file with the soil of a standard case: the entries of
    [SOILS] other than the soil depth file are replaced."""
    start, end = section(text, "SOILS")
    kept = [line for line in text[start:end].splitlines()
            if re.match(r"\s*Soil\s+Depth\s+File\s*=", line)]
    lines = [f"Soil Map File = {soil_map}", *kept, *soil_entries(case.soil)]
    return text[:start] + "\n".join(lines) + "\n\n" + text[end:]


# ----------------------------- the two cases ---------------------------
class CampBranch:
    name = "camp_branch"
    task = "t12"            # the runs and the work folder start with it
    reference = "new_soil"
    start_tag = "01.01.2016.00.00.00"
    state_date, state_tag = "01/01/2017-00", "01.01.2017.00.00.00"

    def __init__(self):
        cb.prepare()
        cb.set_up(self.reference)
        runs = cb.WORK / "runs"
        self.text = (runs / self.reference / "INPUT").read_text()
        with rasterio.open(cb.CLIPPED / "elev_clipped.tif") as src:
            self.grid = RegularGrid.from_transform(src.crs, src.transform,
                                                   src.shape)
        self.mask = np.fromfile(cb.BINS / "mask.bin", "u1").reshape(
            cb.SHAPE) > 0
        self.dem = np.fromfile(cb.BINS / "dem.bin", "<f4").reshape(cb.SHAPE)
        self.soil_map = cb.BINS / "soil.bin"
        self.folder = cb.WORK / self.task

    def run_reference(self):
        return cb.run(self.reference)

    def folder_of(self, run):
        name = (self.reference if run == "reference"
                else f"{self.task}_{run}")
        return cb.WORK / "runs" / name

    def run(self, run, text):
        """Run DHSVM on an INPUT file; return the mass error, mm."""
        folder = self.folder_of(run)
        shutil.rmtree(folder, ignore_errors=True)
        (folder / "output").mkdir(parents=True)
        shutil.copy(self.folder_of("reference") / "stream.network.dat",
                    folder)         # for cb.flows
        (folder / "INPUT").write_text(set_entry(
            text, "OUTPUT", "Output Directory", f"{folder}/output/"))
        return cb.run(folder.name)

    def flow(self, run):
        """m3 in each time step at the outlet."""
        flows, ends = cb.flows(self.folder_of(run).name)
        return pd.DataFrame({"outlet": flows[ends].sum(axis=1)})


class Chiwawa:
    name = "chiwawa"
    task = "t12"
    start_tag = "10.01.1970.00.00.00"
    state_date, state_tag = "10/01/1971-00", "10.01.1971.00.00.00"
    points = {"outlet": "Chiwawa", "p250": "p250", "p110": "p110",
              "p30": "p30"}

    def __init__(self):
        chi.write_reference()       # PNNL's INPUT; saves three more reaches
        self.text = (chi.OUT / "ref" / "INPUT").read_text()
        self.dem, self.grid, self.mask, _ = chiwawa(CHI / "input")
        self.soil_map = CHI / "input" / "soil.bin"
        self.folder = chi.OUT / self.task

    def run_reference(self):
        return self._run("ref")

    def folder_of(self, run):
        name = "ref" if run == "reference" else f"{self.task}_{run}"
        return CASE / "run" / f"cw_{name}"

    def run(self, run, text):
        folder = chi.OUT / f"{self.task}_{run}"
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "INPUT").write_text(text)
        return self._run(folder.name)

    def _run(self, name):
        # up to the end that the INPUT file has
        text = (chi.OUT / name / "INPUT").read_text()
        code, said = chi.run(        # the first pass: a folder cw_*
            name, 1, entries(text, "TIME")["Model End"])
        if code:
            raise SystemExit(f"chiwawa, {name}: {said}")
        summary = CASE / "run" / f"cw_{name}" / "summary.json"
        return json.loads(summary.read_text())["mass_error_mm"]

    def flow(self, run):
        """m3 in each time step at the outlet and three interior reaches."""
        stamps, flows = streamflow(self.folder_of(run).name)
        index = pd.to_datetime(stamps, format="%m.%d.%Y-%H:%M:%S")
        table = pd.DataFrame({point: flows[name] for point, name
                              in self.points.items()}, index=index)
        return table.iloc[chi.SKIP:]


# ----------------------------- the soil --------------------------------
def soils(basin):
    """The `soil` sections to run: the present soil, and the others."""
    values, layers = present(basin.text)
    source = "the INPUT file of the case"
    same = {"map": "uniform", "class": "loamy_sand", "layers_m": layers}
    found = {"present": {**same, "classes": {
        "loamy_sand": {"source": source, **values}}}}
    own = {name: values[name] for name, default in EVERY_CLASS.items()
           if (np.atleast_1d(values[name]) != np.atleast_1d(default)).any()}
    for texture in OTHER:
        found[texture] = {**same, "class": texture}
        if own:
            found[texture]["every_class"] = {"source": source, **own}
    if own:
        found["sandy_loam_defaults"] = {**same, "class": "sandy_loam"}
    return found, own


def build(basin, name, soil):
    """The soil of a configuration on the grid of the DHSVM case: the
    standard case, the map for DHSVM and what `casewright build` says."""
    folder = basin.folder / name
    folder.mkdir(parents=True, exist_ok=True)
    data = yaml.safe_load(template_text())
    data["models"] = ["dhsvm"]      # no settings: the standard case alone
    data["soil"] = soil
    (folder / "case.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
    config = load_config(folder / "case.yaml")
    case = StandardCase(basin.name, basin.grid, {
        "basin_mask": Field(basin.mask.astype("uint8"), ("input",)),
        "elevation": Field(basin.dem.astype("float32"), ("input",))},
        {"input": Source("the DHSVM input of the case", "", "")})
    notes = add_soil(case, config.soil, config.cache_dir)
    wrong = case.problems()
    if wrong:
        raise SystemExit(f"{basin.name}, {name}: {wrong[0]}")
    write_soil_map(case, folder / "soil.bin")
    return case, notes


def from_a_raster(basin, soil):
    """The present soil again, from a raster that has the class in the
    basin and no data outside it."""
    folder = basin.folder / "file"
    folder.mkdir(parents=True, exist_ok=True)
    grid = basin.grid
    with rasterio.open(folder / "classes.tif", "w", driver="GTiff",
                       height=grid.rows, width=grid.cols, count=1,
                       dtype="uint8", crs=grid.crs, transform=grid.transform,
                       nodata=0) as out:
        out.write(basin.mask.astype("uint8") * 7, 1)
    soil = {key: value for key, value in soil.items() if key != "class"}
    case, _ = build(basin, "file", {
        **soil, "map": "file", "path": str(folder / "classes.tif"),
        "numbers": {7: "loamy_sand"}})
    return case


def halves(basin, name, west, east):
    """A raster with one number west of the middle of the grid and another
    east of it."""
    folder = basin.folder / name
    folder.mkdir(parents=True, exist_ok=True)
    grid = basin.grid
    numbers = np.full((grid.rows, grid.cols), east, "uint8")
    numbers[:, :grid.cols // 2] = west
    with rasterio.open(folder / "classes.tif", "w", driver="GTiff",
                       height=grid.rows, width=grid.cols, count=1,
                       dtype="uint8", crs=grid.crs,
                       transform=grid.transform) as out:
        out.write(numbers, 1)
    return str(folder / "classes.tif")


def two_classes(basin, soil):
    """The `soil` sections with two classes, for the names of TWO.

    `two_same` has the present values in both classes. `two_ab` has the
    present soil in the west and the table's sandy loam in the east; in
    `two_ba` the raster numbers are exchanged, so that the classes are
    numbered the other way round and the soil of every cell stays.
    """
    values = soil["classes"]["loamy_sand"]
    same = {"map": "file", "layers_m": soil["layers_m"]}
    found = {"two_same": {
        **same, "path": halves(basin, "two_same", 5, 9),
        "numbers": {5: "west", 9: "east"},
        "classes": {"west": values, "east": values}}}
    for name, (west, east) in (("two_ab", (5, 9)), ("two_ba", (9, 5))):
        found[name] = {
            **same, "path": halves(basin, name, west, east),
            "numbers": {west: "loamy_sand", east: "sandy_loam"},
            "classes": {"loamy_sand": values}}
    return found


def two_rows(basin, cases):
    """The classes of the cases of TWO, and whether DHSVM wrote the same
    files as in the run each is compared with."""
    rows = []
    for name, (other, same) in TWO.items():
        numbers = np.fromfile(basin.folder / name / "soil.bin",
                              "u1").reshape(basin.mask.shape)
        row = {"basin": basin.name, "soil": name}
        for number, soil_class in enumerate(cases[name].soil.classes, 1):
            row.update({
                f"class_{number}": soil_class.name,
                f"cells_{number}": int((numbers == number).sum()),
                f"basin_cells_{number}": int(
                    (numbers[basin.mask] == number).sum())})
        files = same_output(basin, other, name)
        row.update({"compared_with": other, "files": len(files),
                    "files_the_same": sum(file["same"] == "yes"
                                          for file in files),
                    "expected": "all the same" if same else "not all"})
        rows.append(row)
    return rows


def values_rows(basin, text):
    """The numbers of [SOILS] before and after, as DHSVM reads them."""
    old, new = as_dhsvm_reads(basin.text), as_dhsvm_reads(text)
    return [{"basin": basin.name, "key": key, "present": old[key][1],
             "written": new[key][1],
             "same_number": "yes" if old[key][0] == new[key][0] else "no"}
            for key, _ in KEYS]


def map_row(basin, case, how):
    path = basin.folder / how / "soil.bin"
    classes = np.fromfile(path, "u1")
    return {"basin": basin.name, "map": how, "cells": classes.size,
            "cells_of_the_grid": basin.mask.size,
            "classes": " ".join(str(v) for v in np.unique(classes)),
            "filled_outside_the_basin": case.soil.filled[0],
            "filled_in_the_basin": case.soil.filled[1],
            "same_as_the_present_map": "yes" if path.read_bytes()
            == basin.soil_map.read_bytes() else "no"}


def wader(basin, run):
    """What wader says of the input of a run, rule by rule. Paths are
    given from the folder that holds the runs."""
    folder = basin.folder_of(run)
    done = subprocess.run([sys.executable, "-m", "wader", "check", "dhsvm",
                           "INPUT", "--workdir", str(folder), "--json"],
                          cwd=folder, capture_output=True, text=True)
    if not done.stdout:
        raise SystemExit(f"wader, {folder}: {done.stderr.strip()}")
    rows = []
    for result in json.loads(done.stdout)["results"]:
        kinds = [item["severity"] for item in result["findings"]]
        rows.append({"basin": basin.name, "rule": result["rule"]["id"],
                     "outcome": result["outcome"],
                     "errors": kinds.count("error"),
                     "warnings": kinds.count("warning"),
                     "summary": result["summary"].replace(
                         f"{folder.parent}/", "")})
    return rows


# ----------------------------- the runs --------------------------------
def own_state(basin, run, folder):
    """The state a run wrote, named as the state at the start."""
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    output = basin.folder_of(run) / "output"
    for path in output.glob(f"*.State.{basin.state_tag}*"):
        shutil.copy(path, folder / path.name.replace(basin.state_tag,
                                                     basin.start_tag))
    kinds = sorted(path.name.split(".")[0] for path in folder.iterdir())
    if kinds != ["Channel", "Interception", "Snow", "Soil"]:
        raise SystemExit(f"{basin.name}, {run}: the run wrote the states "
                         f"{kinds}")


def runs_of(job):
    """Run a soil from the state of the case and twice from its own state;
    return the mass errors, mm."""
    basin, name, text = job
    if name == "reference":
        return [basin.run_reference()]
    if name in TWO:             # once, from the state of the case
        return [basin.run(name, text)]
    text = set_entry(text, "OUTPUT", "Number of Model States", 1)
    text = set_entry(text, "OUTPUT", "State Date 1", basin.state_date)
    errors = [basin.run(f"{name}_a", text)]
    for last, run in (("a", "b"), ("b", "c")):
        state = basin.folder / name / f"state_{run}"
        own_state(basin, f"{name}_{last}", state)
        errors.append(basin.run(f"{name}_{run}", set_entry(
            text, "OUTPUT", "Initial State Directory", f"{state}/")))
    return errors


def same_output(basin, old="reference", new="present_a"):
    """Every output file of one run, compared with that of another: of the
    reference and the run that has the present soil from this package."""
    old = basin.folder_of(old) / "output"
    new = basin.folder_of(new) / "output"
    rows = []
    for path in sorted(old.iterdir()):
        other = new / path.name
        rows.append({"basin": basin.name, "file": path.name,
                     "bytes": path.stat().st_size,
                     "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                     "same": "yes" if other.is_file() and other.read_bytes()
                     == path.read_bytes() else "no"})
    return rows


# ----------------------------- the flows -------------------------------
def percent(value, reference):
    return round(100 * (value / reference - 1), 2)


def change(new, old):
    """How one series of flow differs from another, % of the other."""
    cold = new.index.month.isin(WINTER)
    a, b = (flow.resample("D").sum() for flow in (new, old))

    def top(flow):
        return flow[flow >= flow.quantile(0.99)].sum()
    return {"all_pct": percent(new.sum(), old.sum()),
            "nov_mar_pct": percent(new[cold].sum(), old[cold].sum()),
            "low_flow_day_pct": percent(a.quantile(0.05), b.quantile(0.05)),
            "highest_1pct_steps_pct": percent(top(new), top(old)),
            "nse_daily": round(float(
                1 - ((a - b)**2).sum() / ((b - b.mean())**2).sum()), 4)}


def flow_rows(basin, names):
    flows = {f"{name}_{run}": basin.flow(f"{name}_{run}")
             for name in names for run in STARTS}
    rows = []

    def add(soil, started, new, old):
        for point in new:
            rows.append({"basin": basin.name, "soil": soil,
                         "started_from": started, "point": point,
                         **change(new[point], old[point])})
    # what the state alone does to the present soil
    add("present", "its own state after a year, against the state of the "
        "case", flows["present_b"], flows["present_a"])
    add("present", "its own state after two years, against one year",
        flows["present_c"], flows["present_b"])
    for name in names[1:]:
        for run, started in STARTS.items():
            add(name, started, flows[f"{name}_{run}"],
                flows[f"present_{run}"])
    flows["reference_a"] = basin.flow("reference")
    flows.update({f"{name}_a": basin.flow(name) for name in TWO})
    step = (flows["present_a"].index[1]
            - flows["present_a"].index[0]).total_seconds()
    means = {run: round(float(flow["outlet"].mean()) / step, 4)
             for run, flow in flows.items()}
    return rows, means


def table_rows():
    """The class table of the package, the values that texture gives."""
    return [{"class": name, **{value: f"{texture_values(name)[0][value]:g}"
                               for value in TEXTURE_VALUES}}
            for name in TEXTURES]


def write(path, rows):
    with open(path, "w", newline="") as out:
        writer = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    tables = {name: [] for name in ("soil_values", "soil_maps", "wader",
                                    "same_output", "two_classes", "runs",
                                    "flow_change")}
    jobs, names, two = [], {}, {}
    basins = [Chiwawa(), CampBranch()]      # the long runs first
    for basin in basins:
        found, own = soils(basin)
        names[basin.name] = list(found)
        print(f"\n{basin.name}: of the values that texture does not give, "
              f"the case has its own for {', '.join(own) or 'none'}")
        jobs.append((basin, "reference", None))
        for name, soil in found.items():
            case, notes = build(basin, name, soil)
            print(f"[{name}] " + "\n    ".join(notes))
            text = with_soil(basin.text, case,
                             basin.folder / name / "soil.bin")
            jobs.append((basin, name, text))
            if name == "present":
                tables["soil_values"] += values_rows(basin, text)
                tables["soil_maps"] += [
                    map_row(basin, case, "present"),
                    map_row(basin, from_a_raster(basin, soil), "file")]
        two[basin.name] = {}
        for name, soil in two_classes(basin, found["present"]).items():
            case, notes = build(basin, name, soil)
            print(f"[{name}] " + "\n    ".join(notes))
            two[basin.name][name] = case
            jobs.append((basin, name, with_soil(
                basin.text, case, basin.folder / name / "soil.bin")))

    with ThreadPoolExecutor(4) as pool:
        for (basin, name, _), errors in zip(jobs, pool.map(runs_of, jobs)):
            print(f"{basin.name}, {name}: mass error "
                  + ", ".join(f"{v:g}" for v in errors) + " mm", flush=True)
            tables["runs"] += [
                {"basin": basin.name, "soil": name, "started_from": started,
                 "mass_error_mm": error}
                for started, error in zip(STARTS.values(), errors)]

    for basin in basins:
        tables["wader"] += wader(basin, "present_a")
        tables["same_output"] += same_output(basin)
        tables["two_classes"] += two_rows(basin, two[basin.name])
        rows, means = flow_rows(basin, names[basin.name])
        tables["flow_change"] += rows
        for row in tables["runs"]:
            run = {v: k for k, v in STARTS.items()}[row["started_from"]]
            if row["basin"] == basin.name:
                row["mean_outlet_m3_s"] = means[f"{row['soil']}_{run}"]
    tables["soil_table"] = table_rows()

    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            write(args.write / f"{name}.csv", rows)

    failed = [f"{row['basin']}: {row['key']} is another number"
              for row in tables["soil_values"] if row["same_number"] != "yes"]
    failed += [f"{row['basin']}: the map from `{row['map']}` is not the "
               "present map" for row in tables["soil_maps"]
               if row["same_as_the_present_map"] != "yes"]
    failed += [f"{row['basin']}: {row['rule']} {row['outcome']}, "
               f"{row['errors']} errors, {row['warnings']} warnings"
               for row in tables["wader"]
               if row["rule"] in ("DHSVM-MAP-001", "DHSVM-MAP-002")
               and (row["outcome"], row["errors"], row["warnings"])
               != ("pass", 0, 0)]
    failed += [f"{row['basin']}: {row['file']} differs"
               for row in tables["same_output"] if row["same"] != "yes"]
    failed += [f"{row['basin']}, {row['soil']}: {row['files_the_same']} of "
               f"{row['files']} files are those of {row['compared_with']}; "
               f"expected {row['expected']}"
               for row in tables["two_classes"]
               if not row["files"] or (row["files_the_same"] == row["files"])
               != (row["expected"] == "all the same")]
    print("\n" + ("\n".join(failed) or "part 1: all criteria are met"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
