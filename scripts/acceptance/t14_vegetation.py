"""Vegetation classes on Camp Branch and Chiwawa (T14).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    export CB_BURN_SEVERITY=/path/to/RdNBR.tif    # optional, for part 3
    export CB_BURN_MAPS=/path/to/folder           # optional, for part 3
    python scripts/acceptance/t14_vegetation.py [--write FOLDER]

Each case keeps all it has, as in t12_soil.py. Only the vegetation class map
and the section [VEGETATION] come from this package. They are made from the
`vegetation` section of a configuration, as `casewright build` makes them, on
the grid and with the basin mask of the DHSVM input.

Part 1, one class. The configuration gives the values that the INPUT file of
the case has now. Then

- the numbers written for DHSVM are the present ones, as 4-byte floats;
- the map is the present one, also when it is read with `map: file` from a
  raster that has the class in the basin and no data outside it;
- wader's DHSVM-MAP-001 and DHSVM-MAP-002 pass without a finding;
- DHSVM writes the same output files, byte for byte. The package leaves out
  seven keys that DHSVM does not read with the options of these cases, so
  this shows that they had no effect.

Part 2, several classes, each with the values of the present class.

- `same`: the quarters of the grid are four classes with the same values.
  DHSVM writes the files of the case as it is.
- `kinds`: the quarters have both canopy layers, the overstory alone, the
  understory alone, and no canopy. DHSVM runs to the end and writes other
  files; in `turned` the raster numbers are the other way round, so that the
  classes are numbered in the other order, and DHSVM writes the files of
  `kinds`.
- `burn`: the present class everywhere, and a burn severity raster on a
  finer grid that is shifted against the case, with a severe burn in the
  eastern half that takes the understory away. In `halves` the same classes
  come from a class raster. DHSVM writes the same files for both.

What DHSVM does at the limits that the package keeps is tried on Camp Branch
in runs of one day: one entry of the INPUT file is changed by hand, and the
package gets the same class through the configuration. It must refuse what
stops DHSVM and write what does not.

Part 3, the burn classes of the earlier scripts (qgis_CA/rdnbr_to_veg_bs.py,
make_2class_veg_map.py, make_4class_veg_map.py), with their limits: every
cell of the basin must have the class of the earlier map. The burn severity
raster and the maps are not in this repository. CB_BURN_SEVERITY names the
raster and CB_BURN_MAPS the folder with veg_bs.bin, veg_bs_2c.bin and
veg_bs_4c.bin; without them this part is left out and the output says so.

Reported without a limit: the flow with each canopy kind in the whole basin
against the present class. These runs differ in vegetation values, so each
starts once from the state of the case and once from its own state after a
year (see t12_soil.py), and is compared with the present class from the same
start. Flows are compared without the first five days.

28 runs of DHSVM, four at a time, about 18 minutes, and eleven of one day.

Exit status 1 if a criterion of parts 1 to 3 fails; the script stops if a
run does not end.
"""

import argparse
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
from rasterio.transform import from_origin  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))
sys.path.insert(0, str(HERE))

import t09_camp_branch_flows as cb  # noqa: E402
import t12_soil as t12  # noqa: E402
from common import CHI  # noqa: E402

from casewright.config import (ConfigError, load_config,  # noqa: E402
                               template_text)
from casewright.dhsvm.entries import MAX_LINE, check_lines  # noqa: E402
from casewright.dhsvm.vegetation import (LAYER_KEYS,  # noqa: E402
                                         OVERSTORY_KEYS,
                                         VegetationFileError, notes,
                                         vegetation_entries,
                                         write_vegetation_map)
from casewright.soil import add_soil  # noqa: E402
from casewright.standard_case import (CANOPY_LAYERS, Field,  # noqa: E402
                                      Source, StandardCase)
from casewright.vegetation import add_vegetation  # noqa: E402

STARTS = {"a": "the state of the case", "b": "its own state after a year"}
# The canopy layers of the present class that each class of part 2 keeps.
KINDS = {"overstory_only": ("overstory",),
         "understory_only": ("understory",), "no_canopy": ()}
# Runs that are compared file by file: with which run, and whether DHSVM must
# write the same files.
COMPARED = {"present_a": ("reference", True), "same": ("reference", True),
            "kinds": ("reference", False), "turned": ("kinds", True),
            "halves": ("reference", False), "burn": ("halves", True)}
CHECKED = ("present_a", "kinds", "burn")        # by wader
# The maps of the earlier scripts, and the burn severities at which their
# classes begin, after the first.
EARLIER = {"veg_bs": (62, 541), "veg_bs_2c": (541,),
           "veg_bs_4c": (62, 181, 541)}
SEVERE = 541
REFERENCE_HEIGHT = "Reference Height"


class CampBranch(t12.CampBranch):
    task = "t14"

    def __init__(self):
        super().__init__()
        self.vegetation_map = cb.BINS / "veg.bin"
        self.soil = t12.soils(self)[0]["present"]


class Chiwawa(t12.Chiwawa):
    task = "t14"

    def __init__(self):
        super().__init__()
        self.vegetation_map = CHI / "input" / "veg.bin"
        self.soil = t12.soils(self)[0]["present"]


# ----------------------------- INPUT files -----------------------------
def present(text):
    """Vegetation class 1 of an INPUT file: its name, and its entry in a
    configuration."""
    found = t12.entries(text, "VEGETATION")
    if (found["Number of Vegetation Types"], found["Overstory Present 1"],
            found["Understory Present 1"]) != ("1", "TRUE", "TRUE"):
        raise SystemExit("this script is for cases with one vegetation "
                         "class that has both canopy layers")

    def numbers(key):
        return [float(v) for v in found[f"{key} 1"].split()]
    over = {name: numbers(key)[0] for key, name in OVERSTORY_KEYS}
    over["light_extinction"] = numbers("Monthly Light Extinction")
    over["canopy_view_adjustment"], = numbers("Canopy View Adj Factor")
    under = {}
    for key, name in LAYER_KEYS:
        over[name], under[name] = numbers(key)
    for layer, values in (("Overstory", over), ("Understory", under)):
        values["lai"] = numbers(f"{layer} Monthly LAI")
        values["albedo"] = numbers(f"{layer} Monthly Alb")
        values["root_fraction"] = numbers(f"{layer} Root Fraction")
    return found["Vegetation Description 1"], {
        "source": "the INPUT file of the case",
        "canopy": list(CANOPY_LAYERS), "overstory": over,
        "understory": under}


def with_vegetation(text, case, vegetation_map):
    """An INPUT file with the vegetation of a standard case in place of its
    section [VEGETATION]."""
    start, end = t12.section(text, "VEGETATION")
    lines = [f"Vegetation Map File = {vegetation_map}",
             *vegetation_entries(case.vegetation, case.soil)]
    return text[:start] + "\n".join(lines) + "\n\n" + text[end:]


# ----------------------------- the vegetation --------------------------
def uniform(name, item):
    return {"map": "uniform", "class": name, "classes": {name: item}}


def of_kind(item, canopy):
    """The class with some of its canopy layers."""
    return {"source": item["source"], "canopy": list(canopy),
            **{layer: item[layer] for layer in canopy}}


def raster(path, grid, values, nodata=None, transform=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(path, "w", driver="GTiff", height=values.shape[0],
                       width=values.shape[1], count=1, dtype=values.dtype,
                       crs=grid.crs, transform=transform or grid.transform,
                       nodata=nodata) as out:
        out.write(values, 1)
    return str(path)


def from_quarters(basin, run, names, classes):
    """A section with a class for each quarter of the grid: north-west,
    north-east, south-west, south-east. The numbers of the raster, and with
    them those of the classes, follow the order of ``classes``."""
    grid = basin.grid
    row, col = grid.rows // 2, grid.cols // 2
    number = {name: 10 * i for i, name in enumerate(classes, start=1)}
    values = np.zeros(grid.shape, "uint8")
    for name, part in zip(names, (np.s_[:row, :col], np.s_[:row, col:],
                                  np.s_[row:, :col], np.s_[row:, col:])):
        values[part] = number[name]
    return {"map": "file", "path": raster(
        basin.folder / run / "classes.tif", grid, values),
        "numbers": {v: k for k, v in number.items()}, "classes": classes}


def severity(basin):
    """A burn severity raster: 0 in the western half of the grid and 600 in
    the eastern half, in cells of 0.3 of a cell of the case. They line up
    with the middle of the grid and with nothing else of it."""
    grid = basin.grid
    size = 0.3 * grid.dx
    west_cells = grid.cols // 2 * 10 // 3 + 2
    middle = grid.west + grid.cols // 2 * grid.dx
    shape = (grid.rows * 10 // 3 + 4, west_cells + (grid.cols * 10 // 3) + 2)
    values = np.zeros(shape, "float32")
    values[:, west_cells:] = 600
    return raster(basin.folder / "burn" / "severity.tif", grid, values,
                  transform=from_origin(middle - west_cells * size,
                                        grid.north + 0.5 * size, size, size))


def sections(basin):
    """The `vegetation` sections to run, {run: section}, and the raster that
    gives the present class again."""
    name, item = present(basin.text)
    kinds = {name: item, **{kind: of_kind(item, canopy)
                            for kind, canopy in KINDS.items()}}
    found = {kind: uniform(kind, value) for kind, value in kinds.items()}
    found = {"present": found.pop(name), **found}
    four = [f"quarter_{i}" for i in range(1, 5)]
    found["same"] = from_quarters(basin, "same", four,
                                  dict.fromkeys(four, item))
    found["kinds"] = from_quarters(basin, "kinds", list(kinds), kinds)
    found["turned"] = from_quarters(basin, "turned", list(kinds),
                                    dict(reversed(kinds.items())))
    burned = f"{name}_high"
    found["halves"] = {
        "map": "file", "path": t12.halves(basin, "halves", 5, 9),
        "numbers": {5: name, 9: burned},
        "classes": {name: item, burned: kinds["overstory_only"]}}
    found["burn"] = {**found["present"], "burn": {
        "path": severity(basin), "classes": {"high": {
            "from": SEVERE, "change": {"without": ["understory"]}}}}}
    again = {"map": "file", "path": raster(
        basin.folder / "file" / "classes.tif", basin.grid,
        basin.mask.astype("uint8") * 7, nodata=0),
        "numbers": {7: name}, "classes": {name: item}}
    return found, again


def build(basin, name, vegetation, cache="cache"):
    """The soil of the case and a `vegetation` section of a configuration on
    the grid of the DHSVM case: the standard case, its map for DHSVM and what
    `casewright build` says of the vegetation. ``cache`` is the folder that
    keeps what is fetched."""
    folder = basin.folder / name
    folder.mkdir(parents=True, exist_ok=True)
    data = yaml.safe_load(template_text())
    data["models"] = ["dhsvm"]      # no settings: the standard case alone
    data["case"]["cache_dir"] = str(cache)
    data["soil"], data["vegetation"] = basin.soil, vegetation
    (folder / "case.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
    config = load_config(folder / "case.yaml")
    case = StandardCase(basin.name, basin.grid, {
        "basin_mask": Field(basin.mask.astype("uint8"), ("input",)),
        "elevation": Field(basin.dem.astype("float32"), ("input",))},
        {"input": Source("the DHSVM input of the case", "", "")})
    add_soil(case, config.soil)
    said = add_vegetation(case, config.vegetation, config.period,
                          config.cache_dir)
    wrong = case.problems()
    if wrong:
        raise SystemExit(f"{basin.name}, {name}: {wrong[0]}")
    write_vegetation_map(case, folder / "veg.bin")
    return case, said


# ----------------------------- the tables ------------------------------
def values_rows(basin, text):
    """The entries of the class before and after, compared as DHSVM holds
    them: 4-byte floats, or text."""
    old = t12.entries(basin.text, "VEGETATION")
    new = t12.entries(text, "VEGETATION")

    def held(value):
        try:
            return [np.float32(float(v)) for v in value.split()]
        except ValueError:
            return value
    rows = []
    for key, value in old.items():
        if not key.endswith(" 1"):
            continue
        written = new.pop(key, None)
        rows.append({
            "basin": basin.name, "key": key[:-2], "present": value,
            "written": "" if written is None else written,
            "same": "not written" if written is None else
            "yes" if held(value) == held(written) else "no"})
    rows += [{"basin": basin.name, "key": key[:-2], "present": "",
              "written": value, "same": "new"}
             for key, value in new.items() if key.endswith(" 1")]
    return rows


def map_row(basin, case, how):
    path = basin.folder / how / "veg.bin"
    classes = np.fromfile(path, "u1")
    return {"basin": basin.name, "map": how, "cells": classes.size,
            "cells_of_the_grid": basin.mask.size,
            "classes": " ".join(str(v) for v in np.unique(classes)),
            "filled_outside_the_basin": case.vegetation.filled[0],
            "filled_in_the_basin": case.vegetation.filled[1],
            "same_as_the_present_map": "yes" if path.read_bytes()
            == basin.vegetation_map.read_bytes() else "no"}


def class_rows(basin, cases):
    """The classes of each run that is compared file by file, and how many
    files are those of the other run."""
    rows = []
    for run, (other, same) in COMPARED.items():
        name = "present" if run == "present_a" else run
        numbers = np.fromfile(basin.folder / name / "veg.bin",
                              "u1").reshape(basin.mask.shape)
        classes = cases[name].vegetation.classes
        cells = [int((numbers[basin.mask] == i).sum())
                 for i in range(1, len(classes) + 1)]
        if not all(cells):
            raise SystemExit(f"{basin.name}, {run}: a class has no cell")
        files = t12.same_output(basin, other, run)
        rows.append({
            "basin": basin.name, "run": run,
            "classes": " ".join(item.name for item in classes),
            "basin_cells": " ".join(str(v) for v in cells),
            "compared_with": other, "files": len(files),
            "files_the_same": sum(row["same"] == "yes" for row in files),
            "expected": "all the same" if same else "not all"})
    return rows


def balance(basin, run):
    """Evapotranspiration and flow into the channels over the whole run,
    mm of the basin."""
    text = (basin.folder_of(run) / "output"
            / "Mass.Final.Balance").read_text()
    return {name: float(re.search(rf"{key} \.+\s+(\S+)", text)[1])
            for name, key in (("evapotranspiration_mm", "ET"),
                              ("into_channels_mm", "ChannelInt"))}


def flow_rows(basin):
    """The flow with each canopy kind against that of the present class from
    the same start, and what the start alone does."""
    names = ("present", *KINDS)
    flows = {(name, start): basin.flow(f"{name}_{start}")
             for name in names for start in STARTS}
    pairs = [("present", "b", "present", "a")] + [
        (kind, start, "present", start) for kind in KINDS
        for start in STARTS]
    return [{"basin": basin.name, "vegetation": name,
             "started_from": STARTS[start],
             "against": f"{other}, from {STARTS[from_]}", "point": point,
             **t12.change(flows[name, start][point],
                          flows[other, from_][point])}
            for name, start, other, from_ in pairs
            for point in flows[name, start]]


# ----------------------------- the limits ------------------------------
def limit_changes(text):
    """The one-day runs: what is changed, the key of the one entry that is,
    and the INPUT file with the change."""
    found = t12.entries(text, "VEGETATION")
    long_line = "Understory Monthly LAI 1"
    line, = re.findall(r"(?m)^Understory Monthly LAI.*$", text)

    def vegetation(what, key, value):
        return what, key, t12.set_entry(text, "VEGETATION", key, value)

    def month(what, key, number, value):
        values = found[key].split()
        values[number - 1] = value
        return vegetation(what, key, " ".join(values))
    return [
        ("nothing", "", text),
        month("overstory without leaves in December",
              "Overstory Monthly LAI 1", 12, "0.0"),
        month("overstory almost without leaves in December",
              "Overstory Monthly LAI 1", 12, "0.01"),
        month("understory without leaves in January",
              "Understory Monthly LAI 1", 1, "0.0"),
        vegetation("crown down to 0.05 of the height", "Trunk Space 1",
                   "0.05"),
        vegetation("crown down to 0.06 of the height", "Trunk Space 1",
                   "0.06"),
        vegetation("a thirteenth monthly albedo", "Overstory Monthly Alb 1",
                   found["Overstory Monthly Alb 1"] + " 0.20"),
        vegetation("a class named glacier", "Vegetation Description 1",
                   "Glacier_north"),
        *[(f"blanks up to a line of {length} characters", long_line,
           text.replace(line, line.ljust(length)))
          for length in (MAX_LINE, MAX_LINE + 1)],
        ("reference height of 10 m", REFERENCE_HEIGHT,
         t12.set_entry(text, "CONSTANTS", REFERENCE_HEIGHT, "10.0"))]


def one_day(folder, text):
    """Run DHSVM on the first day of the case, with the name of the output
    folder in the last line of the INPUT file; return its exit status, what
    it printed, the mass error, and how many numbers in Aggregated.Values
    are NaN. The name is not the full one: DHSVM aborts where it has more
    than 78 characters (source: RouteSubSurface.c:125, 342)."""
    shutil.rmtree(folder, ignore_errors=True)
    (folder / "output").mkdir(parents=True)
    text = t12.set_entry(text, "TIME", "Model End", "01/02/2016-00")
    text = re.sub(r"(?m)^Output Directory.*\n", "", text).rstrip("\n")
    (folder / "INPUT").write_text(f"{text}\nOutput Directory = output/\n")
    done = subprocess.run([os.environ["CB_DHSVM"], "INPUT"], cwd=folder,
                          capture_output=True, text=True, errors="replace")
    said = [line.strip() for line in done.stdout.splitlines()
            if line.strip()]
    if done.returncode:
        return done.returncode, said, "", ""
    balance = (folder / "output" / "Mass.Final.Balance").read_text()
    error = re.search(r"Mass Error \(mm\)\.*\s+-?(\S+)", balance)[1]
    nan = len(re.findall(r"\bnan\b", (
        folder / "output" / "Aggregated.Values").read_text(), re.IGNORECASE))
    return done.returncode, said, error, nan


def package_says(basin, name, key, text):
    """What this package does with the vegetation class of an INPUT file:
    write it, write it with a note, or refuse it. The changed line is judged
    as the lines that the package writes are."""
    start = rf"(?m)^{key.removesuffix(' 1')}\b.*$" if key else "^$"
    try:
        case, _ = build(basin, name, uniform(*present(text)))
        vegetation_entries(case.vegetation, case.soil)
        check_lines(re.findall(start, text), "the changed line",
                    VegetationFileError)
    except (ConfigError, VegetationFileError) as exc:
        return "refused", str(exc)
    said = notes(case.vegetation)
    return ("written, with a note", said[0]) if said else ("written", "")


def limit_rows(basin):
    rows = []
    for what, key, text in limit_changes(basin.text):
        name = f"limits/{what.replace(' ', '_')}"
        answer, why = package_says(basin, f"{name}/package", key, text)
        status, said, error, nan = one_day(basin.folder / name / "dhsvm",
                                           text)
        glacier = sum("resetting glacier swe" in line for line in said)
        rows.append({
            "change": what, "entry": key,
            "package": answer if key != REFERENCE_HEIGHT
            else "not judged here (T16)",
            "dhsvm_exit_status": status,
            "dhsvm_says": said[-1] if status else
            f"snow set to 5 m {glacier} times" if glacier else "",
            "mass_error_mm": error, "nan_in_aggregated_values": nan})
        if why:
            print(f"[{what}] {why}")
    return rows


# ----------------------------- the earlier burn maps -------------------
def burn_rows(basin):
    """The burn classes of the earlier scripts against those of this
    package, cell by cell in the basin."""
    where = [os.environ.get(name) for name in ("CB_BURN_SEVERITY",
                                               "CB_BURN_MAPS")]
    if not all(where):
        print("\npart 3 is left out: CB_BURN_SEVERITY and CB_BURN_MAPS "
              "are not set")
        return []
    path, folder = (Path(text).expanduser().resolve() for text in where)
    rows = []
    for name, limits in EARLIER.items():
        earlier = np.fromfile(folder / f"{name}.bin", "u1").reshape(
            basin.mask.shape)
        case, _ = build(basin, name, {
            **uniform(*present(basin.text)), "burn": {
                "path": str(path), "classes": {
                    f"from_{limit}": {"from": limit, "change": {
                        "without": ["understory"]}} for limit in limits}}})
        ours = case.fields["vegetation_class"].values
        record = case.vegetation.burn.basin
        rows.append({
            "map": name, "limits": " ".join(str(v) for v in limits),
            "classes": len(case.vegetation.classes),
            "basin_cells": int(basin.mask.sum()),
            "same_basin": "yes" if ((earlier > 0) == basin.mask).all()
            else "no",
            "without_burn_severity": record["cells_without_burn_severity"],
            "cells_that_differ": int((ours != earlier)[basin.mask].sum())})
    return rows


# ----------------------------- the runs --------------------------------
def runs_of(job):
    """Run a vegetation from the state of the case, and a canopy kind of the
    whole basin from its own state too; return the mass errors, mm."""
    basin, name, text = job
    if name == "reference":
        return {"reference": basin.run_reference()}
    if name in COMPARED:
        return {name: basin.run(name, text)}
    text = t12.set_entry(text, "OUTPUT", "Number of Model States", 1)
    text = t12.set_entry(text, "OUTPUT", "State Date 1", basin.state_date)
    errors = {f"{name}_a": basin.run(f"{name}_a", text)}
    state = basin.folder / name / "state_b"
    t12.own_state(basin, f"{name}_a", state)
    errors[f"{name}_b"] = basin.run(f"{name}_b", t12.set_entry(
        text, "OUTPUT", "Initial State Directory", f"{state}/"))
    return errors


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    tables = {name: [] for name in (
        "vegetation_values", "vegetation_maps", "limits", "burn_maps",
        "wader", "same_output", "class_maps", "runs", "flow_change")}
    basins = [Chiwawa(), CampBranch()]      # the long runs first
    tables["limits"] = limit_rows(basins[1])
    tables["burn_maps"] = burn_rows(basins[1])
    jobs, cases = [], {}
    for basin in basins:
        found, again = sections(basin)
        jobs.append((basin, "reference", None))
        cases[basin.name] = {}
        for name, vegetation in found.items():
            case, said = build(basin, name, vegetation)
            print(f"\n{basin.name} [{name}] " + "\n    ".join(said))
            cases[basin.name][name] = case
            text = with_vegetation(basin.text, case,
                                   basin.folder / name / "veg.bin")
            jobs.append((basin, name, text))
            if name == "present":
                tables["vegetation_values"] += values_rows(basin, text)
                tables["vegetation_maps"] += [
                    map_row(basin, case, "present"),
                    map_row(basin, build(basin, "file", again)[0], "file")]

    with ThreadPoolExecutor(4) as pool:
        for (basin, _, _), errors in zip(jobs, pool.map(runs_of, jobs)):
            for run, error in errors.items():
                flow = basin.flow(run)["outlet"]
                step = (flow.index[1] - flow.index[0]).total_seconds()
                tables["runs"].append({
                    "basin": basin.name, "run": run, "started_from":
                    STARTS["b" if run.endswith("_b") else "a"],
                    "mass_error_mm": error, **balance(basin, run),
                    "mean_outlet_m3_s": round(float(flow.mean()) / step, 4)})
                print(f"{basin.name}, {run}: mass error {error:g} mm",
                      flush=True)

    for basin in basins:
        for run in CHECKED:
            tables["wader"] += [{"run": run, **row}
                                for row in t12.wader(basin, run)]
        tables["same_output"] += t12.same_output(basin)
        tables["class_maps"] += class_rows(basin, cases[basin.name])
        tables["flow_change"] += flow_rows(basin)

    for name, rows in tables.items():
        if not rows:
            continue
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            t12.write(args.write / f"{name}.csv", rows)

    failed = [f"{row['basin']}: {row['key']} is another value"
              for row in tables["vegetation_values"]
              if row["same"] not in ("yes", "not written")]
    failed += [f"{row['basin']}: the map from `{row['map']}` is not the "
               "present map" for row in tables["vegetation_maps"]
               if row["same_as_the_present_map"] != "yes"]
    failed += [f"{row['basin']}, {row['run']}: {row['rule']} "
               f"{row['outcome']}, {row['errors']} errors, "
               f"{row['warnings']} warnings" for row in tables["wader"]
               if row["rule"] in ("DHSVM-MAP-001", "DHSVM-MAP-002")
               and (row["outcome"], row["errors"], row["warnings"])
               != ("pass", 0, 0)]
    failed += [f"{row['basin']}, {row['run']}: {row['files_the_same']} of "
               f"{row['files']} files are those of {row['compared_with']}; "
               f"expected {row['expected']}" for row in tables["class_maps"]
               if not row["files"] or (row["files_the_same"] == row["files"])
               != (row["expected"] == "all the same")]
    failed += [f"{row['change']}: the package says {row['package']}, DHSVM "
               f"ends with status {row['dhsvm_exit_status']}"
               for row in tables["limits"] if "judged" not in row["package"]
               and (row["package"] == "refused")
               != (row["dhsvm_exit_status"] != 0)]
    failed += [f"{row['map']}: {row['cells_that_differ']} cells differ from "
               "the earlier map" for row in tables["burn_maps"]
               if row["cells_that_differ"] or row["same_basin"] != "yes"]
    print("\n" + ("\n".join(failed) or "all criteria are met"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
