"""Soil classes from SOLUS100, on Camp Branch and Chiwawa (T12).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    python scripts/acceptance/t12_solus100.py [--write FOLDER]

It needs the network: the files of SOLUS100 are on storage.googleapis.com.

Part 1, the map.

- The 18 files that the package reads have the checksums that it knows.
- In blocks of 51.2 km spread over the whole map: sand, silt and clay have a
  value at the same places, and there they add up to 100. Reported: where a
  depth has none although another has one.

Part 2, both basins from the start with `casewright build`, as in
t16_input_set.py but for the soil: its classes come from SOLUS100, with the
values of the package's table. The eight values that no texture table gives
stay those of the case.

- Every cell of the grid has a class, sandy loam in at least 95% of the
  basin, and none of wader's rules has a finding.
- Sand, silt and clay are what the map says: within 1% of the mean of 100
  points in each cell, each with numpy's trapezoidal rule over the depth, from
  the files on the server, wherever the whole cell has values.
- A second build that finds no network writes the same case and the same
  input for DHSVM from what the first one kept. Without that it stops.
- DHSVM runs to the end.

Part 3, the present DHSVM input with only the soil map and the class entries
of [SOILS] made from SOLUS100, and with the package's defaults for the other
eight values as well where the case has its own. Three runs of each, as in
part 2 of t12_soil.py, compared with the present soil started in the same
way. DHSVM has to run to the end; the flows are reported without a limit,
because the values differ on purpose.

17 runs of DHSVM, four at a time, 13 minutes. Of Camp Branch, whose
station file is not in this repository, the tables have differences in
percent only.

Exit status 1 if a criterion fails; the script stops if a build or a run does
not end well.
"""

import argparse
import json
import os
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
from rasterio.transform import rowcol  # noqa: E402
from rasterio.warp import transform, transform_bounds  # noqa: E402
from rasterio.windows import Window  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))

import t12_soil as t12  # noqa: E402
import t16_input_set as t16  # noqa: E402
from test_standard_case import same  # noqa: E402

from casewright import solus100  # noqa: E402
from casewright.downloads import about  # noqa: E402
from casewright.soil import texture_classes  # noqa: E402
from casewright.standard_case import (FRACTIONS, CaseError,  # noqa: E402
                                      read_case)

# numpy before 2.0 has it under its older name
trapezoid = getattr(np, "trapezoid", None) or np.trapz
BLOCK = 512                 # cells; how the files are cut
EVERY = 7                   # every seventh block in both directions
FROM = 3                    # the first one
EXPECTED, LEAST = "sandy_loam", 95      # of the basin, percent
POINTS = 10                 # in a cell, along each side
CLOSE = 1.0                 # percent of sand, silt or clay
MAP_RULES = "DHSVM-MAP-001", "DHSVM-MAP-002"
NOBODY = "127.0.0.1:9"      # no server listens there
NO_NETWORK = {**dict.fromkeys(("http_proxy", "https_proxy", "HTTP_PROXY",
                               "HTTPS_PROXY", "all_proxy", "ALL_PROXY"),
                              f"http://{NOBODY}"),
              "GDAL_HTTP_PROXY": NOBODY, "no_proxy": "", "NO_PROXY": ""}
# How this script reads the files on the server: no other files are looked for
# beside them, and a server that is busy or silent is asked again
BY_GDAL = {"GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
           "CPL_VSIL_CURL_ALLOWED_EXTENSIONS": ".tif",
           "GDAL_HTTP_MAX_RETRY": "3", "GDAL_HTTP_RETRY_DELAY": "1",
           "GDAL_HTTP_LOW_SPEED_TIME": "20", "GDAL_HTTP_LOW_SPEED_LIMIT": "1"}


# ----------------------------- the map ---------------------------------
def file_rows():
    """What the server says about the files, and whether the package knows
    them."""
    return [{"file": name, "bytes": said["bytes"], "changed": said["changed"],
             "md5": said["md5"],
             "known": "yes" if said["md5"] == md5 else "no"}
            for name, md5 in solus100.MD5.items()
            for said in [about(solus100.ADDRESS + name)]]


def by_depth(windows):
    """Sand, silt and clay in some windows of the files on the server: for
    each window an array (3, depths, rows, columns)."""
    def read(name):
        with rasterio.Env(**BY_GDAL), rasterio.open(
                f"/vsicurl/{solus100.ADDRESS}{name}") as src:
            return [src.read(1, window=window) for window in windows]
    with ThreadPoolExecutor(6) as pool:
        layers = list(pool.map(read, solus100.MD5))
    return [np.reshape(parts, (3, len(solus100.DEPTHS), *parts[0].shape))
            for parts in zip(*layers)]


def country_rows():
    """Blocks spread over the whole map: at each depth the cells with a value,
    and the sums; and how many blocks have a value at all."""
    windows = [Window(BLOCK * col, BLOCK * row, BLOCK, BLOCK)
               for row in range(FROM, solus100.SHAPE[0] // BLOCK, EVERY)
               for col in range(FROM, solus100.SHAPE[1] // BLOCK, EVERY)]
    values = np.stack(by_depth(windows), axis=2).astype("int16")
    there = values != solus100.NO_VALUE
    whole, some = there.all(axis=0), there.any(axis=0)
    somewhere = whole.any(axis=0)
    rows = []
    for depth, (cm, has, part) in enumerate(zip(solus100.DEPTHS, whole,
                                                some)):
        sums = values[:, depth][:, has].sum(axis=0)
        above = whole[:depth].any(axis=0)
        below = whole[depth + 1:].any(axis=0)
        rows.append({
            "depth_cm": cm, "cells_with_a_value": int(has.sum()),
            "cells_with_some_of_the_three": int((part & ~has).sum()),
            "least_sum": int(sums.min()), "greatest_sum": int(sums.max()),
            "without_but_with_one_at_another_depth":
                int((somewhere & ~has).sum()),
            "of_these_with_one_below": int((~has & below).sum()),
            "of_these_with_none_above": int((~has & below & ~above).sum())})
    return rows, (len(windows), int(somewhere.any(axis=(1, 2)).sum()),
                  int(somewhere.sum()))


# ----------------------------- the two cases ---------------------------
class CampBranch(t16.CampBranch):
    task = "t12_solus100"
    folder_of = t12.CampBranch.folder_of        # that of a run of part 3


class Chiwawa(t16.Chiwawa):
    task = "t12_solus100"
    folder_of = t12.Chiwawa.folder_of
    points = t12.Chiwawa.points


def soils(basin):
    """The `soil` sections of part 3: the present soil, and SOLUS100."""
    found, own = t12.soils(basin)
    present = found["present"]
    soil = {"map": "solus100", "layers_m": present["layers_m"],
            # both cases keep all they have: no cell without a class
            "missing_in_basin": "nearest"}
    if not own:
        return {"present": present, "solus100": soil}
    return {"present": present, "solus100_defaults": soil, "solus100": {
        **soil, "every_class": found["sandy_loam"]["every_class"]}}


# ----------------------------- from the start --------------------------
def build(path, environment=()):
    """Run `casewright build` as a command; return its exit status and what
    it said."""
    done = subprocess.run([sys.executable, "-m", "casewright", "build", path],
                          capture_output=True, text=True,
                          env={**os.environ, **dict(environment)})
    return done.returncode, done.stderr if done.returncode else done.stdout


def twice(basin, product, **sections):
    """built_twice() for a case from the start, with the soil of SOLUS100 and
    these sections of the configuration."""
    folder, data = t16.from_the_start(basin, "pyflwdir")
    data["soil"] = {**soils(basin)["solus100"],
                    "depth": data["soil"]["depth"]}
    return built_twice(basin, folder, data | sections, product)


def built_twice(basin, folder, data, product):
    """Build the configuration ``data`` in ``folder`` twice, the second time
    without a network; and once more without both a network and what was kept
    of ``product``. Returns the folder of the first and of the second build,
    what the first one said and what the last one did."""
    path = folder / "case.yaml"

    def built(cache, environment=()):
        data["case"]["cache_dir"] = str(cache)
        path.write_text(yaml.safe_dump(data))
        return build(path, environment)
    cache, first = t16.empty(folder / "cache"), folder / "first"
    status, said = built(cache)
    if status:
        raise SystemExit(f"{path}: casewright build failed\n{said}")
    out = Path(data["case"]["output_dir"])
    out.rename(first)
    status, again = built(cache, NO_NETWORK)
    if status:
        raise SystemExit(f"{path}: the second build failed\n{again}")
    second = folder / "second"
    out.rename(second)
    shutil.rmtree(folder / "no_cache", ignore_errors=True)
    shutil.copytree(cache, folder / "no_cache",
                    ignore=shutil.ignore_patterns(f"{product}-*"))
    status, stopped = built(folder / "no_cache", NO_NETWORK)
    return first, second, said, {
        "basin": basin.name, "exit_status": status,
        "case_written": "yes" if out.exists() else "no",
        "files_kept": len(list((folder / "no_cache").glob(f"{product}-*"))),
        "said": stopped.strip()}


def compared(basin, first, second):
    """Every file of two builds. Two of them hold the time at which they were
    written: the manifest, and the file of the network, whose tables are
    compared, with all else that the standard case holds."""
    def case_is_the_same():
        try:
            same(*(read_case(folder / "standard_case")
                   for folder in (first, second)))
        except (AssertionError, CaseError):
            return False
        return True

    def manifest(folder):
        found = json.loads((folder / "standard_case" / "manifest.json"
                            ).read_text())
        del found["created"], found["files"]["network.gpkg"]
        return found
    rows = []
    for path in sorted(p for p in first.rglob("*") if p.is_file()):
        name = path.relative_to(first)
        other = second / name
        how = "without the time of writing"
        if path.name == "network.gpkg":
            equal = case_is_the_same()
        elif path.name == "manifest.json":
            equal = manifest(first) == manifest(second)
        else:
            how = "byte for byte"
            equal = other.is_file() and (path.read_bytes()
                                         == other.read_bytes())
        rows.append({"basin": basin.name, "file": str(name), "compared": how,
                     "same": "yes" if equal else "no"})
    more = {p.relative_to(second) for p in second.rglob("*") if p.is_file()
            } - {Path(row["file"]) for row in rows}
    return rows + [{"basin": basin.name, "file": str(name),
                    "compared": "only in the second build", "same": "no"}
                   for name in sorted(more)]


def class_rows(name, case):
    """How many cells of the grid and of the basin each class has."""
    mask = case.fields["basin_mask"].values == 1
    numbers = case.fields["soil_class"].values
    return [{"basin": name, "class": item.name,
             "cells": int((numbers == i).sum()),
             "basin_cells": int((numbers[mask] == i).sum()),
             "of_the_basin_pct": round(
                 100 * float((numbers[mask] == i).mean()), 2)}
            for i, item in enumerate(case.soil.classes, start=1)]


def map_row(name, case):
    """What SOLUS100 has under the grid."""
    mask = case.fields["basin_mask"].values == 1
    counted = case.soil.texture.counted
    row = {"basin": name, "cells_of_the_grid": mask.size,
           "basin_cells": int(mask.sum()),
           "grid_cells_without_a_value": case.soil.filled[0],
           "basin_cells_without_a_value": case.soil.filled[1],
           "cells_of_the_map_in_the_basin":
               counted["cells_of_the_map"]["in_the_basin"],
           **{f"of_these_without_a_value_at_{at.replace(' ', '_')}":
              cells["in_the_basin"]
              for at, cells in counted["without_a_value_at"].items()}}
    for part in FRACTIONS:
        values = case.fields[part].values[mask]
        row[f"{part}_pct"] = (f"{values.mean():.1f} ({values.min():.1f} to "
                              f"{values.max():.1f})")
    return row


def point_row(name, case):
    """Sand, silt and clay of a case against the mean of points in each cell,
    read from the server once more, where all points have all depths."""
    grid = case.grid
    left, bottom, right, top = transform_bounds(
        grid.crs, solus100.MAP_CRS, grid.west,
        grid.north - grid.rows * grid.dy, grid.west + grid.cols * grid.dx,
        grid.north)
    with rasterio.open(f"/vsicurl/{solus100.ADDRESS}"
                       f"{next(iter(solus100.MD5))}") as src:
        (first, last), (west, east) = rowcol(src.transform, [left, right],
                                             [top, bottom])
        window = Window(west - 1, first - 1, east - west + 3,
                        last - first + 3)
        where = src.window_transform(window)
    values, = by_depth([window])
    values = np.where(values == solus100.NO_VALUE, np.nan, values)
    means = trapezoid(values, solus100.DEPTHS, axis=1) / 100
    total = np.zeros((3, *grid.shape))
    rows, cols = np.mgrid[:grid.rows, :grid.cols]
    for i in range(POINTS):
        for j in range(POINTS):
            x, y = transform(
                grid.crs, solus100.MAP_CRS,
                (grid.west + (cols + (j + 0.5) / POINTS) * grid.dx).ravel(),
                (grid.north - (rows + (i + 0.5) / POINTS) * grid.dy).ravel())
            row, col = rowcol(where, x, y)
            total += means[:, row, col].reshape(total.shape)
    total /= POINTS**2
    whole = np.isfinite(total[0])
    own = np.array([case.fields[part].values for part in FRACTIONS])
    apart = np.abs(own - total)[:, whole]
    return {"basin": name, "cells": whole.size,
            "cells_with_all_values": int(whole.sum()),
            **{f"{part}_{word}_difference_pct": round(float(number), 3)
               for part, away in zip(FRACTIONS, apart)
               for word, number in (("mean", away.mean()),
                                    ("largest", away.max()))},
            "cells_with_another_class": int((
                texture_classes(*own[:, whole])
                != texture_classes(*total[:, whole])).sum())}


# ----------------------------- the flows -------------------------------
def flow_rows(basin, names):
    """The flow of each soil against that of the present one."""
    rows = []
    for run, started in t12.STARTS.items():
        present = basin.flow(f"present_{run}")
        for name in names:
            if name != "present":
                flow = basin.flow(f"{name}_{run}")
                rows += [{"basin": basin.name, "soil": name,
                          "started_from": started, "point": point,
                          **t12.change(flow[point], present[point])}
                         for point in flow]
    return rows


# ----------------------------- the script ------------------------------
def failures(tables, stopped):
    failed = [f"{row['file']} is not the file that the package knows"
              for row in tables["files"] if row["known"] != "yes"]
    failed += [f"at {row['depth_cm']} cm: "
               f"{row['cells_with_some_of_the_three']} cells have some of the "
               f"three, the sums go from {row['least_sum']} to "
               f"{row['greatest_sum']}" for row in tables["country"]
               if row["cells_with_some_of_the_three"]
               or (row["least_sum"], row["greatest_sum"]) != (100, 100)]
    for row in tables["map"]:
        rows = [r for r in tables["classes"] if r["basin"] == row["basin"]]
        cells = sum(r["cells"] for r in rows)
        if cells != row["cells_of_the_grid"]:
            failed.append(f"{row['basin']}: {cells} cells have a class")
        share = sum(r["of_the_basin_pct"] for r in rows
                    if r["class"] == EXPECTED)
        if share < LEAST:
            failed.append(f"{row['basin']}: {EXPECTED} in {share}% of the "
                          "basin")
    failed += [f"{row['basin']}: {key} {value}" for row in tables["points"]
               for key, value in row.items()
               if "largest" in key and not value <= CLOSE]
    failed += [f"{row['basin']}, second build: {row['file']} is not the same"
               for row in tables["second_build"] if row["same"] != "yes"]
    failed += [f"{row['basin']}: with neither a network nor what was kept "
               f"the build ends with status {row['exit_status']}, a case is "
               f"written: {row['case_written']}" for row in stopped
               if row["exit_status"] != 1 or row["case_written"] != "no"
               or row["files_kept"] or solus100.ADDRESS not in row["said"]]
    # PNNL's own network file has a warning of wader (T12)
    failed += [f"{row['basin']}, {row['input']}: {row['rule']} "
               f"{row['outcome']}, {row['errors']} errors, "
               f"{row['warnings']} warnings" for row in tables["wader"]
               if (row["input"] == "from the start"
                   or row["rule"] in MAP_RULES)
               and (row["outcome"], row["errors"], row["warnings"])
               != ("pass", 0, 0)]
    rules = pd.DataFrame(tables["wader"]).groupby(["basin", "input"]).size()
    failed += [f"{key}: {count} rules of wader, not 14"
               for key, count in rules.items() if count != 14]
    return failed


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    tables = {"files": file_rows()}
    tables["country"], (blocks, on_land, cells) = country_rows()
    print(f"{blocks} blocks of the map, {on_land} with a value, in {cells} "
          "cells")
    basins = Chiwawa(), CampBranch()        # the long runs first
    tables |= {name: [] for name in (
        "map", "classes", "points", "second_build", "wader", "runs",
        "flow_change")}
    jobs, starts, stopped = [], {}, []
    for basin in basins:
        first, second, said, without = twice(basin, "solus100")
        print(f"[{basin.name}, from the start] " + "\n    ".join(
            line for line in said.splitlines()
            if "SOLUS100" in line or "soil class" in line))
        print(f"[{basin.name}, with neither a network nor what was kept] "
              f"status {without['exit_status']}: {without['said']}")
        stopped.append(without)
        case = read_case(first / "standard_case")
        tables["map"].append(map_row(basin.name, case))
        tables["classes"] += class_rows(basin.name, case)
        tables["points"].append(point_row(basin.name, case))
        tables["second_build"] += compared(basin, first, second)
        starts[basin.name] = first / "dhsvm"
        tables["wader"] += [
            {"basin": basin.name, "input": "from the start", **{
                key: row[key] for key in ("rule", "outcome", "errors",
                                          "warnings", "summary")}}
            for row in t16.wader(basin.name, "pyflwdir", first / "dhsvm")]
        for name, soil in soils(basin).items():
            made, notes = t12.build(basin, name, soil)
            print(f"[{basin.name}, {name}] " + "\n    ".join(notes))
            jobs.append((basin, name, t12.with_soil(
                basin.text, made, basin.folder / name / "soil.bin")))

    with ThreadPoolExecutor(4) as pool:
        whole = {name: pool.submit(t16.finished, folder)
                 for name, folder in starts.items()}
        for (basin, name, _), errors in zip(jobs, pool.map(t12.runs_of,
                                                           jobs)):
            tables["runs"] += [
                {"basin": basin.name, "input": "the present one",
                 "soil": name, "started_from": started,
                 "mass_error_mm": error}
                for started, error in zip(t12.STARTS.values(), errors)]
        for name, run in whole.items():
            row = t16.step_row(name, "from the start", run.result())
            if row["from_the_first_to_the_last"] != "yes" \
                    or row["files_with_nan"]:
                raise SystemExit(f"{name}, from the start: DHSVM left out "
                                 "steps or gave numbers that are none")
            tables["runs"].append({
                "basin": name, "input": "from the start", "soil": "solus100",
                "started_from": "a cold start",
                "mass_error_mm": row["mass_error_mm"]})

    for basin in basins:
        names = [name for other, name, _ in jobs if other is basin]
        tables["flow_change"] += flow_rows(basin, names)
        tables["wader"] += [
            {"basin": basin.name, "input": "the present one", **{
                key: row[key] for key in ("rule", "outcome", "errors",
                                          "warnings", "summary")}}
            for row in t12.wader(basin, "solus100_a")]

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
