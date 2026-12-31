"""What the repair of the DEM in section 7 of docs/quick_start.md is worth
(T24, T26).

    python scripts/acceptance/t24_repair.py OWN DHSVM [--write FOLDER]

OWN is the folder `own` that the walk through the page leaves, with
cane_creek.yaml and data/dem_lowered.tif, and DHSVM the program. casewright and
wader must be installed. The script builds two cases there for the water year
2020, `as_it_is` with the elevations of 3DEP and `lowered` with the DEM that
the page makes of them. The first one is allowed to leave 3% of the basin
without a way to a channel. DHSVM runs in both at once, from the same cold
start. The first time needs the network, 1 GB of weather.

1. The build of `lowered` goes through with no share allowed.
2. wader has no error for it, and at least one for `as_it_is`.
3. At the end of the year `lowered` has less than 0.5 mm of water on the
   ground, and `as_it_is` more than ten times as much as that case.

It also counts the lowered cells that are not below the lowest ground that
3DEP has in them, in its own cells of 10 m. There the water has such a way in
the field, and the cell of the case was too wide to show it.

repair.csv has the numbers. Exit status 1 if a criterion fails. About 4
minutes on 4 cores.
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import yaml
from rasterio.warp import Resampling, reproject

from casewright.config import load_config
from casewright.report.runs import read_balance
from casewright.terrain import elevations, terrain_case

START, END = "2019-10-01T05:00", "2020-10-01T05:00"
PARTS = 6           # of the side of a cell, where the finer DEM is read
# The DEM of each, None for that of the page at its end, and the share that
# may stay on the ground. The day is that of the page
CASES = {"as_it_is": ({"map": "3dep", "as_of": "2026-12-18"}, 0.03),
         "lowered": (None, 0)}


def build(own, name):
    """Build one of the CASES and return its folder for DHSVM."""
    dem, share = CASES[name]
    data = yaml.safe_load((own / "cane_creek.yaml").read_text())
    data["case"]["output_dir"] = name
    data["dem"] = dem or data["dem"]
    data["routing"]["max_stranded_share"] = share
    data["period"].update(start=START, end=END)
    (own / f"{name}.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
    done = subprocess.run([sys.executable, "-m", "casewright", "build",
                           f"{name}.yaml"], cwd=own, text=True,
                          capture_output=True)
    if done.returncode:
        sys.exit(done.stderr)
    return own / name / "dhsvm"


def errors(folder):
    """How many errors wader finds, and the rules that find them."""
    done = subprocess.run([sys.executable, "-m", "wader", "check", "dhsvm",
                           "INPUT", "--json"], cwd=folder, text=True,
                          capture_output=True)
    said = json.loads(done.stdout)
    return said["counts"]["error"], " ".join(
        item["rule"]["id"] for item in said["results"]
        if item["outcome"] == "fail" and item["rule"]["severity"] == "error")


def terrain(path):
    """The case of a configuration, as far as the terrain goes."""
    case, _ = terrain_case(load_config(path), crop=False)
    return case


def slopes(path):
    """The smallest and the largest slope of the reaches."""
    slope = terrain(path).network.reaches.slope
    return dict(least_slope=round(slope.min(), 5),
                largest_slope=round(slope.max(), 5))


def lowest(grid, path):
    """The lowest ground of the DEM at ``path`` in every cell of ``grid``."""
    parts = np.full((grid.rows * PARTS, grid.cols * PARTS), np.nan, "float32")
    with rasterio.open(path) as src:
        reproject(rasterio.band(src, 1), parts, dst_crs=grid.crs,
                  dst_transform=grid.transform * grid.transform.scale(
                      1 / PARTS), dst_nodata=np.nan,
                  resampling=Resampling.bilinear)
    return parts.reshape(grid.rows, PARTS, grid.cols, PARTS).min(axis=(1, 3))


def repair(before, after):
    """What the repaired DEM of the configuration ``after`` changes."""
    case = terrain(before)
    grid, cells = case.grid, case.network.channel_cells
    height = terrain(after).fields["elevation"].values
    fall = np.nan_to_num(case.fields["elevation"].values - height)
    found = dict(cells_lowered=int((fall > 0).sum()),
                 with_a_channel=int((fall[cells.row, cells.col] > 0).sum()),
                 at_most_m=round(float(fall.max()), 2),
                 volume_m3=round(float(fall.sum()) * grid.dx * grid.dy))
    fine = elevations(load_config(before)).path
    below = (lowest(grid, fine) - height)[fall > 0]
    return found | dict(not_below_fine_ground=int((below <= 0).sum()),
                        less_than_half_a_m_below=int((below < 0.5).sum()))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("own", type=Path)
    parser.add_argument("dhsvm", type=Path)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    folders = {name: build(args.own, name) for name in CASES}
    rows = {name: dict(zip(("errors", "rules"), errors(folder)),
                       **slopes(args.own / f"{name}.yaml"))
            for name, folder in folders.items()}
    runs = {}
    for name, folder in folders.items():
        with open(folder / "dhsvm.log", "w") as log:
            runs[name] = subprocess.Popen(
                [args.dhsvm.expanduser().resolve(), "INPUT"], cwd=folder,
                stdout=log, stderr=subprocess.STDOUT)
    for name, run in runs.items():
        if run.wait():
            sys.exit(f"DHSVM ended with status {run.returncode} in {name}")
        found = dict(read_balance(
            folders[name] / "output" / "Mass.Final.Balance"))
        rows[name].update(
            precipitation_mm=found["Precip/Inflow"],
            into_channels_mm=found["ChannelInt"],
            on_the_ground_mm=found["Final Surface"],
            mass_error_mm=found["Mass Error (mm)"])
    rows["lowered"].update(repair(
        *(args.own / f"{name}.yaml" for name in CASES)))
    table = pd.DataFrame(rows).T.rename_axis("dem")
    print(table.to_string())
    if args.write:
        table.to_csv(args.write / "repair.csv", lineterminator="\n")
    left = {name: row["on_the_ground_mm"] for name, row in rows.items()}
    fine = (rows["lowered"]["errors"] == 0 < rows["as_it_is"]["errors"]
            and left["lowered"] < 0.5
            and left["as_it_is"] > 10 * left["lowered"])
    print("ok" if fine else "FAILED")
    return 0 if fine else 1


if __name__ == "__main__":
    sys.exit(main())
