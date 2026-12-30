"""What the repair of the DEM in section 7 of docs/quick_start.md is worth
(T24).

    python scripts/acceptance/t24_repair.py OWN DHSVM [--write FOLDER]

OWN is the folder `own` that the walk through the page leaves, with
cane_creek.yaml, data/dem.tif and data/dem_lowered.tif, and DHSVM the program.
casewright and wader must be installed. The script builds two cases there for
the water year 2020, `as_it_is` and `lowered`, one with each DEM. The first
one is allowed to leave 3% of the basin without a way to a channel. DHSVM runs
in both at once, from the same cold start. The first time needs the network,
1 GB of weather.

1. The build of `lowered` goes through with no share allowed.
2. wader has no error for it, and at least one for `as_it_is`.
3. At the end of the year `lowered` has less than 0.5 mm of water on the
   ground, and `as_it_is` more than ten times as much as that case.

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
import yaml

from casewright.report.runs import read_balance

START, END = "2019-10-01T05:00", "2020-10-01T05:00"
CASES = {"as_it_is": ("data/dem.tif", 0.03), "lowered": (None, 0)}


def build(own, name):
    """Build one of the CASES and return its folder for DHSVM."""
    dem, share = CASES[name]
    data = yaml.safe_load((own / "cane_creek.yaml").read_text())
    data["case"]["output_dir"] = name
    data["dem"]["path"] = dem or data["dem"]["path"]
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


def fall(own):
    """How far the repaired DEM lies below the other, cell by cell, m."""
    from casewright.config import load_config
    from casewright.terrain import terrain_case
    heights = []
    for name in CASES:
        case, _ = terrain_case(load_config(own / f"{name}.yaml"), crop=False)
        heights.append(case.fields["elevation"].values)
    return np.nan_to_num(heights[0] - heights[1])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("own", type=Path)
    parser.add_argument("dhsvm", type=Path)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    folders = {name: build(args.own, name) for name in CASES}
    rows = {name: dict(zip(("errors", "rules"), errors(folder)))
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
    lower = fall(args.own)
    rows["lowered"].update(cells_lowered=int((lower > 0).sum()),
                           by_more_than_1_m=int((lower > 1).sum()),
                           at_most_m=round(float(lower.max()), 2))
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
