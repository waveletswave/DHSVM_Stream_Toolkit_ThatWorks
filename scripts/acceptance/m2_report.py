"""Numbers of the M2 report that no other script gives: the flow that its
figure 1 draws, the noon of DHSVM's sun, how long the example takes, what the
height of AORC's wind is worth, and what two faults of this package did before
they were found.

    export CB_MET=/path/to/met_file.txt       # as for t12_soil.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5
    python scripts/acceptance/m2_report.py [--write FOLDER]

It needs the network for part 3.

Part 1, the flow at the outlet of PNNL's Chiwawa case by day and by month,
with one part of the case replaced by that of the package and without. The
eight runs are those that t12_solus100.py, t13_soil_depth.py, t14_nlcd.py and
t16_input_set.py leave in CHI_WORK; these run first. The first five days are
left out as in their records. What the flow of the year, of November to March
and of the highest 1% of the steps changes by, and the efficiency of the daily
flow, have to be the numbers of the records. A step counts for the day in
which it starts, whose date DHSVM gives it. The tables end with September 30,
1971; the runs have one step more.

Part 2, how much later than the sun DHSVM has its noon, for every day of a
year. The noon of DHSVM comes from its own function SolarDay, which is
compiled from the source with a C compiler (`cc`) and run alone. That of the
sun is the middle of the radiation at the top of the atmosphere in
casewright.sun, whose formulas are those of the U.S. Naval Observatory. The
place and the meridian are at longitude 0, so what remains is the equation of
time. Beside it stands the same with the sign of that equation turned.

Part 3, the time that the example of `casewright init` takes with nothing
changed, for the boundary of Camp Branch: `casewright build` from an empty
folder, with its downloads, and DHSVM after it. The DEM is one of the
downloads since T26; before, that of tests/fixtures/camp_branch was given. It
depends on the machine and the network, so nothing else should run beside it.

Part 4, the water year 2017 of both basins with the weather of AORC, again
with more wind. AORC has the wind at 10 m, and DHSVM takes it as that at
`Reference Height`. Here it is multiplied by what a logarithmic profile over
short grass gives between the two heights (Allen et al. 1998, FAO Irrigation
and Drainage Paper 56, equation 47). The runs that it starts from are those
that `t15_aorc.py --months 12` leaves; the change is reported as there, without
a limit. On Chiwawa, with 865 stations, the run takes half an hour.

Part 5, two faults. GDAL places the cells of a grid only roughly unless it is
asked for exact places: how many cells then get another class from the maps of
Annual NLCD that t14_nlcd.py leaves. And a DEM that does not declare its number
for missing data: the elevation that a cell of AORC at the edge of Camp Branch
gets when the columns farthest west of the DEM of the tests hold such a number,
without the limits that the package has for it since the review, and with them.

Exit status 1 if a number of part 1 is not that of its record.
"""

import argparse
import os
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import timedelta
from pathlib import Path
from unittest.mock import patch

import geopandas
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import Resampling, reproject, transform_bounds

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import t11_chiwawa_flows as chi  # noqa: E402
import t12_soil as t12  # noqa: E402
import t14_nlcd as t14  # noqa: E402
import t15_aorc as aorc  # noqa: E402
import t16_input_set as t16  # noqa: E402
from common import CASE, streamflow  # noqa: E402
from stranded_water import camp_branch_files  # noqa: E402

from casewright import aorc as weather  # noqa: E402
from casewright.config import template_text  # noqa: E402
from casewright.grid import resampled  # noqa: E402
from casewright.nlcd import land_cover  # noqa: E402
from casewright.sun import sky_radiation  # noqa: E402
from casewright.terrain import InputError  # noqa: E402

AUDIT = HERE.parents[1] / "docs" / "audit"
DEM = HERE.parents[1] / "tests" / "fixtures" / "camp_branch" / "dem.tif"
STEP = 3 * 3600             # s
END = "1971-10-01"
OWN = "its own state after a year"
# The panels of the figure: the run with the part of the package, the run of
# the present case from the same start, and the row of the record.
PANELS = {
    "soil": ("cw_t12_solus100_solus100_b", "cw_t12_solus100_present_b",
             "solus100_2026_12_27",
             {"soil": "solus100", "started_from": OWN}),
    "soil_depth": ("cw_t13_map_cut_b", "cw_t13_pnnl_b",
                   "soil_depth_2026_12_27",
                   {"run": "map_cut_b", "against": "pnnl_b"}),
    "vegetation": ("cw_t14_nlcd_nlcd_2025_b", "cw_t14_nlcd_present_b",
                   "nlcd_2026_12_27",
                   {"vegetation": "nlcd_2025", "against": "present",
                    "started_from": OWN}),
    "no_shadows": ("t16_by_hand", "t16_reference", "input_set_2026_12_27",
                   {}),
}
WIND = 10.                  # m, the height of the wind of AORC
# How many columns of the DEM hold which number, and what the file declares
EDGES = ((0, None, None), (2, -9999, None), (4, -9999, None), (4, 0, None),
         (4, -9999, -9999))
YEAR = 2017
NOON = """
#include <stdio.h>
void SolarDay(int, float, float, float, float *, float *, float *, float *,
              float *, float *, float *);
/* SolarAngle, in the same file and not called here, asks for this one */
unsigned char fequal(float a, float b) { return a == b; }
int main(void)
{
  float noon, declination, half, sunrise, sunset, adjustment, distance;
  int day;
  for (day = 1; day <= 365; day++) {
    SolarDay(day, 0., 0., 0., &noon, &declination, &half, &sunrise, &sunset,
             &adjustment, &distance);
    /* solar time = the time of the clock + TimeAdjustment */
    printf("%.6f\\n", noon - adjustment);
  }
  return 0;
}
"""


# ------------------------------ the flow -------------------------------
def outlet(run):
    """m3/s at the outlet in each step after the first five days, read as in
    the record of the run."""
    if run.startswith("t16"):
        flow = t16.flow(CASE / "run" / run)["outlet_1"]
    else:
        stamps, flows = streamflow(run)
        flow = pd.Series(flows["Chiwawa"], pd.to_datetime(
            stamps, format="%m.%d.%Y-%H:%M:%S"))
    return flow.iloc[chi.SKIP:] / STEP


def recorded(record, row):
    """The change of the flow at the outlet of Chiwawa that a record has."""
    table = pd.read_csv(AUDIT / record / "flow_change.csv")
    for key, value in {"basin": "chiwawa", "point": "outlet", **row}.items():
        table = table[table[key] == value]
    return table.squeeze()


def month_rows(panel, package, present):
    a, b = (flow.groupby(flow.index.strftime("%Y-%m")).mean()
            for flow in (package, present))
    return [{"panel": panel, "month": month,
             "present_m3_s": round(b[month], 3),
             "package_m3_s": round(a[month], 3),
             "change_pct": round(100 * (a[month] / b[month] - 1), 1)}
            for month in b.index]


# ------------------------------ the noon -------------------------------
def noon_of_dhsvm():
    """The hour of the clock at which DHSVM has its noon, day by day."""
    with tempfile.TemporaryDirectory() as folder:
        code, program = Path(folder) / "noon.c", Path(folder) / "noon"
        code.write_text(NOON)
        subprocess.run(["cc", "-w", f"-I{t16.SOURCE}", str(code),
                        str(t16.SOURCE / "CalcSolar.c"), "-lm", "-o",
                        str(program)], check=True)
        said = subprocess.run([str(program)], check=True,
                              capture_output=True, text=True).stdout
    return np.array(said.split(), float)


def noon_of_the_sun(days, step=300):
    """The same of the sun: the middle of the radiation of each day."""
    slots = np.arange(86400 // step)
    starts = (days.to_numpy("datetime64[s]")[:, None]
              + slots * np.timedelta64(step, "s")).ravel()
    sky = sky_radiation(starts, timedelta(seconds=step), [0.], [0.]).reshape(
        len(days), -1)
    return (sky * (slots + 0.5)).sum(axis=1) / sky.sum(axis=1) * step / 3600


def noon_rows():
    days = pd.date_range(f"{YEAR}-01-01", periods=365)
    model, sun = noon_of_dhsvm(), noon_of_the_sun(days)
    return [{"date": day.strftime("%Y-%m-%d"),
             "later_than_the_sun_min": round(60 * late, 1),
             "with_the_sign_turned_min": round(60 * turned, 1)}
            for day, late, turned in zip(days, model - sun,
                                         24 - model - sun)]


# ----------------------------- the example -----------------------------
def example_row():
    """Seconds from the boundary to the input of DHSVM, and from there to the
    end of its run."""
    folder = t16.empty(Path(os.environ["CB_WORK"]) / "m2_example")
    data, files = folder / "data", camp_branch_files()
    data.mkdir()
    geopandas.read_file(files["basin"]["polygon"]).to_file(
        data / "basin.gpkg")
    path = folder / "casewright.yaml"
    path.write_text(template_text(), encoding="utf-8")
    start = time.monotonic()
    run, _ = t16.build(path)
    built = time.monotonic()
    t16.finished(run)
    return {"basin": "camp_branch", "cores": os.cpu_count(),
            "build_s": round(built - start),
            "dhsvm_s": round(time.monotonic() - built)}


# ------------------------------ the wind -------------------------------
def over_grass(height):
    """The wind at a height over short grass, in parts of a number that is
    the same for every height."""
    return np.log(67.8 * height - 5.42)


def wind_row(basin):
    """The run of a basin again, with the wind of AORC brought from 10 m to
    the reference height of DHSVM."""
    folder = basin.folder / "first" / "dhsvm"
    made = aorc.again(folder, "wind_at_reference", "INPUT", "input", "state")
    height = float(re.search(r"(?m)^Reference Height = (\S+)",
                             (folder / "INPUT").read_text())[1])
    more = over_grass(height) / over_grass(WIND)
    (made / "forcing").mkdir()
    for path in (folder / "forcing").iterdir():
        table = pd.read_csv(path, sep=" ", header=None, dtype=str)
        table[2] = (more * table[2].astype(float)).round(5)
        table.to_csv(made / "forcing" / path.name, sep=" ", header=False,
                     index=False)
    t16.finished(made)
    return {"basin": basin.name, "reference_height_m": height,
            "wind_times": round(more, 3), **aorc.worth(basin, folder, made)}


# ----------------------------- two faults ------------------------------
def place_rows(basin):
    """The cells that get another class from a map where GDAL places them as
    it does by default, up to an eighth of a cell of the map off."""
    grid, rows = basin.grid, []
    for year in sorted({*t14.YEARS[basin.name], t14.LATEST}):
        with rasterio.open(land_cover(grid, year, basin.folder
                                      / "cache").path) as src:
            values, where, crs = src.read(1), src.transform, src.crs
        roughly = np.full(grid.shape, np.nan)
        reproject(values.astype("float64"), roughly, src_transform=where,
                  src_crs=crs, src_nodata=np.nan,
                  dst_transform=grid.transform, dst_crs=grid.crs,
                  dst_nodata=np.nan, resampling=Resampling.nearest)
        exact = resampled(values, where, crs, grid, Resampling.nearest)
        rows.append({"basin": basin.name, "year": year, "cells": exact.size,
                     "with_another_class": int((roughly != exact).sum())})
    return rows


def edge_rows():
    """The elevation of the cell of AORC over the middle of the western edge
    of the DEM."""
    whole, rows = weather.cells(), []
    with rasterio.open(DEM) as src:
        values, profile = src.read(1), src.profile
        west, south, _, north = transform_bounds(src.crs, 4326, *src.bounds)
    row = np.abs(whole.y - (south + north) / 2).argmin(keepdims=True)
    col = np.abs(whole.x - west).argmin(keepdims=True)
    for wide, number, declared in EDGES:
        changed = values.copy()
        if wide:
            changed[:, :wide] = number
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "dem.tif"
            with rasterio.open(path, "w", **{
                    **profile, "nodata": declared}) as out:
                out.write(changed, 1)

            def elevation():
                return round(float(weather.mean_elevation(
                    path, whole.y[row], whole.x[col])[0].item()))
            with patch.multiple(weather, LOWEST=-1e9, HIGH=1e9):
                before = elevation()
            try:
                weather.check_dem(path, row, col)
                now = elevation()
            except InputError:
                now = "the build stops"
        rows.append({"columns": wide, "with": number, "declared": declared,
                     "without_the_limits_m": before, "with_them_m": now})
    return rows


# ----------------------------- the script ------------------------------
def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    days, months, failed = {}, [], []
    for panel, (new, old, record, row) in PANELS.items():
        package, present = outlet(new), outlet(old)
        there = recorded(record, row)
        for key, value in t12.change(package, present).items():
            print(f"{panel}, {key}: {value}")
            if value != there[key]:
                failed.append(f"{panel}, {key}: {value}, and {there[key]} "
                              f"in {record}")
        package, present = (flow[flow.index < END]
                            for flow in (package, present))
        months += month_rows(panel, package, present)
        days[f"{panel}_present_m3_s"] = present.resample("D").mean()
        days[f"{panel}_package_m3_s"] = package.resample("D").mean()
    by_day = pd.DataFrame(days).round(3).rename_axis("date").reset_index()
    by_day["date"] = by_day["date"].dt.strftime("%Y-%m-%d")

    example = [example_row()]           # before the runs that take a core
    places = [row for basin in (t14.Chiwawa(), t14.CampBranch())
              for row in place_rows(basin)]
    with ThreadPoolExecutor(2) as pool:
        wind = list(pool.map(wind_row, aorc.BASINS))

    for name, rows in {"flow_by_month": months,
                       "flow_by_day": by_day.to_dict("records"),
                       "noon": noon_rows(), "example": example,
                       "wind": wind, "places": places,
                       "edge_of_the_dem": edge_rows()}.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            t12.write(args.write / f"{name}.csv", rows)
    print("\n" + ("\n".join(failed) or "the changes are those of the "
                  "records"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
