"""What it changes on Camp Branch, a small basin with little snow, to run
DHSVM without terrain shading.

    python scripts/acceptance/terrain_shading_camp_branch.py DHSVM WORK
        [--write FOLDER]

DHSVM is the program, built from DHSVM-PNNL e6f333d, and WORK a folder for the
case and for what is downloaded. terrain_shading.py asks the same of Chiwawa,
where snow makes the flow. Camp Branch, 3.4 km2 in North Carolina, faces
southeast, and all that is used here is public.

`casewright build` makes the case: the example of `casewright init` with the
boundary, the DEM and the clock of Camp Branch, for the water years 2017 to
2019 by the hour. So the weather is that of AORC, the soil that of SOLUS100,
the land cover Annual NLCD's of 2016, and the values are the package's own.
What has no default is as in the example, the soil depth of 2 to 6 m too. Two
settings are other ones, those of the other scripts for Camp Branch: a channel
starts where 47,571.5 m2 drain, not 50,000, and the width and the bank height
of the channels follow the Appalachian Highlands, not the whole country. DHSVM
runs the three years twice in a row, the second time from the state at the end
of the first, in five ways:

- `none`: with the input as it is built, which has `Shading = FALSE`;
- `own`: with maps for every hour that own_maps in terrain_shading.py makes
  from the DEM, up to 20 cells or 560 m beyond the basin;
- `own_south`, `own_northeast` and `own_north`: with the maps of the same land
  after a turn, so that the basin as a whole falls to the south, the northeast
  and the north. Only the light on it is another one. The DEM of DHSVM, the
  channels, the soil, the land cover and the weather stay as they are, so
  without maps these are `none`, too.

The flow of `none` is compared with that of each other way as there. There is
no limit for that.

Criteria:

- DHSVM ends with status 0 and has a record for every step and no number that
  is none. The mass error is at most 1 mm.
- In the basin the DEM of the case is the one that the maps are made from.

Tables of the second time, with --write. In all three `maps` is the way that
`none` is set against, and `own` in the name of a column means with them:

camp_branch.csv          each water year and all three: the flow at the outlet
                         without the maps against that with them; and what
                         falls on the basin, what leaves it in both ways, the
                         light on it, and the most snow that ever lies there
camp_branch_months.csv   each month of the year, all three years: the light in
                         the maps over a day, 1 for flat, open ground, and
                         what it changes
camp_branch_reaches.csv  the flow of every reach, all three years

8 minutes, and what the first build needs to download 3 GB of AORC. Exit
status 1 if a criterion fails.
"""

import argparse
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))

from common import TOOLKIT, records, set_entries  # noqa: E402
from terrain_shading import (LEFT_OUT, change, checks, empty,  # noqa: E402
                             flows, light_of_a_day, means, own_maps, percent,
                             rounded, unsound)

from casewright.config import template_text  # noqa: E402
from casewright.standard_case import read_case  # noqa: E402

FIXTURE = TOOLKIT / "tests" / "fixtures" / "camp_branch"
CELL = 28.15774009521518            # m
START, END = pd.Timestamp("2016-10-01"), pd.Timestamp("2019-10-01")
# the maps, and where the basin falls to after the turn, in degrees from north
FALLS_TO = {"own": None, "own_south": 180, "own_northeast": 45, "own_north": 0}
WAYS, TIMES = ("none", *FALLS_TO), ("first", "second")
MAPS = """TRUE
Shading data path = ../maps_{way}/Shadow
Shading data extension = bin
Skyview data path = ../maps_{way}/SkyView.bin
"""


def build(work):
    """The case for DHSVM; returns its folder."""
    data = yaml.safe_load(template_text())
    data |= {
        "case": {"name": "camp_branch", "output_dir": str(work / "out"),
                 "cache_dir": str(work / "cache")},
        "basin": {"polygon": str(FIXTURE / "basin.geojson")},
        "grid": {"crs": "EPSG:32617", "resolution": CELL},
        "dem": {"path": str(FIXTURE / "dem.tif"), "source": "3DEP",
                "version": "2022-07-25", "licence": "public domain"},
        "routing": {"channel_area_m2": 47571.5},
        "channels": {"hydraulic_geometry": "appalachian_highlands"},
        "period": {"start": f"{START:%Y-%m-%d}T00:00-05:00",
                   "end": f"{END:%Y-%m-%d}T00:00-05:00",
                   "timestep_minutes": 60}}
    data["vegetation"]["year"] = 2016
    data["models"]["dhsvm"] |= {"time_zone_meridian": -75,
                                "output": {"streamflow": "all"}}
    (work / "case.yaml").write_text(yaml.safe_dump(data))
    shutil.rmtree(work / "out", ignore_errors=True)
    subprocess.run([sys.executable, "-m", "casewright", "build",
                    str(work / "case.yaml")], check=True)
    return work / "out" / "dhsvm"


def write_maps(work, case):
    """All the maps, on the grid of the case. Returns what they need to be
    read, and by how much the two DEMs differ in the basin, m."""
    text = (case / "INPUT").read_text()

    def entry(name):
        return float(re.search(rf"(?m)^{name}\s*=\s*(\S+)", text)[1])
    shape = tuple(int(entry(f"Number of {name}"))
                  for name in ("Rows", "Columns"))
    where = [entry(name) for name in (
        "Center Latitude", "Center Longitude", "Time Zone Meridian")]
    with rasterio.open(FIXTURE / "dem.tif") as src:
        dem, edge = src.read(1).astype(float), src.bounds
    top = round((edge.top - entry("Extreme North")) / CELL)
    left = round((entry("Extreme West") - edge.left) / CELL)
    part = np.s_[..., top:top + shape[0], left:left + shape[1]]
    mask, given = (np.fromfile(case / "input" / f"{name}.bin", kind
                               ).reshape(shape)
                   for name, kind in (("mask", "u1"), ("dem", "<f4")))
    mask = mask > 0
    south, east = (slope[part][mask].mean()
                   for slope in np.gradient(dem, CELL))
    falls = np.degrees(np.arctan2(-east, south)) % 360
    print(f"as a whole the basin falls by "
          f"{np.degrees(np.arctan(np.hypot(south, east))):.1f} degrees, to "
          f"{falls:.1f} degrees from north")
    for way, to in FALLS_TO.items():
        own_maps(empty(work / f"maps_{way}"), dem, CELL,
                 [*where, 0 if to is None else to - falls], 24, part)
    return where, mask, np.abs(dem[part] - given)[mask].max()


def run_twice(dhsvm, work, case, way):
    """The three years twice in a row."""
    states, stamp = case / "state", START
    for time in TIMES:
        folder = empty(work / f"{way}_{time}")
        for name in ("input", "forcing"):
            (folder / name).symlink_to(case / name)
        for name in ("output", "state"):
            (folder / name).mkdir()
        for path in states.glob(f"*.State.{stamp:%m.%d.%Y}*"):
            shutil.copy(path, folder / "state" / path.name.replace(
                f"{stamp:%m.%d.%Y}", f"{START:%m.%d.%Y}"))
        text = (case / "INPUT").read_text()
        (folder / "INPUT").write_text(text if way == "none" else set_entries(
            text, {"Shading": MAPS.format(way=way)}))
        with open(folder / "log", "w") as log:
            done = subprocess.run([str(dhsvm), "INPUT"], cwd=folder,
                                  stdout=log, stderr=subprocess.STDOUT)
        if done.returncode:
            raise SystemExit(f"DHSVM stopped, see {folder / 'log'}")
        print(f"{folder.name} is done", flush=True)
        states, stamp = folder / "output", END


def tables(work, case, where, mask):
    names = {int(f[0]): line.split('"')[1] for line, f in records(
        case / "input" / "stream.network.dat")}
    km2 = read_case(work / "out" / "standard_case").network.reaches.set_index(
        "reach_id").drainage_area / 1e6
    flow = {way: flows(work / f"{way}_second", names)[START + LEFT_OUT:]
            for way in WAYS}
    steps = {way: means(work / f"{way}_second") for way in WAYS}
    outlet, count = km2.idxmax(), END.year - START.year
    new, years, months, reaches = flow["none"], [], [], []
    for way in FALLS_TO:
        old, both = flow[way], {"none": steps["none"], "own": steps[way]}
        for year in (*range(START.year + 1, END.year + 1), "all"):
            part = slice(None) if year == "all" else slice(
                f"{year - 1}-10-01", f"{year}-09-30")
            own = both["own"][part]
            years.append({
                "maps": way, "water_year": year,
                **change(new[outlet][part], old[outlet][part]),
                "precipitation_mm": rounded(1000 * own["Precip(m)"].sum()),
                **{f"{name}_{one}_mm": rounded(1000 * run[part][column].sum())
                   for name, column in (("evapotranspiration", "TotalET"),
                                        ("to_channels", "ChannelInt"))
                   for one, run in both.items()},
                **{f"shortwave_{one}_w_m2": rounded(
                    run[part].PixelShortIn.mean())
                   for one, run in both.items()},
                "most_snow_own_mm": rounded(1000 * own.Swq.max())})
        for month in range(1, 13):
            light = light_of_a_day(
                work / f"maps_{way}", month, where, 24, mask.shape)
            months.append({
                "maps": way, "month": month,
                "light": rounded(light[mask].mean(), 3),
                "flow_pct": percent(*(
                    one[outlet][one.index.month == month].sum()
                    for one in (new, old))),
                **{f"evapotranspiration_{one}_mm": rounded(
                    1000 * run[run.index.month == month].TotalET.sum() / count)
                   for one, run in both.items()}})
        reaches += [{"maps": way, "reach": reach, "km2": rounded(area, 3),
                     **change(new[reach], old[reach])}
                    for reach, area in km2.items()]
    return {"camp_branch": years, "camp_branch_months": months,
            "camp_branch_reaches": reaches}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("dhsvm", type=Path, metavar="DHSVM")
    parser.add_argument("work", type=Path, metavar="WORK")
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    dhsvm, work = args.dhsvm.resolve(), args.work.resolve()

    work.mkdir(parents=True, exist_ok=True)
    case = build(work)
    where, mask, apart = write_maps(work, case)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda way: run_twice(dhsvm, work, case, way), WAYS))

    for name, rows in tables(work, case, where, mask).items():
        table = pd.DataFrame(rows)
        print(f"\n{name}\n" + table.to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            table.to_csv(args.write / f"{name}.csv", index=False,
                         lineterminator="\n")
    steps = pd.date_range(START, END, freq="h", inclusive="left")
    found = {run: checks(work / run, steps) for run in (
        f"{way}_{time}" for way in WAYS for time in TIMES)}
    print("\n" + pd.DataFrame(found).T.to_string())
    print(f"in the basin the two DEMs differ by {apart:g} m at most")
    wrong = [f"{run}: {row}" for run, row in found.items() if unsound(row)]
    if apart:
        wrong.append("the maps are made from another DEM")
    print("\n".join(wrong) or "all criteria are met")
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
