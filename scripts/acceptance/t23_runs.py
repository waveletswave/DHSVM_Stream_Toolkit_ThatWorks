"""The runs of DHSVM on Chiwawa that T23 compares with a gauge.

    export CB_MET=/path/to/met_file.txt       # as for t18_end_to_end.py; no
    export CB_WORK=~/camp_branch              # file of Camp Branch is read
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CHI_WORK=~/chiwawa_ef5
    export WADER_CACHE=~/t23/cache            # a cache of its own
    export T23_WORK=~/t23
    python $CHI_WORK/wader/cases/chiwawa/fetch.py --no-trim
    python scripts/acceptance/t23_runs.py fetch [gauge] [stations] [aorc]
    python scripts/acceptance/t23_runs.py run [RUN ...] [--look] [--jobs N]
    python scripts/acceptance/t23_runs.py again
    python scripts/acceptance/t23_runs.py holes
    python scripts/acceptance/t23_runs.py days FOLDER

`fetch.py --no-trim` gets PNNL's Chiwawa example with all years of its
weather, 1950 to 2013. What it gets belongs into a cache of its own, because
the other scripts take the short tables. wader has to be installed in the
Python that runs this.

RUNS has the six runs of issue #83, C once more in the pieces of A, and four
short ones that have the defaults but for some values of PNNL's example. With
AORC each water year is a run of its own, from the state that the year before
left on October 1. A row of years begins cold one year before the first that
counts. Several rows go side by side, four at a time.

Eleven more were added after the flow had been compared, to find the reason of
what it showed. They change none of the others. `A_goes_on` is A for 2004 and
2009, where rows of it begin, from the state in which the row before ended; it
needs A. Five are PNNL's example with something in it changed. In
`E_no_shading` it has no terrain shading, as A to D have none: every cell gets
the sunlight of flat, open ground, whatever its slope, its aspect and the
ridges around it. And three faults of the example are put right, one after the
other. In `E_clock` its weather is no longer three hours late. In `E_mended`
no old snow lies in the basin at the start either. In `E_right_maps` its maps
of the shading are made anew by PNNL's own programs, with what is wrong in
them mended (MENDED below), for with those that come with it the basin as a
whole loses a tenth of its sunlight. `E_mended_no_shading` is `E_mended`
without terrain shading. The last five have terrain shading with the default
values: `C_right_maps` is C with the maps made anew, `C_pnnl_maps` C with those
of the example, and `C_own_maps` C with maps that owe nothing to PNNL's
programs (own_maps in terrain_shading.py). `A_right_maps` and `A_own_maps` are
A with the first and the last of these, in the six years of B and F. The maps
that are made anew need gcc, and PNNL's two programs for them. They are in
../src/DHSVM/program beside the folder of CB_DHSVM, so that has to be a DHSVM
that wader's build_dhsvm.sh built.

- `fetch` gets the days of the gauge and of three snow stations, and reads
  AORC again with GDAL alone: the mean over the basin and the cells of the
  stations, by day. The stations are SNOTEL of the NRCS, taken from NOAA's
  GHCN-Daily, which has them.
- `run` builds each year, asks wader, runs DHSVM and checks how it ended. A
  finding of wader that wader_rules.py does not expect stops the row before
  DHSVM starts, and so does each thing that is wrong after it. What is needed
  later is kept, the rest is deleted: a year with AORC has 320 MB. A year
  that is done is not run again, so the command can be given again after a
  break. `--look` builds the first year of each row and asks wader, no more.
- `again` builds one year of A, B, C and F a second time without a network.
  Each file has to be the one that the first build wrote. It also writes down
  what the two sets of values are in the mean of the basin.
- `holes` lists the hours of the runs for which AORC has no value in the
  cells that they have read, and looks whether the eight pieces of NOAA's
  store around theirs have one.
- `days` writes the files of the days into a folder, with the tables of the
  checks, two of what the evapotranspiration is made of and one of the
  sunlight. t23_gauge.py makes all other tables from the days.

A step of DHSVM has the time of its start, and a day of these files is one of
Pacific Standard Time. DHSVM writes no flow for the first step of a run, so
the first of October is the mean of the other seven steps in a year that is a
run of its own.

About 43 hours of one core, so 11 hours on four. 1.3 GB of memory for each run
with AORC.

Exit status 1 if one of the checks fails.
"""

import argparse
import fcntl
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import NamedTuple

for needed in ("CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK",
               "T23_WORK"):
    if needed not in os.environ:
        raise SystemExit(f"set {needed}; see the head of this file")

import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402
import zstandard  # noqa: E402
from pyproj import Transformer  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import t12_soil as t12  # noqa: E402
import t12_solus100 as solus  # noqa: E402
import t15_forcing as t15  # noqa: E402
import t16_input_set as t16  # noqa: E402
import t18_end_to_end as t18  # noqa: E402
import t23_gauge as gauge  # noqa: E402
import terrain_shading  # noqa: E402
import wader_rules  # noqa: E402
from common import BASELINE, CASE, CHI, DHSVM, grid  # noqa: E402

from casewright import aorc  # noqa: E402
from casewright.config import template_text  # noqa: E402
from casewright.downloads import RECORD, bucket_file  # noqa: E402

WORK = Path(os.environ["T23_WORK"]).resolve()
FIRST, LAST = 1992, 2013            # water years that are compared
ROWS = (1992, 1997), (1998, 2003), (2004, 2008), (2009, 2013)
SIX = (1998, 2003),
WHOLE = (FIRST, LAST),
STEP = timedelta(hours=3)
CLOCK = -8                          # Pacific Standard Time, hours from UTC
LAND_COVER = 2002
# hours. NOAA's store of AORC has four holes in the piece of Chiwawa from
# October 1990 to September 2013, and a build over them stops without this: no
# longwave from July 25 to 28, 1996, on February 12, 1998, and from September
# 13 to 15, 2006, and no wind from December 9 to 12, 1998
LONGEST_GAP = 97
CELL_KM2 = 0.0081
# what the evapotranspiration of DHSVM is made of, by the columns of
# Aggregated.Values. Story0 are the trees, Story1 is what grows below them.
# What goes from the snow to the air is not in these columns
PARTS = {"transpired_by_trees_mm": ("ActTransp.Story0",),
         "transpired_below_trees_mm": ("ActTransp.Story1",),
         "off_wet_leaves_mm": ("EvapCanopyInt.Story0",
                               "EvapCanopyInt.Story1"),
         "from_soil_mm": ("SoilEvap",)}
# the site of the USGS, and the parameter and the statistic: daily mean flow
GAUGE = "USGS-12456500", "00060", "00003"
USGS = "https://api.waterdata.usgs.gov/ogcapi/v0/collections/daily/items"
NOAA = "https://noaa-ghcn-pds.s3.amazonaws.com/csv/by_station"
# SNOTEL 1171, 606 and 699: the name in GHCN-Daily, latitude, longitude (as
# the NRCS gives them). Trinity is in the basin, Lyman Lake north of it and
# Pope Ridge east of it.
STATIONS = {"trinity": ("USS0020A46S", 48.07471, -120.84989),
            "lyman_lake": ("USS0020A23S", 48.19798, -120.91678),
            "pope_ridge": ("USS0020B24S", 47.9909, -120.56622)}
PIXEL = {"name": "Trinity", "x": 660169.6, "y": 5325946.1}
ERROR = 0.1, 0.5            # of the precipitation, percent; mm
RAIN = 0.1                  # percent, against AORC by GDAL
KEPT = ("Mass.Balance", "Aggregated.Values", "Streamflow.Only",
        "Pixel.Trinity")
# PNNL's example has fewer warnings of these two rules than wader_rules.py
# lists for it: wader is asked before the run, so there are no results yet,
# and [OUTPUT] is written anew, without the dates of seven states
FEWER = {"DHSVM-RUN-003": 0, "DHSVM-CFG-003": 1}
# what the build writes with the time of writing in it (t12_solus100.py)
WITH_TIME = "manifest.json", "network.gpkg"


class Run(NamedTuple):
    weather: str
    values: str             # soil, vegetation, soil depth and constants
    engine: str
    rows: tuple             # the water years that count, in rows
    by_year: bool           # each water year a run of its own
    after: str = ""         # the run whose row before it goes on from
    changed: tuple = ()     # see example() and with_shading()


RUNS = {
    "A": Run("aorc", "defaults", "pyflwdir", ROWS, True),
    "B": Run("aorc", "pnnl", "pyflwdir", SIX, True),
    "C": Run("pnnl", "defaults", "pyflwdir", WHOLE, False),
    "D": Run("pnnl", "pnnl", "pyflwdir", WHOLE, False),
    "E": Run("pnnl", "example", "pnnl", WHOLE, False),
    "F": Run("aorc", "defaults", "grass", SIX, True),
    "C_in_rows": Run("pnnl", "defaults", "pyflwdir", ROWS, True)}
# C for one water year with some values of PNNL's example: its soil, its
# vegetation, or one value of its trees in all forests of the map
SINGLE = "soil", "vegetation", "minimum_resistance", "cover"
ONE_YEAR = 1992
RUNS |= {f"C_{what}": Run("pnnl", what, "pyflwdir", ((ONE_YEAR,) * 2,), False)
         for what in SINGLE}
FORESTS = ("evergreen_forest", "deciduous_forest", "mixed_forest",
           "woody_wetland")
# Those that were added after the comparison, to find the reason of what it
# showed: A in the two years that the rows change most in C, from the state
# in which the row before them ended; E without terrain shading, as A to D
# are; E with one fault after the other put right; and without terrain
# shading when its clock and its old snow are right; and C and A, which have
# the default values, with terrain shading
RUNS |= {
    "A_goes_on": Run("aorc", "defaults", "pyflwdir",
                     tuple((first, first) for first, _ in ROWS[2:]), True,
                     after="A"),
    **{name: RUNS["E"]._replace(changed=changed) for name, changed in {
        "E_no_shading": ("no_shading",),
        "E_clock": ("clock",),
        "E_mended": ("clock", "no_old_snow"),
        "E_mended_no_shading": ("clock", "no_old_snow", "no_shading"),
        "E_right_maps": ("clock", "no_old_snow", "right_maps"),
    }.items()},
    "C_right_maps": RUNS["C"]._replace(changed=("right_maps",)),
    "C_pnnl_maps": RUNS["C"]._replace(changed=("pnnl_maps",)),
    "C_own_maps": RUNS["C"]._replace(changed=("own_maps",)),
    "A_right_maps": RUNS["A"]._replace(rows=SIX, changed=("right_maps",)),
    "A_own_maps": RUNS["A"]._replace(rows=SIX, changed=("own_maps",))}
# PNNL's two programs for the maps of terrain shading, and the words that are
# wrong in them. A slope that faces west gets another aspect: 57.3, the
# degrees of a radian, stands where 2 pi belongs. A ridge is looked for only
# as far as its height times the tangent of the sun's altitude, and the shadow
# is as long as the height divided by it. The light is that on a square metre
# of the slope, and DHSVM counts light, snow and water by the map. And both
# programs cut off the decimals
PROGRAMS = DHSVM.parents[1] / "src" / "DHSVM" / "program"
MENDED = {
    "make_shade_maps_bin": (
        ("57.29578 + (*aspect)", "2 * PI + (*aspect)"),
        ("tan(sal)*(max_elev - start_elev)",
         "(max_elev - start_elev)/tan(sal)"),
        ("*cos(slope[ny][nx]));",
         "*cos(slope[ny][nx])) / cos(slope[ny][nx]);"),
        ("sinesolaraltitude / 11.47)", "sinesolaraltitude / 11.47 + 0.5)")),
    "average_shadow_bin": (
        ("(unsigned char)temp[k]", "(unsigned char)(temp[k] + 0.5)"),)}


def pieces(run, row):
    """The runs of DHSVM of a row, as (first, last) water year. The first
    year of a row is the one before those that count, unless the row goes on
    from another."""
    first, last = row
    if run.after:
        return [(year, year) for year in range(first, last + 1)]
    if run.by_year:
        return [(year, year) for year in range(first - 1, last + 1)]
    return [(first - 1, last)]


def period(first, last):
    """The start of the first and the end of the last water year."""
    return datetime(first - 1, 10, 1), datetime(last, 10, 1)


def folder_of(kind, name, row, piece):
    return WORK.joinpath(kind, name, *("_".join(map(str, years))
                                       for years in (row, piece)))


def beginning(name, row):
    """The folder of the state that a row starts from: that in which the row
    before it ended if it goes on from one, else none."""
    other = RUNS[name].after
    if not other:
        return None
    before, = (years for years in RUNS[other].rows if years[1] == row[0] - 1)
    kept = folder_of("kept", other, before, pieces(RUNS[other], before)[-1])
    if not (kept / "done.json").exists():
        raise SystemExit(f"{name} {row[0]}: {other} has not come to its end")
    return kept / "state"


def say(*words):
    print(f"{datetime.now():%H:%M:%S}", *words, flush=True)


# ----------------------------- the case --------------------------------
class Chiwawa(t16.Chiwawa):
    """PNNL's case with all years of its weather, of which the runs read the
    part that they need."""

    task = "t23"

    def tables(self):
        start, end = period(FIRST - 1, LAST)
        first, last = (f"{day:%Y%m%d}" for day in (
            start - timedelta(days=1), end + timedelta(days=1)))
        folder, found = t16.empty(self.folder / "years"), []
        for *row, source in super().tables():
            path = folder / Path(source).name
            with open(source) as whole, open(path, "w") as part:
                part.writelines(line for line in whole if first <= (
                    line[6:10] + line[:2] + line[3:5]) <= last)
            found.append((*row, path))
        return found

    def configuration_of(self, run, folder, first, last, state):
        """The configuration of `casewright init` with the boundary and the
        DEM of PNNL, and what a run has otherwise."""
        start, end = period(first, last)
        data = yaml.safe_load(template_text())
        data |= self.terrain(folder, run.engine)
        data["case"] = {"name": self.name, "output_dir": str(folder / "out"),
                        "cache_dir": str(WORK / "downloads")}
        data["period"] = {
            "start": self.moment(start), "end": self.moment(end),
            "timestep_minutes": STEP // timedelta(minutes=1)}
        # SOLUS100 has no value under water and on bare rock
        data["soil"]["missing_in_basin"] = "nearest"
        data["vegetation"]["year"] = LAND_COVER
        models = data["models"]["dhsvm"]
        models["time_zone_meridian"] = 15 * CLOCK
        if run.values in ("pnnl", "soil"):
            data["soil"] = {**self.soil, "depth": {
                **self.depth_map, "missing_in_basin": "nearest"}}
        if run.values in ("pnnl", "vegetation"):
            data["vegetation"] = self.vegetation
        if run.values in ("minimum_resistance", "cover"):
            pnnl, = self.vegetation["classes"].values()
            data["vegetation"]["classes"] = {name: {
                "source": "PNNL's Chiwawa example", "overstory": {
                    run.values: pnnl["overstory"][run.values]}}
                for name in FORESTS}
        if run.values == "pnnl":
            models = data["models"]["dhsvm"] = self.settings()
        data["forcing"]["fill_gaps_up_to"] = LONGEST_GAP
        if run.weather == "pnnl":
            data["forcing"] = t15.station_section(
                self.by_rows, utc_offset_hours=CLOCK, stamp="end",
                on_clock_problem="report")
        models["output"] = {"pixels": [PIXEL]}
        if state:
            models["start"] = {"folder": str(state), "stamp": self.tag(start)}
        return data


def a_step_earlier(folder, start, end):
    """PNNL's tables with each stamp one step earlier, for the steps of a run
    and the day after it."""
    for path in sorted((CHI / "LivnehForcing").iterdir()):
        with open(path) as whole, open(folder / path.name, "w") as part:
            for line in whole:
                if not start.year <= int(line[6:10]) <= end.year:
                    continue
                stamp, numbers = line.split(maxsplit=1)
                time = datetime.strptime(stamp, "%m/%d/%Y-%H") - STEP
                if start <= time < end + timedelta(days=1):
                    part.write(f"{time:%m/%d/%Y-%H} {numbers}")


def shade_maps(folder, changes):
    """The maps of terrain shading of PNNL's example, by PNNL's two programs
    with some of their words changed: for the 15th of each month by the hour,
    then the mean of the three hours of a step."""
    folder.mkdir()
    for name in MENDED:
        words = (PROGRAMS / f"{name}.c").read_text()
        for old, new in changes.get(name, ()):
            if words.count(old) != 1:
                raise SystemExit(f"{name}.c does not have once: {old}")
            words = words.replace(old, new)
        (folder / f"{name}.c").write_text(words)
        subprocess.run(["gcc", "-w", "-O2", f"{name}.c", "-o", name, "-lm"],
                       cwd=folder, check=True)
    area = t12.entries(BASELINE.read_text(), "AREA")
    size = area["Number of Rows"], area["Number of Columns"]
    place = [area[key] for key in ("Grid spacing", "Center Longitude",
                                   "Center Latitude", "Time Zone Meridian")]
    make, average = (folder / name for name in MENDED)
    hourly = folder / "hourly"
    for month in range(1, 13):
        for order in (
                (make, CHI / "input" / "dem.bin", hourly, *size, *place,
                 "2000", f"{month}", "15", "1"),
                (average, hourly, folder / f"Shadow.{month:02d}.bin", "24",
                 "8", *size)):
            subprocess.run(order, check=True, stdout=subprocess.DEVNULL)
    hourly.unlink()


def right_maps(folder):
    """The maps of the shading made anew, see MENDED, in the folder of an
    input. With nothing changed the programs have to make the maps of the
    example."""
    shade_maps(folder / "again", {})
    for path in (folder / "again").glob("Shadow.*"):
        if path.read_bytes() != (CHI / "input" / "shadow" / path.name
                                 ).read_bytes():
            raise SystemExit(f"PNNL's {path.name} is not made again")
    shutil.rmtree(folder / "again")
    shade_maps(folder / "shade", MENDED)
    return "shade/Shadow"


def own_maps(folder):
    """The maps of the shading made from the DEM without PNNL's programs, in
    the folder of an input."""
    (folder / "shade").mkdir()
    terrain_shading.own_maps(
        folder / "shade", grid("dem.bin", "<f4").astype(float),
        terrain_shading.CELL, terrain_shading.place(),
        timedelta(days=1) // STEP)
    return "shade/Shadow"


def with_shading(folder, changed):
    """Switch terrain shading on in an input of this package, which has none.
    The maps are those of PNNL's example, as they are (pnnl_maps) or made
    anew (right_maps), or they owe nothing to PNNL's programs (own_maps). All
    are for the grid and the clock of the example, so the input needs both.
    """
    path = folder / "INPUT"
    text = path.read_text()
    for key in ("Number of Rows", "Number of Columns", "Extreme North",
                "Extreme West", "Time Zone Meridian"):
        ours, theirs = (float(t12.entries(words, "AREA")[key])
                        for words in (text, BASELINE.read_text()))
        if abs(ours - theirs) > 0.01:
            raise SystemExit(f"{key} is {ours}, and {theirs} for the maps")
    maps = CHI / "input" / "shadow"
    make = {("right_maps",): right_maps, ("own_maps",): own_maps}.get(changed)
    for key, value in (
            ("Shading", "TRUE"),
            ("Shading Data Path", make(folder) if make else maps / "Shadow"),
            ("Shading Data Extension", "bin"),
            ("Skyview Data Path", maps / "SkyView.bin")):
        text = t12.set_entry(text, "OPTIONS", key, value)
    path.write_text(text)


def example(basin, folder, first, last, changed=()):
    """PNNL's INPUT file as it is, for other years: the start, the end, and
    the section [OUTPUT]. It begins with the state that comes with it. What
    `changed` names is not as in the example:

    - no_shading: the terrain shading is switched off;
    - clock: each stamp of the weather is one step earlier. It is the end of
      its three hours, and DHSVM takes it as their start;
    - no_old_snow: no snow lies in the basin at the start, on October 1;
    - right_maps: the maps of the shading are made anew, see MENDED.
    """
    text = BASELINE.read_text()
    start, end = period(first, last)
    head, foot = t12.section(text, "OUTPUT")
    text = text[:head] + "\n".join([
        "Output Directory = output/", "Initial State Directory = state/",
        "Number of Output Pixels = 1", f"Name 1 = {PIXEL['name']}",
        f"North Coordinate 1 = {PIXEL['y']}",
        f"East Coordinate 1 = {PIXEL['x']}", "Number of Model States = 1",
        f"State Date 1 = {end:%m/%d/%Y-%H}", "Number of Map Variables = 0",
        "Number of Image Variables = 0", "Number of Graphics = 0",
        ""]) + text[foot:]
    for key, moment in (("Model Start", start), ("Model End", end - STEP)):
        text = t12.set_entry(text, "TIME", key, f"{moment:%m/%d/%Y-%H}")
    if "no_shading" in changed:
        text = t12.set_entry(text, "OPTIONS", "Shading", "FALSE")
    if "clock" in changed:
        text = t12.set_entry(text, "METEOROLOGY", "Met File Path", "weather/")
        (folder / "weather").mkdir()
        a_step_earlier(folder / "weather", start, end)
    if "right_maps" in changed:
        text = t12.set_entry(text, "OPTIONS", "Shading data path",
                             right_maps(folder))
    (folder / "output").mkdir()
    (folder / "state").mkdir()
    old = basin.tag(basin.start)
    for path in (CHI / "modelstate").glob(f"*.State.{old}*"):
        shutil.copy(path, folder / "state" / path.name.replace(
            old, basin.tag(start)))
    if "no_old_snow" in changed:
        path, = (folder / "state").glob("Snow.State.*")
        maps = np.fromfile(path, "<f4").reshape(-1, *basin.mask.shape)
        maps[:, basin.mask > 0] = 0
        maps.tofile(path)
    (folder / "INPUT").write_text(text)
    return folder


def made(basin, name, folder, first, last, state):
    """The input of DHSVM of one piece, in the folder where DHSVM starts, and
    the folder with everything that was written for it."""
    run = RUNS[name]
    if run.values == "example":
        # its INPUT file names its files from two folders below the case
        folder = t16.empty(CASE / "run" / f"t23_{name}")
        return example(basin, folder, first, last, run.changed), folder
    path = folder / "case.yaml"
    path.write_text(yaml.safe_dump(basin.configuration_of(
        run, folder, first, last, state), sort_keys=False))
    ready, _ = t16.build(path)
    if run.changed:
        with_shading(ready, run.changed)
    return ready, ready.parent


def sums(folder):
    """{file: its SHA-256} for everything in a folder. The two files with the
    time of writing are left out."""
    found = {}
    for path in sorted(folder.rglob("*")):
        if path.is_file() and path.name not in WITH_TIME:
            with open(path, "rb") as content:
                found[str(path.relative_to(folder))] = hashlib.file_digest(
                    content, "sha256").hexdigest()
    return found


# ----------------------------- the runs --------------------------------
def wader(name, ready):
    """What wader says of an input before the run, and what of it nobody
    expects."""
    run = RUNS[name]
    rows = wader_rules.rows("chiwawa", wader_rules.results(ready))
    if run.values != "example":
        return rows, wader_rules.problems(rows, "chiwawa", run.engine, None)
    wrong = wader_rules.problems(
        rows, "chiwawa", run.engine, "end" if "clock" in run.changed
        else "start", only=wader_rules.rules() - set(FEWER))
    return rows, wrong + [
        f"{row['rule']}: {row['errors']} errors, {row['warnings']} warnings"
        for row in rows if row["rule"] in FEWER
        and (row["errors"], row["warnings"]) != (0, FEWER[row["rule"]])]


def ended(folder, first, last):
    """How a run of DHSVM ended, and what is wrong with that."""
    output, (start, end) = folder / "output", period(first, last)
    steps = t16.records_of(output / "Mass.Balance", "%m/%d/%Y-%H:%M:%S", 1)
    wanted = pd.date_range(start, end - STEP, freq=STEP)
    broken = subprocess.run(
        ["grep", "-lriwE", "--exclude=*.bin", "nan|inf", output],
        capture_output=True, text=True).stdout.split()
    text = (output / "Mass.Final.Balance").read_text()
    water = t18.balance(folder)
    rain = float(text.split("Precip/Inflow")[1].split()[1])
    limit = max(ERROR[0] / 100 * rain, ERROR[1])
    row = {"steps": len(steps), "precipitation_mm": rain,
           "mass_error_mm": water["mass_error_mm"],
           "mass_error_limit_mm": round(limit, 3),
           "files_with_nan": len(broken)}
    wrong = []
    if not steps.equals(wanted):
        wrong.append(f"{len(steps)} steps, not the {len(wanted)} from "
                     f"{start} to {end}")
    if broken:
        wrong.append(f"no number in {', '.join(broken)}")
    if not abs(row["mass_error_mm"]) <= limit:
        wrong.append(f"mass error {row['mass_error_mm']} mm, more than "
                     f"{limit:.2f}")
    return row, wrong


def keep(folder, whole, end, kept):
    """What is needed of a run later."""
    output = folder / "output"
    for name in KEPT:
        with open(output / name, "rb") as plain, gzip.open(
                kept / f"{name}.gz", "wb", 6) as packed:
            shutil.copyfileobj(plain, packed)
    with open(folder / "log", "rb") as plain, gzip.open(
            kept / "log.gz", "wb") as packed:
        shutil.copyfileobj(plain, packed)
    shutil.copy(output / "Mass.Final.Balance", kept)
    shutil.copy(folder / "INPUT", kept)
    (kept / "state").mkdir()
    for path in output.glob(f"*.State.{end}*"):
        shutil.copy(path, kept / "state")
    for name in WITH_TIME:
        path = whole / "standard_case" / name
        if path.exists():
            shutil.copy(path, kept)


def piece_of(basin, name, row, first, last, state, look=False):
    """Build, check and run one piece, unless that is done. Returns the
    folder of the state at its end."""
    kept = folder_of("kept", name, row, (first, last))
    if (kept / "done.json").exists():
        return kept / "state"
    start, end = period(first, last)
    folder, kept = t16.empty(folder_of("runs", name, row, (first, last))), \
        t16.empty(kept)
    began, title = time.monotonic(), f"{name} {first}-{last}"
    ready, whole = made(basin, name, folder, first, last, state)
    row_of = {"run": name, "row": f"{row[0]}-{row[1]}", "from": first,
              "to": last, "starts": "cold" if state is None and RUNS[
                  name].values != "example" else "from a state"}
    built = time.monotonic()
    files = sums(whole)
    (kept / "files.json").write_text(json.dumps(files, indent=1))
    said, wrong = wader(name, ready)
    (kept / "wader.json").write_text(json.dumps(said, indent=1))
    found = [f"{line['rule']} {line['errors']} errors, {line['warnings']} "
             "warnings" for line in said if line["errors"] or line["warnings"]]
    say(title, f"built in {built - began:.0f} s, {len(files)} files; wader, "
        f"{len(said)} rules:", "; ".join(found) or "nothing")
    if wrong:
        raise SystemExit(f"{title}, wader: " + "; ".join(wrong))
    if look:
        shutil.rmtree(folder)
        shutil.rmtree(kept)
        return None
    asked = time.monotonic()
    status = t16.dhsvm(ready)
    took = time.monotonic() - asked
    if status:
        raise SystemExit(f"{title}: DHSVM ended with status {status}, see "
                         f"{ready / 'log'}")
    how, wrong = ended(ready, first, last)
    if wrong:
        raise SystemExit(f"{title}: " + "; ".join(wrong))
    keep(ready, whole, basin.tag(end), kept)
    if len(list((kept / "state").iterdir())) != len(t16.STATES):
        raise SystemExit(f"{title}: no state at the end")
    say(title, f"DHSVM {took:.0f} s, mass error {how['mass_error_mm']} mm "
        f"of {how['precipitation_mm']}")
    if (folder / "case.yaml").exists():
        shutil.copy(folder / "case.yaml", kept)
    done = {**row_of, "exit_status": status, **how,
            "build_s": round(built - began), "dhsvm_s": round(took)}
    (kept / "done.part").write_text(json.dumps(done, indent=1))
    (kept / "done.part").rename(kept / "done.json")
    shutil.rmtree(whole)
    return kept / "state"


def cost(name, row):
    """About how many minutes a row takes."""
    years = row[1] - row[0] + 2
    return years * (28 if RUNS[name].weather == "aorc" else 4)


def run_all(names, jobs, look):
    """Every row of the runs, the longest ones first."""
    basin = Chiwawa()
    rows = sorted(((name, row) for name in names for row in RUNS[name].rows),
                  key=lambda item: -cost(*item))

    def whole_row(item):
        """What stopped a row, or nothing. The other rows go on."""
        name, row = item
        try:
            state = beginning(name, row)
            for first, last in pieces(RUNS[name], row):
                state = piece_of(basin, name, row, first, last, state, look)
                if look:
                    break
        except (SystemExit, Exception) as problem:
            say("STOPPED", name, row, repr(problem))
            return [f"{name} {row[0]}-{row[1]}: {problem!r}"]
        return []
    with ThreadPoolExecutor(jobs) as pool:
        return sum(pool.map(whole_row, rows), [])


def means_of(folder):
    """What the vegetation and the soil of an input are in the mean of the
    basin."""
    text = (folder / "INPUT").read_text()
    entries = {key: value for name in ("TERRAIN", "SOILS", "VEGETATION")
               for key, value in t12.entries(text, name).items()}
    inside = np.fromfile(folder / entries["Basin Mask File"], "u1") != 0

    def classes(kind):
        """The classes of a map in the basin, and which of them a cell has."""
        numbers = np.fromfile(folder / entries[f"{kind} Map File"], "u1")
        return np.unique(numbers[inside], return_inverse=True)

    def cells(kind, key, place=0):
        """An entry of each class in the cells that have the class, and 0
        where the class has no such entry."""
        numbers, which = classes(kind)
        return np.array([float(entries.get(f"{key} {i}", "0 " * 12).split()[
            place]) for i in numbers])[which]

    trees = cells("Vegetation", "Fractional Coverage")
    depth = np.fromfile(folder / entries["Soil Depth File"], "<f4")[inside]
    roots = sum(cells("Vegetation", "Root Zone Depths", i) for i in range(3))
    # the first number of a class with trees is theirs
    leaves, resistance = "Monthly LAI", "Minimum Resistance"
    numbers, which = classes("Vegetation")
    ice = [entries[f"Vegetation Description {i}"] == "ice_snow"
           for i in numbers]
    return {
        **{f"classes_of_{kind.lower()}": len(classes(kind)[0])
           for kind in ("Vegetation", "Soil")},
        "ice_and_lasting_snow_pct": 100 * np.array(ice)[which].mean(),
        "covered_by_trees_pct": 100 * trees.mean(),
        **{f"leaf_area_of_trees_{month}": np.average(cells(
            "Vegetation", f"Overstory {leaves}", i), weights=trees)
           for month, i in (("january", 0), ("july", 6))},
        "least_resistance_of_trees_s_m": np.average(cells(
            "Vegetation", resistance), weights=trees),
        **{f"leaf_area_of_low_plants_{month}": cells(
            "Vegetation", f"Understory {leaves}", i).mean()
           for month, i in (("january", 0), ("july", 6))},
        "soil_depth_m": depth.mean(), "root_depth_m": roots.mean(),
        # between field capacity and wilting point, down to the last root;
        # both sets have the same soil in all layers
        "water_for_roots_mm": 1000 * (roots * (
            cells("Soil", "Field Capacity")
            - cells("Soil", "Wilting Point"))).mean()}


def build_again(year=1998):
    """Build one year of each run a second time, without a network, in the
    same place, and compare each file with the one of the first build. Write
    down what the two sets of values are."""
    basin, wrong, rows, values = Chiwawa(), [], [], {}
    saved = {key: os.environ.get(key) for key in solus.NO_NETWORK}
    for name in ("A", "B", "F", "C_in_rows"):
        row = next(r for r in RUNS[name].rows if r[0] <= year <= r[1])
        kept = folder_of("kept", name, row, (year, year))
        before = folder_of("kept", name, row, (year - 1, year - 1)) / "state"
        folder = t16.empty(folder_of("runs", name, row, (year, year)))
        os.environ.update(solus.NO_NETWORK)
        try:
            ready, whole = made(basin, name, folder, year, year, before)
        finally:
            for key, value in saved.items():
                os.environ.pop(key)
                if value is not None:
                    os.environ[key] = value
        first = json.loads((kept / "files.json").read_text())
        second = sums(whole)
        other = [path for path in {*first, *second}
                 if first.get(path) != second.get(path)]
        rows.append({"run": name, "water_year": year, "files": len(first),
                     "of_other_content": len(other)})
        say(rows[-1])
        wrong += [f"{name}: {path} is another file" for path in other]
        values.setdefault(RUNS[name].values, means_of(ready))
        shutil.rmtree(folder)
    pd.DataFrame(rows).to_csv(WORK / "second_build.csv", index=False)
    pd.DataFrame(values).round(2).to_csv(WORK / "values.csv",
                                         index_label="mean_of_the_basin")
    return wrong


# ----------------------------- the data --------------------------------
def answer(url, tries=5):
    """What a server sends."""
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as reply:
                return reply.read()
        except OSError as problem:
            if i == tries - 1:
                raise SystemExit(f"{url}: {problem}")
            time.sleep(2 ** (i + 1))


def saved(name, url):
    """Keep an answer as it was sent, with where it came from and when."""
    content = answer(url)
    (WORK / name).write_bytes(content)
    (WORK / f"{name}.source").write_text(json.dumps({
        "file": name, "address": url,
        "fetched": f"{datetime.now(timezone.utc):%Y-%m-%d}",
        "bytes": len(content),
        "sha256": hashlib.sha256(content).hexdigest()}, indent=1))
    say(name, len(content), "bytes")


def fetch_gauge():
    """The daily mean flow at the gauge, as the USGS sends it."""
    site, parameter, statistic = GAUGE
    start, end = period(FIRST, LAST)
    url = f"{USGS}?" + urllib.parse.urlencode({
        "f": "json", "monitoring_location_id": site,
        "parameter_code": parameter, "statistic_id": statistic,
        "time": f"{start:%Y-%m-%d}/{end - timedelta(days=1):%Y-%m-%d}",
        "limit": 10000})
    saved("gauge.json", url)


def fetch_stations():
    """All that NOAA has of the three stations, day by day."""
    for name, (number, _, _) in STATIONS.items():
        saved(f"{name}.csv", f"{NOAA}/{number}.csv")


def basin_cells(basin):
    """The cells of AORC over the basin and how much of it each has: that of
    the nearest one for every cell of the DEM."""
    row, col = np.nonzero(basin.mask)
    grid = basin.grid
    lon, lat = Transformer.from_crs(grid.crs, 4326, always_xy=True).transform(
        grid.west + (col + .5) * grid.dx, grid.north - (row + .5) * grid.dy)
    # AORC has 120 cells to a degree, with one at 20 N 130 W
    places = np.stack([np.rint((lat - 20) * 120),
                       np.rint((lon + 130) * 120)], 1).astype(int)
    cells, count = np.unique(places, axis=0, return_counts=True)
    return (20 + cells[:, 0] / 120, -130 + cells[:, 1] / 120,
            count / count.sum())


def aorc_year(year, lats, lons):
    """The precipitation of a calendar year in some cells of AORC, by GDAL
    alone: hours since 1970 (UTC) and mm, one column for each cell."""
    path = WORK / "aorc" / f"{year}.npz"
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        first, last = (int(datetime(*day, tzinfo=timezone.utc).timestamp())
                       for day in ((year, 1, 1, 0), (year, 12, 31, 23)))
        request, part = path.with_suffix(".json"), path.with_suffix(
            ".part.npz")
        request.write_text(json.dumps({
            "year": year, "variables": ["APCP_surface"], "first": first,
            "last": last, "lats": list(lats), "lons": list(lons)}))
        subprocess.run([os.environ["CB_GDAL_PYTHON"], HERE /
                        "aorc_by_gdal.py", request, part], check=True)
        part.rename(path)
        say("AORC", year)
    with np.load(path) as found:
        return found["time"] // 3600, found["APCP_surface"]


def aorc_days(basin, jobs):
    """The precipitation of AORC by day of Pacific Standard Time, mm: the
    mean over the basin and the cell of each station. An hour of AORC has the
    time of its end."""
    lats, lons, share = basin_cells(basin)
    places = [(lat, lon) for _, lat, lon in STATIONS.values()]
    lats, lons = (np.concatenate([a, b]) for a, b in zip(
        (lats, lons), zip(*places)))
    with ThreadPoolExecutor(jobs) as pool:
        found = list(pool.map(lambda year: aorc_year(year, lats, lons),
                              range(FIRST - 2, LAST + 1)))
    hours, rain = (np.concatenate(part) for part in zip(*found))
    begin = pd.to_datetime(hours - 1 + CLOCK, unit="h")
    table = pd.DataFrame({"basin": rain[:, :len(share)] @ share, **{
        name: rain[:, len(share) + i] for i, name in enumerate(STATIONS)}},
        begin)
    start, end = period(FIRST - 1, LAST)
    table = table[(table.index >= start) & (table.index < end)]
    if len(table) != (end - start) // timedelta(hours=1) or table.isna(
            ).any(axis=None):
        raise SystemExit("AORC has a hole")
    return table.groupby(table.index.normalize()).sum()


def without_a_value(address, hours):
    """The share of the cells of a piece of AORC's store that have no value
    in some of its hours, percent, and the day it was written."""
    content, said = bucket_file(f"{aorc.ADDRESS}/{address}")
    numbers = np.frombuffer(zstandard.ZstdDecompressor().decompress(
        content, max_output_size=2 * int(np.prod(aorc.PIECE))), "<i2")
    none = numbers.reshape(aorc.PIECE)[hours] == aorc.NO_VALUE
    return 100 * none.mean(), said["changed"][:10]


def find_holes(jobs):
    """The hours of the runs for which AORC has no value of a variable in a
    cell that they have read, and what the store has around these cells."""
    rows, (start, end) = [], period(FIRST - 1, LAST)
    for path in sorted((WORK / "downloads").glob(f"aorc-*/{aorc.KEPT}")):
        asked = json.loads((path.parent / RECORD).read_text())["request"]
        number, row, col = (asked[key][0] // size for key, size in zip(
            ("hours", "rows", "columns"), aorc.PIECE))
        with netCDF4.Dataset(path) as nc:
            nc.set_auto_maskandscale(False)
            when = nc["time"][:].astype("datetime64[h]")
            asked_for = (when >= np.datetime64(start)) & (
                when <= np.datetime64(end + timedelta(days=1)))
            none = {name: np.flatnonzero(asked_for & (
                nc[name][:] == aorc.NO_VALUE).any(axis=(1, 2)))
                for name in aorc.VARIABLES}
        for name, hours in none.items():
            if not len(hours):
                continue
            pieces_of = [f"{asked['year']}.zarr/{name}/{number}.{row + i}."
                         f"{col + j}" for i in (0, -1, 1) for j in (0, -1, 1)]
            with ThreadPoolExecutor(jobs) as pool:
                (own, day), *others = pool.map(
                    lambda piece: without_a_value(piece, hours), pieces_of)
            rows.append({
                "variable": name, "first_hour_utc": str(when[hours[0]]),
                "last_hour_utc": str(when[hours[-1]]), "hours": len(hours),
                "piece": pieces_of[0], "written": day,
                "without_a_value_pct": round(float(own), 1),
                "in_the_8_around_it_pct": round(float(max(
                    share for share, _ in others)), 1)})
            say(rows[-1])
    pd.DataFrame(rows).sort_values("first_hour_utc").to_csv(
        WORK / "holes.csv", index=False, lineterminator="\n")


def fetch(names, jobs):
    if "gauge" in names:
        fetch_gauge()
    if "stations" in names:
        fetch_stations()
    if "aorc" in names:
        # not the class of the runs, which writes tables that a run reads
        days = aorc_days(t15.Chiwawa(), jobs)
        days.round(3).to_csv(WORK / "aorc_days.csv", index_label="day")
        say("AORC:", len(days), "days")


# ----------------------------- the days --------------------------------
def packed(path):
    """A table of DHSVM as it was kept: its head and its rows."""
    with gzip.open(path, "rt") as lines:
        return next(lines).split(), [line.split() for line in lines]


def steps_of(folder):
    """The flow at the outlet, m3, and the water of the basin, mm, in every
    step of a run; what is stored and the snow at the end of the step."""
    head, rows = packed(folder / "Mass.Balance.gz")
    index = pd.to_datetime([row[0] for row in rows],
                           format="%m/%d/%Y-%H:%M:%S")
    water = 1000 * pd.DataFrame([[float(v) for v in row[1:]] for row in rows],
                                index, head[1:])
    head, rows = packed(folder / "Streamflow.Only.gz")
    if len(head) != 2:
        raise SystemExit(f"{folder}: the flow of {len(head) - 1} reaches")
    # the first step has no number
    flow = pd.Series([float(row[1]) if len(row) > 1 else np.nan
                      for row in rows], pd.to_datetime(
        [row[0] for row in rows], format="%m.%d.%Y-%H:%M:%S"))
    if not flow.index.equals(index) or flow.isna().sum() != 1:
        raise SystemExit(f"{folder}: the steps of the flow")
    return pd.DataFrame({
        "flow_m3": flow, "precipitation": water["Precip(m)"],
        # DHSVM counts what goes from snow to the air apart, as water that
        # comes in: negative when snow sublimates
        "evapotranspiration": water["TotalET"] - water["SnowVaporFlux"]
        - water["CanopySnowVaporFlux"],
        "snow": water["Swq"], "stored": water["Swq"] + water["TotSoilMoist"]
        + water["CanopyInt"] + water["IExcess(m)"]})


def days_of(name):
    """The days of a run that count: the mean flow, the sums of the water
    that comes and goes, the snow at the end of the day, and how much more is
    stored than a day before."""
    parts = []
    for row in RUNS[name].rows:
        steps = pd.concat([steps_of(folder_of("kept", name, row, piece))
                           for piece in pieces(RUNS[name], row)])
        days = steps.groupby(steps.index.normalize())
        start, end = period(*row)
        wanted = pd.date_range(period(*pieces(RUNS[name], row)[0])[0], end,
                               inclusive="left")
        if not (days["snow"].count().reindex(wanted) == 8).all():
            raise SystemExit(f"{name} {row}: a day without its 8 steps")
        table = pd.DataFrame({
            "flow_m3s": days["flow_m3"].mean() / STEP.total_seconds(),
            "precipitation_mm": days["precipitation"].sum(),
            "evapotranspiration_mm": days["evapotranspiration"].sum(),
            "snow_mm": days["snow"].last(),
            "storage_change_mm": days["stored"].last().diff()})
        parts.append(table[table.index >= start])
    return pd.concat(parts)


def evaporated(name):
    """What the evapotranspiration of a run is made of in each water year
    that counts, mm: a column for each year."""
    years = {}
    for row in RUNS[name].rows:
        for piece in pieces(RUNS[name], row):
            kept = folder_of("kept", name, row, piece)
            head, lines = packed(kept / "Aggregated.Values.gz")
            del lines[-1]       # the last step again, at the time of the end

            def sums(columns):
                places = [head.index(column) for column in columns]
                return [1000 * sum(float(line[i]) for i in places)
                        for line in lines]
            table = pd.DataFrame(
                {part: sums(columns) for part, columns in PARTS.items()},
                pd.to_datetime([line[0] for line in lines],
                               format="%m/%d/%Y-%H:%M:%S"))
            whole = steps_of(kept)["evapotranspiration"]
            if not table.index.equals(whole.index):
                raise SystemExit(f"{kept}: the steps of the water")
            table["from_snow_mm"] = whole - sums(["TotalET"])
            table["total_mm"] = whole
            for year, one in table.groupby(gauge.water_year(table.index)):
                if row[0] <= year <= row[1]:
                    years[year] = one.sum()
                    if abs(2 * one["total_mm"].sum() - years[year].sum()
                           ) > 0.1:
                        raise SystemExit(f"{name} {year}: the parts are not "
                                         "the whole")
    return pd.DataFrame(years)


def evaporation():
    """The parts of the evapotranspiration in the mean of the spans of years
    that are compared, and in the year of the short runs."""
    found = {name: evaporated(name) for name in (
        *gauge.RUNS, *(f"C_{what}" for what in SINGLE))}
    return {
        "evaporation": [
            {"run": name, "years": gauge.text(span), **found[name][list(range(
                span[0], span[1] + 1))].mean(axis=1).round(1)}
            for span, names in gauge.SPANS.items() for name in names],
        "single_values": [
            {"run": name, "water_year": ONE_YEAR,
             **found[name][ONE_YEAR].round(1)}
            for name in ("C", *(f"C_{what}" for what in SINGLE), "D")]}


def sunlight():
    """The sunlight that comes to the ground or to the trees above it, W/m2:
    the mean of the basin and of the years that are compared, for the whole
    year and for each month."""
    found = {}
    for name in gauge.RUNS:
        for row in RUNS[name].rows:
            for piece in pieces(RUNS[name], row):
                head, lines = packed(folder_of("kept", name, row, piece)
                                     / "Mass.Balance.gz")
                place = head.index("PixelShortIn")
                found.setdefault(name, []).append(pd.Series(
                    [float(line[place]) for line in lines],
                    pd.to_datetime([line[0] for line in lines],
                                   format="%m/%d/%Y-%H:%M:%S"))[
                    period(row[0], row[0])[0]:])
    rows = []
    for span, names in gauge.SPANS.items():
        start, end = period(*span)
        for name in names:
            light = pd.concat(found[name])
            light = light[(light.index >= start) & (light.index < end)]
            months = light.groupby(light.index.month).mean()
            rows.append({"run": name, "years": gauge.text(span),
                         "year": round(light.mean(), 1),
                         **{month: round(months[(i + 9) % 12 + 1], 1)
                            for i, month in enumerate(gauge.MONTHS)}})
    return {"sunlight": rows}


def trinity_days(names=("A", "C", "D")):
    """The snow in the cell of Trinity at the end of each day, mm."""
    first, last = gauge.OF_TRINITY
    found = {}
    for name in names:
        parts = []
        for row in RUNS[name].rows:
            for piece in pieces(RUNS[name], row):
                if piece[1] < first or piece[0] > last:
                    continue
                head, rows = packed(folder_of("kept", name, row, piece)
                                    / "Pixel.Trinity.gz")
                snow = pd.Series(
                    [float(line[head.index("Swq")]) for line in rows],
                    pd.to_datetime([line[0] for line in rows],
                                   format="%m/%d/%Y-%H:%M:%S"))
                parts.append(snow[snow.index.hour == 21])
        snow = 1000 * pd.concat(parts)
        snow.index = snow.index.normalize()
        found[f"{name}_snow_mm"] = snow[
            (snow.index >= period(first, last)[0])
            & (snow.index < period(first, last)[1])]
    return pd.DataFrame(found)


def nearest_tables(basin):
    """PNNL's table that is nearest to each station: its name, how far it is
    and its precipitation by month, mm. A stamp is the end of its 3 h."""
    to_grid = Transformer.from_crs(4326, basin.grid.crs, always_xy=True)
    found, tables = {}, basin.tables()
    for name, (_, lat, lon) in STATIONS.items():
        x, y = to_grid.transform(lon, lat)
        apart, table = min((np.hypot(row[1] - x, row[2] - y), row)
                           for row in tables)
        rain = t15.table(table[4])["precipitation"]
        rain.index = rain.index - STEP
        found[name] = table[0], round(apart / 1000, 1), 1000 * rain
    return found


def weather_months(basin):
    """The precipitation of AORC, by GDAL, and of PNNL's tables by month."""
    days = pd.read_csv(WORK / "aorc_days.csv", index_col="day",
                       parse_dates=True)
    table = pd.DataFrame({
        **{f"aorc_{name}_mm": days[name] for name in days},
        **{f"pnnl_{name}_mm": rain.groupby(rain.index.normalize()).sum()
           for name, (_, _, rain) in nearest_tables(basin).items()}})
    return table[days.index[0]:days.index[-1]].groupby(
        pd.Grouper(freq="MS")).sum()[f"{FIRST - 1}-10-01":]


def check_rows():
    """How every run ended, and what wader says of the inputs of a run."""
    done, said = [], {}
    for name, run in RUNS.items():
        for row in run.rows:
            for piece in pieces(run, row):
                kept = folder_of("kept", name, row, piece)
                done.append(json.loads((kept / "done.json").read_text()))
                for line in json.loads((kept / "wader.json").read_text()):
                    key = (name, line["rule"], line["outcome"],
                           line["errors"], line["warnings"])
                    said[key] = said.get(key, 0) + 1
    return {"runs": done, "wader": [
        dict(zip(("run", "rule", "outcome", "errors", "warnings"), key),
             inputs=count) for key, count in said.items()]}


def write_days(folder):
    """The files of the days, and the tables of the checks."""
    basin = t15.Chiwawa()
    folder.mkdir(parents=True, exist_ok=True)

    def written(name, table, form=None):
        table.to_csv(folder / name, index_label="day", float_format=form,
                     date_format="%Y-%m-%d", lineterminator="\n")
        say(name, len(table), "rows")
    found = gauge.gauge_table((WORK / "gauge.json").read_bytes(),
                              gauge.period(FIRST, LAST))
    written("gauge_days.csv", found)
    for name in (*gauge.RUNS, "C_in_rows", "A_goes_on"):
        table = days_of(name)
        for column, decimals in (("flow_m3s", 3), ("precipitation_mm", 2),
                                 ("evapotranspiration_mm", 2),
                                 ("snow_mm", 1), ("storage_change_mm", 2)):
            table[column] = table[column].map(f"{{:.{decimals}f}}".format)
        written(f"days_{name}.csv", table if name in gauge.RUNS
                else table[["flow_m3s"]])
    written("weather_months.csv", weather_months(basin), "%.2f")
    stations = [name for name in STATIONS if (WORK / f"{name}.csv").exists()]
    if len(stations) == len(STATIONS):
        days, tables, doubted = gauge.period(FIRST, LAST), [], []
        for name in stations:
            found, flags = gauge.station_table(
                (WORK / f"{name}.csv").read_text(), name)
            tables.append(found.reindex(days))
            doubted += [row for row in flags if row["day"] in days]
        written("station_days.csv", pd.concat(tables, axis=1).drop(columns=[
            f"{name}_snow_in" for name in stations if name != "trinity"]))
        pd.DataFrame(doubted).to_csv(
            folder / "station_flags.csv", index=False,
            date_format="%Y-%m-%d", lineterminator="\n")
        written("trinity_days.csv", trinity_days(), "%.1f")
    pd.DataFrame([json.loads(path.read_text()) for path in sorted(
        WORK.glob("*.source"))]).to_csv(folder / "sources.csv", index=False,
                                        lineterminator="\n")
    for name, rows in {**check_rows(), **evaporation(), **sunlight()
                       }.items():
        pd.DataFrame(rows).to_csv(folder / f"{name}.csv", index=False,
                                  lineterminator="\n")
    for name in ("second_build.csv", "values.csv", "holes.csv"):
        shutil.copy(WORK / name, folder)
    pd.DataFrame([{"station": name, "table_of_pnnl": table, "km": apart}
                  for name, (table, apart, _) in nearest_tables(
                      basin).items()]).to_csv(
        folder / "nearest_tables.csv", index=False, lineterminator="\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    todo = parser.add_subparsers(dest="todo", required=True)
    todo.add_parser("again")
    todo.add_parser("holes")
    data = todo.add_parser("fetch")
    data.add_argument("names", nargs="*", default=["gauge", "stations",
                                                   "aorc"])
    data.add_argument("--jobs", type=int, default=4)
    run = todo.add_parser("run")
    run.add_argument("names", nargs="*", default=list(RUNS))
    run.add_argument("--look", action="store_true")
    run.add_argument("--jobs", type=int, default=os.cpu_count())
    todo.add_parser("days").add_argument("folder", type=Path)
    args = parser.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    if args.todo == "fetch":
        return fetch(args.names, args.jobs)
    if args.todo == "holes":
        return find_holes(8)
    if args.todo == "days":
        return write_days(args.folder)
    with open(WORK / "lock", "w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            raise SystemExit("this script is at work already")
        if args.todo == "again":
            wrong = build_again()
        else:
            wrong = run_all(args.names, args.jobs, args.look)
    for line in wrong:
        print("FAILED:", line)
    if wrong:
        raise SystemExit(1)
    say("done")


if __name__ == "__main__":
    main()
