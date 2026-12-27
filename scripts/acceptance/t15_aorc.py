"""The weather of AORC, on Camp Branch and Chiwawa (T15).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    python scripts/acceptance/t15_aorc.py [--months N] [--write FOLDER]

It needs the network: AORC is on noaa-nws-aorc-v1-1-1km.s3.amazonaws.com, and
the builds of part 1 fetch SOLUS100 and Annual NLCD as well. The weather of
the present case (CB_MET) is not read; the variable is one that the parts
shared with the other scripts ask for.

What AORC holds is read a second time with GDAL (aorc_by_gdal.py), and every
value of a case is made from these numbers here once more, with the place of
the sun after Blanco-Muriel et al. (2001) and the pressure of saturation after
Murphy and Koop (2005), which are not the formulas of the package.

Part 1, the water year 2017 (October 2016 to September 2017) of both basins
with `casewright build`. The configuration is the example of `casewright
init`. Only the boundary, the DEM, the routing, the period, the meridian and
the year of the land cover are those of the basin, and DHSVM writes the flow
of every reach. For Chiwawa two settings let the build go on where it would
stop: at the water that stands on the flats of the DEM, and at the cells of
the basin without a soil.

- In every cell the rain of the year is that of AORC, within 0.1%, and every
  number of the six variables is the one made here, within LIMITS.
- At most 2% of the records with shortwave lie above the top of the
  atmosphere. Reported: the same for three other ways to read the stamps.
- The mean day is warmest between 12 and 18 h solar time in every cell, in
  the case and in AORC.
- The elevation of a cell is the mean of the DEM over it, within NEAR, as
  PARTS by PARTS places in every pixel give it.
- A second build that finds no network writes the same case and the same
  input for DHSVM from what the first one kept. Without what was kept of AORC
  it stops and names the address.
- None of wader's rules has a finding, and DHSVM runs from the first step to
  the last. Of Chiwawa, where 865 stations cost half a second for each step,
  it runs two months, built from what the build of the year kept, or as many
  as --months says.
- The mean rain of the basin in DHSVM is that of AORC within 0.1%: the nearest
  station of each cell, with the lapse rate of the configuration. In every
  step it is that of the hours that end in the step within 0.001 mm, if these
  are summed as DHSVM does it, cell after cell in a 4-byte number. Reported:
  how far that sum is from the exact one.
- The example itself, with nothing changed and the boundary and the DEM of
  Camp Branch in the two places that it names, passes wader's rules, and DHSVM
  runs its water year, 2015, to the end. AORC stands on the terrain of the DEM
  then, and the build says nothing of another.

Part 2, some days at other times, hour by hour on both basins: the first
ones of AORC, the turn of 2009 to 2010, at which the layout of its files
changes, and the last ones of 2025. Every number is as in part 1. And June
18, 2024, of which AORC has no hour: the build stops, and goes on when gaps
of 25 records may be filled. Reported: the shortwave of gaps that are cut into
the year of part 1, as the package fills them and by a straight line, against
what was there.

Part 3, 24 days of each of some years, six in every season. No limit applies.

- The share of the records with shortwave above the top of the atmosphere, if
  a stamp of AORC is a moment, the end or the start of an hour.
- The height that belongs to the mean pressure of a cell against the mean of
  the DEM in it, and which of the two the temperature follows.
- In 64 x 64 cells around the basin: how the heights have changed since 2015,
  and by how much the temperature of a cell changed with its height.
- What that is worth in DHSVM: each run again, with every station as much
  higher or lower as the terrain of AORC in 2017 is than in 2015, so that
  DHSVM moves the temperature from there to the ground with the lapse rate of
  the configuration, 6.5 K/km.
- What the humidity in frost is worth in DHSVM. Below 0 degC it takes the
  relative humidity as one over ice, and the case has it over liquid water, as
  WMO defines it: each run again, with the humidity below 0 degC with which
  DHSVM has the vapour of AORC.
- The hours of 2016 to 2025 in which AORC holds the values of a much coarser
  grid, so that neighbours have the same pressure.

Seven runs of DHSVM; about 11 GB are read, in about 12 minutes, and in
about 36 with --months 12.

Exit status 1 if a criterion fails; the script stops if a build or a run does
not end well.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from datetime import timedelta
from functools import partial
from pathlib import Path

for needed in ("CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK"):
    if needed not in os.environ:
        raise SystemExit(f"set {needed}; see the head of this file")

import geopandas  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
import yaml  # noqa: E402
from rasterio.warp import transform  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))
sys.path.insert(0, str(HERE))

import t12_soil as t12  # noqa: E402
import t12_solus100 as solus  # noqa: E402
import t16_input_set as t16  # noqa: E402
from common import CHI, WORK  # noqa: E402
from stranded_water import (camp_branch_files,  # noqa: E402
                            chiwawa_files)

from casewright import aorc  # noqa: E402
from casewright.config import Period, load_config, template_text  # noqa: E402
from casewright.forcing import (ForcingError, add_forcing,  # noqa: E402
                                fill_shortwave)
from casewright.standard_case import read_case  # noqa: E402

HOUR = np.timedelta64(1, "h")
LIMITS = {"air_temperature": 0.001, "wind_speed": 0.001,
          "relative_humidity": 0.5, "shortwave": 1.0, "longwave": 0.01,
          "precipitation": 0.0001}
NEAR = 3.0              # m, of the elevation of a cell: 0.02 degC
PARTS = 10              # along each side of a pixel of the DEM
RAIN = 0.1              # percent
RAIN_IN_A_STEP = 0.001  # mm
SKY = 2.0               # percent of the records with shortwave
LIGHT = 1.0             # W/m2; a record with less has no shortwave
AFTERNOON = 12, 18      # h, solar time
EMPTY_DAY = "2024-06-18"
SHORT = {"the first of AORC": ("1979-02-01T00", "1979-02-05T00"),
         "the turn to 2010": ("2009-12-30T00", "2010-01-03T00"),
         "the last of 2025": ("2025-12-28T00", "2025-12-31T23")}
GAPS = 1, 3, 6, 12, 25  # h, cut into the shortwave of the year
AROUND = 32             # cells on each side of the middle of a basin
SEASONS = "02-10", "05-10", "08-10", "11-10"    # six days from each
YEARS = {"1979": SEASONS, "1995": SEASONS, "2010": SEASONS, "2015": SEASONS,
         "2016": SEASONS, "2017": SEASONS, "2018, February and May":
         SEASONS[:2], "2018, August and November": SEASONS[2:],
         "2020": SEASONS, "2025": SEASONS}
BEFORE = "2015"         # the last year fitted to the land at 800 m
COARSE = range(2016, 2026)
SAME = 0.85             # of the neighbours in a row, in a coarse hour


# ----------------------------- the two cases ---------------------------
@dataclass(frozen=True)
class Basin:
    name: str
    meridian: int
    offset: int         # h, midnight on the clock of DHSVM is this in UTC
    minutes: int        # of a time step
    months: int         # that DHSVM runs
    files: object
    settings: dict

    @property
    def folder(self):
        if self.name == "chiwawa":
            return WORK / "casewright" / "t15_aorc"
        return Path(os.environ["CB_WORK"]) / "t15_aorc"

    @property
    def year(self):
        return [np.datetime64(f"{year}-10-01T{self.offset:02}", "h")
                for year in (2016, 2017)]

    def configuration(self, folder, end=None):
        """The example of `casewright init` for this basin."""
        data = yaml.safe_load(template_text())
        parts = self.files(folder)
        for key, more in self.settings.items():
            parts[key] = {**parts.get(key, data[key]), **more}
        data |= parts
        start, last = self.year
        data["case"] = {"name": self.name, "output_dir": str(folder / "out")}
        data["period"] = {"start": f"{start}:00", "end": f"{end or last}:00",
                          "timestep_minutes": self.minutes}
        data["vegetation"]["year"] = 2016
        data["models"]["dhsvm"] |= {"time_zone_meridian": self.meridian,
                                    "output": {"streamflow": "all"}}
        return data


BASINS = (
    Basin("chiwawa", -120, 8, 180, 2, partial(chiwawa_files, CHI / "input"),
          {"routing": {"on_stranded_water": "report"},
           "soil": {"missing_in_basin": "nearest"}}),
    Basin("camp_branch", -75, 5, 60, 12, lambda folder: camp_branch_files(),
          {}))


# ----------------------------- AORC by GDAL ----------------------------
class Reader:
    """Runs aorc_by_gdal.py, some at a time, and keeps nothing."""

    def __init__(self, folder):
        self.folder = t16.empty(folder)
        self.pool = ThreadPoolExecutor(6)
        self.count = 0

    def ask(self, names, first, last, lats, lons):
        """The numbers of some variables from the moment ``first`` to
        ``last`` in one year: a promise of (moments, {name: values as
        (moment, cell)})."""
        self.count += 1
        return self.pool.submit(self._run, self.count, names, first, last,
                                lats, lons)

    def _run(self, number, names, first, last, lats, lons):
        request, answer = (self.folder / f"{number}.{end}"
                           for end in ("json", "npz"))
        request.write_text(json.dumps({
            "year": first.astype(object).year, "variables": names,
            "first": int(first.astype("datetime64[s]").astype(int)),
            "last": int(last.astype("datetime64[s]").astype(int)),
            "lats": list(map(float, lats)), "lons": list(map(float, lons))}))
        done = subprocess.run([
            os.environ["CB_GDAL_PYTHON"], HERE / "aorc_by_gdal.py", request,
            answer], capture_output=True, text=True)
        if done.returncode:
            raise SystemExit(f"GDAL, {request}: {done.stderr.strip()}")
        with np.load(answer) as found:
            both = (np.datetime64(0, "h") + (found["time"] / 3600).astype(int)
                    * HOUR, {name: found[name] for name in names})
        request.unlink()
        answer.unlink()
        return both

    def read(self, names, first, last, lats, lons):
        """The same for some variables, over years: {name: values}, and the
        moments."""
        parts = [(max(first, np.datetime64(f"{year}-01-01", "h")),
                  min(last, np.datetime64(f"{year}-12-31T23", "h")))
                 for year in range(first.astype(object).year,
                                   last.astype(object).year + 1)]
        asked = {name: [self.ask([name], *part, lats, lons) for part in parts]
                 for name in names}
        found = {name: [job.result() for job in jobs]
                 for name, jobs in asked.items()}
        moments = np.concatenate([part[0] for part in found[names[0]]])
        if not np.array_equal(moments, np.arange(first, last + HOUR, HOUR)):
            raise SystemExit(f"AORC has not every hour from {first} to {last}")
        return moments, {name: np.concatenate([part[1][name] for part in both])
                         for name, both in found.items()}


# ----------------------------- made a second time ----------------------
def sun(moments, lats, lons):
    """The radiation on level ground at the top of the atmosphere at some
    moments, W/m2, as (moment, place). The place of the sun is that of
    Blanco-Muriel et al. (2001), Computing the solar vector, Solar Energy
    70(5), 431-441, with sidereal time and no equation of time; its distance
    is that of an ellipse with an eccentricity of 0.0167."""
    moments = np.asarray(moments, "datetime64[s]")
    days = (moments - np.datetime64("2000-01-01T12:00:00", "s")
            ) / np.timedelta64(1, "D")
    hours = (moments - moments.astype("datetime64[D]")) / HOUR
    node = 2.1429 - 0.0010394594 * days
    anomaly = 6.2400600 + 0.0172019699 * days
    ahead = (0.03341607 * np.sin(anomaly) + 0.00034894 * np.sin(2 * anomaly))
    ecliptic = (4.8950630 + 0.017202791698 * days + ahead - 0.0001134
                - 0.0000203 * np.sin(node))
    tilt = 0.4090928 - 6.2140e-9 * days + 0.0000396 * np.cos(node)
    ascension = np.arctan2(np.cos(tilt) * np.sin(ecliptic), np.cos(ecliptic))
    north = np.arcsin(np.sin(tilt) * np.sin(ecliptic))
    angle = np.pi / 12 * (6.6974243242 + 0.0657098283 * days + hours
                          ) - ascension
    nearer = ((1 + 0.0167 * np.cos(anomaly + ahead)) / (1 - 0.0167**2))**2
    lats, lons = np.radians(lats), np.radians(lons)
    # cos(angle + lon) taken apart, so that this is a product of two tables
    height = (np.stack([np.sin(north), np.cos(north) * np.cos(angle),
                        np.cos(north) * np.sin(angle)], axis=1)
              @ np.stack([np.sin(lats), np.cos(lats) * np.cos(lons),
                          -np.cos(lats) * np.sin(lons)]))
    return 1361 * nearer[:, None] * np.maximum(height, 0)


def sky_of_the_hours(moments, lats, lons):
    """The mean of the sun over each hour between the moments, from its
    minutes."""
    minutes = np.arange(60) * np.timedelta64(60, "s") + np.timedelta64(30, "s")
    out = np.empty((len(moments) - 1, len(lats)))
    for low in range(0, len(out), 48):
        some = moments[low:min(low + 48, len(out))].astype("datetime64[s]")
        out[low:low + 48] = sun((some[:, None] + minutes).ravel(), lats, lons
                                ).reshape(len(some), 60, -1).mean(axis=1)
    return out


def by_hand(moments, found, lats, lons, sky):
    """What each hour between the moments holds, {variable of the case:
    values as (hour, cell)}."""
    def between(values):
        return (values[1:] + values[:-1]) / 2
    warmth = found["TMP_2maboveground"]
    moist, pressure = found["SPFH_2maboveground"], found["PRES_surface"]
    vapour = moist * pressure / (0.622 + 0.378 * moist)
    # over water, also below its freezing point: Murphy and Koop (2005),
    # Q. J. R. Meteorol. Soc. 131, 1539-1565, (10)
    log = np.log(warmth)
    most = np.exp(
        54.842763 - 6763.22 / warmth - 4.210 * log + 0.000367 * warmth
        + np.tanh(0.0415 * (warmth - 218.8)) * (
            53.878 - 1331.22 / warmth - 9.44523 * log + 0.014025 * warmth))
    ends = between(sun(moments, lats, lons))
    light = between(found["DSWRF_surface"])
    return {
        "air_temperature": between(warmth - 273.15),
        "wind_speed": between(np.hypot(found["UGRD_10maboveground"],
                                       found["VGRD_10maboveground"])),
        "relative_humidity": between(np.minimum(100 * vapour / most, 100)),
        "shortwave": light * sky / np.where(ends > 0, ends, np.inf),
        "longwave": between(found["DLWRF_surface"]),
        "precipitation": found["APCP_surface"][1:]}


def cells_of(case):
    """The cells that serve the basin: their number in the grid of the case,
    and latitude and longitude."""
    forcing = case.forcing
    at = np.nonzero(forcing.needed)
    return at, forcing.y[at[0]], forcing.x[at[1]]


def covered(basin, case):
    """Which of the cells that serve the basin the DEM covers whole."""
    return aorc.mean_elevation(
        options_of(basin).dem_path, case.forcing.y, case.forcing.x)[1][
            cells_of(case)[0]] > 0.999


def value_rows(basin, days, case, made):
    """Every number of a case against the one made here."""
    at = cells_of(case)[0]
    rows = []
    for name, limit in LIMITS.items():
        own = np.asarray(case.forcing.values[name], "float64")[:, *at]
        away = np.abs(own - made[name])
        rows.append({"basin": basin.name, "days": days, "variable": name,
                     "cells": own.shape[1], "records": own.shape[0],
                     "largest_difference": float(f"{away.max():.3g}"),
                     "mean_difference": float(f"{away.mean():.3g}"),
                     "limit": limit,
                     "within": "yes" if away.max() <= limit else "no"})
    return rows


# ----------------------------- the water year --------------------------
def rain_row(basin, case, found):
    """The rain of the year in every cell against that of AORC."""
    own = np.asarray(case.forcing.values["precipitation"], "float64")[
        :, *cells_of(case)[0]].sum(axis=0)
    source = found["APCP_surface"][1:].sum(axis=0)
    return {"basin": basin.name, "cells": len(own),
            "aorc_mm": f"{source.min():,.1f} to {source.max():,.1f}",
            "largest_difference_pct": float(
                f"{100 * np.abs(own / source - 1).max():.2g}")}


def clock_rows(basin, case, moments, found, sky, lons):
    """The shortwave against the top of the atmosphere, in several ways to
    read the stamps; and when the mean day is warmest."""
    light = found["DSWRF_surface"]
    own = np.asarray(case.forcing.values["shortwave"], "float64")[
        :, *cells_of(case)[0]]
    rows = []
    for how, values in (
            ("the case", own),
            ("the mean of the two ends", (light[1:] + light[:-1]) / 2),
            ("a stamp is the end of its hour", light[1:]),
            ("a stamp is the start of its hour", light[:-1])):
        lit = values > LIGHT
        above = 100 * (lit & (values > sky)).sum(axis=0) / lit.sum(axis=0)
        rows.append({"basin": basin.name, "shortwave": how,
                     "above_the_sky_pct": round(float(above.mean()), 3),
                     "in_the_worst_cell_pct": round(float(above.max()), 3)})

    def warmest(starts, values):
        """The hour of the mean day at which it is warmest, by solar time."""
        clock = (starts - starts.astype("datetime64[D]")) / np.timedelta64(
            1, "h")
        mean = pd.DataFrame(values).groupby(clock).mean()
        return (mean.idxmax().to_numpy() + np.asarray(lons) / 15) % 24
    starts, days = moments[:-1].astype("datetime64[s]"), []
    for how, hour in (
            ("the case, middle of an hour", warmest(
                starts + np.timedelta64(1800, "s"), np.asarray(
                    case.forcing.values["air_temperature"], "float64")[
                        :, *cells_of(case)[0]])),
            ("AORC, at the stamp", warmest(
                starts, found["TMP_2maboveground"][:-1]))):
        days.append({"basin": basin.name, "temperature": how,
                     "warmest_from_h": round(float(hour.min()), 1),
                     "warmest_to_h": round(float(hour.max()), 1)})
    return rows, days


def mean_of_the_dem(path, lats, lons):
    """The mean of a DEM over each of these cells of AORC, from PARTS by PARTS
    places in every pixel."""
    def place(lat, lon):
        return tuple(np.rint((np.asarray(v) - first) * 120).astype(int)
                     for v, first in ((lat, 20), (lon, -130)))
    number = np.full(aorc.SHAPE, len(lats), "i2")   # that is none of them
    number[place(lats, lons)] = np.arange(len(lats))
    total, count = np.zeros((2, len(lats) + 1))
    with rasterio.open(path) as src:
        values = src.read(1, masked=True).astype("float64").filled(np.nan)
        rows, cols = np.nonzero(np.isfinite(values))
        values = values[rows, cols]
        for part in np.ndindex(PARTS, PARTS):
            down, right = (np.array(part) + 0.5) / PARTS
            lon, lat = transform(src.crs, "EPSG:4326", *(
                src.transform * (cols + right, rows + down)))
            cell = number[place(lat, lon)]
            total += np.bincount(cell, values, len(total))
            count += np.bincount(cell, minlength=len(count))
    return total[:-1] / count[:-1]


def aggregated(folder, name):
    """A column of Aggregated.Values, the means of the basin in each step.
    The last step stands there twice (T16). For NetShort and LongIn the loops
    of DHSVM go one layer beyond the two that these have (ExecDump.c:1224,
    1226, 1295, 1299; data.h:281-282). The names of the third layer are in the
    first line, and whether a number follows is up to the compiler. So what
    comes after them is counted from the end."""
    lines = (folder / "output" / "Aggregated.Values").read_text().splitlines()
    names = lines[0].split()
    column = names.index(name)
    if column > names.index("NetShort.Story1"):
        column -= len(names)
    return np.array([float(line.split()[column]) for line in lines[1:-1]])


def rain_in_dhsvm(basin, folder, case, moments, rain):
    """The mean rain of the basin in DHSVM against that of AORC, step by
    step. Each cell takes the nearest station by rows and columns, the first
    of several (CalcWeights.c:147-177), and its lapse rate for the height
    between the two (LapseT.c:68-80)."""
    text = (folder / "INPUT").read_text()
    area = t12.entries(text, "AREA")
    shape = int(area["Number of Rows"]), int(area["Number of Columns"])
    inside = np.fromfile(folder / "input" / "mask.bin", "u1").reshape(
        shape) == 1
    ground = np.fromfile(folder / "input" / "dem.bin", "<f4").reshape(shape)
    said = (folder / "log").read_text().partition(
        "Summary info on met stations")[2]
    stations = np.array(re.findall(
        r"\t(-?\d+)\t(-?\d+)\t *\S+\t *(-?[\d.]+)\t", said), "float64")
    heights = case.forcing.elevation[cells_of(case)[0]]
    if len(stations) != len(heights) or np.abs(
            stations[:, 2] - heights).max() > 0.1:
        raise SystemExit(f"{folder / 'log'}: the stations are not the cells "
                         "of the case")
    row, col = np.nonzero(inside)       # in the order in which DHSVM goes
    nearest = np.concatenate([
        ((some[:, None, 0] - stations[:, 0])**2
         + (some[:, None, 1] - stations[:, 1])**2).argmin(axis=1)
        for some in np.array_split(np.stack([row, col], axis=1), 50)])
    rate = float(t12.entries(text, "CONSTANTS")["Precipitation Lapse Rate"])
    share = 1 + rate * (ground[inside] - stations[nearest, 2])
    own = 1000 * aggregated(folder, "Precip(m)")
    steps = rain[1:].reshape(-1, basin.minutes // 60, rain.shape[1]).sum(
        axis=1)[:len(own)]
    source = steps @ np.bincount(nearest, share, len(stations)) / len(row)
    # in m and in 4 bytes (Aggregate.c:83)
    summed = 1000 / len(row) * np.array([np.add.accumulate(
        (step[nearest] * share / 1000).astype("float32"))[-1]
        for step in steps], dtype="float64")
    return {"basin": basin.name, "from": str(moments[0]), "steps": len(own),
            "stations": len(stations), "aorc_mm": round(float(source.sum()),
                                                        3),
            "dhsvm_mm": round(float(own.sum()), 3),
            "difference_pct": float(
                f"{100 * abs(own.sum() / source.sum() - 1):.2g}"),
            "largest_difference_of_a_step_mm": float(
                f"{np.abs(own - summed).max():.2g}"),
            "of_the_4_byte_sum_from_the_exact_one_mm": float(
                f"{np.abs(summed - source).max():.2g}")}


def water_year(basin, reader, tables, stopped):
    """Part 1 for a basin, without the run of DHSVM. Returns the folder that
    DHSVM can run in, the case, and what AORC has."""
    folder = t16.empty(basin.folder)
    data = basin.configuration(folder)
    first, second, said, without = solus.built_twice(
        basin, folder, data, "aorc")
    print(f"[{basin.name}, water year 2017] " + "\n    ".join(
        line for line in said.splitlines() if "AORC" in line
        or line.startswith("forcing")))
    print(f"[{basin.name}, with neither a network nor what was kept] status "
          f"{without['exit_status']}: {without['said'].splitlines()[-1]}")
    stopped.append(without)
    tables["second_build"] += solus.compared(basin, first, second)
    kept = sorted((folder / "cache").glob("aorc-*"))
    files = [json.loads((item / "record.json").read_text()) for item in kept]
    case = read_case(first / "standard_case")
    _, lats, lons = cells_of(case)
    tables["downloads"].append({
        "basin": basin.name, "cells": len(lats),
        "files": sum(len(item["server"]) for item in files),
        "fetched_gb": round(sum(part["bytes"] for item in files
                                for part in item["server"].values()) / 1e9,
                            2),
        "folders": len(kept), "kept_mb": round(sum(
            path.stat().st_size for item in kept
            for path in item.iterdir()) / 1e6, 1)})
    moments, found = reader.read(tuple(aorc.VARIABLES), *basin.year, lats,
                                 lons)
    sky = sky_of_the_hours(moments, lats, lons)
    made = by_hand(moments, found, lats, lons, sky)
    tables["values"] += value_rows(basin, "water year 2017", case, made)
    tables["rain"].append(rain_row(basin, case, found))
    clock, days = clock_rows(basin, case, moments, found, sky, lons)
    tables["clock"] += clock
    tables["warmest"] += days
    mean = mean_of_the_dem(data["dem"]["path"], lats, lons)
    away = np.abs(case.forcing.elevation[cells_of(case)[0]] - mean)
    whole = covered(basin, case)
    tables["elevation"].append({
        "basin": basin.name, "cells": len(lats),
        "cells_that_the_dem_covers": int(whole.sum()),
        "elevation_m": f"{mean.min():,.0f} to {mean.max():,.0f}",
        "largest_difference_m": round(float(away[whole].max()), 1),
        "mean_difference_m": round(float(away[whole].mean()), 2)})
    run = first / "dhsvm"
    if basin.months < 12:       # a shorter case, from what is kept
        end = np.datetime64("2016-10", "M") + basin.months
        data = basin.configuration(folder, f"{end}-01T{basin.offset:02}")
        data["case"]["cache_dir"] = str(folder / "cache")
        path = folder / "short.yaml"
        path.write_text(yaml.safe_dump(data))
        status, said = solus.build(path, solus.NO_NETWORK)
        if status:
            raise SystemExit(f"{path}: casewright build failed\n{said}")
        run = folder / "out" / "dhsvm"
    return run, case, moments, found["APCP_surface"]


def the_example():
    """The case of `casewright init` with nothing changed, for the boundary
    and the DEM of Camp Branch. Returns the folder of the run and what the
    build said."""
    folder = t16.empty(Path(os.environ["CB_WORK"]) / "t15_example")
    data, files = folder / "data", camp_branch_files()
    data.mkdir()
    geopandas.read_file(files["basin"]["polygon"]).to_file(
        data / "basin.gpkg")
    shutil.copy(files["dem"]["path"], data / "dem.tif")
    path = folder / "casewright.yaml"
    path.write_text(template_text(), encoding="utf-8")
    status, said = solus.build(path)
    if status:
        raise SystemExit(f"{path}: casewright build failed\n{said}")
    return t16.finished(folder / "output" / "dhsvm"), said


def rules(name, run):
    """What each of wader's rules says of a run."""
    return [{key: row[key] for key in (
        "basin", "rule", "outcome", "errors", "warnings", "summary")}
        for row in t16.wader(name, "pyflwdir", run)]


# ----------------------------- other days ------------------------------
def options_of(basin):
    return load_config(basin.folder / "case.yaml")


def with_the_weather(basin, case, start, end, **more):
    """The case with the weather of other days, hour by hour, and what is
    said."""
    config = options_of(basin)

    def utc(moment):
        return pd.Timestamp(moment, tz="UTC").to_pydatetime()
    period = Period(utc(start), utc(end), timedelta(hours=1))
    case = replace(case, sources=dict(case.sources))
    notes = add_forcing(case, replace(config.forcing, **more), period,
                        dem=config.dem_path, cache=basin.folder / "cache",
                        say=lambda line: None)
    return case, notes


def other_days(basin, case, reader, tables):
    """Part 2."""
    for days, ends in SHORT.items():
        first, last = (np.datetime64(end, "h") for end in ends)
        found_case, _ = with_the_weather(basin, case, first, last)
        _, lats, lons = cells_of(found_case)
        moments, found = reader.read(tuple(aorc.VARIABLES), first, last, lats,
                                     lons)
        made = by_hand(moments, found, lats, lons,
                       sky_of_the_hours(moments, lats, lons))
        tables["values"] += value_rows(basin, days, found_case, made)
    day = np.datetime64(EMPTY_DAY, "h")
    ends = day - 24 * HOUR, day + 48 * HOUR
    try:
        with_the_weather(basin, case, *ends)
        said = "went on"
    except ForcingError as exc:
        said = "stopped"
        print(f"[{basin.name}, {EMPTY_DAY}] "
              + "\n".join(str(exc).splitlines()[:2]))
    filled, _ = with_the_weather(basin, case, *ends, longest_gap=25)
    counts = filled.forcing.record["filled"]
    tables["empty_day"].append({
        "basin": basin.name, "day": EMPTY_DAY, "build": said,
        "with_gaps_up_to_25": "went on",
        "cells_filled": len(counts), **{
            f"{name}_records": max(item.get(name, 0)
                                   for item in counts.values())
            for name in LIMITS}})


def gap_rows(basin, case):
    """Gaps in the shortwave of the year, one in about four days of each of
    ten cells, filled in two ways, against what was there."""
    at, lats, lons = cells_of(case)
    some = np.linspace(0, len(lats) - 1, 10).astype(int)
    was = np.asarray(case.forcing.values["shortwave"], "float64")[
        :, *(v[some] for v in at)]
    hours = np.arange(len(was))
    starts = np.datetime64(case.forcing.start.replace(tzinfo=None), "s"
                           ) + hours * HOUR
    chance, rows = np.random.default_rng(2017), []
    for length in GAPS:
        first = np.arange(48, len(was) - 96, 72 + length)
        first = first[:, None] + chance.integers(24, size=(len(first), 10))
        gaps = ((hours[:, None, None] >= first)
                & (hours[:, None, None] < first + length)).any(axis=1)
        sun_, line_ = np.where(gaps, np.nan, was), was.copy()
        fill_shortwave(sun_, gaps, starts, timedelta(hours=1), lats[some],
                       lons[some])
        for i, there in enumerate(~gaps.T):
            line_[:, i] = np.interp(hours, hours[there], was[there, i])
        rows.append({"basin": basin.name, "gap_h": length,
                     "gaps": first.size, **{
                         f"{key}_{how}_w_m2": round(float(value), 1)
                         for how, made in (("of_the_package", sun_),
                                           ("of_a_straight_line", line_))
                         for key, value in (
                             ("rms", np.sqrt(np.mean((made - was)[gaps]**2))),
                             ("mean", np.mean((made - was)[gaps])))}})
    return rows


# ----------------------------- the terrain -----------------------------
def height(pressure, warmth):
    """The height that the mean pressure of each cell belongs to, m: dry air
    of the mean temperature of all cells, warmer below by 6.5 K/km."""
    level = np.log(1013.25 / (pressure / 100)).mean(axis=0) * 287.05 / 9.80665
    found = level * warmth.mean()
    for _ in range(3):
        found = level * (warmth.mean() + 0.00325 * found)
    return found


def line(x, y):
    """The slope of y over x, and r2."""
    return np.polyfit(x, y, 1)[0], np.corrcoef(x, y)[0, 1]**2


def stamp_row(basin, year, parts, lats, lons):
    """The share of the records with shortwave above the top of the
    atmosphere, for three ways to read a stamp. ``parts`` are (moments,
    shortwave) for some days each."""
    counts = np.zeros((3, 2), dtype=int)
    for moments, light in parts:
        sky = sky_of_the_hours(moments, lats, lons)
        for i, (values, most) in enumerate((
                (light, sun(moments, lats, lons)), (light[1:], sky),
                (light[:-1], sky))):
            lit = values > LIGHT
            counts[i] += (lit & (values > most)).sum(), lit.sum()
    return {"basin": basin.name, "days_of": year, "cells": len(lats),
            "records": int(counts[0, 1]), **{
                f"above_the_sky_{how}_pct": round(100 * above / of, 2)
                for how, (above, of) in zip(
                    ("at_the_moment", "hour_that_ends", "hour_that_starts"),
                    counts)}}


def terrain_rows(basin, case, reader, stamps):
    """Which terrain AORC has, by its pressure, in some years; and by how
    much each cell of the case is higher in 2017 than it was in 2015. The
    rows of stamp_row() go to ``stamps``."""
    at, lats, lons = cells_of(case)
    rows, cols = (np.rint((v - first) * 120).astype(int)
                  for v, first in ((lats, 20), (lons, -130)))
    middle = [int(np.median(v)) for v in (rows, cols)]
    window = np.mgrid[tuple(slice(m - AROUND, m + AROUND) for m in middle)]
    places = (20 + window[0].ravel() / 120, -130 + window[1].ravel() / 120)
    mine = ((rows - middle[0] + AROUND) * 2 * AROUND
            + cols - middle[1] + AROUND)
    every, whole = mine, covered(basin, case)
    ground = case.forcing.elevation[at][whole]
    mine = mine[whole]
    asked = {}
    for year, days in YEARS.items():
        for day in days:
            first = np.datetime64(f"{year[:4]}-{day}", "h")
            asked[year, day] = reader.ask(
                ["PRES_surface", "TMP_2maboveground", "DSWRF_surface"],
                first, first + 143 * HOUR, *places)
    held = {key: job.result() for key, job in asked.items()}
    stamps += [stamp_row(basin, year, [
        (held[year, day][0], held[year, day][1]["DSWRF_surface"][:, every])
        for day in days], lats, lons) for year, days in YEARS.items()]

    def seen(year, days):
        pressure, warmth = (np.concatenate([held[year, day][1][name]
                                            for day in days])
                            for name in ("PRES_surface", "TMP_2maboveground"))
        return height(pressure, warmth), warmth.mean(axis=0)
    out = []
    for year, days in YEARS.items():
        by_pressure, warmth = seen(year, days)
        away = by_pressure[mine] - ground
        away -= away.mean()
        old, was = seen(BEFORE, days)
        higher, warmer = by_pressure - old, warmth - was
        higher, warmer = higher - higher.mean(), warmer - warmer.mean()
        if year == "2017":
            moved = higher[every]
        on_ground = line(ground, warmth[mine])
        on_own = line(by_pressure[mine], warmth[mine])
        change = (line(higher, warmer) if higher.std() > 20
                  else (np.nan, np.nan))
        out.append({
            "basin": basin.name, "days_of": year,
            "cells_that_the_dem_covers": int(whole.sum()),
            "height_off_the_dem_sd_m": round(float(away.std())),
            "largest_m": round(float(np.abs(away).max())),
            "metres_for_each_metre_of_the_dem": round(line(
                ground, by_pressure[mine])[0], 2),
            "temperature_r2_with_the_dem": round(on_ground[1], 2),
            "temperature_r2_with_the_height": round(on_own[1], 2),
            "height_since_2015_sd_m": round(float(higher.std())),
            "degc_for_100_m_of_it": round(100 * change[0], 2),
            "r2_of_that": round(change[1], 2)})
    return out, moved


def again(folder, name, *parts):
    """A folder beside that of a run for another one, with these parts of its
    input."""
    made = t16.empty(folder.with_name(name))
    for part in parts:
        (made / part).symlink_to(folder / part)
    (made / "output").mkdir()
    return made


def on_its_own_terrain(folder, moved):
    """The input of a run again, with each station moved by so many metres."""
    made = again(folder, "own_terrain", "forcing", "input", "state")
    by = iter(moved)
    text, count = re.subn(
        r"(?m)^(Elevation \d+ = )(\S+)$",
        lambda old: f"{old[1]}{float(old[2]) + next(by):.3f}",
        (folder / "INPUT").read_text())
    if count != len(moved):
        raise SystemExit(f"{folder / 'INPUT'}: {count} stations have an "
                         f"elevation, not {len(moved)}")
    (made / "INPUT").write_text(text)
    return made


def over_ice(folder):
    """The input of a run again, with the humidity below 0 degC that gives
    DHSVM the vapour of the case. It multiplies the relative humidity by a
    pressure of saturation that is one over ice there (MakeLocalMetData.c:315,
    322; SatVaporPressure.c:70-76)."""
    made = again(folder, "over_ice", "INPUT", "input", "state")
    (made / "forcing").mkdir()
    for path in (folder / "forcing").iterdir():
        table = pd.read_csv(path, sep=" ", header=None, dtype=str)
        warmth, moist = (table[column].astype(float) for column in (1, 3))
        water = 611.2 * np.exp(17.62 * warmth / (243.12 + warmth))
        ice = 610.78 * np.exp(17.269 * warmth / (237.3 + warmth)) * (
            1 + 0.00972 * warmth + 0.000042 * warmth**2)
        table[3] = moist.where(warmth >= 0, np.minimum(
            moist * water / ice, 100)).round(5)
        table.to_csv(made / "forcing" / path.name, sep=" ", header=False,
                     index=False)
    return made


def worth(basin, case, other):
    """How a run that was made again differs from that of the case, without
    the first five days."""
    days = 5 * 24 * 60 // basin.minutes
    old, new = (t16.flow(folder).iloc[days:] for folder in (case, other))
    reaches = 100 * (new.sum() / old.sum() - 1)
    snow = [1000 * aggregated(folder, "Swq").max() for folder in (case, other)]
    air = [aggregated(folder, "Tair")[days:].mean()
           for folder in (case, other)]
    outlet = t12.change(new["outlet_1"], old["outlet_1"])
    del outlet["low_flow_day_pct"]      # a cold start has days without flow
    return {"air_temperature_degc": f"{air[1] - air[0]:+.2f}",
            "largest_snow_mm": round(snow[0], 1),
            "largest_snow_pct": t12.percent(snow[1], snow[0]),
            **{f"flow_{name}": value for name, value in outlet.items()},
            "reaches": len(reaches),
            "flow_of_their_middle_80pct": "{:+.1f} to {:+.1f}%".format(
                *reaches.quantile([0.1, 0.9]))}


def coarse_rows(basin, case, reader):
    """The hours in which neighbours along a row have the same pressure, as
    in a grid of 12 km laid over that of AORC. 96 cells of the row through
    the middle of the basin are looked at."""
    _, lats, lons = cells_of(case)
    row = round((np.median(lats) - 20) * 120)
    first = round((np.median(lons) + 130) * 120) - 48
    places = np.full(96, 20 + row / 120), -130 + (first + np.arange(96)) / 120
    asked = [reader.ask(["PRES_surface"], np.datetime64(f"{year}-01-01", "h"),
                        np.datetime64(f"{year}-12-31T23", "h"), *places)
             for year in COARSE]
    out = []
    for year, job in zip(COARSE, asked):
        moments, found = job.result()
        pressure = found["PRES_surface"]
        has = np.isfinite(pressure).all(axis=1)
        same = (np.diff(pressure, axis=1) == 0).mean(axis=1)
        coarse = (same > SAME) & has
        edges = np.flatnonzero(np.diff(np.r_[0, coarse.astype(int), 0]))
        out.append({
            "basin": basin.name, "year": year, "hours": len(moments),
            "hours_without_a_value": int((~has).sum()),
            "neighbours_the_same_pct": round(100 * float(np.median(
                same[has]))),
            "coarse_hours": int(coarse.sum()),
            "from": "; ".join(f"{moments[a]} {b - a} h" for a, b in zip(
                edges[::2], edges[1::2]))})
    return out


# ----------------------------- the script ------------------------------
def failures(tables, stopped):
    failed = [f"{row['basin']}, {row['days']}: {row['variable']} is off by "
              f"{row['largest_difference']}" for row in tables["values"]
              if row["within"] != "yes"]
    failed += [f"{row['basin']}: the rain of a cell is off by "
               f"{row['largest_difference_pct']}%" for row in tables["rain"]
               if not row["largest_difference_pct"] <= RAIN]
    failed += [f"{row['basin']}: {row['in_the_worst_cell_pct']}% of the "
               "shortwave lies above the sky" for row in tables["clock"]
               if row["shortwave"] == "the case"
               and not row["in_the_worst_cell_pct"] <= SKY]
    failed += [f"{row['basin']}, {row['temperature']}: warmest at "
               f"{row['warmest_from_h']} to {row['warmest_to_h']} h"
               for row in tables["warmest"]
               if not (AFTERNOON[0] <= row["warmest_from_h"]
                       and row["warmest_to_h"] <= AFTERNOON[1])]
    failed += [f"{row['basin']}: the elevation of a cell is off by "
               f"{row['largest_difference_m']} m"
               for row in tables["elevation"]
               if not row["largest_difference_m"] <= NEAR]
    failed += [f"{row['basin']}, second build: {row['file']} is not the same"
               for row in tables["second_build"] if row["same"] != "yes"]
    failed += [f"{row['basin']}: with neither a network nor what was kept "
               f"the build ends with status {row['exit_status']}, a case is "
               f"written: {row['case_written']}" for row in stopped
               if row["exit_status"] != 1 or row["case_written"] != "no"
               or row["files_kept"] or aorc.ADDRESS not in row["said"]]
    failed += [f"{row['basin']}: {row['rule']} {row['outcome']}, "
               f"{row['errors']} errors, {row['warnings']} warnings"
               for row in tables["wader"]
               if (row["outcome"], row["errors"], row["warnings"])
               != ("pass", 0, 0)]
    counts = pd.DataFrame(tables["wader"]).groupby("basin").size()
    failed += [f"{key}: {count} rules of wader, not 14"
               for key, count in counts.items() if count != 14]
    failed += [f"{row['basin']}, {row['run']}: DHSVM left out steps, or its "
               "output has numbers that are none" for row in tables["runs"]
               if row["from_the_first_to_the_last"] != "yes"
               or row["files_with_nan"]
               or row["files_with_these_steps"] != row["station_files"]]
    failed += [f"{row['basin']}: the rain in DHSVM is off by "
               f"{row['difference_pct']}%, in a step by "
               f"{row['largest_difference_of_a_step_mm']} mm"
               for row in tables["rain_in_dhsvm"]
               if not (row["difference_pct"] <= RAIN
                       and row["largest_difference_of_a_step_mm"]
                       <= RAIN_IN_A_STEP)]
    failed += [f"{row['basin']}, {row['day']}: the build {row['build']}"
               for row in tables["empty_day"] if row["build"] != "stopped"]
    failed += ["the example: the build tells of another terrain than that of "
               "the DEM" for row in tables["example"]
               if row["another_terrain_told"] != "no"]
    return failed


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--months", type=int, choices=range(1, 13),
                        default=2, metavar="N",
                        help="that DHSVM runs on Chiwawa; 2 if left out")
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    sys.stdout.reconfigure(line_buffering=True)
    reader = Reader(Path(os.environ["CB_WORK"]) / "t15_aorc_gdal")
    tables = {name: [] for name in (
        "downloads", "rain", "values", "clock", "warmest", "elevation",
        "second_build", "wader", "runs", "rain_in_dhsvm", "empty_day",
        "gaps", "stamps", "terrain", "own_terrain", "over_ice",
        "coarse_hours", "example")}
    stopped, started = [], []
    with ThreadPoolExecutor(4) as pool:
        example = pool.submit(the_example)
        for basin in BASINS:
            if basin.name == "chiwawa":
                basin = replace(basin, months=args.months)
            run, case, moments, rain = water_year(basin, reader, tables,
                                                  stopped)
            tables["wader"] += rules(basin.name, run)
            rows, moved = terrain_rows(basin, case, reader, tables["stamps"])
            tables["terrain"] += rows
            started.append((basin, case, moments, rain, moved, [
                pool.submit(t16.finished, folder)
                for folder in (run, on_its_own_terrain(run, moved),
                               over_ice(run))]))
        for basin, case, *_ in started:
            other_days(basin, case, reader, tables)
            tables["gaps"] += gap_rows(basin, case)
            tables["coarse_hours"] += coarse_rows(basin, case, reader)
        for basin, case, moments, rain, moved, jobs in started:
            folders = [job.result() for job in jobs]
            tables["runs"] += [
                t16.step_row(basin.name, what, folder) for what, folder in
                zip(("the case", "on the terrain of AORC",
                     "with the humidity over ice"), folders)]
            run, own, ice = folders
            tables["rain_in_dhsvm"].append(rain_in_dhsvm(
                basin, run, case, moments, rain))
            tables["own_terrain"].append({
                "basin": basin.name, "months": basin.months,
                "stations_moved_sd_m": round(float(moved.std())),
                "largest_m": round(float(np.abs(moved).max())),
                **worth(basin, run, own)})
            tables["over_ice"].append({
                "basin": basin.name, "months": basin.months,
                **worth(basin, run, ice)})
        run, said = example.result()
        tables["wader"] += rules("the example", run)
        tables["runs"].append(t16.step_row(
            "camp_branch", "the example as it is", run))
        tables["example"].append({
            "files_given": "boundary and DEM of Camp Branch",
            "settings_changed": 0, "another_terrain_told":
                "yes" if "terrain of AORC is not" in said else "no"})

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
