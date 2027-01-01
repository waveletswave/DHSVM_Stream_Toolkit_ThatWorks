"""NLDAS-2, the second weather that is downloaded (T29, issue #105).

    export EARTHDATA_TOKEN=...      # as docs/quick_start.md says
    python scripts/acceptance/t29_nldas2.py WORK CHIWAWA [PART ...]
        [--only BASIN] [--dhsvm PROGRAM] [--ef5 PROGRAM] [--before FOLDER]
        [--write FOLDER]

WORK keeps what is fetched and built. CHIWAWA is the folder `input` of PNNL's
Chiwawa example, as for t26_dem.py. So are the three basins, with the DEM of
3DEP and a water year each: Camp Branch 2015, Cane Creek 2020 and the Chiwawa
2010. The PARTs are:

values    Every number of a case against the one that is made here from
          NASA's hourly files. They come from OPeNDAP, which is not the
          service that the package asks. The place of the sun is that of
          Blanco-Muriel et al. (2001) and the pressure of saturation that of
          Murphy and Koop (2005), as in t15_aorc.py; the package has others.
          The three days with the most rain of the autumn, the winter and the
          summer come from the case of the water year, and WINDOWS are read
          for themselves.
heights   The height of each cell is that of NASA's map, read by GDAL.
          Reported: how far the basin lies from it; and in 11 by 11 cells
          around the basin how far the heights of the map are from those that
          belong to the pressure, and how the longwave changes with them.
steps     How the numbers go from one value of the three-hourly reanalysis
          under NLDAS-2 to the next, at five places in 2013: how far they are
          off a straight line, and off the value before; and whether the
          longwave follows the temperature of the three hours after its stamp
          or before it. No limit applies.
clock     In the water year at most 2% of the records with shortwave lie
          above the top of the atmosphere, and the mean day is warmest between
          12 and 18 h solar time. Reported: the same where a stamp is read as
          the end or the start of its hour.
again     A second build that has neither a network nor a token writes the
          same files. Where nothing of NLDAS-2 was kept, a build without a
          token stops and names the variable, and one without a network stops
          and names the address. The token is in none of the files and in
          nothing that the builds said.
stations  The temperature beside that of public stations (GHCN-Daily) around
          the basins, water years 2011 to 2015: as NLDAS-2 has it, and brought
          to the station by 6.5 K/km. No limit applies.
months    The rain of the days of every month from 1979 to 2025 beside that of
          48 public stations all over the country: how well they agree, and
          whether they agree better some days earlier or later. No limit
          applies. It fetches 240 series of ten years, 475 MB, in ten minutes.
late      The same for each day around the two months of 2007 in which they
          agree better four days later, and the rain of AORC too, read by
          GDAL (CB_GDAL_PYTHON, as for t15_aorc.py).
storm     The days of the flood in western Washington of December 2007 at two
          stations, in both.
beside    The six variables beside those of AORC in the same water year, as
          means of the basin. No limit applies.
years     The rain of the Chiwawa in 22 water years beside that of AORC and the
          flow at its gauge, which docs/audit/chiwawa_gauge_2026_12_30 has. No
          limit applies.
runs      DHSVM and EF5 run the water year with both. wader finds no error
          with NLDAS-2 that it does not find with AORC, and the balance is one
          that the check report passes. It needs both programs and wader, and
          an hour and a half, most of it for the Chiwawa with AORC.
before    Cases with aorc, stations and grid are the same byte for byte when
          they are built by the package in FOLDER, a checkout from before the
          change.

A table for each goes to --write. Exit status 1 if a criterion fails.
"""

import argparse
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import timedelta
from pathlib import Path
from types import SimpleNamespace
from urllib.parse import quote
from urllib.request import Request, urlopen

import netCDF4
import numpy as np
import pandas as pd
import rasterio
import xarray as xr
import yaml
from pyproj import Transformer

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
# t15_aorc.py asks for these when it is read. Only its formulas are used here
for name in ("CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK"):
    os.environ.setdefault(name, "not used")

import t15_aorc as t15  # noqa: E402
import t20_ef5 as t20  # noqa: E402
import t26_dem as t26  # noqa: E402

from forktail import nldas2  # noqa: E402
from forktail.config import Period, parse_config, template_text  # noqa: E402
from forktail.ef5.check import run_ef5  # noqa: E402
from forktail.forcing import add_forcing  # noqa: E402
from forktail.standard_case import (FORCING_VALUES,  # noqa: E402
                                    read_case)

TOKEN = os.environ.get(nldas2.TOKEN, "")
GRANULES = ("https://opendap.earthdata.nasa.gov/collections/"
            "C2033151148-GES_DISC/granules/")
STATIONS = "https://noaa-ghcn-pds.s3.amazonaws.com"
HOUR = np.timedelta64(1, "h")
# The names of the variables in NASA's files, by those of AORC, which the
# formulas of t15_aorc.py have
NAMES = {"TMP_2maboveground": "Tair", "SPFH_2maboveground": "Qair",
         "PRES_surface": "PSurf", "UGRD_10maboveground": "Wind_E",
         "VGRD_10maboveground": "Wind_N", "DSWRF_surface": "SWdown",
         "DLWRF_surface": "LWdown", "APCP_surface": "Rainf"}
WINDOWS = {"the first hours": ("1979-01-01T13", "1979-01-03T13"),
           "the turn to 2012": ("2011-12-30T12", "2012-01-02T12"),
           "December 2026": ("2026-12-12T00", "2026-12-15T00")}
# Days of the water year, among which are the three with the most rain
DAYS = {"autumn": (5, 90), "winter": (92, 180), "summer": (275, 360)}
LAPSE = 0.0065          # K/m, that of the example
# Around a basin: latitude, longitude, half the height of the box in degrees,
# and the hours of its standard time
AROUND = {"camp_branch": (35.18, -83.56, 0.45, -5),
          "cane_creek": (36.0, -79.2, 0.35, -5),
          "chiwawa": (48.0, -120.8, 0.45, -8)}
SEASONS = {"dec_feb": (12, 1, 2), "jun_aug": (6, 7, 8)}
PLACES = {"North Carolina": (35.3125, -83.5625),
          "Washington": (47.9375, -120.8125), "Oklahoma": (36.5625, -97.4375),
          "Arizona": (32.1875, -111.0625), "Maine": (45.1875, -69.0625)}
LAGS = range(-6, 7)     # days
# Airports with their latitude, longitude and the hours of standard time
STORM = {"Olympia": ("USW00024227", 46.9733, -122.9033),
         "Seattle": ("USW00024233", 47.4444, -122.3139)}
AWAY = 5                # cells, to each side of the middle of a basin


# ------------------------------- the cases -----------------------------
def example():
    """The example of `forktail init` with EF5 switched on as it says."""
    lines = template_text().splitlines()
    first = lines.index("  # ef5:")
    last = next(i for i in range(first, len(lines))
                if not lines[i].startswith("  #"))
    lines[first:last] = ["  " + line[4:] for line in lines[first:last]]
    return yaml.safe_load("\n".join(lines))


def configuration(work, given, name, form, folder):
    """The configuration of a basin for its water year and both models."""
    data = t26.written(work, given, name, output_dir=str(folder / "out"))
    data["forcing"] = {"form": form}
    data["models"] |= {"ef5": example()["models"]["ef5"]}
    for model in data["models"].values():
        model["output"] = {"streamflow": "all"}
    if name == "cane_creek":        # its DEM is lowered, as in the quick start
        path = work / "lowered.tif"
        if not path.exists():
            grid, _, after, *_ = t26.lower_dem.lowered(parse_config(data, "/"))
            t26.lower_dem.write(path, grid, after)
        data["dem"] = {"map": "file", "path": str(path)}
    return data


def build(path, environment=(), root=None):
    """Run `forktail build`, of the checkout at ``root`` if there is one:
    its status and what it said."""
    more = {} if root is None else {"PYTHONPATH": str(root / "src")}
    done = subprocess.run(
        [sys.executable, "-m", "forktail", "build", path], text=True,
        capture_output=True, env={**os.environ, **more, **dict(environment)})
    return done.returncode, done.stdout + done.stderr


def built(work, given, name, form="nldas2"):
    """The folder with the case of a basin for its water year."""
    folder = work / "cases" / f"{name}_{form}"
    if not (folder / "said.txt").exists():
        subprocess.run(["rm", "-rf", folder / "out"], check=True)
        folder.mkdir(parents=True, exist_ok=True)
        path = folder / "case.yaml"
        path.write_text(yaml.safe_dump(configuration(
            work, given, name, form, folder), sort_keys=False))
        status, said = build(path)
        if status:
            raise SystemExit(f"{path}:\n{said}")
        (folder / "said.txt").write_text(said)
    return folder


def with_the_weather(work, given, name, first, last):
    """A case that has nothing but the terrain and the weather of some
    days."""
    config, case = t26.terrain(configuration(work, given, name, "nldas2",
                                             work / "windows"))

    def utc(moment):
        return pd.Timestamp(moment, tz="UTC").to_pydatetime()
    add_forcing(case, config.forcing, Period(
        utc(first), utc(last), timedelta(hours=1)), cache=config.cache_dir,
        say=lambda line: None)
    return case


def start_of(case):
    return np.datetime64(case.forcing.start.replace(tzinfo=None), "h")


# ------------------------------ the numbers ----------------------------
def fetch_file(path, moment, rows, cols):
    """Keep the variables of NASA's file for an hour in a box of cells at
    ``path``."""
    if path.exists():
        return
    day, hour = str(moment).split("T")
    file = (f"{nldas2.PRODUCT}:NLDAS_FORA0125_H.A{day.replace('-', '')}."
            f"{hour}00.020.nc")
    down, right = (f"[{at.min()}:1:{at.max()}]" for at in (rows, cols))
    asked = ";".join([*(f"/{name}[0]{down}{right}" for name in NAMES.values()),
                      f"/lat{down}", f"/lon{right}", "/time"])
    with urlopen(Request(
            f"{GRANULES}{quote(file, safe='')}.dap.nc4?dap4.ce="
            f"{quote(asked, safe='')}",
            headers={"Authorization": f"Bearer {TOKEN}"}), timeout=120
            ) as answer:
        content = answer.read()
    part = path.with_suffix(".part")
    part.write_bytes(content)
    part.rename(path)


def read_file(path, moment, case):
    """The variables of such a file, each as (row, column)."""
    with netCDF4.Dataset(path) as nc:
        when = netCDF4.num2date(nc["time"][:], nc["time"].units,
                                only_use_cftime_datetimes=False)[0]
        if np.datetime64(when, "h") != moment or any(
                np.abs(nc[name][:] - there).max() > 1e-4 for name, there in (
                    ("lat", case.forcing.y), ("lon", case.forcing.x))):
            raise SystemExit(f"{path}: has another hour or other cells")
        return [np.asarray(nc[name][:], "float64").reshape(
            len(case.forcing.y), len(case.forcing.x))
            for name in NAMES.values()]


def of_the_files(work, name, moments, case):
    """What NASA's files have at some moments in the cells that serve the
    basin: {name in AORC: numbers as (moment, cell)}."""
    (rows, cols), lats, lons = t15.cells_of(case)
    # the centres are 1/8 degree apart, and the first is at 25.0625, -124.9375
    down = np.rint((case.forcing.y - 25.0625) * 8).astype(int)
    right = np.rint((case.forcing.x + 124.9375) * 8).astype(int)
    found = files_of(work / "hourly" / name, moments, down, right, case)
    return {key: found[:, i, rows, cols] for i, key in enumerate(NAMES)
            }, lats, lons


def files_of(folder, moments, down, right, case):
    """The variables of NASA's files for some moments in a box of cells, as
    (moment, variable, row, column)."""
    folder.mkdir(parents=True, exist_ok=True)
    paths = [folder / f"{moment}.nc4" for moment in moments]
    with ThreadPoolExecutor(8) as pool:
        list(pool.map(lambda path, moment: fetch_file(path, moment, down,
                                                      right), paths, moments))
    # one after the other: the library of NetCDF is not made for threads
    return np.array([read_file(path, moment, case)
                     for path, moment in zip(paths, moments)])


def values(work, given, _):
    for name in t26.BASINS:
        year = read_case(built(work, given, name) / "out" / "standard_case")
        cases = [(f"wet days in {when}", year, wettest(year, *days), 72)
                 for when, days in DAYS.items()]
        for when, ends in WINDOWS.items():
            first, last = (np.datetime64(end, "h") for end in ends)
            cases.append((when, with_the_weather(
                work, given, name, first, last), first,
                int((last - first) / HOUR)))
        for when, case, first, hours in cases:
            moments = first + np.arange(hours + 1) * HOUR
            found, lats, lons = of_the_files(work, name, moments, case)
            made = t15.by_hand(moments, found, lats, lons,
                               t15.sky_of_the_hours(moments, lats, lons))
            # NLDAS-2 repeats the mean of three hours at 00, 01 and 02 UTC
            made["longwave"] = found["DLWRF_surface"][:-1]
            at, low = t15.cells_of(case)[0], int((first - start_of(case))
                                                 / HOUR)
            for variable, limit in t15.LIMITS.items():
                own = np.asarray(case.forcing.values[variable], "float64")[
                    low:low + hours, *at]
                away = np.abs(own - made[variable])
                yield {"basin": name, "when": when, "first": str(first),
                       "variable": variable, "cells": own.shape[1],
                       "records": hours,
                       "largest": float(f"{np.abs(own).max():.4g}"),
                       "largest_difference": float(f"{away.max():.2g}"),
                       "limit": limit, "ok": bool(away.max() <= limit)}


def wettest(case, first, last):
    """Where the three days with the most rain begin, among some days of a
    case."""
    rain = case.forcing.values["precipitation"][:, *t15.cells_of(case)[0]]
    daily = rain.mean(axis=1)[24 * first:24 * last].reshape(-1, 24).sum(axis=1)
    three = daily[:-2] + daily[1:-1] + daily[2:]
    return start_of(case) + 24 * (first + int(three.argmax())) * HOUR


def heights(work, given, _):
    for name in t26.BASINS:
        folder = built(work, given, name)
        case = read_case(folder / "out" / "standard_case")
        at, lats, lons = t15.cells_of(case)
        path, = (work / "cache").glob("nldas2-heights-*/heights.nc4")
        with rasterio.open(f"netcdf:{path}:NLDAS_elev") as src:
            there = np.array([value[0] for value in src.sample(
                zip(lons, lats))], "float64")
            around, above, longwave = cells_around(work, name, case, src)
        own = case.forcing.elevation[at]
        inside = case.fields["basin_mask"].values == 1
        ground = case.fields["elevation"].values[inside].mean(dtype=float)
        yield {"basin": name, "cells": len(own),
               "height_m": " ".join(f"{v:.1f}" for v in own),
               "off_the_map_m": float(f"{np.abs(own - there).max():.2g}"),
               "basin_m": round(float(ground), 1),
               "basin_above_its_cells_m": round(float(
                   ground - own @ shares(case)[0]), 1),
               "cells_around": around.size,
               "their_heights_sd_m": round(float(around.std()), 1),
               "by_the_pressure_off_sd_m": round(float(above.std()), 1),
               "longwave_wm2_for_100_m": round(float(longwave), 1),
               "ok": bool(np.abs(own - there).max() < 0.001)}


def cells_around(work, name, case, src):
    """The heights of NASA's map in the cells around a basin; how far those
    are from them that belong to the pressure and the temperature; and how
    much the longwave changes for 100 m of height. All of it on the 15th of
    each month at 12 UTC, in the mean. The air is colder by 6.5 K for each km,
    and its pressure at sea level changes evenly from west to east and from
    south to north; so does the longwave at one height."""
    down, right = (np.rint((edge.mean() - first) * 8).astype(int)
                   + np.arange(-AWAY, AWAY + 1)
                   for edge, first in ((case.forcing.y, 25.0625),
                                       (case.forcing.x, -124.9375)))
    place = SimpleNamespace(forcing=SimpleNamespace(
        y=25.0625 + down / 8, x=-124.9375 + right / 8))
    first = start_of(case).astype("datetime64[M]")
    moments = [np.datetime64(f"{first + np.timedelta64(n, 'M')}-15T12", "h")
               for n in range(12)]
    found = files_of(work / "around" / name, moments, down, right, place)
    warmth, pressure, longwave = (
        found[:, list(NAMES.values()).index(key)]
        for key in ("Tair", "PSurf", "LWdown"))
    above = (warmth / LAPSE * ((101325 / pressure)**(287.05 * LAPSE / 9.80665)
                               - 1)).mean(axis=0)
    lon, lat = (axis.ravel() for axis in np.meshgrid(place.forcing.x,
                                                     place.forcing.y))
    there = np.array([value[0] for value in src.sample(zip(lon, lat))],
                     "float64")
    evenly = np.stack([np.ones(there.size), lon, lat], axis=1)
    off = above.ravel() - there
    off -= evenly @ np.linalg.lstsq(evenly, off, rcond=None)[0]
    with_height = np.column_stack([evenly, there])
    return there, off, 100 * np.linalg.lstsq(
        with_height, longwave.mean(axis=0).ravel(), rcond=None)[0][3]


def shares(case):
    """The share of the basin that each of these cells serves, and the mean
    height of that part."""
    inside = np.nonzero(case.fields["basin_mask"].values == 1)
    x, y = case.grid.centres(*inside)
    _, lats, lons = t15.cells_of(case)
    east, north = Transformer.from_crs(
        case.forcing.crs, case.grid.crs, always_xy=True).transform(lons, lats)
    nearest = np.concatenate([
        ((some[:, None, 0] - east)**2 + (some[:, None, 1] - north)**2).argmin(
            axis=1)
        for some in np.array_split(np.stack([x, y], axis=1), 50)])
    count = np.bincount(nearest, minlength=len(east))
    ground = case.fields["elevation"].values[inside].astype("float64")
    return count / count.sum(), np.bincount(
        nearest, ground, len(east)) / np.maximum(count, 1)


def of_the_year(work, name, case, names):
    """The numbers of the service at the moments of a case, {name in
    NLDAS-2: (moment, cell)}, from what the package kept."""
    _, lats, lons = t15.cells_of(case)
    first = start_of(case)
    last = first + len(case.forcing.values["precipitation"]) * HOUR
    return series(work, names, lats, lons, first, last)


def series(work, names, lats, lons, first, last):
    places = [(round((lat - 25.0625) * 8), round((lon + 124.9375) * 8))
              for lat, lon in zip(lats, lons)]
    kept = nldas2.fetch(first, last, places, names, work / "cache", print)
    out = {}
    for name, years in kept.items():
        parts = []
        for begins, ends, cells in years:
            table = np.stack([pd.read_csv(item.folder / "series.csv").iloc[
                :, 1].to_numpy("float64") for item in cells], axis=1)
            parts.append(table[max(0, int((first - begins) / HOUR)):])
        out[name] = np.concatenate(parts)[:int((last - first) / HOUR) + 1]
        out[name][out[name] == -9999] = np.nan
    return out


def steps(work, given, _):
    begins = np.datetime64("2013-01-01T00", "h")
    names = [key for key in NAMES.values() if key not in ("SWdown", "Rainf")]
    found = series(work, names, *np.array(list(PLACES.values())).T, begins,
                   begins + (365 * 24 + 3) * HOUR)
    for i, place in enumerate(PLACES):
        warmth = found["Tair"][:, i]
        for name in names:
            numbers = found[name][:, i]
            ends = numbers[::3]         # at 00, 03, 06 UTC ...
            between = np.stack([numbers[1::3], numbers[2::3]])
            line = ends[:-1] + np.diff(ends) * np.array([[1], [2]]) / 3
            step = np.abs(np.diff(ends)).mean()
            row = {"place": place, "variable": name, **{
                f"off_{what}_pct_of_a_step": round(float(
                    100 * np.abs(between - there).mean() / step), 1)
                for what, there in (("a_straight_line", line),
                                    ("the_value_before", ends[:-1]))}}
            if name == "LWdown":
                at = np.arange(24, 365 * 24, 3)     # from the second day on
                for when, hours in (("after", range(4)), ("at", [0]),
                                    ("before", range(-3, 1))):
                    row[f"r_with_the_warmth_{when}_it"] = round(float(
                        np.corrcoef(*(within_a_day(part) for part in (
                            numbers[at], np.mean([warmth[at + n]
                                                  for n in hours], axis=0))
                                      ))[0, 1]), 3)
            yield {**row, "ok": None}


def within_a_day(numbers):
    """Eight numbers of each day without the mean of the day."""
    days = numbers.reshape(-1, 8)
    return (days - days.mean(axis=1, keepdims=True)).ravel()


def clock(work, given, _):
    for name in t26.BASINS:
        case = read_case(built(work, given, name) / "out" / "standard_case")
        _, lats, lons = t15.cells_of(case)
        raw = of_the_year(work, name, case, ("SWdown", "Tair"))
        moments = start_of(case) + np.arange(len(raw["Tair"])) * HOUR
        light, warmest = t15.clock_rows(
            SimpleNamespace(name=name), case, moments,
            {"DSWRF_surface": raw["SWdown"], "TMP_2maboveground": raw["Tair"]},
            t15.sky_of_the_hours(moments, lats, lons), lons)
        above = {row["shortwave"]: row["in_the_worst_cell_pct"]
                 for row in light}
        low, high = (warmest[0][f"warmest_{end}_h"] for end in ("from", "to"))
        yield {"basin": name, "cells": len(lats), "records": len(moments) - 1,
               "above_the_sky_pct": above["the case"],
               "stamp_is_the_end_pct": above[
                   "a stamp is the end of its hour"],
               "stamp_is_the_start_pct": above[
                   "a stamp is the start of its hour"],
               "warmest_h": low if low == high else f"{low} to {high}",
               "ok": above["the case"] <= t15.SKY
               and t15.AFTERNOON[0] <= low <= high <= t15.AFTERNOON[1]}


# ----------------------------- a second build --------------------------
def again(work, given, _):
    if not TOKEN:
        raise SystemExit(f"set {nldas2.TOKEN}")
    nobody = {nldas2.TOKEN: ""}
    for name in t26.BASINS:
        folder = built(work, given, name)
        first, out = folder / "first", folder / "out"
        subprocess.run(["rm", "-rf", first], check=True)
        # the models may have run in `out`, and what they left is left out
        out.rename(first)
        status, said = build(folder / "case.yaml", {**t26.NO_NETWORK,
                                                    **nobody})
        if status:
            raise SystemExit(f"{folder}: the second build failed\n{said}")
        copies = clean(first), clean(out)
        differ, count = t20.files_that_differ(*copies)
        subprocess.run(["rm", "-rf", out, *copies], check=True)
        first.rename(out)
        yield {"basin": name, "what": "without a network and without a token",
               "files": count, "said": " ".join(differ) or "the same files",
               "ok": not differ}
    # the first basin without what was kept of NLDAS-2
    name, folder = next(iter(t26.BASINS)), work / "nothing_kept"
    subprocess.run(["rm", "-rf", folder], check=True)
    (folder / "cache").mkdir(parents=True)
    for item in (work / "cache").iterdir():
        if not item.name.startswith("nldas2"):
            (folder / "cache" / item.name).symlink_to(item)
    data = configuration(work, given, name, "nldas2", folder)
    data["case"]["cache_dir"] = str(folder / "cache")
    path = folder / "case.yaml"
    path.write_text(yaml.safe_dump(data, sort_keys=False))
    for what, environment, wanted in (
            ("nothing kept, no token", nobody, nldas2.TOKEN),
            ("nothing kept, no network", t26.NO_NETWORK, "https://")):
        status, said = build(path, environment)
        yield {"basin": name, "what": what, "files": 0,
               "said": said.strip().splitlines()[-1],
               "ok": status == 1 and wanted in said
               and not (folder / "out").exists()}
    found = [str(path) for part in ("cache", "cases", "nothing_kept")
             for path in (work / part).rglob("*") if path.is_file()
             and TOKEN.encode() in path.read_bytes()]
    yield {"basin": "all", "what": "files that hold the token", "files": sum(
        path.is_file() for part in ("cache", "cases")
        for path in (work / part).rglob("*")),
        "said": " ".join(found) or "none", "ok": not found}


def clean(folder):
    """A copy of a folder, made of links, with the input of the models and
    without what they left, without the lines that only a build that fetches
    says, and without the commit, which the tables give."""
    copy = folder.with_name(folder.name + "_clean")
    subprocess.run(["rm", "-rf", copy], check=True)
    subprocess.run(["cp", "-rl", folder, copy], check=True)
    for path in (copy / "dhsvm" / "output").glob("*"):
        path.unlink()
    for name in ("dhsvm.log", "log"):
        (copy / "dhsvm" / name).unlink(missing_ok=True)
    (copy / "report.html").unlink(missing_ok=True)
    said, manifest = copy / "build.txt", copy / "standard_case/manifest.json"
    lines = [line for line in said.read_text().splitlines(True)
             if not re.match("NLDAS-2: (fetching|[0-9]+% fetched)", line)]
    data = json.loads(manifest.read_text())
    del data["software"]["forktail_commit"]
    for path, text in ((said, "".join(lines)), (manifest, json.dumps(data))):
        path.unlink()       # the link, not what the folder itself has
        path.write_text(text)
    return copy


# ---------------------------- public stations --------------------------
def fetched(path, address):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_name(path.name + ".part")
        with urlopen(address, timeout=300) as answer:
            part.write_bytes(answer.read())
        part.rename(path)
    return path


def inventory(work, element):
    """The stations of GHCN-Daily that have an element: number, latitude,
    longitude, height, name, first and last year."""
    years = {}
    for line in fetched(work / "ghcn" / "inventory.txt",
                        f"{STATIONS}/ghcnd-inventory.txt"
                        ).read_text().splitlines():
        if line[31:35] == element:
            years[line[:11]] = int(line[36:40]), int(line[41:45])
    for line in fetched(work / "ghcn" / "stations.txt",
                        f"{STATIONS}/ghcnd-stations.txt"
                        ).read_text("latin-1").splitlines():
        if line[:11] in years:
            yield (line[:11], float(line[12:20]), float(line[21:30]),
                   float(line[31:37]), line[38:71].strip(), *years[line[:11]])


def measured(work, number, elements, first, last):
    """What a station measured on each day between two dates, in degC or mm,
    without what NOAA's checks flag."""
    found = pd.read_csv(fetched(
        work / "ghcn" / f"{number}.csv",
        f"{STATIONS}/csv/by_station/{number}.csv"), dtype={"DATE": str},
        usecols=["DATE", "ELEMENT", "DATA_VALUE", "Q_FLAG"], low_memory=False)
    found = found[found.DATE.between(first, last) & found.Q_FLAG.isna()
                  & found.ELEMENT.isin(elements)]
    found = found.pivot_table(index="DATE", columns="ELEMENT",
                              values="DATA_VALUE") / 10
    found.index = pd.to_datetime(found.index)
    return found


def cell_of(lat, lon):
    return (25.0625 + round((lat - 25.0625) * 8) / 8,
            -124.9375 + round((lon + 124.9375) * 8) / 8)


def stations(work, given, _):
    first, last = (np.datetime64(f"{year}-10-01T00", "h")
                   for year in (2010, 2015))
    ground = nldas2.heights(work / "cache")[0]
    every = list(inventory(work, "TMAX"))
    for name, (lat, lon, size, zone) in AROUND.items():
        if name not in t26.BASINS:
            continue
        near = [item for item in every if abs(item[1] - lat) < size
                and abs(item[2] - lon) < 1.25 * size
                and item[5] <= 2011 and item[6] >= 2014]
        with ThreadPoolExecutor(6) as pool:
            tables = list(pool.map(lambda item: measured(
                work, item[0], ("TMAX", "TMIN"), "20101001", "20150930"),
                near))
        cells = sorted({cell_of(*item[1:3]) for item in near})
        air = series(work, ["Tair"], *np.array(cells).T, first, last + 24
                     * HOUR)["Tair"] - 273.15
        days = pd.DataFrame(air, columns=pd.MultiIndex.from_tuples(cells),
                            index=pd.DatetimeIndex(first + np.arange(
                                len(air)) * HOUR) + pd.Timedelta(hours=zone))
        high, low = (getattr(days.resample("D"), end)() for end in (
            "max", "min"))
        rows = []
        for (_, lat_, lon_, height, *_), table in zip(near, tables):
            table = table.reindex(columns=["TMAX", "TMIN"]).dropna()
            if len(table) < 1000:
                continue
            cell = cell_of(lat_, lon_)
            up = height - ground[round((cell[0] - 25.0625) * 8),
                                 round((cell[1] + 124.9375) * 8)]
            off = pd.DataFrame({
                "max": high[cell].reindex(table.index) - table.TMAX,
                "min": low[cell].reindex(table.index) - table.TMIN})
            mean, month = off.mean(axis=1), off.index.month
            rows.append({"up": up, "as_it_is": mean.mean(), **{
                key: mean[month.isin(months)].mean() - LAPSE * up
                for key, months in SEASONS.items()}, **{
                f"daily_{key}": off[key].mean() - LAPSE * up
                for key in ("max", "min")}})
        rows = pd.DataFrame(rows)
        there = rows.as_it_is - LAPSE * rows.up
        yield {"basin": name, "stations": len(rows),
               "above_their_cell_m": f"{rows.up.min():.0f} to "
                                     f"{rows.up.max():.0f}",
               **{f"{key}_{what}_k": round(float(made), 2)
                  for what, off in (("as_it_is", rows.as_it_is),
                                    ("lapsed", there))
                  for key, made in (("mean", off.mean()), (
                      "rms", np.sqrt((off**2).mean())))},
               "stations_show_k_per_km": round(float(np.polyfit(
                   rows.up / 1000, -rows.as_it_is, 1)[0]), 1),
               **{f"lapsed_{key}_k": round(float(rows[key].mean()), 2)
                  for key in (*SEASONS, "daily_max", "daily_min")},
               "ok": None}


def at_the_stations(work):
    """The rain of each day since 1979 at stations all over the country, by
    their standard time, of NLDAS-2 and as measured. There is one station in
    each box of 4 by 6 degrees that has one with nearly every day, of those
    with a WBAN number."""
    first, last = "19790102", "20251231"
    boxes, chosen = {}, {}
    for item in sorted(inventory(work, "PRCP")):
        number, lat, lon, _, _, begins, ends = item
        if number.startswith("USW000") and begins <= 1960 and ends >= 2025 \
                and 25.5 < lat < 49 and -124.5 < lon < -67.5:
            boxes.setdefault((int(lat // 4), int(lon // 6)), []).append(item)
    for items in boxes.values():
        for number, lat, lon, *_ in items:
            table = measured(work, number, ("PRCP",), first, last)
            if len(table) > 0.97 * 365.25 * 47:
                chosen[number] = lat, lon, table.PRCP
                break
    places = {number: item[:2] for number, item in chosen.items()}
    begins = nldas2.FIRST
    own = daily(series(work, ["Rainf"], *np.array(
        [cell_of(*place) for place in places.values()]).T, begins,
        np.datetime64("2026-01-01T12", "h"))["Rainf"], begins, places)[:last]
    there = pd.DataFrame({number: item[2] for number, item in chosen.items()})
    return own, there.reindex(own.index), places


def like(own, there):
    """How well the days agree: r of the square roots, which a single great
    sum does not rule."""
    good = np.isfinite(own) & np.isfinite(there)
    return np.corrcoef(np.sqrt(own[good]), np.sqrt(there[good]))[0, 1]


def months(work, given, _):
    own, there, _ = at_the_stations(work)
    for month, part in own.groupby(own.index.to_period("M")):
        found = {lag: like(part.to_numpy(), there.reindex(
            part.index - pd.Timedelta(days=lag)).to_numpy()) for lag in LAGS}
        measured_ = there.loc[part.index]
        good = part.notna() & measured_.notna()
        yield {"month": str(month), "stations": own.shape[1],
               **{f"{name}_mm": round(float(table[good].mean().sum()), 1)
                  for name, table in (("stations", measured_),
                                      ("nldas2", part))},
               "r_of_the_days": round(found[0], 3),
               "best_days_late": max(found, key=found.get),
               "r_then": round(max(found.values()), 3), "ok": None}


def late(work, given, _):
    """The days around the two months in which months() finds them late."""
    own, there, places = at_the_stations(work)
    days = pd.date_range("2007-10-29", "2008-01-04")
    both = {"nldas2": own, "aorc": aorc_at(work, places, days[0], days[-1])}
    for day in days:
        row = {"day": str(day.date()), "stations_mm": round(float(
            there.loc[day].mean()), 1)}
        for name, table in both.items():
            row[f"{name}_mm"] = round(float(table.loc[day].mean()), 1)
            for lag in (0, 4):
                then = there.loc[day - pd.Timedelta(days=lag)]
                row[f"{name}_r_{lag}_days_before"] = round(like(
                    table.loc[day].to_numpy(), then.to_numpy()), 2)
        yield {**row, "ok": None}


def storm(work, given, _):
    days = pd.date_range("2007-11-30", "2007-12-10")
    places = {number: (lat, lon) for number, lat, lon in STORM.values()}
    first, last = (np.datetime64(day, "h") for day in (
        "2007-11-30T00", "2007-12-12T00"))
    found = {"nldas2": daily(series(work, ["Rainf"], *np.array(
        [cell_of(*place) for place in places.values()]).T, first, last
        )["Rainf"], first, places),
        "aorc": aorc_at(work, places, days[0], days[-1])}
    for name, (number, *_) in STORM.items():
        table = pd.DataFrame({
            "measured_mm": measured(work, number, ("PRCP",), "20071130",
                                    "20071210").PRCP,
            **{f"{key}_mm": part[number] for key, part in found.items()}},
            index=days)
        for day, row in table.iterrows():
            yield {"station": name, "day": str(day.date()),
                   **row.astype(float).round(1), "ok": None}


def daily(rain, first, places):
    """Sums of the days by the standard time of some places. The first row is
    of the hour that ends at ``first``."""
    ends = pd.DatetimeIndex(first + np.arange(len(rain)) * HOUR
                            ) - pd.Timedelta(seconds=1)
    return pd.DataFrame({number: pd.Series(
        rain[:, i], index=ends + pd.Timedelta(hours=round(lon / 15))
        ).resample("D").sum(min_count=20)
        for i, (number, (_, lon)) in enumerate(places.items())})


def aorc_at(work, places, first, last):
    """The daily rain of AORC in the cells of some places."""
    begins, ends = (np.datetime64(day, "h") for day in (
        first, last + pd.Timedelta(days=2)))
    reader = t15.Reader(work / "gdal")
    with ThreadPoolExecutor(6) as pool:     # places far apart in no one piece
        parts = list(pool.map(lambda place: reader.read(
            ["APCP_surface"], begins, ends, [20 + round(
                (place[0] - 20) * 120) / 120], [-130 + round(
                    (place[1] + 130) * 120) / 120])[1]["APCP_surface"],
            places.values()))
    return daily(np.concatenate(parts, axis=1), begins, places)


# ------------------------------ beside AORC ----------------------------
def beside(work, given, _):
    for name in t26.BASINS:
        made = {}
        for form in ("aorc", "nldas2"):
            case = read_case(built(work, given, name, form) / "out"
                             / "standard_case")
            at = t15.cells_of(case)[0]
            part, ground = shares(case)
            hours = {key: np.asarray(case.forcing.values[key], "float64")[
                :, *at] @ part for key in t15.LIMITS}
            # brought to the ground as DHSVM and EF5 do it
            hours["air_temperature"] += LAPSE * (
                case.forcing.elevation[at] - ground) @ part
            made[form] = pd.DataFrame(hours, index=pd.date_range(
                case.forcing.start.replace(tzinfo=None), periods=len(
                    hours["precipitation"]), freq="h"))
            made[form].attrs["cells"] = len(part)
        for key in t15.LIMITS:
            rain = key == "precipitation"       # a sum, the others are means
            a, b = (getattr(made[form][key].resample("D"), (
                "sum" if rain else "mean"))() for form in ("aorc", "nldas2"))
            yield {
                "basin": name, "variable": key,
                **{f"cells_{form}": made[form].attrs["cells"]
                   for form in made},
                **{form: round(float(table[key].sum() if rain
                                     else table[key].mean()), 2)
                   for form, table in made.items()},
                "rms_of_the_days": round(float(np.sqrt(
                    ((b - a)**2).mean())), 2),
                "r_of_the_days": round(float(np.corrcoef(a, b)[0, 1]), 3),
                **{f"highest_hour_{form}": round(float(table[key].max()), 2)
                   for form, table in made.items()},
                "ok": None}


def years(work, given, _):
    if "chiwawa" not in t26.BASINS:
        return
    case = read_case(built(work, given, "chiwawa") / "out" / "standard_case")
    _, lats, lons = t15.cells_of(case)
    first, last = (np.datetime64(f"{year}-10-01T08", "h")   # 0 h of UTC-8
                   for year in (1991, 2013))
    rain = series(work, ["Rainf"], lats, lons, first, last)["Rainf"][1:]
    there = HERE.parents[1] / "docs/audit/chiwawa_gauge_2026_12_30"
    gauge = pd.read_csv(there / "years.csv").query("run == 'A'").set_index(
        "water_year").gauge_mm
    own, aorc = (table.groupby(table.index.year + (table.index.month > 9)
                               ).sum() for table in (
        pd.Series(rain @ shares(case)[0], pd.date_range(
            "1991-10-01", periods=len(rain), freq="h")),
        pd.read_csv(there / "days_A.csv", index_col="day",
                    parse_dates=True).precipitation_mm))
    for year, flow in gauge.items():
        yield {"basin": "chiwawa", "water_year": year,
               "nldas2_mm": round(float(own[year]), 1),
               "aorc_mm": round(float(aorc[year]), 1), "gauge_mm": flow,
               "ok": None}


# ------------------------------ the models -----------------------------
def runs(work, given, programs):
    jobs = [(name, form) for name in t26.BASINS for form in ("aorc",
                                                             "nldas2")]
    for job in jobs:
        built(work, given, *job)

    def dhsvm(job):
        folder, begins = work / "cases" / "_".join(job), time.monotonic()
        run = folder / "out" / "dhsvm"
        balance = run / "output" / "Mass.Final.Balance"
        # DHSVM opens this file when it starts, and fills it when it ends
        if not balance.exists() or not balance.stat().st_size:
            with open(run / "dhsvm.log", "w") as log:
                subprocess.run([programs.dhsvm, "INPUT"], cwd=run, stdout=log,
                               stderr=subprocess.STDOUT, check=True)
            (folder / "minutes.txt").write_text(
                f"{(time.monotonic() - begins) / 60:.1f}")

    def ef5(job):
        folder = work / "cases" / "_".join(job) / "out" / "ef5"
        if not (folder / "output" / "results.json").exists():
            run_ef5(programs.ef5, folder / "control.txt")
    # EF5 takes every core, and two of them would wait for each other
    os.environ["OMP_NUM_THREADS"] = "1"
    jobs.reverse()                          # the longest first
    with ThreadPoolExecutor(4) as pool:
        for done in [pool.submit(model, job) for model in (dhsvm, ef5)
                     for job in jobs]:
            done.result()
    for name in t26.BASINS:
        outlet = {}
        for form in ("aorc", "nldas2"):
            folder = work / "cases" / f"{name}_{form}"
            # one after the other: NetCDF takes one thread at a time
            outlet[form] = t26.one_run(folder, programs.dhsvm)
            said, _, case = outlet[form]
            hours = t20.table(folder / "out/ef5")
            last = case.network.outlets.sort_values("drainage_area").iloc[-1]
            # m3/s of an hour over the basin, in mm
            water = hours.flow.sum() * 3.6 / (last.drainage_area / 1e6)
            done = subprocess.run(
                [sys.executable, "-m", "forktail", "report",
                 folder / "case.yaml"], text=True, capture_output=True)
            checks = re.findall(r"\d+ checks? [a-z ]+", done.stdout)
            row = {"basin": name, "form": form, "dhsvm_minutes": float(
                (folder / "minutes.txt").read_text())}
            for key in ("precipitation_mm", "into_channels_mm",
                        "mass_error_mm", "wader_errors"):
                row[key] = said[key]
            row["ef5_rain_mm"] = round(float(hours.precipitation.sum()), 1)
            row["ef5_flow_mm"] = round(float(water), 1)
            if form == "nldas2":
                flows = t26.beside(outlet["aorc"], outlet["nldas2"])
                for key in "year_pct", "nov_mar_pct", "nse_of_days":
                    row[key] = flows[key]
            known = set(outlet["aorc"][0]["wader_errors"].split())
            yield {**row, "report": " ".join(checks) or done.stderr[-200:],
                   "ok": said["ok"] and not done.returncode
                   and set(said["wader_errors"].split()) <= known}


# ------------------------------ before it ------------------------------
def before(work, given, programs):
    """The three forms that there were, for three weeks of Camp Branch."""
    root = programs.before
    if root is None:
        raise SystemExit("--before FOLDER is missing")
    for form in ("aorc", "stations", "grid"):
        folder = work / "before" / form
        subprocess.run(["rm", "-rf", folder], check=True)
        folder.mkdir(parents=True)
        data = configuration(work, given, "camp_branch", form, folder)
        data["period"] = {"start": "2016-12-20T05:00", "timestep_minutes": 60,
                          "end": "2017-01-10T05:00"}
        data["vegetation"]["year"] = 2016
        if form != "aorc":
            data["forcing"] = other_form(work, given, form)
        path = folder / "case.yaml"
        path.write_text(yaml.safe_dump(data, sort_keys=False))
        out = folder / "out"
        for which, checkout in (("then", root), ("now", None)):
            status, said = build(path, root=checkout)
            if status:
                raise SystemExit(f"{path}, {which}:\n{said}")
            out.rename(folder / which)
            (folder / f"{which}.txt").write_text(said)
        differ, count = t20.files_that_differ(clean(folder / "then"),
                                              clean(folder / "now"))
        commits = {which: json.loads((
            folder / which / "standard_case" / "manifest.json").read_text()
            )["software"] for which in ("then", "now")}
        words = [(folder / f"{which}.txt").read_text()
                 for which in ("then", "now")]
        yield {"form": form, "files": count,
               **{which: made["forktail_commit"]["id"][:7]
                  for which, made in commits.items()},
               "differ": " ".join(differ) or "none",
               "same_words": words[0] == words[1], "ok": not differ}


def other_form(work, given, form):
    """The section `forcing` for the same days from files of a user: the
    weather of AORC in the basin, as a station or as a grid."""
    case = read_case(work / "before" / "aorc" / "now" / "standard_case")
    forcing, folder = case.forcing, work / "before"
    units = {name: FORCING_VALUES[name].units for name in t15.LIMITS}
    times = pd.date_range(forcing.start.replace(tzinfo=None), periods=len(
        forcing.values["precipitation"]), freq="h")
    section = {"form": form, "utc_offset_hours": 0, "stamp": "start",
               "wind_height_m": 10}
    if form == "stations":
        row, col = np.argwhere(forcing.needed)[0]
        x, y = Transformer.from_crs(forcing.crs, case.grid.crs, always_xy=True
                                    ).transform(forcing.x[col],
                                                forcing.y[row])
        table = pd.DataFrame({name: forcing.values[name][:, row, col]
                              for name in units})
        table.insert(0, "time", times.strftime("%m/%d/%Y-%H:%M"))
        path = folder / "station.txt"
        table.to_csv(path, index=False, header=False, sep=" ")
        return {**section, "stations": [{
            "name": "place", "x": float(x), "y": float(y), "path": str(path),
            "elevation_m": float(forcing.elevation[row, col])}],
            "columns": [{"time": "%m/%d/%Y-%H:%M"}] + [
                {name: unit} for name, unit in units.items()]}
    path = folder / "grid.nc"
    lat, lon = ("lat", {"units": "degrees_north"}), ("lon", {
        "units": "degrees_east"})
    xr.Dataset({
        "height": (("lat", "lon"), forcing.elevation, {"units": "m"}),
        **{name: (("time", "lat", "lon"), forcing.values[name],
                  {"units": unit}) for name, unit in units.items()}},
        coords={"time": times, "lat": (lat[0], forcing.y, lat[1]),
                "lon": (lon[0], forcing.x, lon[1])}).to_netcdf(path)
    return {**section, "path": str(path), "crs": "EPSG:4326",
            "elevation": "height", "variables": {name: name for name in units}}


def main():
    parts = {part.__name__: part for part in (
        values, heights, steps, clock, again, stations, months, late, storm,
        beside, years, runs, before)}
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("work", type=Path)
    parser.add_argument("chiwawa", type=Path)
    parser.add_argument("parts", nargs="*", metavar="PART")
    parser.add_argument("--only", choices=t26.BASINS)
    parser.add_argument("--dhsvm", default="DHSVM")
    parser.add_argument("--ef5", default="ef5")
    parser.add_argument("--before", type=Path)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    work, failed = args.work.resolve(), []
    given = t26.prepare(work, args.chiwawa)
    for name in set(t26.BASINS) - {args.only} if args.only else ():
        del t26.BASINS[name]
    for name in args.parts or parts:
        table = pd.DataFrame(parts[name](work, given, args))
        table.insert(len(table.columns) - 1, "ok", table.pop("ok"))
        print(f"\n{name}\n{table.to_string(index=False)}", flush=True)
        failed += [name] * (not table.ok.dropna().all())
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            table.to_csv(args.write / f"{name}.csv", index=False,
                         lineterminator="\n")
    print(f"FAILED: {', '.join(failed)}" if failed else "ok")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
