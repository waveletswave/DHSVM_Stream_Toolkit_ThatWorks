"""The precipitation of a grid by the months of PRISM (T30), in two built
cases, beside rain gauges and beside a measured flow.

    python scripts/acceptance/t30_prism.py cases WORK [--before CLONE]
    python scripts/acceptance/t30_prism.py runs WORK --dhsvm DHSVM
    python scripts/acceptance/t30_prism.py basins WORK [--nldas2 FILE]
    python scripts/acceptance/t30_prism.py around WORK [--nldas2 FILE]
    python scripts/acceptance/t30_prism.py gauges WORK [--again N]

WORK keeps what is fetched and built. All of it is public. PRISM sends a map
twice in 24 hours and then no more, so leave WORK/cache where it is: the whole
needs 168 maps, 10 GB, and each is fetched once. Tables go to TABLES, or to
the folder after --write. Exit status 1 if a criterion fails.

cases   Two months of Chiwawa River in Washington, in cells of 90 m, and of
        Camp Branch in North Carolina, in cells of 30 m, from a boundary alone
        (`forktail init`), each built without and with PRISM.
        - Without it every file is byte for byte the one that CLONE writes,
          a clone of Forktail from before, but for the time of the build, the
          commit, and what the build says of its downloads.
        - With it nothing but the precipitation changes, in the case and in
          the input of both models. In every cell of AORC the hours of a month
          are those from before times one number, to 1e-6 of it.
        - The mean of the basin is that of PRISM for a whole month of the
          period, to 0.01 mm. Here GDAL looks up each cell of the basin in the
          map by its longitude and latitude (rasterio, sample); the package
          counts rows and columns.
runs    The input of DHSVM of these four builds, as wader and DHSVM read it.
        Needs wader, and the program DHSVM of PNNL at e6f333d. A run that
        WORK has is not made again.
        - wader finds the same with PRISM as without.
        - DHSVM runs the two months to the end. With PRISM its mean
          precipitation of the basin is that of the case, to 0.1%. In all four
          runs it is that of the station files, to 0.01%, where each cell
          takes the station that DHSVM gives it: DHSVM rounds the places of
          the stations to whole cells, so at the edges of the cells of AORC
          the basin has another one than in the case.
basins  The two basins in the calendar years 2011 to 2024, by the month: AORC
        as it is, PRISM, and AORC brought to PRISM, with the functions of the
        package. Besides, where the months have to begin, how large the
        factors are, and how much precipitation a limit for them costs. FILE
        has the hours of NLDAS-2 around Chiwawa (NetCDF: precipitation in mm
        of the hour that ends at its time, for time, lat and lon); with it
        NLDAS-2 goes the same way.
around  The same grids beside four rain gauges in and around each basin, all of
        which PRISM uses, and beside the flow that the USGS measures at the
        outlet of Chiwawa, which no map of precipitation uses. Needs the
        months that `basins` has written.
gauges  Rain gauges of the USGS that are in no list of PRISM: what their
        months say of AORC and of AORC brought to PRISM, and of the step that
        AORC has in 2016 and about 2020. TABLES has them, gauges.csv and
        gauge_months.csv; --again makes two years of N gauges anew from the
        public data, and they have to be the same to 0.1 mm.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import ZipFile

import geopandas as gpd
import netCDF4
import numpy as np
import pandas as pd
import wader_rules
import yaml
from pyproj import Transformer
from rasterio.features import shapes
from rasterio.io import MemoryFile
from rasterio.transform import from_origin
from shapely.geometry import shape

from forktail import aorc, prism
from forktail.config import template_text
from forktail.forcing import needed_cells
from forktail.standard_case import FORCING_VALUES, read_case

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "docs" / "audit" / "prism_2027_01_01"
H = np.timedelta64(1, "h")
MASK = ("https://raw.githubusercontent.com/pnnl/DHSVM-PNNL/e6f333d/TestCase/"
        "Chiwawa/input/mask.bin")       # 425 rows of 300 cells of 90 m
CORNER = 651368.575710976, 5338622.09046602
NOAA = "https://noaa-ghcn-pds.s3.amazonaws.com/"        # GHCN-Daily
USGS = "https://api.waterdata.usgs.gov/ogcapi/v0/collections/daily/items"
# what differs from the example of `forktail init`
BASINS = {
    "chiwawa": {
        "case": {"name": "chiwawa"},
        "grid": {"crs": "EPSG:32610", "resolution": 90},
        "dem": {"as_of": "2025-08-13"},
        "routing": {"channel_area_m2": 405000, "max_stranded_share": 0.03},
        "channels": {"hydraulic_geometry": "pacific_mountain_system"},
        "soil": {"missing_in_basin": "nearest"}, "vegetation": {"year": 2012},
        "period": {"start": "2012-10-01T08:00", "end": "2012-12-01T08:00"},
        "models": {"dhsvm": {"time_zone_meridian": -120}}},
    "camp_branch": {
        "case": {"name": "camp_branch"}, "dem": {"as_of": "2026-12-18"},
        "soil": {"missing_in_basin": "nearest"}, "vegetation": {"year": 2016},
        "period": {"start": "2016-12-01T05:00", "end": "2017-02-01T05:00"}}}
MIDNIGHT = {"chiwawa": 8, "camp_branch": 5}     # local, hours UTC
YEARS = range(2011, 2025)
# AORC changed in 2016 the way in which its precipitation is made, and about
# 2020 what it makes it from
SPANS = {"2011-2015": (2011, 2015), "2016-2019": (2016, 2019),
         "2020-2024": (2020, 2024)}
EVERYTHING = {**SPANS, "all": (2011, 2024)}
LIMITS = (2, 3, 5, 10, 20)
# In and around the basins, all of them used by PRISM: the station of NOAA,
# and the hour UTC at which its days end. Those of SNOTEL (USS) go from
# midnight to midnight of Pacific Standard Time, those of the observers (USC)
# end in the morning
AROUND = {
    "chiwawa": {"Trinity": ("USS0020A46S", 8), "Lyman Lake": (
        "USS0020A23S", 8), "Pope Ridge": ("USS0020B24S", 8),
        "Holden Village": ("USC00453730", 12)},
    "camp_branch": {"Coweeta": ("USC00312102", 12), "Highlands": (
        "USC00314055", 12), "Cullowhee": ("USC00312200", 12),
        "Murphy": ("USC00316001", 12)}}
FLOW = "USGS-12456500", 440.3e6         # the gauge, and m2 that drain there
STORM = np.datetime64("2021-11-11T12"), np.datetime64("2021-11-16T12")
DAYS = 27                       # that a month of a gauge has at least
TWICE = "2014", "2021"          # the years that --again makes anew


def changed(data, changes):
    return data | {key: changed(data[key], value) if isinstance(value, dict)
                   else value for key, value in changes.items()}


def example():
    """The example of `forktail init`, with the lines for EF5 that it has as
    comments."""
    lines = template_text().splitlines()
    first = lines.index("  # ef5:")
    last = lines.index("", first)
    return yaml.safe_load("\n".join(
        [*lines[:first], *("  " + line[4:] for line in lines[first:last]),
         *lines[last:]]))


def fetched(address, **words):
    if words:
        address += "?" + urllib.parse.urlencode(words)
    with urllib.request.urlopen(address, timeout=120) as answer:
        return answer.read()


def once(path, address, **words):
    """The content of an address, kept in ``path``."""
    if not path.exists():
        path.write_bytes(fetched(address, **words))
    return path.read_bytes()


def daily_of_usgs(answer):
    """The values of the days in an answer of the USGS, of the one series
    that has the most of them."""
    table = pd.DataFrame(item["properties"] for item in json.loads(answer)[
        "features"])
    table = table[table.time_series_id == table.time_series_id.mode()[0]]
    unit, = table.unit_of_measure.unique()
    return pd.Series(table.value.to_numpy(float), pd.to_datetime(
        table.time)).sort_index() * {"in": 25.4, "mm": 1, "ft^3/s": 0.3048 ** 3
                                     }[unit]


class Check:
    """Collects what was asked and whether it holds."""

    def __init__(self):
        self.failed = 0

    def __call__(self, text, holds):
        self.failed += not holds
        print(f"{'ok    ' if holds else 'FAILED'} {text}", flush=True)


def write(table, folder, name, digits=3):
    folder.mkdir(parents=True, exist_ok=True)
    table.to_csv(folder / f"{name}.csv", index=False,
                 float_format=f"%.{digits}f", lineterminator="\n")
    print(f"wrote {folder / name}.csv, {len(table)} rows", flush=True)


# ------------------------------ the cases ------------------------------
def outline(name, work):
    """The boundary of a basin, as a file."""
    if name == "camp_branch":
        return ROOT / "tests" / "fixtures" / "camp_branch" / "basin.geojson"
    path = work / "chiwawa.gpkg"
    if not path.exists():
        mask = np.frombuffer(fetched(MASK), "u1").reshape(425, 300) > 0
        gpd.GeoSeries([shape(part) for part, _ in shapes(
            mask.astype("u1"), mask, transform=from_origin(*CORNER, 90, 90))],
            crs="EPSG:32610").to_file(path)
    return path


def build(name, work, how, code=ROOT, **forcing):
    """Build a case with the code of a clone; the folder of what it wrote."""
    folder = work / name / how
    if folder.exists():
        return folder
    data = changed(example(), BASINS[name])
    data["case"] |= {"output_dir": str(folder),
                     "cache_dir": str(work / "cache")}
    data["basin"]["polygon"] = str(outline(name, work))
    data["forcing"] |= forcing
    path = work / name / f"{how}.yaml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(data, sort_keys=False))
    done = subprocess.run(
        [sys.executable, "-c", "import sys; from forktail.cli import main; "
         "sys.exit(main(sys.argv[1:]))", "build", str(path)],
        env={**os.environ, "PYTHONPATH": str(code / "src")},
        capture_output=True, text=True)
    if done.returncode:
        sys.exit(f"{path} is not built:\n{done.stderr}")
    return folder


def both(name, work):
    """A case without and with PRISM, by the name of its build."""
    return {"as_it_is": build(name, work, "as_it_is"),
            "by_prism": build(name, work, "by_prism",
                              monthly_precipitation=prism.NAME)}


def told_apart(first, second):
    """The files of two cases that differ, and how many there are. Left out is
    what differs from one build to the next: its time, the commit of the code,
    the folder, and what it says of its downloads."""
    names = [sorted(str(p.relative_to(folder)) for p in folder.rglob("*")
                    if p.is_file()) for folder in (first, second)]
    if names[0] != names[1]:
        return sorted(set(names[0]) ^ set(names[1])), len(names[0])

    def plain(folder, name):
        content = (folder / name).read_bytes().replace(
            str(folder).encode(), b"HERE")
        if name.endswith("network.gpkg"):
            return re.sub(rb"20\d\d-\d\d-\d\dT[\d:.]{12}Z", b"", content)
        if name == "build.txt":
            return [line for line in content.splitlines()
                    if b" fetch" not in line]
        if name.endswith("manifest.json"):
            content = json.loads(content)
            del content["created"], content["files"]["network.gpkg"]
            del content["software"]["forktail_commit"]
        return content
    return [name for name in names[0] if plain(first, name) != plain(
        second, name)], len(names[0])


def but_the_last(path):
    """The lines of a table without their last column."""
    return [line.rsplit(None, 1)[0] for line in path.read_text().splitlines()]


def by_gdal(path, x, y, crs):
    """What the map in a file of PRISM has at these places."""
    with ZipFile(path) as archive:
        name, = (v for v in archive.namelist() if v.endswith(".tif"))
        content = archive.read(name)
    with MemoryFile(content) as memory, memory.open() as src:
        places = Transformer.from_crs(crs, src.crs, always_xy=True).transform(
            x, y)
        values = np.array([v[0] for v in src.sample(zip(*places))], float)
        assert (values != src.nodata).all()
    return values


def maps(work):
    """{month: the file of its map} of what the cache has."""
    return {json.loads((path.parent / "record.json").read_text())["request"][
        "month"]: path for path in (work / "cache").glob("prism-*/*.zip")}


def cells_of(case):
    return case.grid.centres(*np.nonzero(
        case.fields["basin_mask"].values == 1))


def cases(options, check):
    files, months = [], []
    for name in BASINS:
        off, on = both(name, options.work).values()
        if options.before:
            other, count = told_apart(build(
                name, options.work, "before", options.before), off)
            check(f"{name}: without PRISM {count} files are as before"
                  + "".join(f"; not {v}" for v in other), not other)
            files.append([name, "before, as it is", count, len(other)])
        other, count = told_apart(off, on)
        files.append([name, "as it is, by PRISM", count, len(other)])
        rest = [v for v in other if not v.startswith(
            ("dhsvm/forcing/", "ef5/precip/")) and v not in (
                "build.txt", "build.yaml", "build.sha256",
                "standard_case/forcing.nc", "standard_case/manifest.json")]
        check(f"{name}: with PRISM {len(other)} of {count} files change: the "
              "station files of DHSVM, the precipitation of EF5, and what the "
              "case says of them" + "".join(f"; not {v}" for v in rest),
              not rest)
        check(f"{name}: in those of DHSVM only the last column does, the "
              "precipitation", all(
                  but_the_last(off / v) == but_the_last(on / v)
                  for v in other if v.startswith("dhsvm/")))
        was, now = (read_case(folder / "standard_case")
                    for folder in (off, on))
        changed_ = [v for v in was.forcing.values if was.forcing.values[
            v].tobytes() != now.forcing.values[v].tobytes()]
        check(f"{name}: of {len(FORCING_VALUES)} variables only the "
              f"precipitation changes: {changed_}",
              changed_ == ["precipitation"])
        months += months_of_a_case(name, was, now, maps(options.work), check)
    if options.before:
        write(pd.DataFrame(files, columns=[
            "basin", "builds", "files", "files_that_differ"]), options.write,
            "files")
    write(pd.DataFrame(months, columns=[
        "basin", "month", "hours_of_the_period", "as_it_is_mm", "by_prism_mm",
        "prism_by_gdal_mm", "month_of_aorc_mm", "month_of_prism_mm",
        "month_of_the_case_mm", "smallest_factor", "largest_factor"]),
        options.write, "cases")


def months_of_a_case(name, was, now, found, check):
    """The months of a case without and with PRISM, looked at one by one."""
    x, y = cells_of(was)
    before, after = (case.forcing.points(case.grid.crs).values[
        "precipitation"].astype(float) for case in (was, now))
    points = was.forcing.points(was.grid.crs)
    index, _ = needed_cells(
        np.stack([x, y], 1), np.stack([points.x, points.y], 1),
        np.ones(len(points.x), bool))
    month = prism.month_of(np.datetime64(was.forcing.start.replace(
        tzinfo=None), "h") + np.arange(len(before)) * H)
    record = now.forcing.record["monthly_precipitation"]["months"]
    rows = []
    for one in np.unique(month):
        here, said = month == one, record[str(one)]
        wet = before[here] > 0.05
        times = pd.Series(after[here][wet] / before[here][wet]).groupby(
            np.nonzero(wet)[1])
        low, high = times.min(), times.max()
        apart = (high / low - 1).max() if len(low) else 0
        check(f"{name}: {one}: one factor for all hours of a cell, to "
              f"{apart:.1e} of it, in {len(low)} of {before.shape[1]} cells "
              "with rain", apart < 1e-6)
        wanted = by_gdal(found[str(one)], x, y, was.grid.crs).mean()
        check(f"{name}: {one}: the mean of PRISM over the basin is "
              f"{said['prism_mm']:.3f} mm in the case and {wanted:.3f} by "
              "GDAL", abs(wanted - said["prism_mm"]) < 0.01)
        sums = [v[here].sum(axis=0)[index].mean() for v in (before, after)]
        if here.sum() * H == prism.begins(
                one + np.timedelta64(1, "M")) - prism.begins(one):
            check(f"{name}: {one}, a whole month of the period: {sums[0]:.3f} "
                  f"mm became {sums[1]:.3f}, and PRISM has {wanted:.3f}",
                  abs(sums[1] - wanted) < 0.01)
        rows.append([name, str(one), here.sum(), *sums, wanted,
                     said["source_mm"], said["prism_mm"], said["case_mm"],
                     low.min(), high.max()])
    return rows


def as_dhsvm_spreads(folder, case):
    """The mean precipitation of the basin in mm that DHSVM has to make of its
    station files. A cell takes the first of the nearest stations, whose
    places are rounded to whole cells (InitMetSources.c:182-183,
    CalcWeights.c:155-181), and the precipitation grows with the height above
    the station (LapseT.c:73)."""
    text = (folder / "INPUT").read_text()

    def every(key):
        return re.findall(rf"^{key} = (\S+)", text, re.M)
    north, west, size, lapse = (float(every(key)[0]) for key in (
        "Extreme North", "Extreme West", "Grid Spacing",
        "Precipitation Lapse Rate"))
    y, x, high = (np.array(every(rf"{key} \d+"), float) for key in (
        "North Coordinate", "East Coordinate", "Elevation"))
    row, col = (np.floor(v / size) for v in (north - y, x - west))
    rain = np.array([np.loadtxt(folder / path, usecols=6).sum()
                     for path in every(r"Station File \d+")])
    basin, total = case.fields["basin_mask"].values == 1, 0
    ground = case.fields["elevation"].values
    for r in np.flatnonzero(basin.any(axis=1)):
        c = np.flatnonzero(basin[r])
        near = np.hypot(r - row, c[:, None] - col).argmin(axis=1)
        total += (rain[near] * (1 + lapse * (ground[r, c] - high[near]))).sum()
    return 1000 * total / basin.sum()


def runs(options, check):
    """What wader says of the input of DHSVM, and what DHSVM reads in it."""
    made = {(name, how): folder for name in BASINS
            for how, folder in both(name, options.work).items()}
    said = {key: wader_rules.rows(key[0], wader_rules.results(
        folder / "dhsvm"), present_forcing=False)
            for key, folder in made.items()}
    for name in BASINS:
        # a summary names the range of the precipitation, which changes
        found = [[{**row, "summary": None} for row in said[name, how]]
                 for how in ("as_it_is", "by_prism")]
        check(f"{name}: wader finds the same with PRISM as without, in "
              f"{len(found[0])} rules", found[0] == found[1])

    def ran(key):
        name, how = key
        done = options.work / name / f"{how}_run"
        if not done.exists():
            folder = options.work / name / f"{how}_runs"
            shutil.rmtree(folder, ignore_errors=True)
            shutil.copytree(made[key] / "dhsvm", folder)
            with open(folder / "log", "w") as log:
                subprocess.run([options.dhsvm, "INPUT"], cwd=folder,
                               check=True, stdout=log,
                               stderr=subprocess.STDOUT)
            folder.rename(done)
        return (done / "output" / "Aggregated.Values").read_text().splitlines()
    with ThreadPoolExecutor(4) as pool:
        outputs = dict(zip(made, pool.map(ran, made)))
    rows = []
    for (name, how), lines in outputs.items():
        case = read_case(made[name, how] / "standard_case")
        points = case.forcing.points(case.grid.crs)
        index, _ = needed_cells(
            np.stack(cells_of(case), 1), np.stack([points.x, points.y], 1),
            np.ones(len(points.x), bool))
        rain = points.values["precipitation"].astype(float)
        column = lines[0].split().index("Precip(m)")
        # the last step stands there twice
        read = [float(line.split()[column]) for line in lines[1:-1]]
        mean, there = rain.sum(axis=0)[index].mean(), 1000 * sum(read)
        files = as_dhsvm_spreads(made[name, how] / "dhsvm", case)
        check(f"{name}, {how}: DHSVM runs {len(read)} of {len(rain)} hours, "
              f"with {there:.3f} mm, and its station files have {files:.3f}",
              len(read) == len(rain) and abs(there / files - 1) < 1e-4)
        off = there / mean - 1
        check(f"{name}, {how}: the case has {mean:.3f} mm, and DHSVM "
              f"{100 * off:+.3f}%", abs(off) < 1e-3 or how == "as_it_is")
        rows.append([name, how, len(read), mean, files, there, *(sum(
            row[kind] for row in said[name, how]) for kind in (
                "errors", "warnings"))])
    write(pd.DataFrame(rows, columns=[
        "basin", "build", "hours", "case_mm", "station_files_mm", "dhsvm_mm",
        "wader_errors", "wader_warnings"]), options.write, "runs")


# ------------------------------ the basins -----------------------------
def serving(basin, lon, lat):
    """The cells of a grid from which those of a basin take their weather:
    their rows and columns, and for each cell of the basin which it is."""
    x, y, crs = basin
    cols, rows = (v.ravel() for v in np.meshgrid(np.arange(len(lon)),
                                                 np.arange(len(lat))))
    places = np.stack(Transformer.from_crs(
        prism.DEGREES, crs, always_xy=True).transform(lon[cols], lat[rows]), 1)
    index, _ = needed_cells(np.stack([x, y], 1), places,
                            np.ones(len(places), bool))
    used, index = np.unique(index, return_inverse=True)
    return rows[used], cols[used], index


def aorc_around(x, y, crs):
    """The rows and the columns of AORC up to 0.5 degrees from these places."""
    known = aorc.cells()
    places = Transformer.from_crs(crs, prism.DEGREES, always_xy=True
                                  ).transform(x, y)
    return [np.flatnonzero((axis > v.min() - 0.5) & (axis < v.max() + 0.5))
            for axis, v in ((known.y, places[1]), (known.x, places[0]))]


def hours_of_aorc(rows, cols, first, last, folder):
    window = tuple(slice(int(v.min()), int(v.max()) + 1)
                   for v in (rows, cols))
    return aorc.rain(first, last, window, rows, cols, folder, print)[0]


def hours_of_nldas2(rows, cols, first, last, nc):
    at = nc["time"]
    since = np.datetime64(at.units.removeprefix("hours since ").replace(
        " ", "T"), "h")
    ends = since + at[:].astype(int) * H
    low, high = np.searchsorted(ends, [first, last])
    assert ends[low] == first and ends[high] == last
    assert (high - low) * H == last - first
    return np.ma.filled(nc["precipitation"][low:high + 1].astype(float),
                        np.nan)[:, rows, cols]


def months_of(rain, ends, start):
    """The months of a clock that begins ``start`` hours after midnight UTC,
    and the sums in them."""
    month = (ends - H - start * H).astype("datetime64[M]")
    names, where = np.unique(month, return_inverse=True)
    out = np.zeros((len(names), rain.shape[1]))
    np.add.at(out, where, rain)
    return names, out


def basins(options, check):
    sums, where, factors, largest = [], [], [], []
    nldas2 = options.nldas2 and netCDF4.Dataset(options.nldas2)
    for name in BASINS:
        case = read_case(build(name, options.work, "as_it_is")
                         / "standard_case")
        basin = *cells_of(case), case.grid.crs
        known, (rows, cols) = aorc.cells(), aorc_around(*basin)
        own = serving(basin, known.x[cols], known.y[rows])
        grids = {"aorc": (rows[own[0]], cols[own[1]], own[2], hours_of_aorc,
                          options.work / "cache")}
        if nldas2 and name == "chiwawa":
            grids["nldas2"] = *serving(
                basin, nldas2["lon"][:].data, nldas2["lat"][:].data
                ), hours_of_nldas2, nldas2
        apart, parts = {}, {key: [] for key in grids}
        for year in YEARS:
            hours = one_year(name, year, basin, grids, apart, parts, largest,
                             options, check)
            if name == "chiwawa" and year == STORM[0].astype(object).year:
                write(hours[(hours.end > STORM[0]) & (hours.end <= STORM[1])],
                      options.write, "storm")
        sums += [{"basin": name, "month": month, **item}
                 for month, item in apart.items()]
        for key, found in parts.items():
            rain, wanted = map(np.concatenate, zip(*found))
            ends = np.datetime64(f"{YEARS[0] - 1}-12-31T13", "h") + np.arange(
                len(rain)) * H
            weight = np.bincount(grids[key][2]) / len(basin[0])
            where += begins_when(name, key, rain, ends, wanted, weight)
            factors.append(how_large(name, key, months_of(
                rain, ends, -12)[1], wanted, weight))
    sums = pd.DataFrame(sums)
    write(sums, options.write, "basin_months")
    write(pd.DataFrame(where), options.write, "month_begins", 4)
    write(pd.DataFrame(factors), options.write, "factors", 4)
    write(pd.DataFrame(largest, columns=[
        "basin", "source", "year", "cell_mm_h", "cell_by_prism_mm_h",
        "basin_mm_h", "basin_by_prism_mm_h"]), options.write, "largest_hours")
    for name, table in sums.groupby("basin"):
        years = table.dropna(axis=1).drop(columns=["basin", "month"]).groupby(
            table.month.str[:4].astype(int)).sum()
        print(name, "mm a year")
        print(pd.DataFrame({span: years.loc[first:last].mean() for span, (
            first, last) in EVERYTHING.items()}).T.round(0).to_string())


def one_year(name, year, basin, grids, apart, parts, largest, options, check):
    """Bring a year of each grid to PRISM, as the package does, and keep what
    was before and after; the hours of the mean of the basin."""
    start, end = (np.datetime64(f"{v}-12-31T12", "h")
                  for v in (year - 1, year))
    total = prism.Totals(start, end, *basin, False, options.work / "cache",
                         print)
    hours = {"end": start + H + np.arange(int((end - start) / H)) * H}
    for key, (rows, cols, index, read, source) in grids.items():
        rain = read(rows, cols, start + H, end, source)
        gone = np.isnan(rain).any(axis=1).sum()
        # AORC has no record on June 18, 2024
        check(f"{name}: {key} lacks {gone} hours of {year}", gone <= (
            25 if (key, year) == ("aorc", 2024) else 0))
        rain = np.nan_to_num(rain)
        was, share = rain.copy(), np.bincount(index) / len(index)
        record, _ = total.bring(rain, 3600, None, index, 400.0, key)
        hours |= {key: was @ share, f"{key}_by_prism": rain @ share}
        for month, item in record["months"].items():
            apart.setdefault(month, {"prism": item["prism_mm"]})
            apart[month] |= {key: item["source_mm"],
                             f"{key}_by_prism": item["case_mm"]}
        largest.append([name, key, year, was.max(), rain.max(),
                        hours[key].max(), hours[f"{key}_by_prism"].max()])
        # PRISM in each cell of the source
        weight = np.zeros((total.mm.shape[1], len(rows)))
        np.add.at(weight, (total.of, index), 1)
        parts[key].append((was, total.mm @ weight / weight.sum(axis=0)))
    return pd.DataFrame(hours)


def begins_when(name, key, rain, ends, wanted, weight):
    """How well the months of a source go with those of PRISM if they begin at
    another hour: the spread of ln(PRISM / source) from month to month, less
    the mean of each cell."""
    rows = []
    for start, what in ((-36, "12 UTC, two days before"),
                        (-12, "12 UTC on the day before"), (0, "0 UTC"),
                        (MIDNIGHT[name], "local midnight"), (12, "12 UTC")):
        names, sums = months_of(rain, ends, start)
        inside = (names >= np.datetime64(f"{YEARS[0]}-02")) & (
            names < np.datetime64(f"{YEARS[-1]}-12"))
        part = wanted[1:-1]
        with np.errstate(divide="ignore", invalid="ignore"):
            apart = np.log(part / sums[inside])
        apart[(part < 10) | (sums[inside] < 1)] = np.nan
        apart -= np.nanmean(apart, axis=0)
        rows.append({"basin": name, "source": key, "month_begins": what,
                     "spread": np.sqrt(np.nanmean(apart ** 2, axis=0)
                                       @ weight)})
    return rows


def how_large(name, key, sums, wanted, weight):
    """The factors, and what a limit for them costs, in % of PRISM."""
    with np.errstate(divide="ignore", invalid="ignore"):
        times = np.where(sums > 0, wanted / sums, np.nan)
    flat = np.broadcast_to(weight, times.shape)
    order = np.argsort(times, axis=None)
    steps = np.cumsum(flat.ravel()[order]) / flat[np.isfinite(times)].sum()
    row = {"basin": name, "source": key}
    for part in (0.01, 0.1, 0.5, 0.9, 0.99):
        row[f"factor_{part:g}"] = times.ravel()[order][
            np.searchsorted(steps, part)]
    whole = (wanted @ weight).sum()
    row["dry_months_percent"] = 100 * ((sums == 0) @ weight).mean()
    row["dry_costs_percent"] = 100 * (np.where(sums == 0, wanted, 0) @ weight
                                      ).sum() / whole
    for most in LIMITS:
        lost = np.where(sums > 0, np.maximum(wanted - most * sums, 0), 0)
        row[f"limit_{most}_costs_percent"] = 100 * (lost @ weight).sum() \
            / whole
    return row


# ------------------------ beside what is measured ----------------------
def days_of_noaa(station, work):
    """The daily precipitation of a station in mm, without what NOAA marks."""
    path = work / f"{station}.csv"
    once(path, f"{NOAA}csv/by_station/{station}.csv")
    table = pd.read_csv(path, low_memory=False)
    table = table[(table.ELEMENT == "PRCP") & table.Q_FLAG.isna()]
    return pd.Series(table.DATA_VALUE.to_numpy() / 10, pd.to_datetime(
        table.DATE.astype(str)))


def places_of(stations, work):
    """The latitudes and the longitudes of stations, from NOAA's list."""
    lines = once(work / "ghcnd-stations.txt", f"{NOAA}ghcnd-stations.txt"
                 ).decode().splitlines()
    places = {line[:11]: (float(line[12:20]), float(line[21:30]))
              for line in lines if line[:11] in stations}
    return np.array([places[station] for station in stations]).T


def next_to(axis, values):
    """The numbers of the cells on an axis that are the nearest to these."""
    return np.abs(np.asarray(axis)[:, None] - values).argmin(axis=0)


def by_day(hours, ends, clock):
    """The sums of the days that end at the hour ``clock`` UTC, each with the
    name that it has for somebody who lives by that clock."""
    day = (ends - H - (clock - 24 * (clock > 9)) * H).astype("datetime64[D]")
    sums = pd.Series(hours).groupby(day).sum(min_count=23)
    sums.index = pd.to_datetime(sums.index)
    return sums


def prism_at(work, months, lon, lat):
    """PRISM at some places in these months: a row for each month."""
    found = maps(work)
    with ThreadPoolExecutor(4) as pool:
        values = pool.map(lambda month: by_gdal(
            found[month], lon, lat, prism.DEGREES), months)
    return pd.DataFrame(np.array(list(values)), index=months)


def beside(name, options, nldas2):
    """The months of the gauges in and around a basin."""
    stations, clocks = zip(*AROUND[name].values())
    lat, lon = places_of(stations, options.work)
    first, last = (np.datetime64(v, "h") for v in (
        f"{YEARS[0]}-01-01T01", f"{YEARS[-1] + 1}-01-01T12"))
    ends = first + np.arange(int((last - first) / H) + 1) * H
    known = aorc.cells()
    rain = {"aorc": hours_of_aorc(
        next_to(known.y, lat), next_to(known.x, lon), first, last,
        options.work / "cache")}
    if nldas2 and name == "chiwawa":
        rain["nldas2"] = hours_of_nldas2(
            next_to(nldas2["lat"][:], lat), next_to(nldas2["lon"][:], lon),
            first, last, nldas2)
    months = [str(v) for v in np.arange(f"{YEARS[0]}-01",
                                        f"{YEARS[-1] + 1}-01",
                                        dtype="datetime64[M]")]
    totals, out = prism_at(options.work, months, lon, lat), []
    for number, gauge in enumerate(AROUND[name]):
        days = pd.concat({"gauge": days_of_noaa(
            stations[number], options.work), **{key: by_day(
                hours[:, number], ends, clocks[number])
                for key, hours in rain.items()}}, axis=1, sort=True).dropna()
        days = days[str(YEARS[0]):str(YEARS[-1])]
        groups = days.groupby(days.index.strftime("%Y-%m"))
        sums = groups.sum()[groups.size() >= DAYS]
        sums["prism"] = totals[number]
        out.append(sums.reset_index(names="month").assign(
            basin=name, place=gauge))
    table = pd.concat(out)
    first = ["basin", "place", "month"]
    return table[first + [v for v in table if v not in first]]


def balance(options, sums):
    """The precipitation of Chiwawa beside the flow at its gauge, mm in a
    water year."""
    flow = daily_of_usgs(once(
        options.work / "flow.json", USGS, f="json", limit=50000,
        skipGeometry="true", monitoring_location_id=FLOW[0],
        parameter_code="00060", statistic_id="00003",
        time=f"{YEARS[0]}-10-01/{YEARS[-1]}-09-30"))
    years = flow.index.year + (flow.index.month > 9)
    assert (flow.groupby(years).size() >= 365).all()
    sums = sums[sums.basin == "chiwawa"].dropna(axis=1)
    month = pd.PeriodIndex(sums.month, freq="M")
    water = sums.drop(columns=["basin", "month"]).groupby(
        np.asarray(month.year + (month.month > 9))).sum().loc[
            YEARS[1]:YEARS[-1]]
    water.insert(0, "flow", flow.groupby(years).sum() * 86400 / FLOW[1] * 1000)
    return water.reset_index(names="water_year")


def around(options, check):
    nldas2 = options.nldas2 and netCDF4.Dataset(options.nldas2)
    table = pd.concat([beside(name, options, nldas2) for name in BASINS])
    write(table, options.write, "around")
    rows = {}
    for (_, place), part in table.groupby(["basin", "place"], sort=False):
        year = part.month.str[:4].astype(int)
        for span, (first, last) in EVERYTHING.items():
            some = part[year.between(first, last)].drop(
                columns=["basin", "place", "month"])
            total = some.sum(min_count=1)
            rows[place, span] = {
                "months": len(some), "gauge mm/year": 12 * total.gauge / len(
                    some), **(total / total.gauge).drop("gauge")}
    print("product / gauge")
    print(pd.DataFrame(rows).T.round(2).to_string())
    water = balance(options, pd.read_csv(options.write / "basin_months.csv"))
    write(water, options.write, "water_years", 1)
    water = water.set_index("water_year")
    print(f"water years {water.index[0]} to {water.index[-1]}")
    print(pd.DataFrame({
        "mm a year": water.mean(), "left after the flow":
        water.mean() - water.flow.mean(), "correlation with the flow":
        water.corr().flow}).round(2).to_string())


# ------------------------ the gauges of the USGS -----------------------
def gauges(options, check):
    """What gauges say that PRISM does not use."""
    places = pd.read_csv(TABLES / "gauges.csv").set_index("gauge_id")
    table = pd.read_csv(TABLES / "gauge_months.csv")
    if options.again:
        anew(options, places, table, check)
    print(f"{len(table)} months of {table.gauge_id.nunique()} gauges")
    table["region"] = table.gauge_id.map(places.region)
    table["span"] = ""
    for span, (first, last) in SPANS.items():
        table.loc[table.month.str[:4].astype(int).between(first, last),
                  "span"] = span
    rows = []
    for everywhere in (table.assign(region="all"), table):
        for always in (everywhere, everywhere.assign(span="all")):
            rows += [{"region": region, "span": span, **errors(part)}
                     for (region, span), part in always.groupby(
                         ["region", "span"])]
    rows = pd.DataFrame(rows)
    write(rows, options.write, "errors")
    print(rows.round(3).to_string())
    steps = pd.DataFrame([
        {"region": region, "between": f"{one} and {other}",
         **step(part, one, other)}
        for one, other in zip(list(SPANS), list(SPANS)[1:])
        for everywhere in (table.assign(region="all"), table)
        for region, part in everywhere.groupby("region")])
    write(steps, options.write, "steps")
    print(steps.round(3).to_string())


def errors(table):
    """The medians over the gauges with at least eight months: of the ratio
    of the sums, and of the mean distance of a month from the gauge."""
    size = table.groupby("gauge_id").size()
    table = table[table.gauge_id.isin(size[size >= 8].index)]
    total = table.groupby("gauge_id")[
        ["gauge_mm", "aorc_mm", "by_prism_mm"]].sum()
    out, far = {"gauges": len(total), "months": len(table)}, {}
    for key in ("aorc", "by_prism"):
        out[f"ratio_{key}"] = (total[f"{key}_mm"] / total.gauge_mm).median()
        far[key] = (table[f"{key}_mm"] - table.gauge_mm).abs().groupby(
            table.gauge_id).sum() / total.gauge_mm
        out[f"error_{key}"] = far[key].median()
    return {**out, "closer_at": (far["by_prism"] < far["aorc"]).mean()}


def step(table, one, other):
    """How much the ratio of the sums to those of the gauge changes from one
    span to the next, at the gauges with ten months in both."""
    parts = [table[table.span == span].groupby("gauge_id") for span in (
        one, other)]
    many = pd.concat([part.size() for part in parts], axis=1).min(
        axis=1, skipna=False)
    sums = [part[["gauge_mm", "aorc_mm", "by_prism_mm"]].sum().loc[
        many.index[many >= 10]] for part in parts]
    out, size = {"gauges": len(sums[0])}, {}
    for key in ("aorc", "by_prism"):
        was, now = (part[f"{key}_mm"] / part.gauge_mm for part in sums)
        change = np.log(now / was)
        size[key] = change.abs()
        out[f"step_{key}"] = np.expm1(change.median())
        out[f"size_{key}"] = np.expm1(size[key].median())
    return {**out, "smaller_at": (size["by_prism"] < size["aorc"]).mean()}


def anew(options, places, table, check):
    """Two years of some gauges from the public data, and how far those are
    from any station that PRISM used."""
    known, found = aorc.cells(), maps(options.work)
    for name in table.gauge_id.drop_duplicates().sample(
            options.again, random_state=30):
        lon, lat = places.loc[name, ["lon", "lat"]]
        row, col = next_to(known.y, [lat]), next_to(known.x, [lon])
        clock = 5 if lon > -85.5 else 6 if lon > -101 else \
            7 if lon > -114 else 8
        worst, near, many = 0, np.inf, 0
        for year in TWICE:
            days = daily_of_usgs(fetched(
                USGS, f="json", limit=50000, skipGeometry="true",
                monitoring_location_id=name, parameter_code="00045",
                statistic_id="00006", time=f"{year}-01-01/{year}-12-31"))
            first, last = (np.datetime64(v, "h") for v in (
                f"{int(year) - 1}-12-31T13", f"{int(year) + 1}-01-31T12"))
            rain = hours_of_aorc(row, col, first, last,
                                 options.work / "cache")
            ends = first + np.arange(len(rain)) * H
            month, by = prism.month_of(ends - H).astype(str), rain.copy()
            for one in np.unique(month):
                here = month == one
                have = np.nansum(rain[here])
                wanted, = by_gdal(found[one], [lon], [lat], prism.DEGREES)
                by[here] *= min(wanted / have, prism.MOST) if have else 1
                near = min(near, nearest_station(found[one], lon, lat))
            both = pd.concat([days, *(by_day(v[:, 0], ends, clock)
                                      for v in (rain, by))], axis=1,
                             join="inner", keys=["gauge_mm", "aorc_mm",
                                                 "by_prism_mm"]).dropna()
            sums = both.groupby(both.index.strftime("%Y-%m")).sum()
            part = table[(table.gauge_id == name) & table.month.str.startswith(
                year)].set_index("month")
            many += len(part)
            worst = max(worst, (sums.loc[part.index] - part[
                sums.columns]).abs().max().max())
        check(f"{name}: {many} months come out the same, to {worst:.3f} mm; "
              f"the next station of PRISM is never nearer than {near:.1f} km",
              many > 0 and worst < 0.1 and near >= 2)


def nearest_station(path, lon, lat):
    """How far the next station is that PRISM used for a map, in km."""
    with ZipFile(path) as archive:
        name, = (v for v in archive.namelist() if v.endswith(".stn.csv"))
        with archive.open(name) as lines:
            # the third and the fourth column, whatever they are called
            table = pd.read_csv(lines, skiprows=1, encoding="latin-1")
    there_lon, there_lat = (table.iloc[:, number] for number in (2, 3))
    return float(np.hypot(
        (there_lat - lat) * 111.2, (there_lon - lon) * 111.2
        * np.cos(np.radians(lat))).min())


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    parts = {"cases": cases, "runs": runs, "basins": basins,
             "around": around, "gauges": gauges}
    parser.add_argument("part", choices=parts)
    parser.add_argument("work", type=Path)
    parser.add_argument("--before", type=Path, help="a clone from before")
    parser.add_argument("--dhsvm", type=Path, help="the program")
    parser.add_argument("--nldas2", type=Path, help="hours around Chiwawa")
    parser.add_argument("--again", type=int, default=0, help="gauges")
    parser.add_argument("--write", type=Path, default=TABLES)
    options = parser.parse_args()
    options.work = options.work.resolve()
    options.before = options.before and options.before.resolve()
    options.dhsvm = options.dhsvm and options.dhsvm.resolve()
    options.work.mkdir(parents=True, exist_ok=True)
    check = Check()
    parts[options.part](options, check)
    print(f"{check.failed} criteria failed")
    return int(check.failed > 0)


if __name__ == "__main__":
    sys.exit(main())
