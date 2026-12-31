"""The DEM from USGS 3DEP, from the boundary of a basin alone (T26, issue #93).

    python scripts/acceptance/t26_dem.py WORK CHIWAWA [PART ...]
        [--dhsvm PROGRAM] [--write FOLDER]

WORK keeps what is fetched and built. CHIWAWA is the folder `input` of PNNL's
Chiwawa example, which scripts/diagnostics/chiwawa_ef5/setup.sh fetches. The
three basins are Camp Branch and Cane Creek with the boundaries that the quick
start has, on cells of 30 m, and the Chiwawa with the outline of PNNL's mask on
its cells of 90 m. The elevations are those of 3DEP on the day AS_OF. The PARTs
are:

whole   Every cell that the package keeps of a tile is the same number as in
        the whole file of that tile. The script downloads the seven files, 3
        GB, reads them with tifffile, which is not GDAL, and counts from the
        name of the tile where the cell lies. It needs `pip install tifffile
        imagecodecs`.
basins  The basin beside the one of the DEM that was there before: the DEM of
        tests/fixtures/camp_branch, the tiles of 1 arc-second that the quick
        start had for Cane Creek, and the DEM of PNNL. With both routing
        engines. It overlaps the boundary by at least as much, less 1% of its
        area, and the outlet is at most 3 cells away. The table also has the
        cells that are in the basin or in the boundary and not in both, and
        how many cells from the edge of the boundary the farthest one lies.
margin  The basin is the same whether the map reaches 1,000 or 5,000 m beyond
        it.
again   A build that finds the map in the cache, without a network, and one
        with an empty cache on the same day AS_OF write the same case, but for
        the time of the build.
told    A day in the past takes the file of that day. A day before the first
        one, and basins abroad or in the sea, stop with what is said here.
runs    One year of DHSVM on each of the three basins, with the DEM from
        before and with 3DEP, each with both engines, from the same cold
        start. The DEM of Cane Creek is lowered first where water would stay,
        as in the quick start. wader finds no error that the other DEM does
        not have too, and the mass error is one that the check report passes.
        The table has the flow at the outlet and, for the reaches that both
        cases have, inside the basin, without the first five days. It needs
        PROGRAM, DHSVM, and wader, and 5 GB from the network. An hour and a
        half on 4 cores, nearly all of it for the Chiwawa. A run that has
        ended is taken as it is, so the part can be started again.

A table for each goes to FOLDER. Exit status 1 if a criterion fails.
"""

import argparse
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from urllib.request import urlopen

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import yaml
from rasterio.features import shapes
from rasterio.merge import merge
from scipy.ndimage import distance_transform_cdt
from shapely.geometry import box, shape

from casewright.basin import polygon_cells
from casewright.config import parse_config, template_text
from casewright.dhsvm.directions import dhsvm_targets, stranded
from casewright.downloads import DownloadError
from casewright.report.runs import allowed, read_balance, read_streamflow
from casewright.standard_case import read_case
from casewright.terrain import (InputError, elevations, read_polygon,
                                terrain_case)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT / "docs" / "examples")]
import lower_dem  # noqa: E402
from t08_outlets import chiwawa  # noqa: E402

AS_OF = "2026-12-31"
NOBODY = "127.0.0.1:9"          # no server listens there
NO_NETWORK = {**dict.fromkeys(("http_proxy", "https_proxy", "HTTP_PROXY",
                               "HTTPS_PROXY", "all_proxy", "ALL_PROXY"),
                              f"http://{NOBODY}"),
              "GDAL_HTTP_PROXY": NOBODY, "no_proxy": "", "NO_PROXY": ""}
BUCKET = "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation"
ENGINES = ("pyflwdir", "grass")
FIXTURE = ROOT / "tests" / "fixtures" / "camp_branch"
# of 1 arc-second, the tiles that `current` had on that day
COARSE = {"n36w080": "20240611", "n37w080": "20210305"}
# what the configuration has otherwise than the example of `casewright init`
BASINS = {
    "camp_branch": {},
    "cane_creek": {
        "routing": {"channel_area_m2": 100000},
        "channels": {"hydraulic_geometry": "appalachian_highlands"},
        "soil": {"missing_in_basin": "nearest"},
        "vegetation": {"year": 2019},
        "period": {"start": "2019-10-01T05:00", "end": "2020-10-01T05:00"}},
    "chiwawa": {
        "grid": {"crs": "EPSG:32610", "resolution": 90},
        "routing": {"channel_area_m2": 405000, "max_stranded_share": 0.03},
        "channels": {"hydraulic_geometry": "pacific_mountain_system"},
        "soil": {"missing_in_basin": "nearest"},
        "vegetation": {"year": 2009},
        "period": {"start": "2009-10-01T08:00", "end": "2010-10-01T08:00"},
        "meridian": -120}}
MARGINS = (1000.0, 2000.0, 3000.0, 5000.0)
LESS, AWAY = 0.01, 3            # of the overlap; cells
NEAR, LIKE = 3, 0.1             # cells, and share of the area, of two reaches
LEAST = 2e5                     # m2 that a reach inside the basin drains
SPIN_UP = "5D"
WINTER = (11, 12, 1, 2, 3)


# ------------------------------- the cases -----------------------------
def prepare(work, example):
    """The boundary of each basin and the DEM from before."""
    data = work / "data"
    data.mkdir(parents=True, exist_ok=True)
    dem, grid, mask, _ = chiwawa(example)
    outline = data / "chiwawa.gpkg"
    if not outline.exists():
        gpd.GeoSeries([shape(part) for part, _ in shapes(
            mask.astype("uint8"), mask, transform=grid.transform)],
            crs=grid.crs).to_file(outline)
        with rasterio.open(
                data / "chiwawa.tif", "w", driver="GTiff", dtype="float32",
                count=1, height=grid.rows, width=grid.cols, crs=grid.crs,
                transform=grid.transform) as out:
            out.write(dem, 1)
    if not (data / "cane_creek.tif").exists():
        files = [rasterio.open(f"{BUCKET}/1/TIFF/historical/{tile}/USGS_1_"
                               f"{tile}_{day}.tif")
                 for tile, day in COARSE.items()]
        values, where = merge(files, bounds=(-79.23, 35.96, -79.14, 36.06))
        with rasterio.open(
                data / "cane_creek.tif", "w", driver="GTiff", count=1,
                dtype="float32", height=values.shape[1], crs=files[0].crs,
                width=values.shape[2], transform=where,
                nodata=files[0].nodata) as out:
            out.write(values)
    return {"camp_branch": (FIXTURE / "basin.geojson", FIXTURE / "dem.tif"),
            "cane_creek": (ROOT / "docs" / "examples" / "cane_creek.geojson",
                           data / "cane_creek.tif"),
            "chiwawa": (outline, data / "chiwawa.tif")}


def written(work, given, name, dem="3dep", engine="pyflwdir", **case):
    """The configuration of a basin, as a dictionary: with the DEM of 3DEP or
    with the one from ``before``."""
    data = yaml.safe_load(template_text())
    data["case"] = {"name": name, "cache_dir": str(work / "cache"),
                    "output_dir": str(work / "output"), **case}
    data["basin"] = {"polygon": str(given[name][0])}
    data["dem"] = {"map": "3dep", "as_of": AS_OF} if dem == "3dep" else {
        "path": str(given[name][1])}
    data["routing"]["engine"] = engine
    for section, values in BASINS[name].items():
        if section == "meridian":
            data["models"]["dhsvm"]["time_zone_meridian"] = values
        else:
            data[section] |= values
    return data


def terrain(data, crop=True):
    """The configuration and the case, as far as the terrain goes."""
    config = parse_config({
        **data, "routing": {**data["routing"], "on_outlet_problem": "report"}},
        "/")
    return config, terrain_case(config, crop)[0]


# --------------------------------- the parts ---------------------------
def whole(work, given, _):
    import tifffile
    (work / "whole").mkdir(exist_ok=True)
    kept = {name: elevations(parse_config(written(work, given, name), "/"))
            for name in BASINS}
    tiles = {(tile, day.replace("-", "")) for found in kept.values()
             for tile, day in found.map.days.items()}

    def fetch(tile, day):
        path = work / "whole" / f"USGS_13_{tile}_{day}.tif"
        if not path.exists():
            part = path.with_suffix(".part")
            with urlopen(f"{BUCKET}/13/TIFF/historical/{tile}/{path.name}"
                         ) as answer, open(part, "wb") as out:
                while block := answer.read(1 << 22):
                    out.write(block)
            part.rename(path)
        return path
    with ThreadPoolExecutor(4) as pool:
        paths = dict(zip((tile for tile, _ in tiles), pool.map(
            lambda item: fetch(*item), tiles)))
    for name, found in kept.items():
        with rasterio.open(found.path) as src:
            ours, to = src.read(1), src.transform
        lat = to.f + (np.arange(ours.shape[0]) + 0.5) * to.e
        lon = to.c + (np.arange(ours.shape[1]) + 0.5) * to.a
        for tile in found.map.days:
            north, west = int(tile[1:3]), -int(tile[4:])
            rows = (lat < north) & (lat > north - 1)
            cols = (lon > west) & (lon < west + 1)
            # the first cell begins 6 cells beyond the degree
            row = np.floor((north - lat[rows]) * 10800).astype(int) + 6
            col = np.floor((lon[cols] - west) * 10800).astype(int) + 6
            theirs = tifffile.imread(paths[tile])[np.ix_(row, col)]
            mine = ours[np.ix_(rows, cols)]
            yield {"basin": name, "tile": tile, "day": found.map.days[tile],
                   "cells": mine.size,
                   "others": int((mine != theirs).sum()),
                   "ok": mine.shape == theirs.shape
                   and np.array_equal(mine, theirs)}


def row_of(data):
    """The basin of a configuration in numbers, and its outlet."""
    config, case = terrain(data, crop=False)
    grid, checks = case.grid, case.checks
    height, mask = (case.fields[name].values for name in (
        "elevation", "basin_mask"))
    mask, cells = mask == 1, case.network.channel_cells
    inside = polygon_cells(read_polygon(config.basin_polygon, config.crs),
                           grid)
    # 1 is a cell beside the edge of the polygon, on either side of it
    away = np.where(inside, *(distance_transform_cdt(part, "chessboard")
                              for part in (inside, ~inside)))[inside ^ mask]
    channels = np.zeros_like(mask)
    channels[cells.row, cells.col] = True
    place, _ = stranded(dhsvm_targets(height, mask, grid.dx), channels, mask)
    outlet = case.network.outlets.sort_values("drainage_area").iloc[-1]
    tiles = checks.get("dem.tiles")
    return {
        "cells": int(mask.sum()),
        "km2": round(mask.sum() * grid.dx * grid.dy / 1e6, 3),
        "overlap_pct": round(100 * checks["basin.outline"].found["overlap"],
                             2),
        "cells_in_one_only": len(away),
        "cells_from_the_edge": int(away.max(initial=0)),
        "reaches": len(case.network.reaches), "channel_cells": len(cells),
        "mean_m": round(float(height[mask].mean()), 2),
        "outlet_m": round(float(height[int(outlet.row), int(outlet.col)]), 2),
        "stays_pct": round(100 * (place[mask] > 0).mean(), 2),
        "places": len(np.unique(place[mask & (place > 0)])),
        "tiles_apart_m": round(tiles.found["largest"], 3) if tiles else None,
        }, grid.centres(int(outlet.row), int(outlet.col))


def basins(work, given, _):
    for name in BASINS:
        for engine in ENGINES:
            made = {dem: row_of(written(work, given, name, dem, engine))
                    for dem in ("before", "3dep")}
            size = BASINS[name].get("grid", {}).get("resolution", 30)
            away = max(abs(a - b) for a, b in zip(*(
                place for _, place in made.values()))) / size
            for dem, (row, _) in made.items():
                yield {"basin": name, "engine": engine, "dem": dem, **row,
                       "outlet_cells_away": round(away, 1),
                       "ok": away <= AWAY and made["3dep"][0]["overlap_pct"]
                       >= made["before"][0]["overlap_pct"] - 100 * LESS}


def margin(work, given, _):
    for name in BASINS:
        config, first = terrain(written(work, given, name))
        for more in MARGINS:
            case, _ = terrain_case(replace(config, dem_margin=more))
            inside = first.fields["basin_mask"].values == 1
            same = case.grid == first.grid and all(np.array_equal(
                first.fields[field].values[inside],
                case.fields[field].values[inside]) for field in (
                    "basin_mask", "elevation", "flow_direction"))
            yield {"basin": name, "margin_m": more, "cells": inside.sum(),
                   "reaches": len(case.network.reaches), "ok": same}


def again(work, given, _):
    folder = work / "again"
    for name in BASINS:
        cases = []
        for number, (cache, network) in enumerate((
                ("cache", {}), ("cache", NO_NETWORK), ("new", {}))):
            out = folder / f"{name}_{number}"
            subprocess.run(["rm", "-rf", out, folder / "new"], check=True)
            data = written(work, given, name, output_dir=str(out))
            if cache == "new":
                data["case"]["cache_dir"] = str(folder / "new")
            # nothing but the terrain, and water may stay in it
            data = {key: value for key, value in data.items() if key not in (
                "soil", "vegetation", "forcing")} | {"models": ["dhsvm"]}
            data["routing"]["max_stranded_share"] = 0.5
            path = folder / f"{name}_{number}.yaml"
            path.parent.mkdir(exist_ok=True)
            path.write_text(yaml.safe_dump(data, sort_keys=False))
            done = subprocess.run(
                [sys.executable, "-m", "casewright", "build", path], text=True,
                capture_output=True, env={**os.environ, **network})
            if done.returncode:
                raise SystemExit(f"{path}:\n{done.stderr}")
            cases.append(read_case(out / "standard_case"))
        first, *others = cases
        for what, case in zip(("without a network", "with an empty cache"),
                              others):
            same = [np.array_equal(field.values, case.fields[key].values,
                                   equal_nan=field.values.dtype.kind == "f")
                    for key, field in first.fields.items()]
            yield {"basin": name, "second_build": what, "fields": len(same),
                   "ok": all(same) and first.checks == case.checks
                   and first.network.reaches.equals(case.network.reaches)
                   and first.sources["dem"].files == case.sources["dem"].files
                   and first.sources["dem"].sha256
                   == case.sources["dem"].sha256}


def told(work, given, _):
    data = written(work, given, "camp_branch")
    nothing = "3DEP has no elevation"
    asked = [(f"the day {day}", data | {"dem": {"map": "3dep", "as_of": day}},
              wanted) for day, wanted in (
                  ("2022-07-25", "takes 2022-07-25"),
                  ("2026-12-17", "takes 2022-07-25"),
                  ("2012-01-31", "the first one is of 2012-02-01"))]
    for what, wanted, *edges in (       # west, south, east, north, degrees
            ("a basin in Canada", nothing, -100.2, 50.0, -100.1, 50.1),
            ("a basin on both sides of the border with Mexico", nothing,
             -106.55, 31.70, -106.40, 31.80),
            ("a basin at sea off Cape Hatteras", nothing,
             -74.6, 35.2, -74.5, 35.3),
            ("a basin in Switzerland", "does not lie on the map of 3DEP",
             7.0, 46.5, 7.1, 46.6)):
        path = work / "data" / f"{what.replace(' ', '_')}.gpkg"
        gpd.GeoSeries([box(*edges)], crs=4269).to_file(path)
        zone = 32600 + math.ceil((edges[0] + 180) / 6)
        asked.append((what, data | {
            "basin": {"polygon": str(path)},
            "grid": {"crs": f"EPSG:{zone}", "resolution": 30}}, wanted))
    for what, configuration, wanted in asked:
        try:
            said = "takes " + terrain(configuration)[1].sources["dem"].version
        except (DownloadError, InputError) as stop:
            said = f"stops: {stop}"
        yield {"asked": what, "ok": wanted in said, "said": said}


def runs(work, given, program):
    jobs = [(name, engine, dem) for name in BASINS for engine in ENGINES
            for dem in ("before", "3dep")]
    folders = {job: built(work, given, *job) for job in jobs}
    with ThreadPoolExecutor(4) as pool:     # the longest first
        done = dict(zip(reversed(jobs), pool.map(
            lambda job: one_run(folders[job], program), reversed(jobs))))
    for name in BASINS:
        for engine in ENGINES:
            before, now = (done[name, engine, dem] for dem in ("before",
                                                               "3dep"))
            for dem, (said, *_) in (("before", before), ("3dep", now)):
                yield {"basin": name, "engine": engine, "dem": dem, **said,
                       **(beside(before, now) if dem == "3dep" else {}),
                       "ok": said["ok"] and set(now[0]["wader_errors"].split()
                                                ) <= set(before[0][
                                                    "wader_errors"].split())}


def built(work, given, name, engine, dem):
    """The folder of a case with everything that DHSVM reads."""
    folder = work / "runs" / f"{name}_{engine}_{dem}"
    if (folder / "out").exists():
        return folder
    folder.mkdir(parents=True, exist_ok=True)
    data = written(work, given, name, dem, engine,
                   output_dir=str(folder / "out"))
    data["models"]["dhsvm"]["output"] = {"streamflow": "all"}
    if name == "cane_creek":
        grid, _, after, *_ = lower_dem.lowered(parse_config(data, "/"))
        lower_dem.write(folder / "lowered.tif", grid, after)
        data["dem"] = {"map": "file", "path": str(folder / "lowered.tif")}
    path = folder / "case.yaml"
    path.write_text(yaml.safe_dump(data, sort_keys=False))
    done = subprocess.run(
        [sys.executable, "-m", "casewright", "build", path], text=True,
        capture_output=True)
    if done.returncode:
        raise SystemExit(f"{path}:\n{done.stderr}")
    return folder


def one_run(folder, program):
    """The balance of the case in a folder; for every hour what each of its
    reaches carries, mm on the land above; and the case."""
    run, balance = folder / "out" / "dhsvm", "output/Mass.Final.Balance"
    said = json.loads(subprocess.run(
        [sys.executable, "-m", "wader", "check", "dhsvm", "INPUT", "--json"],
        cwd=run, text=True, capture_output=True).stdout)
    # DHSVM opens this file when it starts, and fills it when it ends
    if not (run / balance).exists() or not (run / balance).stat().st_size:
        with open(run / "dhsvm.log", "w") as log:
            subprocess.run([program, "INPUT"], cwd=run, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
    balance = dict(read_balance(run / balance))
    rain, error = balance["Precip/Inflow"], balance["Mass Error (mm)"]
    case = read_case(folder / "out" / "standard_case")
    ends = list(case.network.outlets.reach_id)
    flow = read_streamflow(run / "output" / "Streamflow.Only").rename(
        columns={f"outlet_{ends.index(reach) + 1}" if reach in ends
                 else f"reach_{reach}": reach
                 for reach in case.network.reaches.reach_id})
    flow = flow[flow.index >= flow.index[0] + pd.Timedelta(SPIN_UP)]
    return {
        "precipitation_mm": rain, "into_channels_mm": balance["ChannelInt"],
        "on_the_ground_mm": balance["Final Surface"], "mass_error_mm": error,
        "wader_errors": " ".join(sorted(
            item["rule"]["id"] for item in said["results"]
            if item["outcome"] == "fail"
            and item["rule"]["severity"] == "error")),
        "ok": abs(error) <= allowed(rain)}, 1000 * flow / (
            case.network.reaches.set_index("reach_id").drainage_area), case


def beside(before, now):
    """The flow of the second run against that of the first, %: of the whole
    year and of November to March, at the outlet and at the reaches inside
    the basin."""
    (_, old, first), (_, new, second) = before, now
    winter = old.index.month.isin(WINTER)

    def off(a, b):
        return (100 * (b.sum() / a.sum() - 1),
                100 * (b[winter].sum() / a[winter].sum() - 1))
    a, b = (flow[case.network.outlets.sort_values(
        "drainage_area").reach_id.iloc[-1]] for flow, case in (
            (old, first), (new, second)))
    x, y = (series.resample("D").sum().to_numpy() for series in (a, b))
    pairs = list(like(first, second))
    inside = np.array([off(old[i], new[j]) for i, j in pairs])
    return {
        "year_pct": round(off(a, b)[0], 2),
        "nov_mar_pct": round(off(a, b)[1], 2),
        "nse_of_days": round(1 - ((y - x) ** 2).sum() / (
            (x - x.mean()) ** 2).sum(), 4),
        "reaches_in_both": len(pairs),
        "inside_year_pct_median": round(np.median(inside[:, 0]), 2),
        "inside_year_pct_most": round(np.abs(inside[:, 0]).max(), 2),
        "inside_nov_mar_pct_most": round(np.abs(inside[:, 1]).max(), 2)}


def like(first, second):
    """The reaches that two networks have in common: those that end within
    NEAR cells of each other and drain the same area within LIKE."""
    def ends(case):
        cells = case.network.channel_cells
        area = case.network.reaches.set_index("reach_id").drainage_area
        last = cells.groupby("reach_id").tail(1)
        x, y = case.grid.centres(last.row.to_numpy(), last.col.to_numpy())
        return pd.DataFrame({"x": x, "y": y, "area": area[
            last.reach_id].to_numpy()}, index=last.reach_id.to_numpy())
    a, b = ends(first), ends(second)
    for number, end in a[a.area >= LEAST].iterrows():
        far = np.maximum(abs(b.x - end.x), abs(b.y - end.y)) / first.grid.dx
        off = abs(b.area / end.area - 1)
        good = b[(far <= NEAR) & (off <= LIKE)]
        if len(good):
            yield number, off[good.index].idxmin()


def main():
    parts = {part.__name__: part for part in (whole, basins, margin, again,
                                              told, runs)}
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("work", type=Path)
    parser.add_argument("chiwawa", type=Path)
    parser.add_argument("parts", nargs="*", metavar="PART")
    parser.add_argument("--only", choices=BASINS, help="one of the basins")
    parser.add_argument("--dhsvm", default="DHSVM")
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    work, failed = args.work.resolve(), []
    given = prepare(work, args.chiwawa)
    for name in set(BASINS) - {args.only} if args.only else ():
        del BASINS[name]
    for name in args.parts or parts:
        table = pd.DataFrame(parts[name](work, given, args.dhsvm))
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
