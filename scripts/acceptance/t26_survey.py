"""What the elevation maps of 3DEP are like, as far as the download of the
package, src/casewright/threedep.py, depends on it (T26).

    python scripts/acceptance/t26_survey.py [PART ...] [--write FOLDER]

USGS keeps its maps in a public bucket, in tiles of one degree, one map with
cells of 1/3 arc-second (13) and one of 1 arc-second (1). The script reads
small parts of a few hundred files there, drawn at random with a fixed seed
from those that were there on the day AS_OF. The PARTs are:

files   For each map the tiles in a box around the conterminous United States:
        how many have files with a day in the name, how many of these are of
        2026, and whether the file in the folder `current`, today, is the
        newest of them.
seams   Two neighbouring tiles, each in its newest file: how far they are
        apart in the cells that both have.
mean    Whether a tile of 1 arc-second is the mean of 3 by 3 cells of the tile
        of 1/3 arc-second of the same day. If it is not, the shift of those
        cells at which the two agree best.
place   How far a tile of either map lies beside the 1 m DEMs of USGS, which
        are made from lidar in UTM. A map z that is moved by a small way s
        differs from the true one by s times its slope, so s comes from
        least squares fits of the differences on 200 by 200 cells of 1
        arc-second. Four places in each of the PROJECTS.

Without a PART it does all of them, in about 4 minutes. A table for each goes
to FOLDER.
"""

import argparse
import math
import random
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from xml.etree import ElementTree

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT
from rasterio.warp import Resampling, transform_bounds
from rasterio.windows import Window
from scipy.ndimage import (binary_erosion, gaussian_filter, shift,
                           uniform_filter)

from casewright.downloads import fetched

ADDRESS = "https://prd-tnm.s3.amazonaws.com/"
FOLDER = "StagedProducts/Elevation/"
AS_OF = "2026-12-31"                # files that came later are not taken
CELLS = {"13": 10800, "1": 3600}    # in a degree
SAME = 0.001                        # m
PAIRS = {"13": 150, "1": 300}
TILES = 150                         # to be compared in both maps
PLACES = 4                          # in each project
PROJECTS = ("NC_Phase5_2018_A18", "KY_Eastern_2019_A19",
            "CO_WestCentral_2019_A19", "ID_NorthForkPayette_2020_B20",
            "MT_RavalliGraniteCusterPowder_2019_B19",
            "OR_McKenzieRiver_2021_B21", "CA_YosemiteNP_2019_D19")
SECOND = 30.87                      # m from south to north
GDAL = {"GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR", "GDAL_HTTP_MAX_RETRY": 4,
        "GDAL_HTTP_RETRY_DELAY": 1}


def listed(prefix):
    """The files of the bucket whose names begin so, with their ETags and the
    days on which they came."""
    found, more = {}, ""
    while more is not None:
        page = ElementTree.fromstring(fetched(
            f"{ADDRESS}?list-type=2&prefix={quote(prefix)}{more}"))
        for item in page.iterfind("{*}Contents"):
            found[item.findtext("{*}Key")] = (
                item.findtext("{*}ETag"), item.findtext("{*}LastModified"))
        token = page.findtext("{*}NextContinuationToken")
        more = token and f"&continuation-token={quote(token, safe='')}"
    return found


def dated(layer):
    """For each tile the days of its files and what they are."""
    found = {}
    for name, (etag, came) in listed(
            f"{FOLDER}{layer}/TIFF/historical/").items():
        said = re.fullmatch(rf".*/(n\d\dw\d{{3}})/USGS_{layer}_\1_(\d{{8}})"
                            r"\.tif", name)
        if said and came[:10] <= AS_OF and in_the_box(said[1]):
            found.setdefault(said[1], {})[said[2]] = name, etag
    return found


def in_the_box(tile):
    return 25 <= int(tile[1:3]) <= 50 and 66 <= int(tile[4:]) <= 125


def opened(name):
    return rasterio.open(f"/vsicurl/{ADDRESS}{name}")


def read(name, tile, cells, row, col, rows, cols):
    """A part of a tile. The first row and column are those of its degree."""
    with opened(name) as src:
        beyond = round((-int(tile[4:]) - src.transform.c) * cells)
        return src.read(1, window=Window(beyond + col, beyond + row, cols,
                                         rows), masked=True
                        ).astype("float64").filled(np.nan)


def each(function, jobs):
    """The rows that a function makes of the jobs, several at once."""
    def one(job):
        with rasterio.Env(**GDAL):
            return function(job)
    with ThreadPoolExecutor(24) as pool:
        return pd.DataFrame([row for row in pool.map(one, jobs) if row])


# -------------------------------- the parts ----------------------------
def files(maps):
    rows = []
    for layer, tiles in maps.items():
        now = {name.split("/")[-2]: etag for name, (etag, _) in listed(
            f"{FOLDER}{layer}/TIFF/current/").items() if name.endswith(".tif")
            and re.fullmatch(r"n\d\dw\d{3}", name.split("/")[-2])
            and in_the_box(name.split("/")[-2])}
        last = {tile: max(days) for tile, days in tiles.items()}
        rows.append({
            "map": layer, "tiles_in_current": len(now),
            "with_dated_files": len(now.keys() & tiles.keys()),
            "dated_files": sum(map(len, tiles.values())),
            "first_day": min(min(days) for days in tiles.values()),
            "newest_of_2026": sum(day >= "20260101" for day in last.values()),
            "current_is_the_newest": sum(
                tiles[tile][last[tile]][1] == etag
                for tile, etag in now.items() if tile in tiles)})
    return pd.DataFrame(rows)


def seams(maps):
    jobs = []
    for layer, tiles in maps.items():
        last = {tile: max(days) for tile, days in tiles.items()}
        pairs = [(layer, tile, beside, side) for tile in sorted(tiles)
                 for beside, side in (
                     (f"{tile[:4]}{int(tile[4:]) - 1:03}", "east"),
                     (f"n{int(tile[1:3]) - 1:02}{tile[3:]}", "south"))
                 if beside in tiles]
        jobs += [(*pair, tiles[pair[1]][last[pair[1]]][0],
                  tiles[pair[2]][last[pair[2]]][0], last[pair[1]],
                  last[pair[2]])
                 for pair in random.Random(26).sample(pairs, PAIRS[layer])]

    def one(job):
        layer, tile, beside, side, first, second, *days = job
        n, m = CELLS[layer], 6      # cells that a tile has beyond its degree
        a, b = (read(first, tile, n, 0, n - m, n, 2 * m),
                read(second, beside, n, 0, -m, n, 2 * m)) \
            if side == "east" else (
                read(first, tile, n, n - m, 0, 2 * m, n),
                read(second, beside, n, -m, 0, 2 * m, n))
        if a.shape != b.shape:      # one that has fewer cells beyond
            return None
        apart = np.abs(a - b)
        return {"map": layer, "tile": tile, "beside": beside,
                "day": days[0], "day_beside": days[1],
                "cells": int(np.isfinite(apart).sum()),
                "cells_apart": int((apart > SAME).sum()),
                "largest_m": round(float(np.nanmax(apart, initial=0)), 3)}
    return each(one, jobs)


def mean(maps):
    both = [tile for tile, days in maps["1"].items()
            if max(days) in maps["13"].get(tile, ())]
    some = random.Random(26).sample(sorted(both), min(TILES, len(both)))
    n, most = 256, 4        # cells of 1 arc-second, cells of 1/3

    def one(tile):
        day = max(maps["1"][tile])
        coarse, fine = (maps[layer][tile][day][0] for layer in ("1", "13"))
        parts = [(read(coarse, tile, 3600, row, col, n, n), row, col)
                 for row, col in ((1536, 1536), (512, 2560), (2560, 512))]
        parts = [part for part in parts if np.isfinite(part[0]).all()]
        if not parts:
            return None
        a, row, col = max(parts, key=lambda part: part[0].std())
        b = uniform_filter(read(fine, tile, 10800, 3 * row - most - 1,
                                3 * col - most - 1, 3 * n + 2 * most + 2,
                                3 * n + 2 * most + 2), 3)
        off = {(south, east): float(np.sqrt(np.mean((a - b[
            most + 2 + south:, most + 2 + east:][:3 * n:3, :3 * n:3]) ** 2)))
            for south in range(-most, most + 1)
            for east in range(-most, most + 1)}
        best = min(off, key=off.get)
        return {"tile": tile, "day": day, "south": best[0], "east": best[1],
                "rms_there_m": round(off[best], 3),
                "rms_in_place_m": round(off[0, 0], 3),
                "relief_m": round(float(a.std()), 1)}
    return each(one, some)


def place(maps):
    jobs = []
    for project in PROJECTS:
        names = sorted(name for name in listed(
            f"{FOLDER}1m/Projects/{project}/TIFF/") if name.endswith(".tif"))
        jobs += random.Random(26).sample(names, PLACES)
    n = 200                 # cells of 1 arc-second

    def one(name):
        with opened(name) as src:
            west, south, east, north = transform_bounds(src.crs, 4269,
                                                        *src.bounds)
            lon, lat = (west + east) / 2, (south + north) / 2
            top, left = math.ceil(lat), -math.floor(lon)
            tile = f"n{top:02}w{left:03}"
            days = set(maps["1"].get(tile, ())) & set(maps["13"].get(tile,
                                                                     ()))
            if not days:
                return None
            row, col = (min(max(round(v * 3600) - n // 2, 0), 3600 - n)
                        for v in (top - lat, lon + left))
            with WarpedVRT(src, crs=4269, transform=from_origin(
                    -left + col / 3600, top - row / 3600, 1 / 10800,
                    1 / 10800), width=3 * n, height=3 * n,
                    resampling=Resampling.average) as seen:
                true = by_threes(seen.read(1, masked=True).astype(
                    "float64").filled(np.nan))
        if np.isfinite(true).mean() < 0.5:
            return None
        day, found = max(days), {}
        for layer, step in (("1", 1), ("13", 3)):
            values = read(maps[layer][tile][day][0], tile, CELLS[layer],
                          step * row, step * col, step * n, step * n)
            east, north = moved(values if step == 1 else by_threes(values),
                                true, lat)
            found |= {f"east_{layer}_m": round(east, 1),
                      f"north_{layer}_m": round(north, 1),
                      f"off_{layer}_m": round(math.hypot(east, north), 1)}
        return {"lidar": name.rpartition("/")[2], "tile": tile, "day": day,
                **found}
    return each(one, jobs)


def by_threes(values):
    rows, cols = (size // 3 for size in values.shape)
    return values.reshape(rows, 3, cols, 3).mean(axis=(1, 3))


def moved(values, true, lat):
    """How far a map lies east and north of the true one, in m.

    The slope of a map between two cells is less than that of the land, so
    one fit finds up to a sixth too much. The true map is moved by what was
    found, and the rest is looked for, until nothing is left."""
    known = np.where(np.isfinite(true), true, np.nanmean(true))
    whole = binary_erosion(np.isfinite(true) & np.isfinite(values),
                           iterations=4)
    wide = SECOND * math.cos(math.radians(lat))
    east = north = 0.0
    for _ in range(5):
        seen = shift(known, (-north / SECOND, east / wide), mode="nearest")
        down, right = np.gradient(gaussian_filter(seen, 0.7))
        slopes = np.column_stack([np.ones(whole.sum()), right[whole] / wide,
                                  -down[whole] / SECOND])
        apart = (values - seen)[whole]
        good = np.full(apart.shape, True)
        for _ in range(6):          # land that changed between the two
            fit, *_ = np.linalg.lstsq(slopes[good], apart[good], rcond=None)
            rest = apart - slopes @ fit
            good = np.abs(rest) < 3 * rest[good].std()
        east, north = east - fit[1], north - fit[2]
    return float(east), float(north)


# --------------------------------- what comes out ----------------------
def said(part, table):
    """The numbers of a table that docs/audit/dem_2026_12_31.md has."""
    if part == "files":
        yield table.to_string(index=False)
    elif part == "seams":
        for layer, rows in table.groupby("map"):
            apart, day = rows.largest_m > SAME, rows.day == rows.day_beside
            yield (f"map {layer}: {len(rows)} pairs, {apart.sum()} apart by "
                   f"more than {SAME * 1000:g} mm, up to "
                   f"{rows.largest_m.max():.1f} m; of the {day.sum()} pairs "
                   f"of one day {(apart & day).sum()}, up to "
                   f"{rows.largest_m[day].max():.1f} m. The largest of each "
                   "pair, m: " + ", ".join(f"{v:.3g}" for v in sorted(
                       rows.largest_m[apart])[::-1][:12]))
    elif part == "mean":
        plain = (table.south == 0) & (table.east == 0)
        yield (f"{len(table)} tiles of 1 arc-second, {plain.sum()} of them "
               "the mean of the tile of 1/3 arc-second. The shifts, in cells "
               "of 1/3 arc-second to the south and to the east:")
        yield table.groupby(["south", "east"]).size().sort_values(
            ascending=False).head(8).to_string()
    else:
        for layer in ("1", "13"):
            off = table[f"off_{layer}_m"]
            yield (f"map {layer}: {len(off)} places, {off.median():.1f} m "
                   f"beside the lidar in the median, {off.min():.1f} to "
                   f"{off.max():.1f} m")


def main():
    parts = {"files": files, "seams": seams, "mean": mean, "place": place}
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("parts", nargs="*", metavar="PART")
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    maps = {layer: dated(layer) for layer in CELLS}
    for part in args.parts or parts:
        table = parts[part](maps)
        print(f"\n{part}", *said(part, table), sep="\n", flush=True)
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            table.to_csv(args.write / f"{part}.csv", index=False,
                         lineterminator="\n")


if __name__ == "__main__":
    sys.exit(main())
