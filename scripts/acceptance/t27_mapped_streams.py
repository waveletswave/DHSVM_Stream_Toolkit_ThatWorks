"""The area that the report suggests by the constant drop test, beside mapped
streams (T27).

    python scripts/acceptance/t27_mapped_streams.py WORK [CONFIG ...]
        [--write FOLDER]

The test looks at heights alone. This script asks a map whether the area that
is suggested gives the streams of the land: the National Hydrography Dataset
(NHD) High Resolution of the USGS, which has the streams of the maps at
1:24,000 and, in places, those of better surveys. It takes `camp_branch`, the
62 basins of t27_constant_drop.py and each CONFIG, which can be that of Cane
Creek or of Chiwawa with pyflwdir. WORK can be the folder of that script. The
NHD comes in one file for each unit of eight digits, 33 of them here, and stays
in WORK/nhd.

Mapped streams are the lines of the NHD that are a stream, the way of one
through a lake or a wide river, or the gap between two. Ditches, pipes and
conduits are left out. mapped.csv has for each basin

- mapped: how many km of them there are for each km2, and how many of these are
  ephemeral, with water only after rain;
- same_km2: the area at which channels would have to begin for as many km;
- own and least: the area of the configuration, 0.05 km2 for the 62, and the
  least one that the report suggests; the km of channel for each km2 that it
  gives; how much of the mapped streams is more than two cells away from any of
  these channels, and how much of the channels from any mapped stream;
- more: whether the report asks for more than `least`, which is the largest
  area that was tried then;
- smallest: the same for the smallest of these areas that passes, which the
  papers and TauDEM take. It is empty where none does.

A channel goes from the middle of one cell to that of the next, so its way is
not as long as that of a stream that winds, and longer than that of a straight
one. Where the test finds nothing against the smallest area that it tries,
`least` is that one.

Exit status 1 where the units do not cover a basin. About a minute on 4 cores
when the files are there.
"""

import argparse
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from functools import partial
from pathlib import Path
from urllib.request import urlretrieve
from zipfile import ZipFile

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from rasterio.features import shapes
from scipy.ndimage import distance_transform_edt
from scipy.stats import spearmanr

from casewright import constant_drop
from casewright.config import load_config
from casewright.terrain import terrain_case

sys.path.insert(0, str(Path(__file__).parent))
import t27_constant_drop as t27  # noqa: E402
from t27_constant_drop import KM2, t24  # noqa: E402

NHD = ("https://prd-tnm.s3.amazonaws.com/StagedProducts/Hydrography/NHD/HU8/"
       "GPKG/NHD_H_{}_HU8_GPKG.zip")
UNITS = {       # of a square or a case
    "basinrange_nv": ["16060004"],
    "coastal_nc": ["03020202", "03020204", "03020302", "03030007"],
    "delta_la": ["08070201"], "farm_ia": ["07080105"],
    "karst_fl": ["03080102", "03110101", "03110206"],
    "karst_ky": ["05110001", "05110002"],
    "lakes_me": ["01020004", "01030001", "01030003"],
    "lakes_mn": ["07010101", "07010103"],
    "mining_wv": ["05050009", "05070101"], "palouse_wa": ["17060108"],
    "piedmont_ga": ["03070101"], "potholes_nd": ["10130103", "10160002"],
    "quarry_pa": ["02040106", "02040203"],
    "sandhills_ne": ["10210001", "10210002"], "sierra_ca": ["18040006"],
    "vail_co": ["14010002", "14010003"], t27.HOME: ["06010202"],
    "camp_branch": ["06010202"], "cane_creek": ["03030002"],
    "chiwawa": ["17020011"]}
# FType: a stream, its way through a lake or a wide river, a gap between two
STREAMS = 460, 558, 334
EPHEMERAL = 46007       # FCode
NEAR = 2                # cells
STEP = 10               # m along a line
COVER = 0.99            # of a basin
ALL = "mapped_km_km2"
LAND = {**dict.fromkeys(t24.HILLS, "hills and mountains"),
        **dict.fromkeys(t24.OTHERS, "plains, dunes, lakes and karst"),
        t27.HOME: "around Camp Branch"}
warnings.filterwarnings("ignore", "Measured .M. geometry types")


def fetch(folder, unit):
    """The file of a unit."""
    path = folder / f"NHD_H_{unit}_HU8_GPKG.gpkg"
    if not path.exists():
        folder.mkdir(parents=True, exist_ok=True)
        packed = path.with_suffix(".zip")
        urlretrieve(NHD.format(unit), packed)
        with ZipFile(packed) as files:
            files.extract(path.name, folder)
        packed.unlink()
    return path


def mapped(folder, units, basin, crs):
    """The mapped streams inside a basin, and how much of it is covered."""
    box = tuple(gpd.GeoSeries([basin], crs=crs).to_crs(4269).total_bounds)
    paths = [fetch(folder, unit) for unit in units]
    lines, outlines = (
        pd.concat([gpd.read_file(path, layer=layer, bbox=box)
                   for path in paths]).to_crs(crs)
        for layer in ("NHDFlowline", "WBDHU8"))
    lines = lines[lines.ftype.isin(STREAMS)].drop_duplicates(
        "permanent_identifier")
    lines["geometry"] = shapely.force_2d(lines.geometry.values)
    covered = basin.intersection(shapely.union_all(outlines.geometry.values))
    return lines.clip(basin), covered.area / basin.area


def places(lines):
    """A point every ``STEP`` m along the lines."""
    parts = lines.geometry.explode().values
    parts = parts[shapely.length(parts) > STEP / 2]
    points = [shapely.line_interpolate_point(
        part, np.arange(STEP / 2, part.length, STEP)) for part in parts]
    return shapely.get_coordinates(np.concatenate(points)) if points \
        else np.empty((0, 2))


def look(work, path):
    """The row of one basin."""
    config = load_config(path)
    case, _ = terrain_case(config)
    grid, drops = case.grid, constant_drop.of_case(case)
    to, drains, *_ = t27.grids(case)
    inside = case.fields["basin_mask"].values == 1
    basin = shapely.union_all([
        shapely.geometry.shape(part) for part, _ in shapes(
            inside.astype("uint8"), inside, transform=grid.transform)])
    name = config.name
    region = name if name in UNITS else name.rsplit("_", 1)[0]
    lines, covered = mapped(work / "nhd", UNITS[region], basin, grid.crs)
    size = drains.max() / KM2
    # how far it is from each cell to the one below it, km
    row, col = np.unravel_index(np.arange(len(to)), grid.shape)
    below = np.unravel_index(np.maximum(to, 0), grid.shape)
    step = np.where(to >= 0, np.hypot((below[0] - row) * grid.dy,
                                      (below[1] - col) * grid.dx), 0) / 1000
    order = np.argsort(-drains, kind="stable")
    total = lines.length.sum() / 1000
    enough = np.searchsorted(np.cumsum(step[order]), total)
    points = places(lines)
    at = tuple(np.floor(np.array(~grid.transform * points.T)[::-1]).astype(
        int)) if len(points) else ()
    streams = np.zeros(grid.shape, bool)
    if len(points):
        streams[at] = True

    def beside(area):
        """What channels from an area on are worth beside the map."""
        channels = (drains >= area).reshape(grid.shape)
        long = np.where(channels, step.reshape(grid.shape), 0)
        far = distance_transform_edt(~channels) > NEAR
        away = distance_transform_edt(~streams) > NEAR
        return {"km2": area / KM2, "km_km2": long.sum() / size,
                "missed_pct": 100 * far[at].mean() if len(points) else None,
                "unmapped_pct": 100 * long[away].sum() / long.sum()
                if len(points) else 100}

    more = drops.begins == len(drops.others)
    least = drops.others[drops.begins - more].area
    theirs = beside(drops.smallest) if drops.smallest else dict.fromkeys(
        beside(least))
    brief = lines[lines.fcode == EPHEMERAL].length.sum() / 1000
    return {"case": name, "land": LAND.get(region, ""),
            "basin_km2": round(size, 2), "covered": round(covered, 3),
            ALL: total / size, "ephemeral_km_km2": brief / size,
            "same_km2": drains[order[min(enough, len(order) - 1)]] / KM2,
            **{f"own_{key}": value
               for key, value in beside(drops.own.area).items()},
            "own_passes": drops.own.passes if drops.own.enough else None,
            **{f"least_{key}": value for key, value in beside(least).items()},
            "more": more,
            **{f"smallest_{key}": value for key, value in theirs.items()}}


def told(table):
    """What the record says of the 62 basins; spreads are 10 / 50 / 90%."""
    many = table[table.land != ""]
    lasting = many[ALL] - many.ephemeral_km_km2
    for land, some in [*many.groupby("land"), ("all", many)]:
        print(f"{land}: {len(some)} basins with "
              f"{t27.spread(some[ALL])} km of mapped streams for each km2, as "
              f"many as from {t27.spread(some.same_km2)} km2 on")
        print(f"   at 0.05 km2: {t27.spread(some.own_km_km2)} km, "
              f"{t27.spread(some.own_missed_pct, 0)}% of the mapped streams "
              "far from a channel, and "
              f"{t27.spread(some.own_unmapped_pct, 0)}% of the channels far "
              "from a mapped stream")
        fewer = some.least_km_km2 < some[ALL]
        print(f"   what the report suggests gives fewer km than mapped in "
              f"{fewer.sum()}, without the ephemeral ones in "
              f"{(some.least_km_km2 < lasting[some.index]).sum()}; there "
              f"{t27.spread((some.least_km_km2 / some[ALL])[fewer])} of the "
              "km, and far from a channel are "
              f"{t27.spread(some.least_missed_pct[fewer], 0)}% of the mapped "
              "streams")
        known = some[~some.more]
        print(f"   rank correlation, in {len(known)}, of the least area and "
              "the one for as many km as mapped: "
              f"{spearmanr(known.least_km2, known.same_km2)[0]:.2f}")
    few = many[many.least_km_km2 < many[ALL]]
    where = few.case.str.rsplit("_", n=1).str[0].value_counts()
    print(f"these {len(few)} lie in {len(where)} of the "
          f"{many.case.str.rsplit('_', n=1).str[0].nunique()} squares: "
          + ", ".join(f"{place} {count}" for place, count in where.items()))
    few = many[many.smallest_km_km2 < many[ALL]]
    print("the smallest area that passes gives fewer km than mapped in "
          f"{len(few)}: {', '.join(few.case)}")
    other = many[many.more | (many.least_km2 != many.smallest_km2)]
    other = other[other.smallest_km2.notna()]
    print(f"it is another one than what the report suggests in {len(other)}; "
          "the km that it gives there for each km2: "
          f"{t27.spread(other.smallest_km_km2)}, at most "
          + ", ".join(f"{row.smallest_km_km2:.1f} ({row.case}, "
                      f"{row.smallest_km2:g} km2)" for row in
                      other.nlargest(3, "smallest_km_km2").itertuples()))
    bare = many[many[ALL] < 0.5]
    print(f"less than 0.5 km for each km2 is mapped in {len(bare)}: 0.05 km2 "
          f"passes in {bare.own_passes.eq(True).sum()} of them")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("work", type=Path)
    parser.add_argument("configs", type=Path, nargs="*", metavar="CONFIG")
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(partial(fetch, work / "nhd"),
                      sorted({unit for some in UNITS.values()
                              for unit in some})))
    with ProcessPoolExecutor(4) as pool:
        paths = [next(t27.camp_branch(work)),
                 *(path.resolve() for path in args.configs),
                 *(path for some in pool.map(
                     partial(t27.landscape, work),
                     sorted({**t24.HILLS, **t24.OTHERS})) for path in some)]
        table = pd.DataFrame(pool.map(partial(look, work), paths))
    print(table.round(3).to_string(index=False))
    told(table)
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        table.to_csv(args.write / "mapped.csv", index=False,
                     float_format="%.4g", lineterminator="\n")
    good = (table.covered > COVER).all()
    print("ok" if good else "FAILED: the units do not cover every basin")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
