"""The soil depth maps of T13 beside the depths of the soil survey.

    export CB_WORK=~/camp_branch              # as for t13_soil_depth.py,
    export CHI_WORK=~/chiwawa_ef5             # which runs first
    python scripts/acceptance/t13_ssurgo_depth.py [--write FOLDER] [--again]

A comparison only: no map is made from it. For the cells of both basins the
script asks Soil Data Access of the USDA NRCS for the map units of SSURGO,
takes for each cell the map unit at its centre and of that map unit the
component with the largest share, and reads

- the depth to bedrock: the shallowest restriction of that component whose
  kind names bedrock (table corestrictions, columns reskind and resdept_r);
- the depth to the first restrictive layer of any kind;
- the depth to which the component is described: the lower end of its
  deepest horizon (table chorizon, column hzdepb_r).

A component that lists no restriction has none in the depth that is
described, so its soil is at least that deep.

Needs the network (sdmdataaccess.sc.egov.usda.gov). The answers are kept in
$CHI_WORK/ssurgo and read from there the next time; --again asks anew. Forty
cells of each basin are also sent as points, and the map unit that the
service finds for each must be the one of the rasterised polygons.

Exit status 1 if fewer than 36 of the 40 are.
"""

import argparse
import hashlib
import json
import os
import random
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

if "CB_WORK" not in os.environ:
    raise SystemExit("set CB_WORK and CHI_WORK; see the head of this file")

import geopandas as gpd  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
from pyproj import Transformer  # noqa: E402
from rasterio.features import rasterize  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))
sys.path.insert(0, str(HERE))

import t09_camp_branch_flows as cb  # noqa: E402
import t11_chiwawa_flows as chi  # noqa: E402
from common import CHI, WORK  # noqa: E402
from t08_outlets import chiwawa  # noqa: E402

from casewright.grid import RegularGrid  # noqa: E402

SERVICE = "https://sdmdataaccess.sc.egov.usda.gov/Tabular/post.rest"
KEPT = WORK / "ssurgo"
MARGIN = 0.002          # degrees around the basin
POINTS = 40
SEED = 20261227


def ask(sql, again=False):
    """The rows of an answer of Soil Data Access, each a dict."""
    kept = KEPT / (hashlib.sha256(sql.encode()).hexdigest()[:16] + ".json")
    if again or not kept.is_file():
        body = urllib.parse.urlencode({"query": sql,
                                       "format": "JSON+COLUMNNAME"})
        try:
            with urllib.request.urlopen(urllib.request.Request(
                    SERVICE, data=body.encode()), timeout=300) as answer:
                found = answer.read()
        except urllib.error.HTTPError as exc:
            raise SystemExit(f"Soil Data Access: {exc.code} "
                             + exc.read().decode(errors="replace")[:300])
        KEPT.mkdir(parents=True, exist_ok=True)
        kept.write_bytes(found)
    text = kept.read_text()
    table = json.loads(text).get("Table", []) if text.strip() else []
    return [dict(zip(table[0], row)) for row in table[1:]]


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return np.nan


def basins():
    """Each basin: its grid, its mask and its soil depth maps in m."""
    _, grid, mask, _ = chiwawa(CHI / "input")

    def chiwawa_map(path):
        return np.fromfile(path, "<f4").reshape(grid.shape)
    yield "chiwawa", grid, mask, {
        "this package, 2 to 6 m": chiwawa_map(
            chi.OUT / "t13" / "formula" / "soildepth.bin"),
        "PNNL's map": chiwawa_map(CHI / "input" / "soild.bin")}
    with rasterio.open(cb.CLIPPED / "elev_clipped.tif") as src:
        grid = RegularGrid.from_transform(src.crs, src.transform, src.shape)
    mask = np.fromfile(cb.BINS / "mask.bin", "u1").reshape(cb.SHAPE) > 0

    def camp_branch_map(path):
        return np.fromfile(path, "<f4").reshape(cb.SHAPE)
    yield "camp_branch", grid, mask, {
        "this package, 2 to 6 m": camp_branch_map(
            cb.WORK / "t13" / "pyflwdir" / "build" / "soildepth.bin"),
        "the earlier pipeline, 2 to 6 m": camp_branch_map(
            cb.BINS / "soildepth.bin")}


def map_units(grid, mask, again):
    """The key of the SSURGO map unit at the centre of every basin cell, 0
    where there is none; the survey area of each key; and how many of
    POINTS cells get the same key from the service itself."""
    rows, cols = np.nonzero(mask)
    lon, lat = Transformer.from_crs(grid.crs, 4326, always_xy=True).transform(
        *grid.centres(rows, cols))
    west, east = lon.min() - MARGIN, lon.max() + MARGIN
    south, north = lat.min() - MARGIN, lat.max() + MARGIN
    box = (f"geometry::STGeomFromText('POLYGON(({west:.5f} {south:.5f}, "
           f"{east:.5f} {south:.5f}, {east:.5f} {north:.5f}, {west:.5f} "
           f"{north:.5f}, {west:.5f} {south:.5f}))', 4326)")
    found = ask("SELECT mukey, areasymbol, mupolygongeo.STAsText() AS wkt "
                f"FROM mupolygon WHERE mupolygongeo.STIntersects({box}) = 1",
                again)
    if not found:
        raise SystemExit("Soil Data Access has no map unit there")
    shapes = gpd.GeoSeries.from_wkt([row["wkt"] for row in found],
                                    crs=4326).to_crs(grid.crs)
    keys = rasterize(zip(shapes, (int(row["mukey"]) for row in found)),
                     out_shape=grid.shape, transform=grid.transform, fill=0,
                     dtype="int32")
    areas = {int(row["mukey"]): row["areasymbol"] for row in found}

    picked = random.Random(SEED).sample(range(rows.size), POINTS)
    points = ", ".join(
        f"({i}, geometry::Point({lon[i]:.6f}, {lat[i]:.6f}, 4326))"
        for i in picked)
    theirs = {}
    for row in ask("SELECT p.id, m.mukey FROM (VALUES " + points + ") AS "
                   "p(id, g) LEFT JOIN mupolygon m ON "
                   "m.mupolygongeo.STIntersects(p.g) = 1", again):
        theirs.setdefault(int(row["id"]), set()).add(
            int(row["mukey"]) if row["mukey"] else 0)
    same = sum(int(keys[rows[i], cols[i]]) in theirs.get(i, {0})
               for i in picked)
    return keys, areas, same


def components(keys, again):
    """For each map unit its component with the largest share: the depth to
    bedrock, to the first restriction with its kind, and to the end of what
    is described, in m; NaN where there is none."""
    listed = ", ".join(str(key) for key in sorted(keys))
    parts = pd.DataFrame(ask(
        "SELECT mukey, cokey, compname, comppct_r, majcompflag FROM "
        f"component WHERE mukey IN ({listed})", again))
    parts["share"] = parts.comppct_r.map(number)
    parts["major"] = parts.majcompflag == "Yes"
    parts = parts.sort_values(["mukey", "share", "major", "cokey"],
                              ascending=[True, False, False, True])
    largest = parts.drop_duplicates("mukey").set_index("cokey")
    limits = pd.DataFrame(ask(
        "SELECT r.cokey, r.reskind, r.resdept_r FROM component c JOIN "
        "corestrictions r ON r.cokey = c.cokey WHERE c.mukey IN "
        f"({listed})", again), columns=["cokey", "reskind", "resdept_r"])
    limits["depth"] = limits.resdept_r.map(number) / 100
    limits = limits.dropna(subset="depth").sort_values("depth")
    ends = pd.DataFrame(ask(
        "SELECT h.cokey, MAX(h.hzdepb_r) AS bottom FROM component c JOIN "
        f"chorizon h ON h.cokey = c.cokey WHERE c.mukey IN ({listed}) "
        "GROUP BY h.cokey", again), columns=["cokey", "bottom"])
    first = limits.drop_duplicates("cokey").set_index("cokey")
    rock = limits[limits.reskind.str.contains("bedrock", case=False)]
    rock = rock.drop_duplicates("cokey").set_index("cokey")
    table = pd.DataFrame({
        "mukey": largest.mukey.astype(int), "component": largest.compname,
        "share": largest.share,
        "bedrock": rock.depth.reindex(largest.index),
        "restriction": first.depth.reindex(largest.index),
        "kind": first.reskind.reindex(largest.index),
        "described": ends.set_index("cokey").bottom.map(number).reindex(
            largest.index) / 100})
    return table.set_index("mukey")


def row(basin, what, values, cells):
    """One depth in the cells of a basin that have it."""
    there = np.isfinite(values)
    low, middle, high = np.percentile(values[there], (5, 50, 95))
    return {"basin": basin, "depth": what, "cells": int(there.sum()),
            "of_the_basin_pct": f"{100 * there.sum() / cells:.1f}",
            "cells_at_0_m": int((values[there] == 0).sum()),
            "p05_m": f"{low:.2f}", "median_m": f"{middle:.2f}",
            "p95_m": f"{high:.2f}"}


def against(basin, name, depth, what, values):
    """A soil depth map beside one depth of the survey, where it has one."""
    there = np.isfinite(values)
    more = depth[there] - values[there]
    return {"basin": basin, "soil_depth_map": name, "ssurgo_depth": what,
            "cells": int(there.sum()),
            "map_is_deeper_pct": f"{100 * (more > 0).mean():.1f}",
            "median_of_map_minus_ssurgo_m": f"{np.median(more):+.2f}",
            "p05_m": f"{np.percentile(more, 5):+.2f}",
            "p95_m": f"{np.percentile(more, 95):+.2f}"}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    parser.add_argument("--again", action="store_true",
                        help="ask Soil Data Access anew")
    args = parser.parse_args()
    tables = {"ssurgo": [], "ssurgo_against_maps": [], "ssurgo_kinds": [],
              "ssurgo_areas": []}
    failed = []
    for basin, grid, mask, maps in basins():
        keys, areas, same = map_units(grid, mask, args.again)
        if same < 0.9 * POINTS:
            failed.append(f"{basin}: only {same} of {POINTS} cells have the "
                          "map unit that the service finds at their centre")
        inside = keys[mask]
        table = components(set(inside[inside > 0].tolist()), args.again)
        cells = inside.size

        def of_cells(column):
            return table[column].reindex(inside).to_numpy()
        survey = {what: of_cells(column).astype("float64")
                  for column, what in (
                      ("bedrock", "to bedrock"),
                      ("restriction", "to the first restrictive layer"),
                      ("described", "to the end of what is described"))}
        tables["ssurgo"] += [row(basin, f"SSURGO, {what}", values, cells)
                             for what, values in survey.items()]
        for name, depth in maps.items():
            depth = depth[mask].astype("float64")
            tables["ssurgo"].append(
                row(basin, f"soil depth map, {name}", depth, cells))
            tables["ssurgo_against_maps"] += [
                against(basin, name, depth, what, values)
                for what, values in survey.items()]
        kinds = pd.Series(of_cells("kind")).fillna("none listed")
        kinds[inside == 0] = "no map unit"
        depths = pd.Series(of_cells("restriction"))
        for kind, count in kinds.value_counts().items():
            tables["ssurgo_kinds"].append({
                "basin": basin, "first_restrictive_layer": kind,
                "of_the_basin_pct": f"{100 * count / cells:.1f}",
                "median_depth_m": f"{depths[kinds == kind].median():.2f}"
                if depths[kinds == kind].notna().any() else ""})
        versions = {item["areasymbol"]: item for item in ask(
            "SELECT areasymbol, saversion, saverest FROM sacatalog WHERE "
            "areasymbol IN (" + ", ".join(
                f"'{area}'" for area in sorted(set(areas.values()))) + ")",
            args.again)}
        counts = pd.Series(inside[inside > 0]).map(areas).value_counts()
        units = pd.Series(areas)
        share = pd.Series(of_cells("share"))
        tables["ssurgo_areas"] += [{
            "basin": basin, "survey_area": area,
            "of_the_basin_pct": f"{100 * count / cells:.1f}",
            "version": versions[area]["saversion"],
            "established": versions[area]["saverest"],
            "map_units_in_the_basin": int(
                units[units == area].index.isin(inside).sum()),
            "mean_share_of_the_largest_component_pct":
                f"{share[pd.Series(inside).map(areas) == area].mean():.1f}",
            "checked_cells_with_the_same_map_unit": f"{same} of {POINTS}"}
            for area, count in counts.items()]
    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(rows).to_csv(args.write / f"{name}.csv",
                                      index=False, lineterminator="\n")
    print("\n" + ("\n".join(failed) or "the map units are those of the "
                  "service"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
