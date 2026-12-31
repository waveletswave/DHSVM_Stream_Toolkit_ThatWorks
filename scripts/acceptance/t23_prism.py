"""AORC beside PRISM over the Chiwawa basin, for T23.

    (the environment of t23_runs.py, after its `fetch aorc`)
    python scripts/acceptance/t23_prism.py FOLDER

PRISM maps the mean precipitation and temperature of the United States from
stations and the shape of the land. Its means of 30 years are made anew every
ten years, and they do not agree here. The EPA has two of them for the small
catchments of its NHDPlus Version 2.1, in the public domain:

- the mean of 1971 to 2000 in NHDPlus itself, for each catchment;
- the mean of 1991 to 2020 in StreamCat, in its file for Washington, but only
  for all that lies above the end of a reach. What a catchment has of its own
  is what is left of that without the reaches that flow into it.

The files, 633 MB, are fetched once and kept in T23_WORK. To open them takes
py7zr and pyarrow, which the package does not need.

Each cell of the DEM in the basin gets PRISM's numbers for its catchment, and
that of the nearest cell of AORC, which was read with GDAL alone. AORC's is the
mean of the water years 1992 to 2013, so the years are not quite the same.

    prism.csv          for each cell of AORC the three in mm a year, and how
                       many cells of the DEM in the basin it is nearest to
    prism_places.csv   the three in the mean of the basin and at the snow
                       stations, and PRISM for all that lies above the gauge;
                       with the temperatures of PRISM. A station gets every
                       catchment within 100 m of it

Exit status 1 if AORC's mean over the basin is not that of `fetch aorc`.
"""

import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import py7zr
import pyarrow.parquet as pq
from pyproj import Transformer
from rasterio.features import rasterize
from rasterio.transform import from_origin
from shapely import Point

sys.path.insert(0, str(Path(__file__).resolve().parent))

import t15_forcing as t15  # noqa: E402
import t23_runs as runs  # noqa: E402

EPA = "https://dmap-data-commons-ow.s3.amazonaws.com"
STORE = f"{EPA}/NHDPlusV21/Data"
STREAMCAT = (f"{EPA}/data/streamcat/CASTool_State_SC/"
             "WA_CASTool_StreamCatMetrics.parquet")
ARCHIVES = {            # its name here, its address, and what is read of it
    "nhdplus_gages.7z": (
        "NationalData/NHDPlusV21_NationalData_GageLoc_05.7z",
        ("GageLoc.dbf",)),
    "nhdplus_precipitation.7z": (
        "NHDPlusPN/NHDPlusV21_PN_17_VPUAttributeExtension_06.7z",
        ("IncrPrecipMA.txt", "IncrTempMA.txt", "CumTotPrecipMA.txt",
         "CumTotTempMA.txt")),
    "nhdplus_rivers.7z": (
        "NHDPlusPN/NHDPlusV21_PN_17_NHDPlusAttributes_10.7z",
        ("PlusFlow.dbf", "CumulativeArea.dbf")),
    "nhdplus_catchments.7z": (
        "NHDPlusPN/NHDPlusV21_PN_17_NHDPlusCatchment_02.7z",
        ("Catchment.shp", "Catchment.shx", "Catchment.dbf",
         "Catchment.prj"))}
OLD, NEW = "prism_1971_2000", "prism_1991_2020"
PRISM = [f"{mean}_{unit}" for unit in ("mm", "degc") for mean in (OLD, NEW)]
NEAR = 100                              # of a station, in metres
YEARS = runs.LAST - runs.FIRST + 1


def unpacked():
    """The files of the archives that are read: where each of them lies."""
    folder, found = runs.WORK / "nhdplus", {}
    for name, (address, wanted) in ARCHIVES.items():
        if not (runs.WORK / name).exists():
            runs.saved(name, f"{STORE}/{address}")
        with py7zr.SevenZipFile(runs.WORK / name) as archive:
            inside = [path for path in archive.getnames()
                      if Path(path).name in wanted]
            if not all((folder / path).exists() for path in inside):
                archive.extract(folder, targets=inside)
        found |= {Path(path).name: folder / path for path in inside}
    return found


def above_reaches(files):
    """The means of 1991 to 2020 of all that lies above the end of each reach
    in Washington, each times that area in km2, and the area."""
    path = runs.WORK / "streamcat_washington.parquet"
    if not path.exists():
        runs.saved(path.name, STREAMCAT)
    table = pq.read_table(path, columns=[
        "comid", "precip9120ws", "tmean9120ws"]).to_pandas()
    table = table.set_index(table.pop("comid").astype("int64"))
    table.columns = [f"{NEW}_mm", f"{NEW}_degc"]
    area = gpd.read_file(files["CumulativeArea.dbf"], ignore_geometry=True)
    area = area.set_index("ComID")["TotDASqKM"].reindex(table.index)
    return table.mul(area, axis=0).assign(area=area)


def of_catchments(files, above, bounds):
    """The catchments in a part of the map with PRISM's means, precipitation
    in mm a year and temperature in degC; NaN where the EPA has none, or where
    the reaches that flow in do not leave the area of the catchment."""
    table = gpd.read_file(files["Catchment.shp"], bbox=bounds)
    table = table.set_index("FEATUREID")
    for unit, kind, column in (("mm", "Precip", "PrecipV"),
                               ("degc", "Temp", "TempV")):
        found = pd.read_csv(files[f"Incr{kind}MA.txt"], index_col="FeatureID")
        table[f"{OLD}_{unit}"] = found[column] / 100    # it has hundredths
    flow = gpd.read_file(files["PlusFlow.dbf"], ignore_geometry=True)
    flow = flow[flow["TOCOMID"].isin(table.index) & (flow["FROMCOMID"] > 0)]
    into = above.reindex(flow["FROMCOMID"]).set_axis(flow["TOCOMID"])
    own = above.reindex(table.index) - into.groupby(level=0).sum().reindex(
        table.index, fill_value=0)
    lost = own.index.isin(into.index[into.isna().any(axis=1)])
    lost |= ~np.isclose(own["area"], table["AreaSqKM"], atol=0.001)
    for unit in ("mm", "degc"):
        table[f"{NEW}_{unit}"] = (own[f"{NEW}_{unit}"] / own["area"]).mask(
            lost)
    return table


def above_the_gauge(files, above):
    """PRISM's means of all that lies above the gauge: those of its reach."""
    gauges = gpd.read_file(files["GageLoc.dbf"], ignore_geometry=True)
    number = runs.GAUGE[0].removeprefix("USGS-")
    reach, = gauges.loc[gauges["SOURCE_FEA"] == number, "FLComID"]
    found = above.loc[reach] / above.loc[reach, "area"]
    for unit, kind, column in (("mm", "Precip", "PrecipVC"),
                               ("degc", "Temp", "TempVC")):
        found[f"{OLD}_{unit}"] = pd.read_csv(
            files[f"CumTot{kind}MA.txt"], index_col="ComID").loc[
                reach, column] / 100
    return {"place": "above_the_gauge", "catchment": reach, **found[PRISM]}


def of_aorc(basin):
    """The cells of AORC over the basin and at the stations, and their mean
    precipitation in the water years that are compared."""
    lats, lons, _ = runs.basin_cells(basin)
    _, more_lats, more_lons = zip(*runs.STATIONS.values())
    lats, lons = np.append(lats, more_lats), np.append(lons, more_lons)
    start, end = runs.period(runs.FIRST, runs.LAST)
    total = np.zeros(len(lats))
    for year in range(runs.FIRST - 1, runs.LAST + 1):
        hours, rain = runs.aorc_year(year, lats, lons)
        begin = pd.to_datetime(hours - 1 + runs.CLOCK, unit="h")
        total += rain[(begin >= start) & (begin < end)].sum(axis=0)
    return lats, lons, total / YEARS


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    folder, files, basin = Path(sys.argv[1]), unpacked(), t15.Chiwawa()
    lats, lons, aorc = of_aorc(basin)
    above, grid = above_reaches(files), basin.grid
    catchments = of_catchments(files, above, (
        lons.min() - .1, lats.min() - .1, lons.max() + .1, lats.max() + .1)
        ).to_crs(grid.crs)
    inside = np.nonzero(basin.mask)
    own = rasterize(zip(catchments.geometry, range(1, len(catchments) + 1)),
                    basin.mask.shape, transform=from_origin(
                        grid.west, grid.north, grid.dx, grid.dy),
                    dtype="int32")[inside]
    if not own.all():
        raise SystemExit("a cell of the basin lies in no catchment")
    prism = catchments[PRISM].to_numpy()[own - 1]
    known = ~np.isnan(prism).any(axis=1)
    print(f"{(~known).sum()} of the {len(known)} cells of the DEM lie in a "
          "catchment without a number and are left out of PRISM")

    # the cells of AORC in the order of basin_cells
    lon, lat = Transformer.from_crs(grid.crs, 4326, always_xy=True).transform(
        grid.west + (inside[1] + .5) * grid.dx,
        grid.north - (inside[0] + .5) * grid.dy)
    _, nearest, count = np.unique(
        np.rint(np.stack([lat, lon], 1) * 120), axis=0, return_inverse=True,
        return_counts=True)
    size, nearest = len(count), nearest.ravel()[known]
    weight = np.bincount(nearest, minlength=size)
    cells = pd.DataFrame({
        "latitude": lats[:size], "longitude": lons[:size], "dem_cells": count,
        **{name: np.bincount(nearest, prism[known, at], size) / weight
           for at, name in enumerate(PRISM[:2])}, "aorc_mm": aorc[:size]})
    mean = count @ cells["aorc_mm"] / count.sum()
    rows = [{"place": "basin", "aorc_mm": mean,
             **dict(zip(PRISM, prism[known].mean(axis=0)))},
            above_the_gauge(files, above)]
    points = gpd.GeoSeries(
        [Point(lon, lat) for _, lat, lon in runs.STATIONS.values()], crs=4326
        ).to_crs(grid.crs)
    for name, point, here in zip(runs.STATIONS, points, aorc[size:]):
        away = catchments.distance(point)
        rows += [{"place": name, "catchment": number, "metres_away": metres,
                  **catchments.loc[number, PRISM], "aorc_mm": here}
                 for number, metres in away[away < NEAR].sort_values().items()]
    places = pd.DataFrame(rows)[["place", "catchment", "metres_away", *PRISM,
                                 "aorc_mm"]]
    places["catchment"] = places["catchment"].astype("Int64")
    for column in PRISM[:2]:
        places[column.replace("prism", "aorc_of").replace("mm", "pct")] = (
            100 * places["aorc_mm"] / places[column])
    print(places.round(1).to_string(index=False))
    if (~known).sum() > 10 or places[PRISM].isna().any(axis=None):
        raise SystemExit("too many catchments without a number")

    folder.mkdir(parents=True, exist_ok=True)
    cells.round({"latitude": 5, "longitude": 5, "aorc_mm": 1}
                | dict.fromkeys(PRISM[:2], 1)).to_csv(
        folder / "prism.csv", index=False, lineterminator="\n")
    places.round(1).to_csv(folder / "prism_places.csv", index=False,
                           lineterminator="\n")
    days = pd.read_csv(runs.WORK / "aorc_days.csv", index_col="day",
                       parse_dates=True)["basin"]
    start, end = runs.period(runs.FIRST, runs.LAST)
    before = days[(days.index >= start) & (days.index < end)].sum() / YEARS
    if abs(mean / before - 1) > 1e-4:
        raise SystemExit(f"AORC: {mean:.1f} mm a year here, {before:.1f} in "
                         "aorc_days.csv")


if __name__ == "__main__":
    main()
