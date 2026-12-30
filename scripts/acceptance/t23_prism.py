"""AORC beside PRISM over the Chiwawa basin, for T23.

    (the environment of t23_runs.py, after its `fetch aorc`)
    python scripts/acceptance/t23_prism.py FOLDER

PRISM maps the mean precipitation and temperature of the United States from
stations and the shape of the land. The EPA's NHDPlus Version 2.1 has PRISM's
means of 1971 to 2000 for each of its small catchments, and for all that lies
above the end of a reach. Its three archives, 468 MB in the public domain, are
fetched once and kept in T23_WORK. To open them takes py7zr, which the package
does not need.

Each cell of the DEM in the basin gets PRISM's number for its catchment, and
that of the nearest cell of AORC, which was read with GDAL alone. AORC's is the
mean of the water years 1992 to 2013, so the years of the two are not the same.

    prism.csv          for each cell of AORC the two in mm a year, and how
                       many cells of the DEM in the basin it is nearest to
    prism_places.csv   the two in the mean of the basin and at the three snow
                       stations, and PRISM for all that lies above the gauge;
                       with the temperature of PRISM

Exit status 1 if AORC's mean over the basin is not that of `fetch aorc`.
"""

import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import py7zr
from pyproj import Transformer
from rasterio.features import rasterize
from rasterio.transform import from_origin
from shapely import Point

sys.path.insert(0, str(Path(__file__).resolve().parent))

import t15_forcing as t15  # noqa: E402
import t23_runs as runs  # noqa: E402

STORE = "https://dmap-data-commons-ow.s3.amazonaws.com/NHDPlusV21/Data"
ARCHIVES = {            # its name here, its address, and what is read of it
    "nhdplus_gages.7z": (
        "NationalData/NHDPlusV21_NationalData_GageLoc_05.7z",
        ("GageLoc.dbf",)),
    "nhdplus_precipitation.7z": (
        "NHDPlusPN/NHDPlusV21_PN_17_VPUAttributeExtension_06.7z",
        ("IncrPrecipMA.txt", "IncrTempMA.txt", "CumTotPrecipMA.txt",
         "CumTotTempMA.txt")),
    "nhdplus_catchments.7z": (
        "NHDPlusPN/NHDPlusV21_PN_17_NHDPlusCatchment_02.7z",
        ("Catchment.shp", "Catchment.shx", "Catchment.dbf",
         "Catchment.prj"))}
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


def of_catchments(files, bounds):
    """The catchments in a part of the map, with PRISM's precipitation, mm a
    year, and temperature, degC. The tables have hundredths of both."""
    table = gpd.read_file(files["Catchment.shp"], bbox=bounds)
    for name, kind, column in (("rain", "Precip", "PrecipV"),
                               ("warmth", "Temp", "TempV")):
        found = pd.read_csv(files[f"Incr{kind}MA.txt"],
                            index_col="FeatureID")[column]
        table[name] = found.reindex(table["FEATUREID"]).to_numpy() / 100
    if table[["rain", "warmth"]].isna().any(axis=None):
        raise SystemExit("a catchment without a number")
    return table


def above_the_gauge(files):
    """PRISM's precipitation and temperature of all that lies above the
    gauge: those of its reach in the EPA's means along the rivers."""
    gauges = gpd.read_file(files["GageLoc.dbf"], ignore_geometry=True)
    number = runs.GAUGE[0].removeprefix("USGS-")
    reach, = gauges.loc[gauges["SOURCE_FEA"] == number, "FLComID"]
    return [pd.read_csv(files[f"CumTot{kind}MA.txt"], index_col="ComID").loc[
        reach, column] / 100 for kind, column in (("Precip", "PrecipVC"),
                                                  ("Temp", "TempVC"))]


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
    catchments = of_catchments(files, (lons.min() - .1, lats.min() - .1,
                                       lons.max() + .1, lats.max() + .1))
    grid = basin.grid
    shapes = catchments.to_crs(grid.crs).geometry
    inside = np.nonzero(basin.mask)
    own = rasterize(zip(shapes, range(1, len(shapes) + 1)), basin.mask.shape,
                    transform=from_origin(grid.west, grid.north, grid.dx,
                                          grid.dy), dtype="int32")[inside]
    if not own.all():
        raise SystemExit("a cell of the basin lies in no catchment")
    rain, warmth = (catchments[name].to_numpy()[own - 1]
                    for name in ("rain", "warmth"))

    # the cells of AORC in the order of basin_cells
    lon, lat = Transformer.from_crs(grid.crs, 4326, always_xy=True).transform(
        grid.west + (inside[1] + .5) * grid.dx,
        grid.north - (inside[0] + .5) * grid.dy)
    _, nearest, count = np.unique(
        np.rint(np.stack([lat, lon], 1) * 120), axis=0, return_inverse=True,
        return_counts=True)
    nearest, size = nearest.ravel(), len(count)
    cells = pd.DataFrame({
        "latitude": lats[:size], "longitude": lons[:size], "dem_cells": count,
        "prism_mm": np.bincount(nearest, rain) / count,
        "aorc_mm": aorc[:size]})
    share = count / count.sum()
    rows = [("basin", rain.mean(), warmth.mean(), share @ cells["aorc_mm"]),
            ("above_the_gauge", *above_the_gauge(files), np.nan)]
    for (name, (_, *place)), here in zip(runs.STATIONS.items(), aorc[size:]):
        there, = catchments[catchments.contains(Point(place[::-1]))].index
        rows.append((name, *catchments.loc[there, ["rain", "warmth"]], here))
    places = pd.DataFrame(rows, columns=["place", "prism_mm", "prism_degc",
                                         "aorc_mm"])
    places["aorc_of_prism_pct"] = 100 * places["aorc_mm"] / places["prism_mm"]
    print(places.round(1).to_string(index=False))

    folder.mkdir(parents=True, exist_ok=True)
    cells.round({"latitude": 5, "longitude": 5, "prism_mm": 1, "aorc_mm": 1}
                ).to_csv(folder / "prism.csv", index=False,
                         lineterminator="\n")
    places.round(1).to_csv(folder / "prism_places.csv", index=False,
                           lineterminator="\n")
    days = pd.read_csv(runs.WORK / "aorc_days.csv", index_col="day",
                       parse_dates=True)["basin"]
    start, end = runs.period(runs.FIRST, runs.LAST)
    before = days[(days.index >= start) & (days.index < end)].sum() / YEARS
    if abs(rows[0][-1] / before - 1) > 1e-4:
        raise SystemExit(f"AORC: {rows[0][-1]:.1f} mm a year here, "
                         f"{before:.1f} in aorc_days.csv")


if __name__ == "__main__":
    main()
