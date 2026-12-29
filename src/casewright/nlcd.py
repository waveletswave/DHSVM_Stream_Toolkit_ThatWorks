"""The land cover of Annual NLCD, fetched for the grid of a case, and values
of the vegetation table for its classes.

Annual NLCD is the land cover of the conterminous United States in 30 m
cells, one map for every year from 1985 on:

    U.S. Geological Survey (2024): Annual National Land Cover Database (NLCD)
    Collection 1 Science Products. U.S. Geological Survey data release,
    doi:10.5066/P94UXNTS.

The map of a year shows the state that the surface had for the greater part
of it (User Guide LSDS-2103, version 1.2, section 2.1.1). The part under the
grid is asked of the map server of the MRLC consortium, a Web Coverage
Service, and kept in the cache folder (downloads.py). That server has the
newest version of the collection alone and does not name it; in December 2026
that was version 1.2 of the maps of these states, of June 2026.

What the server was seen to do (docs/audit/nlcd_2026_12_27.md), and what
follows from it here:

- For a year it does not have it sends an error in XML with the status 200,
  and for a request without a year the newest map. So the year is looked up
  in what it says about the map before the map is asked for.
- A window that reaches beyond the map comes back squeezed onto the cells
  that were asked for. So the window ends where the map does, and the size
  and the place of an answer are checked.
- The corner of an answer lies up to 1 cm off. What is kept has the corners
  of the map.

DHSVM comes with no values for land cover classes. The table here is put
together from others and calibrated for no basin; the source of each value
goes with it into the case:

    cover, height, trunk space,     the rows for NLCD in the table of the
    albedo and least resistance     Noah land surface model as WRF
    of the stomata                  distributes it (NOAH)
    the least resistance of grass,  the largest conductance of a leaf in
    pasture, herbaceous wetland     Kelliher et al. (1995), turned round
    and crops                       (LEAF)
    leaf area of each month         the table of Noah-MP in WRF (LEAVES), by
                                    way of its classes. Where the stems have
                                    a larger area than the leaves, theirs:
                                    DHSVM stops at an overstory without leaf
                                    area in any month (CheckOut.c:101-107)
    the leaves of deciduous and     the largest leaf area of Noah-MP with the
    mixed forest and of woody       season that was measured in deciduous
    wetland                         forest (SEASON)
    roots                           Jackson et al. (1996), Table 1 (BETA)
    the understory of a forest      PNNL's Chiwawa example (UNDER_A_FOREST);
                                    the tables above have one canopy layer

Every other value is the default that vegetation.py has for every class.

    Brown, L.A., Fernandes, R., Verrelst, J., Morris, H., Djamai, N.,
    Reyes-Munoz, P., Kovacs, D.D., Meier, C. (2025): GROUNDED EO: Data-driven
    Sentinel-2 LAI and FAPAR retrieval using Gaussian processes trained with
    extensive fiducial reference measurements. Remote Sensing of Environment
    326, 114797, doi:10.1016/j.rse.2025.114797. The measurements:
    doi:10.5281/zenodo.14293472, CC BY 4.0.

    Jackson, R.B., Canadell, J., Ehleringer, J.R., Mooney, H.A., Sala, O.E.,
    Schulze, E.D. (1996): A global analysis of root distributions for
    terrestrial biomes. Oecologia 108, 389-411, doi:10.1007/BF00333714.

    Kelliher, F.M., Leuning, R., Raupach, M.R., Schulze, E.D. (1995): Maximum
    conductances for evaporation from global vegetation types. Agricultural
    and Forest Meteorology 73, 1-16, doi:10.1016/0168-1923(94)02178-M.

WRF is in the public domain; its notice is in LICENSES/WRF.txt.

Noah's table gives every kind of herbs a least resistance of 40 s/m, less
than a third of that of its forests, and holds them back with a second
number, for the light, that DHSVM is not given here. What was measured on
leaves is three times as much in grassland, 125 s/m, and twice as much in
crops, 83 s/m. So grassland has the first of the two and crops the second,
rounded; pasture and herbaceous wetland, for which the paper has nothing,
have that of grassland. The forests keep the numbers of Noah, 100 to 140
s/m, where the same paper has 217 for deciduous and 175 for conifer forest.
What other papers and models have for grass, and what other numbers do to the
flow, is in docs/audit/nlcd_2026_12_27.md.

Noah-MP's leaf area of a deciduous forest was put together for a climate model
in 1996 and not measured in a forest. In September it has 34% of the leaves of
June, where 85% were measured. So three classes have the season of 14 sites of
the National Ecological Observatory Network (NEON), whose plots NLCD calls
deciduous forest: that forest, woody wetland, and mixed forest as the mean of
deciduous and evergreen forest, which it is in Noah-MP too. The largest leaf
area of deciduous forest and of woody wetland is still that of Noah-MP, and so
is the area of the stems, 0.4 in winter. The wood of these sites has more, 1.0.
But DHSVM has one number for the rain that a canopy holds back and for what it
transpires, and wood does not transpire: from November to March a canopy of 1.0
that only holds rain back gives off as much water as one of 0.13 to 0.65 that
does both, as the weather and the understory are. The data, the numbers and
what they do to the flow are in docs/audit/leaf_area_2026_12_29.md.

The leaf area is that of the ground under the canopy, in both models. DHSVM
multiplies it by the cover (InitNewMonth.c:124 at e6f333d), and so does
Noah-MP with what the leaves give off (phys/module_sf_noahmplsm.F:3754-3755
and 3959-3962 at v4.3). An understory covers the whole cell in DHSVM
(InitTables.c:531). So the cover that Noah's table has for shrub, grass,
crops and developed land, 0.27 to 0.80, is not used.
"""

import hashlib
import html
import re
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import urlencode
from xml.etree import ElementTree

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.errors import RasterioError
from rasterio.io import MemoryFile
from rasterio.transform import Affine, array_bounds
from rasterio.windows import transform

from casewright.downloads import DownloadError, fetched, kept
from casewright.grid import window_under
from casewright.soil import UNCALIBRATED
from casewright.standard_case import MONTHS, Source

ADDRESS = ("https://www.mrlc.gov/geoserver/"
           "mrlc_Land-Cover-Native_conus_year_data/wcs")
COVERAGE = "Land-Cover-Native_conus_year_data"
VERSION = "Collection 1; the server does not name its version"
LICENCE = "CC0 1.0; the U.S. Geological Survey asks to be cited"
FIRST_YEAR = 1985

# How the map is laid out.
MAP_CRS = CRS.from_epsg(5070)
CELL = 30
MAP = Affine(CELL, 0, -2415585, 0, -CELL, 3314805)
SHAPE = (105000, 160000)
NO_VALUE = 250
KEPT = "land_cover.tif"
GML, WCS = "{http://www.opengis.net/gml}", "{http://www.opengis.net/wcs}"

# ----------------------------- the values ------------------------------
# Columns SHDFAC, RS, ALBEDOMIN, ALBEDOMAX, ZTOPV and ZBOTV of rows of WRF's
# run/VEGPARM.TBL, section NLCD40, at e209f84 (v4.8.1): the share of the cell
# that is green, the least resistance of the stomata in s/m, the albedo with
# the most and with the least green, and the top and the bottom of the
# canopy in m.
NOAH = {
    "Developed Open Space": (0.30, 200.0, 0.20, 0.20, 0.0, 0.0),
    "Developed Low Intensity": (0.27, 200.0, 0.20, 0.20, 0.0, 0.0),
    "Deciduous Forest": (0.80, 125.0, 0.14, 0.17, 20.0, 11.5),
    "Evergreen Forest": (0.95, 140.0, 0.12, 0.12, 17.0, 8.5),
    "Mixed Forest": (0.80, 125.0, 0.17, 0.25, 18.0, 10.0),
    "Shrub/Scrub": (0.70, 300.0, 0.22, 0.30, 0.5, 0.1),
    "Grassland/Herbaceous": (0.80, 40.0, 0.19, 0.23, 0.5, 0.1),
    "Pasture/Hay": (0.80, 40.0, 0.17, 0.23, 0.5, 0.1),
    "Cultivated Crops": (0.80, 40.0, 0.20, 0.25, 0.5, 0.1),
    "Woody Wetland": (0.60, 100.0, 0.14, 0.14, 20.0, 11.5),
    "Emergent Herbaceous Wetland": (0.60, 40.0, 0.12, 0.12, 0.5, 0.1),
}
NOAH_TABLE = "WRF run/VEGPARM.TBL (NLCD40)"
# Columns of WRF's run/MPTABLE.TBL, noahmp_modis_parameters, at v4.3, the
# last version that has the file: leaf area index and stem area index from
# January to December.
LEAVES = {
    "Evergreen Needleleaf Forest": (
        (4.0,) * 12,
        (0.4, 0.4, 0.4, 0.3, 0.4, 0.5, 0.5, 0.6, 0.6, 0.7, 0.6, 0.5)),
    "Deciduous Broadleaf Forest": (
        (0.0, 0.0, 0.3, 1.2, 3.0, 4.7, 4.5, 3.4, 1.2, 0.3, 0.0, 0.0),
        (0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.9, 1.2, 1.6, 1.4, 0.6, 0.4)),
    "Mixed Forests": (
        (2.0, 2.0, 2.2, 2.6, 3.5, 4.3, 4.3, 3.7, 2.6, 2.2, 2.0, 2.0),
        (0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 0.7, 0.8, 1.0, 1.0, 0.5, 0.4)),
    "Open Shrublands": (
        (0.0, 0.0, 0.2, 0.6, 1.5, 2.3, 2.3, 1.7, 0.6, 0.2, 0.0, 0.0),
        (0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.4, 0.6, 0.8, 0.7, 0.3, 0.2)),
    "Grasslands": (
        (0.4, 0.5, 0.6, 0.7, 1.2, 3.0, 3.5, 1.5, 0.7, 0.6, 0.5, 0.4),
        (0.3, 0.3, 0.3, 0.3, 0.3, 0.4, 0.8, 1.3, 1.1, 0.4, 0.4, 0.4)),
    "Permanent wetlands": (
        (0.2, 0.3, 0.3, 0.5, 1.5, 2.9, 3.5, 2.7, 1.2, 0.3, 0.3, 0.2),
        (0.3, 0.3, 0.3, 0.3, 0.3, 0.4, 0.6, 0.9, 0.9, 0.6, 0.4, 0.3)),
    "Croplands": (
        (0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 1.5, 0.0, 0.0, 0.0),
        (0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.4, 0.5, 0.4, 0.3, 0.3, 0.3)),
}
LEAF_TABLE = "WRF run/MPTABLE.TBL (v4.3, MODIS classes)"
# The leaves of three classes from January to December in the place of those
# of LEAVES, and where they come from, for the source of the value. The months
# are computed from what was measured by tests/test_measured_leaf_area.py and
# scripts/acceptance/measured_leaf_area.py.
MEASURED = ("the season measured in deciduous forest at 14 sites of NEON, "
            "Brown et al. (2025)")
SEASON = {
    "deciduous_forest": (
        (0.0, 0.0, 0.0, 1.0, 3.1, 4.7, 4.6, 4.5, 4.0, 2.5, 0.8, 0.1),
        f"from its largest month there and {MEASURED}"),
    "mixed_forest": (
        (2.0, 2.0, 2.0, 2.5, 3.6, 4.4, 4.3, 4.3, 4.0, 3.3, 2.4, 2.1),
        "as the mean of evergreen_forest and deciduous_forest, the second "
        f"with {MEASURED}"),
    "woody_wetland": (
        (0.0, 0.0, 0.0, 0.7, 2.3, 3.5, 3.4, 3.4, 3.0, 1.9, 0.6, 0.1),
        f"from its largest month there and {MEASURED}"),
}
# The largest conductance of a single leaf in mm/s, the mean of what was
# measured on leaves that had water and light enough; with it the least
# resistance of the stomata in s/m, 1000 divided by it; and what the mean is
# of, for the source of the value.
LEAF = {
    "grassland": (8, 125.0, ("temperate grassland, five species, Kelliher et "
                             "al. (1995), Table 1")),
    "crops": (12, 85.0, "crops, Kelliher et al. (1995), page 8"),
}
# Of the roots, 1 - beta^d lie in the upper d cm.
BETA = {
    "temperate deciduous forest": 0.966,
    "temperate coniferous forest": 0.976,
    "temperate grassland": 0.943,
    "sclerophyllous shrubs": 0.964,
    "crops": 0.961,
}
# The understory of TestCase/Chiwawa/INPUT.Chiwawa.Baseline at e6f333d,
# lines 286 to 296.
UNDER_A_FOREST = {"height": 0.5, "lai": [3.0] * MONTHS,
                  "albedo": [0.2] * MONTHS, "minimum_resistance": 200.0}
GRASS = "Grassland/Herbaceous"          # for what has no height in NOAH


@dataclass(frozen=True)
class Cover:
    """A class of the map with vegetation: its rows in NOAH and in LEAVES,
    and those of BETA whose mean its roots have. A ``forest`` has an
    overstory with these values and the understory UNDER_A_FOREST; the other
    classes have an understory with these values and no overstory. ``leaf``
    is the row of LEAF that takes the place of the resistance in NOAH."""

    noah: str
    leaves: str
    roots: tuple
    forest: bool = False
    leaf: str = ""


DECIDUOUS = "temperate deciduous forest",
CONIFERS = "temperate coniferous forest",
MEADOW = "temperate grassland",
# The number of a class on the map and its name in a case.
CLASSES = {
    11: "open_water",
    12: "ice_snow",
    21: "developed_open",
    22: "developed_low",
    23: "developed_medium",
    24: "developed_high",
    31: "barren",
    41: "deciduous_forest",
    42: "evergreen_forest",
    43: "mixed_forest",
    52: "shrub",
    71: "grassland",
    81: "pasture",
    82: "crops",
    90: "woody_wetland",
    95: "herbaceous_wetland",
}
# The classes that are not named here have no canopy.
COVERS = {
    "developed_open": Cover("Developed Open Space", "Grasslands", MEADOW),
    "developed_low": Cover("Developed Low Intensity", "Grasslands", MEADOW),
    "deciduous_forest": Cover("Deciduous Forest",
                              "Deciduous Broadleaf Forest", DECIDUOUS, True),
    "evergreen_forest": Cover("Evergreen Forest",
                              "Evergreen Needleleaf Forest", CONIFERS, True),
    "mixed_forest": Cover("Mixed Forest", "Mixed Forests",
                          DECIDUOUS + CONIFERS, True),
    "shrub": Cover("Shrub/Scrub", "Open Shrublands",
                   ("sclerophyllous shrubs",)),
    "grassland": Cover(GRASS, "Grasslands", MEADOW, leaf="grassland"),
    "pasture": Cover("Pasture/Hay", "Grasslands", MEADOW, leaf="grassland"),
    "crops": Cover("Cultivated Crops", "Croplands", ("crops",),
                   leaf="crops"),
    "woody_wetland": Cover("Woody Wetland", "Permanent wetlands", DECIDUOUS,
                           True),
    "herbaceous_wetland": Cover("Emergent Herbaceous Wetland",
                                "Permanent wetlands", MEADOW,
                                leaf="grassland"),
}


def table(layers):
    """What the tables above give for each class of the map on a soil whose
    ``layers`` have these thicknesses in m: {class: {canopy layer: {value:
    (number or numbers, source)}}}. A class without canopy has no layer."""
    return {name: _canopy(COVERS[name], layers, SEASON.get(name))
            if name in COVERS else {} for name in CLASSES.values()}


def _canopy(item, layers, season):
    """The canopy layers of a class with their values. ``season`` is its row
    of SEASON, if it has one."""
    share, resistance, darkest, brightest, top, bottom = NOAH[item.noah]
    row = f"{item.noah!r} in {NOAH_TABLE}"
    stomata = resistance, f"RS, {row}"
    if item.leaf:
        conductance, resistance, measured = LEAF[item.leaf]
        rounded = "" if conductance * resistance == 1000 else ", rounded"
        stomata = resistance, (
            f"1000 / {conductance}{rounded}: {conductance} mm/s is the mean "
            f"of the largest conductance of a leaf in {measured}")
    leaves, stems = LEAVES[item.leaves]
    area = (f"the larger of LAI and SAI in each month, {item.leaves!r} in "
            f"{LEAF_TABLE}")
    if season:
        leaves, origin = season
        area = ("the larger of LAI and SAI in each month: SAI from "
                f"{item.leaves!r} in {LEAF_TABLE}, LAI {origin}")
    lai = [max(pair) for pair in zip(leaves, stems)]
    height = top, f"ZTOPV, {row}"
    if not top:
        height = NOAH[GRASS][4], (f"ZTOPV, {GRASS!r} in {NOAH_TABLE}, which "
                                  f"has none for {item.noah!r}")
    values = {
        "height": height,
        "lai": (lai, area),
        "albedo": (_albedo(lai, darkest, brightest),
                   "ALBEDOMAX with the least leaf area of the year, "
                   "ALBEDOMIN with the most, in a straight line between "
                   f"them, {row}"),
        "minimum_resistance": stomata,
        "root_fraction": _roots(item.roots, layers),
    }
    if not item.forest:
        return _with_state({"understory": values})
    example = ("PNNL's Chiwawa example (INPUT.Chiwawa.Baseline), the same "
               "under every forest")
    return _with_state({
        "overstory": {
            "cover": (share, f"SHDFAC, {row}"),
            "trunk_space": (round(bottom / top, 3), f"ZBOTV / ZTOPV, {row}"),
            **values},
        "understory": {
            **{name: (value, example)
               for name, value in UNDER_A_FOREST.items()},
            "root_fraction": _roots(MEADOW, layers)}})


def _with_state(canopy):
    """The values with sources that say that they are not calibrated."""
    return {layer: {name: (value, f"{source}; {UNCALIBRATED}")
                    for name, (value, source) in values.items()}
            for layer, values in canopy.items()}


def _albedo(lai, darkest, brightest):
    """The albedo of each month, as Noah takes it from the share of the cell
    that is green (phys/module_sf_noahlsm.F:442-485 at e209f84); here the
    leaf area says how green a month is."""
    least, most = min(lai), max(lai)
    if least == most:
        return [round((darkest + brightest) / 2, 3)] * MONTHS
    return [round(brightest + (darkest - brightest) * (value - least)
                  / (most - least), 3) for value in lai]


def _roots(biomes, layers):
    formula = " and ".join(f"1 - {BETA[name]}^d for {name}"
                           for name in biomes)
    return root_shares(biomes, layers), (
        f"Jackson et al. (1996), Table 1: {formula}, with d in cm, scaled to "
        "the depth of the soil layers" + (
            "; the mean of the two" if len(biomes) > 1 else ""))


def root_shares(biomes, layers):
    """The share of the roots in each of the soil ``layers`` (m), as the mean
    of the ``biomes`` of BETA. The shares add up to 1."""
    depth = 100 * np.cumsum(layers)
    above = [1 - BETA[name]**depth for name in biomes]
    reached = np.mean([share / share[-1] for share in above], axis=0)
    return np.diff(reached.round(3), prepend=0).round(3).tolist()


# ------------------------------ the map --------------------------------
@dataclass(frozen=True)
class LandCover:
    """The numbers of the map under a grid, as a raster file."""

    path: Path
    source: Source


def land_cover(grid, year, cache):
    """The land cover of ``year`` under ``grid``; what is not in the folder
    ``cache`` yet is fetched into it."""
    window = window_under(grid, MAP_CRS, MAP, SHAPE)
    if window is None or (window.height, window.width) == SHAPE:
        raise DownloadError("the grid does not lie on the map of Annual "
                            "NLCD, which covers the conterminous United "
                            "States")
    found = kept(cache, "annual_nlcd", {
        "year": year, "address": ADDRESS, "coverage": COVERAGE,
        "rows": [window.row_off, window.row_off + window.height],
        "columns": [window.col_off, window.col_off + window.width]},
        lambda folder: _fetch(window, year, folder))
    return LandCover(found.folder / KEPT, Source(
        f"Annual NLCD (USGS): the land cover of {year}", VERSION, LICENCE,
        found.record["server"]["address"], found.day,
        found.record["files"][KEPT]))


def _fetch(window, year, folder):
    """Ask the server for ``window`` of the map of ``year`` and write it into
    ``folder``; return what the server said about it."""
    years = _years()
    if year not in years:
        raise DownloadError(
            f"Annual NLCD: the server has no land cover of {year}; it has "
            f"{min(years)} to {max(years)} ({ADDRESS})")
    where = transform(window, MAP)
    bounds = array_bounds(window.height, window.width, where)
    address = _request("GetCoverage", {
        "crs": "EPSG:5070", "bbox": ",".join(f"{v:.0f}" for v in bounds),
        "width": window.width, "height": window.height, "format": "GeoTIFF",
        "time": _time(year)})
    answer = fetched(address)
    wanted = (1, "uint8", NO_VALUE, (window.height, window.width), 5070)
    try:
        with MemoryFile(answer) as file, file.open(driver="GTiff") as src:
            given = (src.count, src.dtypes[0], src.nodata, src.shape,
                     src.crs and src.crs.to_epsg())
            values, place = src.read(1), tuple(src.bounds)
    except RasterioError as exc:
        raise DownloadError(
            f"Annual NLCD: the server sent no land cover of {year} for the "
            f"grid but this: {_words(answer)} ({address})") from exc
    if given != wanted or not np.allclose(place, bounds, rtol=0, atol=0.1):
        raise DownloadError(
            "Annual NLCD: the server sent another map than it was asked "
            f"for: {given} within {place}, not {wanted} within {bounds} "
            f"({address})")
    unknown = sorted(set(np.unique(values).tolist()) - {NO_VALUE, *CLASSES})
    if unknown:
        raise DownloadError(
            f"Annual NLCD: the land cover of {year} holds "
            + ", ".join(map(str, unknown)) + ", which is no class of the "
            f"map ({address})")
    with rasterio.open(
            folder / KEPT, "w", driver="GTiff", count=1,
            height=window.height, width=window.width, dtype="uint8",
            nodata=NO_VALUE, crs=MAP_CRS, transform=where,
            compress="deflate") as out:
        out.write(values, 1)
        out.set_band_description(1, f"land cover of {year}")
    return {"years": [min(years), max(years)], "address": address,
            "bytes": len(answer),
            "sha256": hashlib.sha256(answer).hexdigest()}


def _years():
    """The years that the server has, after a look at how it lays out the
    map: on another one it would give the nearest of its cells for those that
    are asked of it, without a word."""
    answer = fetched(_request("DescribeCoverage", {}))
    try:
        said = ElementTree.fromstring(answer)
        grid = said.find(f".//{GML}RectifiedGrid")
        layout = [float(number) for tag in ("low", "high", "pos",
                                            "offsetVector")
                  for item in grid.iter(GML + tag)
                  for number in item.text.split()]
        crs = grid.get("srsName")
        times = {item.text for item
                 in said.find(f".//{WCS}temporalDomain")}
        years = [year for year in (int(text[:4]) for text in times)
                 if _time(year) in times]
    except (ElementTree.ParseError, AttributeError, TypeError,
            ValueError) as exc:
        raise DownloadError(f"{ADDRESS}: what the server says about "
                            f"{COVERAGE} cannot be read: {_words(answer)}"
                            ) from exc
    middle = MAP.c + CELL / 2, MAP.f - CELL / 2         # of the first cell
    if crs != "EPSG:5070" or not years or layout != [
            0, 0, SHAPE[1] - 1, SHAPE[0] - 1, *middle, CELL, 0, 0, -CELL]:
        raise DownloadError(f"{ADDRESS}: {COVERAGE} is not laid out as this "
                            "version of casewright knows it")
    return years


def _request(name, more):
    return f"{ADDRESS}?" + urlencode({
        "service": "WCS", "version": "1.0.0", "request": name,
        "coverage": COVERAGE, **more})


def _time(year):
    """How the server names the map of a year."""
    return f"{year}-01-01T00:00:00.000Z"


def _words(answer):
    """What an answer says that is no map: its text without the tags, on one
    line and not all of it."""
    text = html.unescape(re.sub(
        r"<[^>]*>", " ", answer[:4000].decode("utf-8", "replace")))
    return " ".join("".join(
        c if c.isprintable() else " " for c in text).split())[:200]
