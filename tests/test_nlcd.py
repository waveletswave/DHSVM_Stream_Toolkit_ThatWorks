"""Annual NLCD: the values of its classes, the part of the map under a grid,
and what is refused. A server on this computer stands in for the real one."""

import copy
import json
import re
from pathlib import Path
from urllib.parse import parse_qsl

import numpy as np
import pytest
import rasterio
import yaml
from pyproj import Transformer
from rasterio.crs import CRS
from rasterio.io import MemoryFile
from rasterio.transform import Affine
from test_config import changed, problems
from test_dhsvm_input import camp_branch, settled
from test_downloads import Server
from test_routing import make_grid
from test_soil import SOIL, camp_branch_grid, class_raster, soiled, with_soil
from test_standard_case import same
from test_vegetation import BURN, CHIWAWA, as_configured

from casewright import downloads, nlcd
from casewright.cli import main
from casewright.config import parse_config
from casewright.downloads import DownloadError
from casewright.grid import RegularGrid
from casewright.nlcd import (CLASSES, LEAVES, NOAH, land_cover, root_shares,
                             table)
from casewright.standard_case import (layer_values, read_case,
                                      vegetation_class_problems)
from casewright.vegetation import (VegetationError, add_vegetation,
                                   build_classes, uncalibrated,
                                   uncalibrated_notes)

FIXTURES = Path(__file__).parent / "fixtures"
LAYERS = (0.1, 0.3, 0.6)
BOTH, LOW, BARE = ("overstory", "understory"), ("understory",), ()
WEST, NORTH, CELL = -2415585, 3314805, 30       # of the map, EPSG:5070
NONE = 250


# ----------------------------- the values ------------------------------
def noah_rows():
    """The land cover rows of WRF's VEGPARM.TBL, {name: {column: number}}."""
    lines = (FIXTURES / "wrf" / "VEGPARM_NLCD40.TBL").read_text().splitlines()
    columns = lines[2].split("'")[1].split()
    rows = {}
    for line in lines[3 + 20:]:     # rows 21 to 40 are the classes of NLCD
        numbers, name, _ = line.split("'")
        rows[name] = dict(zip(columns, map(float,
                                           numbers.split(",")[1:-1])))
    return rows


def leaf_rows():
    """LAI and SAI by month of WRF's MPTABLE.TBL, {name: (LAI, SAI)}."""
    text = (FIXTURES / "wrf" / "MPTABLE_MODIS_LAI.TBL").read_text()
    names = re.findall(r"(?m)^! \d+,?\s+'([^']+)'", text)
    months = {kind: [[float(v) for v in row.split(",")[:20]] for row
                     in re.findall(rf"(?m)^ {kind}_\w+ =(.*)$", text)]
              for kind in ("LAI", "SAI")}
    assert len(names) == 20 and all(len(v) == 12 for v in months.values())
    return {name: tuple(tuple(month[i] for month in months[kind])
                        for kind in ("LAI", "SAI"))
            for i, name in enumerate(names)}


def test_the_numbers_are_those_of_wrf():
    noah, leaves = noah_rows(), leaf_rows()
    assert len(noah) == 20
    for name, row in NOAH.items():
        assert row == tuple(noah[name][column] for column in (
            "SHDFAC", "RS", "ALBEDOMIN", "ALBEDOMAX", "ZTOPV", "ZBOTV")), name
    for name, months in LEAVES.items():
        assert months == leaves[name], name


def test_the_classes_of_the_map():
    # the legend of Annual NLCD for the conterminous United States
    assert list(CLASSES) == [11, 12, 21, 22, 23, 24, 31, 41, 42, 43, 52, 71,
                             81, 82, 90, 95]
    found = table(LAYERS)
    assert list(found) == list(CLASSES.values())
    assert len(set(found)) == 16
    # DHSVM takes a class whose name starts with glacier for ice
    assert not any(name.startswith("glacier") for name in found)
    canopies = {name: tuple(layers) for name, layers in found.items()}
    assert canopies == {
        "open_water": BARE, "ice_snow": BARE, "developed_open": LOW,
        "developed_low": LOW, "developed_medium": BARE,
        "developed_high": BARE, "barren": BARE, "deciduous_forest": BOTH,
        "evergreen_forest": BOTH, "mixed_forest": BOTH, "shrub": LOW,
        "grassland": LOW, "pasture": LOW, "crops": LOW,
        "woody_wetland": BOTH, "herbaceous_wetland": LOW}


def values(name, layer, layers=LAYERS):
    return {value: number for value, (number, source)
            in table(layers)[name][layer].items()}


def test_the_values_of_a_deciduous_forest():
    over = values("deciduous_forest", "overstory")
    assert set(over) == {"cover", "height", "trunk_space", "lai", "albedo",
                         "minimum_resistance", "root_fraction"}
    assert (over["cover"], over["height"], over["minimum_resistance"]) == (
        0.8, 20.0, 125.0)
    assert over["trunk_space"] == 0.575             # 11.5 m of 20 m
    # without leaves the stems count; how the leaves come and go was
    # measured (test_measured_leaf_area.py)
    assert over["lai"] == [0.4, 0.4, 0.4, 1.0, 3.1, 4.7, 4.6, 4.5, 4.0, 2.5,
                           0.8, 0.4]
    # brightest with the least leaf area, darkest with the most, and
    # between them in a straight line: 0.17 - 0.03 x 2.7 / 4.3 in May
    assert over["albedo"][:3] == [0.17] * 3 and over["albedo"][5] == 0.14
    assert over["albedo"][4] == 0.151
    # below it the understory of PNNL's Chiwawa example, value for value
    written = as_configured(CHIWAWA)["understory"]
    under = values("deciduous_forest", "understory")
    assert (under["height"], under["minimum_resistance"]) == (
        written["height"], written["minimum_resistance"]) == (0.5, 200.0)
    assert under["lai"] == [written["lai"]] * 12 == [3.0] * 12
    assert under["albedo"] == [written["albedo"]] * 12 == [0.2] * 12
    assert "cover" not in under and "trunk_space" not in under


def test_the_values_of_the_other_classes():
    evergreen = values("evergreen_forest", "overstory")
    # the same in every month
    assert evergreen["lai"] == [4.0] * 12
    assert evergreen["albedo"] == [0.12] * 12
    assert (evergreen["cover"], evergreen["trunk_space"]) == (0.95, 0.5)
    mixed = values("mixed_forest", "overstory")
    assert mixed["lai"] == [2.0, 2.0, 2.0, 2.5, 3.6, 4.4, 4.3, 4.3, 4.0, 3.3,
                            2.4, 2.1]
    assert (max(mixed["albedo"]), min(mixed["albedo"])) == (0.25, 0.17)
    assert mixed["trunk_space"] == 0.556            # 10 m of 18 m
    wetland = values("woody_wetland", "overstory")
    assert wetland["lai"] == [0.3, 0.3, 0.3, 0.7, 2.3, 3.5, 3.4, 3.4, 3.0,
                              1.9, 0.6, 0.3]
    assert values("woody_wetland", "understory") == values(
        "deciduous_forest", "understory")
    shrub = values("shrub", "understory")
    assert (shrub["height"], shrub["minimum_resistance"]) == (0.5, 300.0)
    assert shrub["lai"] == [0.2, 0.2, 0.2, 0.6, 1.5, 2.3, 2.3, 1.7, 0.8, 0.7,
                            0.3, 0.2]
    grass = values("grassland", "understory")
    assert grass["lai"] == [0.4, 0.5, 0.6, 0.7, 1.2, 3.0, 3.5, 1.5, 1.1, 0.6,
                            0.5, 0.4]
    assert values("crops", "understory")["lai"] == [
        0.3, 0.3, 0.3, 0.3, 1.0, 2.0, 3.0, 3.0, 1.5, 0.3, 0.3, 0.3]
    # Noah's table has no height for developed land: that of grass
    for name in ("developed_open", "developed_low"):
        lawn = values(name, "understory")
        assert lawn["lai"] == grass["lai"] and lawn["height"] == 0.5
        assert lawn["minimum_resistance"] == 200.0
        assert lawn["albedo"] == [0.2] * 12


def test_herbs_have_the_resistance_of_a_leaf():
    """Noah has 40 s/m for all of them, a third of what was measured."""
    found = {name: layers["overstory" if len(layers) == 2 else "understory"][
        "minimum_resistance"] for name, layers in table(LAYERS).items()
        if layers}
    # 8 mm/s in temperate grassland and 12 in crops
    assert {name: number for name, (number, source) in found.items()
            if "Kelliher et al. (1995)" in source} == {
        "grassland": 125.0, "pasture": 125.0, "herbaceous_wetland": 125.0,
        "crops": 85.0}
    # the source says on what plants it was measured, for pasture and
    # wetland as well: on neither of the two themselves
    for name in ("grassland", "pasture", "herbaceous_wetland"):
        assert found[name][1] == (
            "1000 / 8: 8 mm/s is the mean of the largest conductance of a "
            "leaf in temperate grassland, five species, Kelliher et al. "
            "(1995), Table 1; not calibrated")
    assert found["crops"][1] == (
        "1000 / 12, rounded: 12 mm/s is the mean of the largest conductance "
        "of a leaf in crops, Kelliher et al. (1995), page 8; not calibrated")
    # the others have that of Noah's table as before
    assert {name: number for name, (number, source) in found.items()
            if source.startswith("RS, ")} == {
        "developed_open": 200.0, "developed_low": 200.0,
        "deciduous_forest": 125.0, "evergreen_forest": 140.0,
        "mixed_forest": 125.0, "shrub": 300.0, "woody_wetland": 100.0}
    for conductance, resistance, _ in nlcd.LEAF.values():
        assert resistance == pytest.approx(1000 / conductance, rel=0.025)


def test_leaf_area_is_within_bounds():
    for name, layers in table(LAYERS).items():
        for layer, given in layers.items():
            lai = given["lai"][0]
            # DHSVM stops at an overstory with 0 in any month
            assert len(lai) == 12 and min(lai) > 0 and max(lai) <= 8, name


def test_where_the_roots_are():
    """Jackson et al. (1996): 1 - beta^d of the roots lie above d cm."""
    whole = 1 - 0.966**100
    deciduous = values("deciduous_forest", "overstory")["root_fraction"]
    assert deciduous == pytest.approx([
        (1 - 0.966**10) / whole, (0.966**10 - 0.966**40) / whole,
        (0.966**40 - 0.966**100) / whole], abs=6e-4)
    assert deciduous == [0.302, 0.472, 0.226]
    evergreen = values("evergreen_forest", "overstory")["root_fraction"]
    # the mixed forest has the mean of the two
    assert values("mixed_forest", "overstory")["root_fraction"] == \
        pytest.approx(np.mean([deciduous, evergreen], axis=0), abs=1e-3)
    # grass keeps its roots highest up, conifers lowest down
    top = {name: layers[tuple(layers)[0]]["root_fraction"][0][0]
           for name, layers in table(LAYERS).items() if layers}
    assert max(top, key=top.get) in ("grassland", "pasture",
                                     "herbaceous_wetland", "developed_open",
                                     "developed_low")
    assert min(top, key=top.get) == "evergreen_forest"
    assert values("deciduous_forest", "understory")["root_fraction"] == \
        values("grassland", "understory")["root_fraction"]


@pytest.mark.parametrize("layers", [
    LAYERS, (0.06, 0.13, 0.21), (0.2, 0.6, 1.1), (0.5,), (0.05,) * 7,
    (0.001, 0.999), (1.0, 2.0, 3.0, 4.0)])
def test_the_shares_of_the_roots_add_up(layers):
    for name, canopy in table(layers).items():
        for layer, given in canopy.items():
            shares = given["root_fraction"][0]
            assert len(shares) == len(layers) and min(shares) >= 0
            assert sum(shares) == pytest.approx(1, abs=1e-12), (name, layer)
            assert all(type(v) is float for v in shares)


def test_roots_of_two_kinds():
    grass, = (root_shares(("temperate grassland",), LAYERS),)
    assert root_shares(("temperate grassland",) * 2, LAYERS) == grass


# ------------------------ classes from the table -----------------------
def made(names, layers=LAYERS, **given):
    found, wrong = build_classes(
        {name: "vegetation.map" for name in names}, len(layers),
        table=table(layers), **given)
    assert not wrong, wrong
    return found


def test_every_value_of_a_class_has_its_source():
    found = made(CLASSES.values())
    assert [item.name for item in found] == list(CLASSES.values())
    said = {}
    for item in found:
        assert vegetation_class_problems(item, 3) == []
        for layer in item.canopy:
            for value in layer_values(layer):
                text = item.sources[layer][value]
                assert text.endswith("; not calibrated"), (item.name, value)
                said[item.name, layer, value] = text
        # all of them are defaults, and the build says so
        assert uncalibrated((item,)) == ({} if not item.canopy else {
            item.name: {layer: list(layer_values(layer))
                        for layer in item.canopy}})
    over = "deciduous_forest", "overstory"
    assert said[*over, "cover"].startswith("SHDFAC, 'Deciduous Forest' in ")
    assert "run/VEGPARM.TBL" in said[*over, "height"]
    assert said[*over, "lai"] == (
        "the larger of LAI and SAI in each month: SAI from 'Deciduous "
        "Broadleaf Forest' in WRF run/MPTABLE.TBL (v4.3, MODIS classes), LAI "
        "from its largest month there and the season measured in deciduous "
        "forest at 14 sites of NEON, Brown et al. (2025); not calibrated")
    assert said["mixed_forest", "overstory", "lai"] == (
        "the larger of LAI and SAI in each month: SAI from 'Mixed Forests' in "
        "WRF run/MPTABLE.TBL (v4.3, MODIS classes), LAI as the mean of "
        "evergreen_forest and deciduous_forest, the second with the season "
        "measured in deciduous forest at 14 sites of NEON, Brown et al. "
        "(2025); not calibrated")
    assert said["shrub", "understory", "lai"] == (
        "the larger of LAI and SAI in each month, 'Open Shrublands' in WRF "
        "run/MPTABLE.TBL (v4.3, MODIS classes); not calibrated")
    assert "Jackson et al. (1996)" in said[*over, "root_fraction"]
    assert "0.966^d" in said[*over, "root_fraction"]
    assert "PNNL's Chiwawa example" in said[*over, "rpc"]
    assert "PNNL's Chiwawa example" in said[over[0], "understory", "lai"]
    # what does not come from the row of the class itself is named
    assert "Grassland/Herbaceous" in said["developed_low", "understory",
                                          "height"]
    # one line for all of them, not one for each
    assert uncalibrated_notes(found) == [
        "note: vegetation classes developed_open, developed_low, "
        "deciduous_forest, evergreen_forest, mixed_forest, shrub, grassland, "
        "pasture, crops, woody_wetland, herbaceous_wetland: every value is a "
        "default of the package, not calibrated for this basin"]
    assert uncalibrated_notes(found[10:11]) == [
        "note: vegetation class shrub: every value is a default of the "
        "package, not calibrated for this basin"]


def test_own_values_come_before_the_table():
    lai = [0.7, 0.7, 1.0, 1.7, 2.1, 2.1, 2.1, 2.1, 1.7, 1.4, 1.0, 0.7]
    forest, shrub, rock = made(
        ("deciduous_forest", "shrub", "barren"), classes={
            "deciduous_forest": {"source": "plots", "overstory": {
                "lai": lai, "cover": 0.9}}},
        every_class={"source": "survey", "overstory": {"cover": 0.7},
                     "understory": {"albedo": 0.18}})
    # the class needs no canopy of its own: the table names it
    assert forest.canopy == BOTH and shrub.canopy == LOW
    over, under = forest.values["overstory"], forest.values["understory"]
    assert over["lai"] == lai and over["cover"] == 0.9
    assert forest.sources["overstory"]["cover"] == "plots"
    assert under["albedo"] == [0.18] * 12 == shrub.values["understory"][
        "albedo"]
    assert shrub.sources["understory"]["albedo"] == "survey"
    # the rest is as in the table
    assert over["height"] == 20.0
    assert forest.sources["overstory"]["height"].startswith("ZTOPV, ")
    assert rock.canopy == () and rock.values == {}
    notes = uncalibrated_notes((forest, shrub, rock))
    assert len(notes) == 2 and notes[0].startswith(
        "note: vegetation class deciduous_forest: defaults of the package, "
        "not calibrated for this basin: overstory trunk_space, ")


def test_a_class_may_get_another_canopy():
    shrub = values("shrub", "understory")
    thin, bush, park = made(
        ("deciduous_forest", "shrub", "developed_high"), classes={
            "deciduous_forest": {"canopy": ["overstory"]},
            "shrub": {"canopy": [], "source": "burned in 2016"},
            "developed_high": {"canopy": ["understory"], "understory": {
                "height": 0.5, "lai": 2.0, "albedo": 0.2,
                "minimum_resistance": 40, "root_fraction": [1, 0, 0]}}})
    assert thin.canopy == ("overstory",) and set(thin.values) == {
        "overstory"}
    assert bush.canopy == () and shrub["lai"][5] == 2.3
    assert park.values["understory"]["lai"] == [2.0] * 12
    # a layer that the table does not have needs its values from the user
    found, wrong = build_classes(
        {"shrub": "vegetation.map"}, 3, table=table(LAYERS), classes={
            "shrub": {"canopy": ["overstory", "understory"]}})
    assert found == () and wrong == [(
        "vegetation.classes.shrub.overstory", "cover, trunk_space, height, "
        "lai, albedo, minimum_resistance, root_fraction are missing; they "
        "have no default")]
    # and a class of the map has the name it has there
    found, wrong = build_classes(
        {"shrub": "vegetation.map"}, 3, table=table(LAYERS),
        classes={"shrubs": {"canopy": []}})
    assert wrong == [("vegetation.classes.shrubs",
                      "is not a class of this case, which has shrub")]


# --------------------------- from the server ---------------------------
class MapServer(Server):
    """Answers as the map server of MRLC did on 2026-12-27. ``maps`` has for
    a year the function that gives the numbers of the map for rows and
    columns. What it cannot serve it says in XML, with the status 200."""

    def __init__(self, maps):
        super().__init__(FIXTURES / "mrlc")
        self.maps = maps
        self.description = (self.folder / "DescribeCoverage.xml").read_text()
        self.other = {}         # how an answer differs from what was asked

    @property
    def address(self):
        return super().address + "geoserver/wcs"

    def found(self, address, asked):
        ask = dict(parse_qsl(address.query))
        if (ask["service"], ask["version"], ask["coverage"]) != (
                "WCS", "1.0.0", "Land-Cover-Native_conus_year_data"):
            return 404, {}, b""
        if ask["request"] == "DescribeCoverage":
            return 200, {"Content-Type": "application/xml"}, \
                self.description.encode()
        assert ask["request"] == "GetCoverage"
        assert (ask["crs"], ask["format"]) == ("EPSG:5070", "GeoTIFF")
        west, south, east, north = map(float, ask["bbox"].split(","))
        width, height = int(ask["width"]), int(ask["height"])
        year, rest = ask["time"].split("-", 1)
        assert rest == "01-01T00:00:00.000Z"
        if int(year) not in self.maps:
            return 200, {"Content-Type": "application/xml"}, (
                self.folder / "no_data.xml").read_bytes()
        # whole cells of the map: what lies between them is not on it
        row, col = (NORTH - north) / CELL, (west - WEST) / CELL
        assert row == int(row) >= 0 and col == int(col) >= 0
        assert (east - west, north - south) == (width * CELL, height * CELL)
        content = self.maps[int(year)](
            int(row) + np.arange(height)[:, None],
            int(col) + np.arange(width)[None, :])
        # its cells are not quite 30 m, and its corner lies 8 mm off
        profile = dict(
            driver="GTiff", count=1, height=height, width=width,
            dtype="uint8", nodata=NONE, crs=CRS.from_epsg(5070),
            transform=Affine(29.99999998497078, 0, west - 0.001, 0,
                             -30.000000097427982, north + 0.0078))
        profile.update(self.other)
        content = np.broadcast_to(content, (height, width))[
            :profile["height"], :profile["width"]]
        with MemoryFile() as file:
            with file.open(**profile) as dst:
                dst.write(content.astype(profile["dtype"]), 1)
            return 200, {"Content-Type": "image/tiff"}, bytes(
                file.getbuffer())


def place_of(grid):
    """Row and column of the map, with fractions, of each cell centre."""
    x, y = Transformer.from_crs(grid.crs, 5070, always_xy=True).transform(
        *grid.centres(*np.indices(grid.shape)))
    return (NORTH - y) / CELL, (x - WEST) / CELL


def patches(rows, cols):
    """A map on which every cell differs from its neighbours."""
    return np.array([41, 43, 52, 71, 90])[(rows + 2 * cols) % 5]


def later(rows, cols):
    """The same map after two of its classes became a third."""
    now = patches(rows, cols)
    return np.where((now == 41) | (now == 43), 71, now)


@pytest.fixture
def server(monkeypatch):
    monkeypatch.setattr(downloads, "WAIT", 0)
    with MapServer({2015: patches, 2017: later}) as running:
        monkeypatch.setattr(nlcd, "ADDRESS", running.address)
        yield running


def test_the_part_of_the_map_under_a_grid(server, tmp_path):
    grid = make_grid((60, 50), 30.0)
    found = land_cover(grid, 2015, tmp_path / "cache")
    with rasterio.open(found.path) as src:
        numbers, where = src.read(1), src.transform
        assert (src.count, src.dtypes, src.nodata) == (1, ("uint8",), NONE)
        assert src.crs.to_epsg() == 5070
    # whole cells of the map, on its own corners: those under the grid and
    # two around it
    row, col = place_of(grid)
    first, left = (NORTH - where.f) / CELL, (where.c - WEST) / CELL
    assert first == int(first) and left == int(left)
    assert (where.a, where.b, where.d, where.e) == (CELL, 0, 0, -CELL)
    for start, count, place in ((first, numbers.shape[0], row),
                                (left, numbers.shape[1], col)):
        assert 1 < place.min() - start < 4
        assert 1 < start + count - place.max() < 4
    rows, cols = np.indices(numbers.shape)
    assert (numbers == patches(rows + int(first), cols + int(left))).all()
    # the server is asked what it has, and then once for the map
    assert [dict(parse_qsl(path.partition("?")[2]))["request"]
            for _, path in server.asked] == ["DescribeCoverage",
                                             "GetCoverage"]


def test_the_year_is_part_of_the_request(server, tmp_path):
    grid = make_grid((20, 20), 30.0)
    first = land_cover(grid, 2015, tmp_path / "cache")
    other = land_cover(grid, 2017, tmp_path / "cache")
    assert first.path != other.path
    with rasterio.open(first.path) as a, rasterio.open(other.path) as b:
        before, after = a.read(1), b.read(1)
    assert (before == 41).any() and not (after == 41).any()
    assert ((before == after) | (after == 71)).all()
    assert "time=2017-01-01T00%3A00%3A00.000Z" in server.asked[-1][1]


def test_the_source_of_the_map(server, tmp_path):
    source = land_cover(make_grid((9, 9), 30.0), 2015,
                        tmp_path / "cache").source
    kept, = (tmp_path / "cache").iterdir()
    record = json.loads((kept / "record.json").read_text())
    assert record["request"] == {
        "product": "annual_nlcd", "year": 2015, "address": server.address,
        "coverage": "Land-Cover-Native_conus_year_data",
        "rows": record["request"]["rows"],
        "columns": record["request"]["columns"]}
    assert "Annual NLCD" in source.title and "2015" in source.title
    # which version of the collection it is the server does not say
    assert source.version == \
        "Collection 1; the server does not name its version"
    assert source.licence.startswith("CC0 1.0")
    assert source.retrieved == record["fetched"][:10]
    assert source.sha256 == record["files"]["land_cover.tif"]
    # the whole request, so that it can be asked again
    assert source.url == record["server"]["address"]
    assert source.url.startswith(server.address + "?")
    assert source.url.endswith(server.asked[-1][1].partition("?")[2])
    assert record["server"]["years"] == [1985, 2025]
    assert len(record["server"]["sha256"]) == 64


def test_a_second_time_needs_no_server(server, tmp_path):
    grid = make_grid((20, 20), 30.0)
    first = land_cover(grid, 2015, tmp_path / "cache")
    server.asked = []
    server.busy = 10**6         # the server answers nothing any more
    assert land_cover(grid, 2015, tmp_path / "cache") == first
    assert server.asked == []
    # another year is another request
    with pytest.raises(DownloadError, match="503"):
        land_cover(grid, 2017, tmp_path / "cache")


def test_a_year_that_the_server_does_not_have(server, tmp_path):
    grid = make_grid((9, 9), 30.0)
    with pytest.raises(DownloadError, match="has no land cover of 2030; it "
                                            "has 1985 to 2025"):
        land_cover(grid, 2030, tmp_path / "cache")
    assert len(server.asked) == 1       # and no map was asked for
    # it may name a year and send none: it says so with the status 200
    with pytest.raises(DownloadError) as stop:
        land_cover(grid, 2016, tmp_path / "cache")
    assert "land cover of 2016" in str(stop.value)
    assert "No raster data found in the request" in str(stop.value)
    assert "\n" not in str(stop.value)
    assert list((tmp_path / "cache").iterdir()) == []


@pytest.mark.parametrize("other", [
    {"width": 9}, {"height": 9}, {"dtype": "int16"}, {"nodata": 0},
    {"crs": CRS.from_epsg(5072)}, {"crs": None},
    {"transform": Affine(26.25, 0, 0, 0, -26.25, 0)}])
def test_an_answer_that_is_not_what_was_asked(other, server, tmp_path):
    grid = make_grid((9, 9), 30.0)
    if "transform" in other:        # another cell size at the same corner
        row, col = place_of(grid)
        window = nlcd.window_under(grid, nlcd.MAP_CRS, nlcd.MAP, nlcd.SHAPE)
        assert window.row_off < row.min() and window.col_off < col.min()
        other = {"transform": Affine(
            26.25, 0, WEST + CELL * window.col_off, 0, -26.25,
            NORTH - CELL * window.row_off)}
    server.other = other
    with pytest.raises(DownloadError, match="sent another map than it was "
                                            "asked for"):
        land_cover(grid, 2015, tmp_path / "cache")
    assert list((tmp_path / "cache").iterdir()) == []
    server.other = {}
    land_cover(grid, 2015, tmp_path / "cache")


def test_an_answer_that_is_no_map(server, tmp_path, monkeypatch):
    grid = make_grid((9, 9), 30.0)
    # a number that no class has
    server.maps[2015] = lambda rows, cols: np.where(
        (rows + cols) % 2, 41, 44)
    with pytest.raises(DownloadError, match="holds 44, which is no class "):
        land_cover(grid, 2015, tmp_path / "cache")
    # a page in place of a map
    found = server.found
    page = 200, {"Content-Type": "text/html"}, b"<html>Down for work</html>"
    monkeypatch.setattr(server, "found", lambda address, asked: found(
        address, asked) if "Describe" in address.query else page)
    with pytest.raises(DownloadError, match="Down for work"):
        land_cover(grid, 2015, tmp_path / "cache")
    # or in place of what the server says about the map
    monkeypatch.setattr(server, "found", lambda address, asked: page)
    with pytest.raises(DownloadError, match="cannot be read: .*Down for "
                                            "work"):
        land_cover(grid, 2015, tmp_path / "cache")
    assert list((tmp_path / "cache").iterdir()) == []


@pytest.mark.parametrize("old, new", [
    ("<gml:high>159999 104999</gml:high>",
     "<gml:high>160000 104999</gml:high>"),
    ("<gml:pos>-2415570.0 3314790.0</gml:pos>",
     "<gml:pos>-2415555.0 3314790.0</gml:pos>"),
    ("<gml:offsetVector>30.0 0.0</gml:offsetVector>",
     "<gml:offsetVector>10.0 0.0</gml:offsetVector>"),
    ('<gml:RectifiedGrid dimension="2" srsName="EPSG:5070">',
     '<gml:RectifiedGrid dimension="2" srsName="EPSG:3857">')])
def test_a_map_that_is_laid_out_in_another_way(old, new, server, tmp_path):
    """The server would give the class of the nearest of its cells for the
    cells that are asked of it, and say nothing."""
    assert server.description.count(old) == 1
    server.description = server.description.replace(old, new)
    with pytest.raises(DownloadError, match="is not laid out as"):
        land_cover(make_grid((9, 9), 30.0), 2015, tmp_path / "cache")
    assert len(server.asked) == 1


def test_a_grid_beside_the_map_or_on_its_edge(server, tmp_path):
    grid = RegularGrid(CRS.from_epsg(32632), 5e5, 5e6, 30.0, 30.0, 9, 9)
    with pytest.raises(DownloadError, match="does not lie on the map .* "
                                            "conterminous United States"):
        land_cover(grid, 2015, tmp_path / "cache")
    assert server.asked == []
    # a request that reaches beyond the map comes back squeezed onto the
    # cells that were asked for, so it ends where the map does
    server.maps[2015] = lambda rows, cols: np.where(cols < 3, NONE, 41)
    edge = RegularGrid(CRS.from_epsg(5070), WEST - 90.0, NORTH - 3000.0,
                       30.0, 30.0, 8, 12)
    found = land_cover(edge, 2015, tmp_path / "cache")
    with rasterio.open(found.path) as src:
        assert src.transform.c == WEST
        assert (src.read(1)[:, :3] == NONE).all()
        assert (src.read(1)[:, 3:] == 41).all()


# ---------------------------- configuration ----------------------------
NLCD = {"map": "nlcd", "year": 2015}


def configured(**more):
    data = changed("soil", dict(SOIL))
    data["vegetation"] = {k: v for k, v in {**NLCD, **copy.deepcopy(
        more)}.items() if v is not None}
    return data


def test_the_section_for_nlcd():
    given = parse_config(configured(), "/case").vegetation
    assert (given.map, given.year) == ("nlcd", 2015)
    # the map stands for its year
    assert given.date == "2015-01-01"
    assert [c.name for c in given.classes] == list(CLASSES.values())
    assert (given.missing_in_basin, given.own, given.path) == ("stop", (),
                                                               None)
    # the roots are those of the soil layers of the case
    forest = given.classes[7]
    assert forest.name == "deciduous_forest"
    assert forest.values["overstory"]["root_fraction"] == [0.302, 0.472,
                                                           0.226]
    data = configured(classes={"shrub": {"understory": {"lai": 1.5}}},
                      missing_in_basin="nearest", burn=BURN)
    data["soil"]["layers_m"] = [0.2, 0.6, 1.1]
    given = parse_config(data, "/case").vegetation
    assert (given.missing_in_basin, given.own) == ("nearest", ("shrub",))
    assert given.classes[7].values["overstory"]["root_fraction"] == \
        root_shares(("temperate deciduous forest",), (0.2, 0.6, 1.1))
    assert given.classes[10].values["understory"]["lai"] == [1.5] * 12
    assert [item.name for item in given.burn.classes] == ["moderate", "high"]


@pytest.mark.parametrize("change, said", [
    ({"year": None}, "vegetation.year: is missing"),
    ({"year": "2015"}, "vegetation.year: must be a year from 1985 on, the "
     "first one of Annual NLCD; got '2015'"),
    ({"year": 2015.5}, "vegetation.year: must be a year from 1985 on"),
    ({"year": True}, "vegetation.year: must be a year from 1985 on"),
    ({"year": 1984}, "vegetation.year: must be a year from 1985 on"),
    ({"date": "2015-06-01"}, "vegetation.date: is not used with map: nlcd"),
    ({"class": "shrub"}, "vegetation.class: is not used with map: nlcd"),
    ({"path": "c.tif"}, "vegetation.path: is not used with map: nlcd"),
    ({"numbers": {52: "shrub"}},
     "vegetation.numbers: is not used with map: nlcd"),
    ({"version": "1.3"}, "vegetation.version: is not used with map: nlcd"),
    ({"missing_in_basin": "fill"},
     "vegetation.missing_in_basin: must be one of stop, nearest"),
    ({"classes": {"forest": {"overstory": {"lai": 2}}}},
     "vegetation.classes.forest: is not a class of this case, which has "
     "open_water, ice_snow, developed_open, "),
    ({"classes": {"shrub": {"overstory": {"lai": 2}}}},
     "vegetation.classes.shrub.overstory: has values, and the canopy of the "
     "class is understory"),
    ({"classes": {"shrub": {"understory": {"lai": [2, 3]}}}},
     "vegetation.classes.shrub.understory.lai: has 2 values"),
])
def test_one_mistake_in_the_section_for_nlcd(change, said, tmp_path):
    found = problems(configured(**change), tmp_path)
    assert len(found) == 1, found
    assert found[0].startswith(said), found


# ------------------------------ the case -------------------------------
def test_a_cell_takes_the_class_at_its_centre(server, tmp_path):
    case = soiled()
    given = parse_config(configured(), tmp_path).vegetation
    said = add_vegetation(case, given, cache=tmp_path / "cache")
    names = [item.name for item in case.vegetation.classes]
    row, col = place_of(case.grid)
    numbers = patches(np.floor(row).astype(int), np.floor(col).astype(int))
    found = case.fields["vegetation_class"].values
    assert (np.array(names)[found - 1] == np.vectorize(CLASSES.get)(
        numbers)).all()
    # only the classes that occur, in the order of their numbers
    there = np.unique(numbers)
    assert 1 < len(there) < 16
    assert names == [CLASSES[number] for number in there.tolist()]
    assert found.dtype == "uint8" and set(np.unique(found)) == set(
        range(1, len(names) + 1))
    assert case.problems() == []
    assert case.vegetation.date == "2015-01-01"
    # and nothing is said about the others
    assert not any("developed" in text or "open_water" in text
                   for text in said)


def rows_of(numbers):
    """A map that has ``numbers`` from north to south in the rows of the
    small case, and the last one below it."""
    row, _ = place_of(soiled().grid)

    def cover(rows, cols):
        # the small grid is hardly turned: a row of it is a row of the map
        limits = row.mean(axis=1) + 0.5 * 28.15774 / CELL
        return np.array([*numbers, numbers[-1]])[
            np.searchsorted(limits, rows + 0.5)]
    return cover


def test_cells_without_a_class(server, tmp_path):
    # rows 0 to 2 of the small case are its basin, row 3 lies outside
    server.maps[2015] = rows_of([41, NONE, 52, NONE])
    given = parse_config(configured(), tmp_path).vegetation
    case = soiled()
    with pytest.raises(VegetationError, match="of the basin, .* have no "
                                              "class. Set vegetation."
                                              "missing_in_basin"):
        add_vegetation(case, given, cache=tmp_path / "cache")
    assert case.vegetation is None and "vegetation" not in case.sources
    given = parse_config(configured(missing_in_basin="nearest"),
                         tmp_path).vegetation
    said = add_vegetation(case, given, cache=tmp_path / "cache")
    outside, inside = case.vegetation.filled
    assert outside == 3 and 1 <= inside <= 5
    assert (f"note: 3 cells outside the basin and {inside} inside it have no "
            "vegetation class in Annual NLCD and took the class of the "
            "nearest cell that has one") in said


def test_what_the_table_does_not_hold_is_told(server, tmp_path):
    server.maps[2015] = rows_of([21, 11, 24, 41])
    case = soiled()
    given = parse_config(configured(classes={
        "crops": {"understory": {"lai": 3}}}), tmp_path).vegetation
    said = add_vegetation(case, given, cache=tmp_path / "cache")
    names = [item.name for item in case.vegetation.classes]
    assert names == ["open_water", "developed_open", "developed_high",
                     "deciduous_forest"]
    share = np.bincount(case.fields["vegetation_class"].values[:3].ravel(),
                        minlength=5)[1:] / 9
    assert share[:3].sum() == 1 and share.min() == 0
    assert said[0].endswith("; not in it: deciduous_forest")
    assert (f"note: developed land is {share[1] + share[2]:.1%} of the "
            "basin. The case does not hold its sealed surfaces: rain goes "
            "into the soil there as elsewhere") in said
    assert (f"note: open_water ({share[0]:.1%} of the basin) counts as "
            "ground without vegetation") in said
    # the forest lies outside the basin, where nothing is computed
    assert ("note: vegetation class developed_open: every value is a default "
            "of the package, not calibrated for this basin") in said
    assert not any("deciduous_forest" in text for text in said[1:])
    assert ("note: vegetation.classes gives values for crops, and no cell "
            "of the grid has such a class") in said


def test_a_burn_on_several_land_covers(server, tmp_path):
    """The changes of a burn class reach the canopy layers that a class has.
    A land cover map has trees beside shrubs, and one burn on both."""
    server.maps[2015] = rows_of([41, 43, 52, 52])
    case = soiled()
    grid = case.grid
    class_raster(tmp_path / "rdnbr.tif", np.full((4, 3), 400.0), grid.west,
                 grid.north, grid.dx, dtype="float32")
    burn = {**BURN, "path": "rdnbr.tif", "classes": {"high": {
        "from": 300, "change": {"overstory": {"lai": 0.5}, "understory": {
            "lai": 0.3}}}}}
    given = parse_config(configured(burn=burn), tmp_path).vegetation
    said = add_vegetation(case, given, cache=tmp_path / "cache")
    after = {item.name: item for item in case.vegetation.classes}
    assert list(after) == ["deciduous_forest", "mixed_forest", "shrub",
                           "deciduous_forest_high", "mixed_forest_high",
                           "shrub_high"]
    assert after["mixed_forest_high"].values["overstory"]["lai"] == [0.5] * 12
    assert after["shrub_high"].canopy == ("understory",)
    assert after["shrub_high"].values["understory"]["lai"] == [0.3] * 12
    shrub = case.vegetation.burn.basin["cells"]["shrub_high"]
    assert shrub > 0
    assert (f"note: burn class high changes the overstory, and shrub ({shrub} "
            "cells) has none that it could change") in said


def with_nlcd(tmp_path, **vegetation):
    path = with_soil(tmp_path)
    data = yaml.safe_load(path.read_text())
    data["vegetation"] = {**NLCD, **vegetation}
    path.write_text(yaml.safe_dump(data))
    return path


def halves(tmp_path):
    """Forest in the west of the Camp Branch grid and shrub in its east, with
    a road through both."""
    grid = camp_branch_grid(tmp_path).grid
    _, col = place_of(grid)
    middle = col.mean()

    def cover(rows, cols):
        found = np.where(cols < middle, 41, 52)
        return np.where(rows % 25 == 0, 22, found)
    return cover


def test_build_from_nlcd(server, tmp_path, capsys):
    server.maps[2015] = halves(tmp_path)
    path = with_nlcd(tmp_path, classes={"shrub": {
        "source": "plots", "understory": {"lai": 1.5}}})
    assert main(["validate", str(path)]) == 0
    assert ("vegetation nlcd, the land cover of 2015, kept in "
            f"{tmp_path / 'cache'}") in capsys.readouterr().out
    assert server.asked == []
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    folder = tmp_path / "out" / "standard_case"
    built = read_case(folder)
    mask = built.fields["basin_mask"].values == 1
    found = built.fields["vegetation_class"]
    names = [item.name for item in built.vegetation.classes]
    assert names == ["developed_low", "deciduous_forest", "shrub"]
    assert built.vegetation.date == "2015-01-01"
    assert found.sources == ("vegetation",)
    share = np.bincount(found.values[mask], minlength=4)[1:] / mask.sum()
    assert (f"vegetation: 3 classes from Annual NLCD, the land cover of 2015, "
            f"fetched on {built.sources['vegetation'].retrieved} and kept in "
            f"{tmp_path / 'cache'}; of the basin ") in out
    for name, part in zip(names, share):
        assert f"{name} {part:.1%}" in out
    # the period starts within the year of the map
    assert "the whole period runs with it" not in out
    assert ("note: vegetation classes developed_low, deciduous_forest: every "
            "value is a default of the package") in out
    assert ("note: vegetation class shrub: defaults of the package, not "
            "calibrated for this basin: understory height, albedo, ") in out
    shrub = built.vegetation.classes[2]
    assert shrub.sources["understory"]["lai"] == "plots"
    # where the map came from stays with the case
    source = built.sources["vegetation"]
    assert source.title == "Annual NLCD (USGS): the land cover of 2015"
    assert "time=2015-01-01" in source.url and len(source.sha256) == 64
    # a second build needs no server, and gives the same files
    server.asked, server.busy = [], 10**6
    data = yaml.safe_load(path.read_text())
    data["case"]["output_dir"] = str(tmp_path / "again")
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 0
    assert server.asked == []
    again = tmp_path / "again" / "standard_case"
    assert sorted(item.name for item in folder.iterdir()) == sorted(
        item.name for item in again.iterdir())
    # the manifest and the network also hold the time of writing
    assert (folder / "terrain.nc").read_bytes() == (again / "terrain.nc"
                                                    ).read_bytes()
    found = read_case(again)
    same(built, found)
    assert found.vegetation == built.vegetation


def test_build_without_a_server(server, tmp_path, capsys):
    server.busy = 10**6
    path = with_nlcd(tmp_path)
    assert main(["build", str(path)]) == 1
    assert f"casewright: {server.address}?" in (
        said := capsys.readouterr().err) and "503" in said
    assert not (tmp_path / "out").exists()


def test_the_wind_is_judged_by_the_classes_that_are_there(server, tmp_path,
                                                          capsys):
    """A wind at 10 m is too low for DHSVM where there are trees, and the
    configuration does not know whether there are any."""
    trees = halves(tmp_path)
    low = settled("constants.reference_height", 10)
    path = camp_branch(tmp_path, low, vegetation=NLCD)
    assert main(["validate", str(path)]) == 0
    server.maps[2015] = lambda rows, cols: np.full((1, 1), 71)
    assert main(["build", str(path)]) == 0
    capsys.readouterr()
    data = yaml.safe_load(path.read_text())
    data["case"].update(output_dir=str(tmp_path / "trees"),
                        cache_dir=str(tmp_path / "other"))
    path.write_text(yaml.safe_dump(data))
    server.maps[2015] = trees
    assert main(["build", str(path)]) == 1
    assert ("models.dhsvm.constants.reference_height: 10 m is not above the "
            "tallest canopy, 20 m in deciduous_forest") in \
        capsys.readouterr().err
    assert not (tmp_path / "trees" / "standard_case").exists()
