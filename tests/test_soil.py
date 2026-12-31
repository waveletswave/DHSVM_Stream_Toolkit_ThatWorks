"""Soil: texture classes, the class table, the class map, DHSVM's files."""

import json
import re
from pathlib import Path

import numpy as np
import pytest
import rasterio
import yaml
from pyproj import Transformer
from rasterio.crs import CRS
from rasterio.transform import from_origin
from rasterio.windows import Window
from test_config import GOOD, changed, problems
from test_routing import configuration
from test_solus100 import NONE, place_of, publish, server  # noqa: F401
from test_standard_case import case as small_case, same

from casewright.cli import main
from casewright.config import load_config, parse_config
from casewright.dhsvm.soil import SoilFileError, soil_entries, write_soil_map
from casewright.grid import RegularGrid
from casewright.soil import (COSBY, EVERY_CLASS, TEXTURE_VALUES, TEXTURES,
                             SoilError, add_soil, basin_shares, build_classes,
                             fill_from_nearest, read_numbers, texture_class,
                             texture_classes, uncalibrated,
                             uncalibrated_notes)
from casewright.standard_case import (SOIL_VALUES, CaseError, Field, Soil,
                                      SoilClass, SoilTexture, read_case,
                                      soil_class_problems, write_case)

WRF_ROWS = (Path(__file__).parent / "fixtures" / "wrf"
            / "SOILPARM_STAS_1_12.TBL")
# PNNL's Chiwawa example, INPUT.Chiwawa.Baseline at e6f333d, as written there
CHIWAWA = {
    "lateral_conductivity": ".0001848", "exponential_decrease": "2.0",
    "depth_threshold": "0.5", "maximum_infiltration": "6.0e-5",
    "capillary_drive": "0.07", "surface_albedo": "0.1",
    "porosity": ".47 .47 .47", "pore_size_distribution": ".25 .25 .25",
    "bubbling_pressure": ".09 .09 .09", "field_capacity": ".168 .168 .168",
    "wilting_point": ".067 .067 .067", "bulk_density": "1520. 1520. 1520.",
    "vertical_conductivity": "0.000017 0.000017 0.000017",
    "thermal_conductivity": "7.114 6.923 7.0",
    "thermal_capacity": "1.4e6 1.4e6 1.4e6"}
# the keys DHSVM reads for a class, in its order (InitTables.c:81-99)
DHSVM_KEYS = [
    "SOIL DESCRIPTION", "LATERAL CONDUCTIVITY", "EXPONENTIAL DECREASE",
    "DEPTH THRESHOLD", "MAXIMUM INFILTRATION", "CAPILLARY DRIVE",
    "SURFACE ALBEDO", "NUMBER OF SOIL LAYERS", "POROSITY",
    "PORE SIZE DISTRIBUTION", "BUBBLING PRESSURE", "FIELD CAPACITY",
    "WILTING POINT", "BULK DENSITY", "VERTICAL CONDUCTIVITY",
    "THERMAL CONDUCTIVITY", "THERMAL CAPACITY"]
SOIL = {"map": "uniform", "class": "sandy_loam", "layers_m": [0.1, 0.3, 0.6]}


def chiwawa_values():
    """The present values of PNNL's example as a class of the configuration:
    one number where the layers agree."""
    values = {}
    for name, text in CHIWAWA.items():
        numbers = [float(v) for v in text.split()]
        values[name] = numbers[0] if len(set(numbers)) == 1 else numbers
    return values


def classes(names, layers=3, **given):
    made, found = build_classes({n: "soil.class" for n in names}, layers,
                                **given)
    assert not found, found
    return made


# ----------------------------- texture ---------------------------------
@pytest.mark.parametrize("sand, silt, clay, name", [
    # well inside each class
    (92, 5, 3, "sand"), (82, 12, 6, "loamy_sand"), (65, 25, 10, "sandy_loam"),
    (40, 40, 20, "loam"), (20, 65, 15, "silt_loam"), (7, 88, 5, "silt"),
    (60, 13, 27, "sandy_clay_loam"), (32, 34, 34, "clay_loam"),
    (10, 56, 34, "silty_clay_loam"), (52, 6, 42, "sandy_clay"),
    (6, 47, 47, "silty_clay"), (20, 20, 60, "clay"),
    # the corners of the triangle
    (100, 0, 0, "sand"), (0, 100, 0, "silt"), (0, 0, 100, "clay"),
    # on the limits, as the Soil Survey Manual words them
    (86, 14, 0, "sand"),                # silt + 1.5 clay less than 15
    (85, 15, 0, "loamy_sand"),          # 15 or more
    (90, 0, 10, "loamy_sand"),
    (71, 29, 0, "loamy_sand"),          # silt + 2 clay less than 30
    (70, 30, 0, "sandy_loam"),          # 30 or more
    (85, 0, 15, "sandy_loam"),
    (51, 49, 0, "sandy_loam"),          # less than 50 percent silt
    (50, 50, 0, "silt_loam"),           # 50 or more
    (45, 49, 6, "sandy_loam"),          # less than 7 percent clay
    (53, 40, 7, "sandy_loam"),          # more than 52 percent sand
    (52, 41, 7, "loam"),                # 52 or less
    (65, 28, 7, "sandy_loam"),
    (53, 28, 19, "sandy_loam"),         # 7 to less than 20 percent clay
    (53, 27, 20, "sandy_clay_loam"),
    (52, 28, 20, "loam"),               # 28 to less than 50 percent silt
    (24, 50, 26, "silt_loam"),
    (8, 80, 12, "silt_loam"),           # 12 to less than 27 percent clay
    (9, 80, 11, "silt"),                # 80 or more silt, less than 12 clay
    (10, 79, 11, "silt_loam"),
    (45, 28, 27, "clay_loam"),          # 27 to less than 40 percent clay
    (46, 27, 27, "sandy_clay_loam"),    # more than 45 percent sand
    (21, 52, 27, "clay_loam"),          # more than 20 percent sand
    (20, 53, 27, "silty_clay_loam"),    # 20 or less
    (45, 20, 35, "clay_loam"),
    (50, 15, 35, "sandy_clay"),         # 35 or more clay
    (46, 14, 40, "sandy_clay"),
    (45, 15, 40, "clay"),               # 40 or more clay, 45 or less sand
    (20, 40, 40, "silty_clay"),         # 40 or more silt
    (21, 39, 40, "clay"),               # less than 40 percent silt
    (0, 40, 60, "silty_clay"), (45, 0, 55, "clay"), (46, 0, 54, "sandy_clay"),
])
def test_texture_class_of_a_point(sand, silt, clay, name):
    assert texture_class(sand, silt, clay) == name


def manual(sand, silt, clay):
    """The classes whose definition in the Soil Survey Manual (2017, chapter
    3, "Texture classes") a point meets, every clause of it."""
    return [name for name, meets in (
        ("sand", sand > 85 and silt + 1.5 * clay < 15),
        ("loamy_sand", 70 <= sand <= 90 and silt + 1.5 * clay >= 15
         and silt + 2 * clay < 30),
        ("sandy_loam", (7 <= clay < 20 and sand > 52
                        and silt + 2 * clay >= 30)
         or (clay < 7 and silt < 50 and silt + 2 * clay >= 30)),
        ("loam", 7 <= clay < 27 and 28 <= silt < 50 and sand <= 52),
        ("silt_loam", (silt >= 50 and 12 <= clay < 27)
         or (50 <= silt < 80 and clay < 12)),
        ("silt", silt >= 80 and clay < 12),
        ("sandy_clay_loam", 20 <= clay < 35 and silt < 28 and sand > 45),
        ("clay_loam", 27 <= clay < 40 and 20 < sand <= 45),
        ("silty_clay_loam", 27 <= clay < 40 and sand <= 20),
        ("sandy_clay", clay >= 35 and sand > 45),
        ("silty_clay", clay >= 40 and silt >= 40),
        ("clay", clay >= 40 and sand <= 45 and silt < 40)) if meets]


def test_every_point_of_the_triangle_has_one_class():
    """At every half percent: one class by the manual's words, and the same
    one from the package."""
    points = [(100 - (i + j) / 2, i / 2, j / 2)
              for i in range(201) for j in range(201 - i)]
    sand, silt, clay = (np.array(v) for v in zip(*points))
    found = texture_classes(sand, silt, clay)
    for point, number in zip(points, found):
        assert manual(*point) == [TEXTURES[number - 1]], point
    assert set(found.tolist()) == set(range(1, 13))


def test_texture_of_rasters_and_of_sums_near_100():
    sand = np.array([[92.0, 40.0], [7.0, 20.0]])
    silt = np.array([[5.0, 40.0], [88.0, 20.0]])
    clay = np.array([[3.0, 20.0], [5.0, 60.0]])
    found = texture_classes(sand, silt, clay)
    assert found.dtype == "uint8" and found.shape == (2, 2)
    assert [TEXTURES[n - 1] for n in found.ravel()] == [
        "sand", "loam", "silt", "clay"]
    # 99.5 in all: scaled, so that the limits are those of the definition
    assert texture_class(69.5, 30, 0) == "sandy_loam"
    assert texture_class(85.4, 14.1, 0) == "sand"


@pytest.mark.parametrize("sand, silt, clay, name", [
    (44.275, 50, 5.725, "silt_loam"),       # 50 percent or more silt
    (43.15, 50, 6.85, "silt_loam"),
    (52, 40.995, 7.005, "loam")])           # 52 percent or less sand
def test_a_limit_holds_for_numbers_in_4_bytes(sand, silt, clay, name):
    """A case stores 4 bytes. There the three no longer add up to 100 in
    full, and to scale them would move the one that is on the limit."""
    assert texture_class(sand, silt, clay) == name
    stored = np.array([sand, silt, clay], dtype="float32")
    assert texture_class(*stored) == name


@pytest.mark.parametrize("sand, silt, clay", [
    (50, 30, 30), (50, 20, 20), (110, -10, 0), (float("nan"), 50, 50),
    (0.6, 0.3, 0.1)])
def test_texture_needs_percentages_that_add_up(sand, silt, clay):
    with pytest.raises(ValueError, match="add up to 100"):
        texture_classes(sand, silt, clay)


# ----------------------------- the table -------------------------------
def test_every_value_of_every_texture_class_has_a_source():
    made = classes(TEXTURES)
    assert [item.name for item in made] == list(TEXTURES)
    for item in made:
        assert set(item.values) == set(item.sources) == set(SOIL_VALUES)
        assert all(text.strip() for text in item.sources.values())
        assert soil_class_problems(item, 3) == []
        for name in TEXTURE_VALUES:
            assert "SOILPARM.TBL" in item.sources[name] or \
                name == "bulk_density"
        for name in EVERY_CLASS:
            assert "PNNL's Chiwawa example" in item.sources[name]
        # nothing here is calibrated, and the case says so
        assert uncalibrated([item]) == {item.name: list(SOIL_VALUES)}
    silt = made[TEXTURES.index("silt")]
    assert "Cosby et al. (1984) have no class silt" in \
        silt.sources["porosity"]
    assert silt.sources["porosity"] != made[0].sources["porosity"]


@pytest.mark.parametrize("lost", ["value", "source", "empty source"])
def test_a_class_without_a_value_or_its_source_is_refused(lost):
    item = classes(["loam"])[0]
    values, sources = dict(item.values), dict(item.sources)
    if lost == "value":
        del values["bubbling_pressure"]
    elif lost == "source":
        del sources["bubbling_pressure"]
    else:
        sources["bubbling_pressure"] = " "
    found = soil_class_problems(SoilClass("loam", values, sources), 3)
    assert found == [("bubbling_pressure", "is missing" if lost == "value"
                      else "has no source")]


def test_the_table_holds_the_rows_of_wrf():
    """All twelve classes, against the lines of WRF's own file."""
    lines = WRF_ROWS.read_text().splitlines()
    assert lines[0] == "STAS" and len(lines) == 14
    columns = lines[1].split("'")[1].split()
    rows = {}
    for line in lines[2:]:
        fields = [field.strip() for field in line.split(",")]
        numbers = dict(zip(columns, (float(v) for v in fields[1:-1]),
                           strict=True))
        name = fields[-1].strip("'").lower().replace(" ", "_")
        rows[name] = tuple(numbers[column] for column in (
            "BB", "MAXSMC", "SATPSI", "SATDK"))
    assert rows == COSBY
    assert tuple(rows) == TEXTURES      # in WRF's order, too


@pytest.mark.parametrize("name, expected", [
    # porosity, pore size distribution, bubbling pressure, field capacity,
    # wilting point, vertical conductivity: the table of issue #52
    ("loamy_sand", (0.421, 0.235, 0.036, 0.145, 0.059, 1.41e-5)),
    ("sandy_loam", (0.434, 0.211, 0.141, 0.222, 0.099, 5.23e-6)),
    ("loam", (0.439, 0.190, 0.355, 0.286, 0.138, 3.38e-6)),
])
def test_values_of_the_table(name, expected):
    values = classes([name])[0].values
    found = [values[k][0] for k in (
        "porosity", "pore_size_distribution", "bubbling_pressure",
        "field_capacity", "wilting_point", "vertical_conductivity")]
    # the issue gives three decimals, the table four for 1 / b
    assert found[:5] == pytest.approx(expected[:5], abs=5.1e-4)
    assert found[5] == expected[5]
    assert values["bulk_density"][0] == round(2650 * (1 - expected[0]))
    for key in values:      # the same in every layer, but for PNNL's own
        if isinstance(values[key], list) and key != "thermal_conductivity":
            assert len(set(values[key])) == 1 and len(values[key]) == 3
    assert values["thermal_conductivity"] == [7.114, 6.923, 7.0]


def test_the_curve_behind_field_capacity_and_wilting_point():
    for name, (b, porosity, suction, _) in COSBY.items():
        values = classes([name])[0].values
        for key, kilopascal in (("field_capacity", 33),
                                ("wilting_point", 1500)):
            head = kilopascal * 1000 / (1000 * 9.80665)
            assert values[key][0] == pytest.approx(
                porosity * (suction / head) ** (1 / b), abs=5e-4)
        assert values["porosity"][0] > values["field_capacity"][0] > \
            values["wilting_point"][0] > 0


# ------------------------ values of the user ---------------------------
def test_own_values_replace_those_of_the_table():
    made = classes(
        ["sandy_loam", "loam"],
        every_class={"exponential_decrease": 3.5, "source": "calibration"},
        classes={"loam": {"porosity": [0.5, 0.45, 0.44],
                          "exponential_decrease": 1}})
    sandy, loam = made
    assert sandy.values["exponential_decrease"] == 3.5
    assert sandy.sources["exponential_decrease"] == "calibration"
    assert loam.values["exponential_decrease"] == 1.0     # the class wins
    assert loam.sources["exponential_decrease"] == "configuration"
    assert loam.values["porosity"] == [0.5, 0.45, 0.44]
    assert loam.values["field_capacity"] == [0.286] * 3
    assert sandy.values["porosity"] == [0.434] * 3
    assert uncalibrated(made)["loam"] == [
        name for name in SOIL_VALUES
        if name not in ("porosity", "exponential_decrease")]
    assert uncalibrated_notes(made) == [
        "note: soil class sandy_loam: all values but exponential_decrease "
        "are defaults of the package, not calibrated for this basin",
        "note: soil class loam: all values but porosity, "
        "exponential_decrease are defaults of the package, not calibrated "
        "for this basin"]


def test_a_class_of_ones_own_with_the_present_values():
    """The class of PNNL's Chiwawa example, value for value."""
    made = classes(["loamy_sand_pnnl"], classes={
        "loamy_sand_pnnl": {**chiwawa_values(), "source": "PNNL"}})
    assert made[0].values["thermal_conductivity"] == [7.114, 6.923, 7.0]
    assert made[0].values["porosity"] == [0.47] * 3
    assert set(made[0].sources.values()) == {"PNNL"}
    assert uncalibrated(made) == {}
    assert uncalibrated_notes(made) == []
    # a class with a few values left to the defaults
    few = classes(["own"], classes={"own": {
        k: v for k, v in chiwawa_values().items()
        if k not in ("surface_albedo", "capillary_drive")}})
    assert uncalibrated_notes(few) == [
        "note: soil class own: capillary_drive, surface_albedo are defaults "
        "of the package, not calibrated for this basin"]
    one = classes(["own"], classes={"own": {
        k: v for k, v in chiwawa_values().items() if k != "surface_albedo"}})
    assert uncalibrated_notes(one) == [
        "note: soil class own: surface_albedo is a default of the package, "
        "not calibrated for this basin"]


@pytest.mark.parametrize("given, key, said", [
    ({"classes": {"gravel": {"porosity": 0.3, "bulk_density": 1800}}},
     "soil.classes.gravel", "is not a texture class and needs every value "
     "that texture gives; field_capacity, wilting_point, "
     "pore_size_distribution, bubbling_pressure, vertical_conductivity are "
     "missing"),
    ({"classes": {"loam": {"porosty": 0.3}}},
     "soil.classes.loam.porosty", "unknown key"),
    ({"classes": {"loam": {"porosity": "0.3"}}},
     "soil.classes.loam.porosity", "must be a number, or a list"),
    ({"classes": {"loam": {"porosity": True}}},
     "soil.classes.loam.porosity", "must be a number"),
    ({"classes": {"loam": {"porosity": [0.4, 0.4]}}},
     "soil.classes.loam.porosity", "has 2 values for 3 layers"),
    ({"classes": {"loam": {"surface_albedo": [0.1, 0.1, 0.1]}}},
     "soil.classes.loam.surface_albedo", "is one number for the whole soil"),
    ({"classes": {"loam": {"source": 3}}},
     "soil.classes.loam.source", "must be text"),
    ({"classes": {"loam": 0.3}}, "soil.classes.loam", "must be a mapping"),
    ({"classes": {"sand": {"porosity": 0.3}}},
     "soil.classes.sand", "is not a class of this case, which has loam"),
    ({"every_class": {"depth": 2}}, "soil.every_class.depth", "unknown key"),
    ({"every_class": {"lateral_conductivity": float("inf")}},
     "soil.every_class.lateral_conductivity", "must be a number"),
    # other units than the table's
    ({"classes": {"loam": {"bulk_density": 1.52}}},
     "soil.classes.loam.bulk_density", "is outside 100 to 2700; is it in"),
    ({"classes": {"loam": {"vertical_conductivity": 12.2}}},
     "soil.classes.loam.vertical_conductivity", "m s-1 is outside"),
    ({"classes": {"loam": {"porosity": 43.9}}},
     "soil.classes.loam.porosity", "is outside 0.001 to 0.999"),
    ({"every_class": {"thermal_capacity": 1.4}},
     "soil.classes.loam.thermal_capacity", "J m-3 K-1 is outside"),
    # what DHSVM cannot compute with
    ({"classes": {"loam": {"field_capacity": 0.439}}},
     "soil.classes.loam.porosity", "must be above the field capacity"),
    ({"classes": {"loam": {"field_capacity": 0.5}}},
     "soil.classes.loam.porosity", "must be above the field capacity"),
    ({"classes": {"loam": {"wilting_point": [0.1, 0.1, 0.3]}}},
     "soil.classes.loam.field_capacity",
     "must be at least the wilting point, 0.3, in layer 3"),
    ({"classes": {"loam": {"pore_size_distribution": 0}}},
     "soil.classes.loam.pore_size_distribution", "is outside 0.01 to 5"),
])
def test_values_that_are_refused(given, key, said):
    names = {"loam": "soil.class"}
    if "gravel" in str(given):
        names = {"gravel": "soil.class"}
    made, found = build_classes(names, 3, **given)
    assert made == () and len(found) == 1, found
    assert found[0][0] == key and said in found[0][1], found


def test_names_that_are_no_classes():
    made, found = build_classes({"gravel": "soil.class",
                                 "my soil": "soil.numbers"}, 3)
    assert made == ()
    assert found[0][0] == "soil.class" and \
        "'gravel' is not a texture class (sand, loamy_sand" in found[0][1]
    assert found[1][0] == "soil.numbers" and "may hold only" in found[1][1]


def test_other_layers_than_three_need_a_thermal_conductivity():
    made, found = build_classes({"sand": "soil.class", "loam": "soil.class"},
                                2)
    assert made == () and found == [(
        "soil.every_class.thermal_conductivity", "is missing: the default "
        "has a value for each of 3 layers, and this case has 2")]
    made = classes(["sand"], layers=4,
                   every_class={"thermal_conductivity": 7.0})
    assert made[0].values["thermal_conductivity"] == [7.0] * 4
    assert made[0].values["porosity"] == [0.339] * 4


# ----------------------------- the map ---------------------------------
def with_soil(tmp_path, **soil):
    path = configuration(tmp_path)
    data = yaml.safe_load(path.read_text())
    data["soil"] = {**SOIL, **soil}
    path.write_text(yaml.safe_dump(data))
    return path


def test_fill_from_the_nearest():
    classes_ = np.zeros((5, 6), dtype="uint8")
    classes_[0, 0], classes_[4, 5], classes_[2, 2] = 1, 2, 3
    found = fill_from_nearest(classes_)
    assert (found != 0).all() and classes_[1, 1] == 0    # a copy
    assert found[0, 1] == 1 and found[4, 4] == 2 and found[2, 3] == 3
    # two steps from 1 and one from 3, over a corner
    assert found[1, 1] == 3
    # one step from two classes: north comes before east, east before south
    two = np.array([[0, 1, 0], [2, 0, 3], [0, 4, 0]], dtype="uint8")
    assert fill_from_nearest(two)[1, 1] == 1
    two[0, 1] = 0
    assert fill_from_nearest(two)[1, 1] == 3
    with pytest.raises(SoilError, match="no cell has a soil class"):
        fill_from_nearest(np.zeros((2, 2), dtype="uint8"))


def test_build_with_one_class_everywhere(tmp_path, capsys):
    path = with_soil(tmp_path)
    assert main(["validate", str(path)]) == 0
    assert "soil       uniform, sandy_loam; layers 0.1, 0.3, 0.6 m" in \
        capsys.readouterr().out
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    assert "soil: sandy_loam in every cell; layers 0.1, 0.3, 0.6 m" in out
    assert ("note: soil class sandy_loam: all 15 values are defaults of the "
            "package, not calibrated for this basin") in out
    case = read_case(tmp_path / "out" / "standard_case")
    classes_ = case.fields["soil_class"]
    # every cell of the grid, also outside the basin
    assert (case.fields["basin_mask"].values == 0).any()
    assert classes_.values.dtype == "uint8" and (classes_.values == 1).all()
    assert classes_.sources == ("soil",)
    assert case.soil.layers == (0.1, 0.3, 0.6)
    assert [c.name for c in case.soil.classes] == ["sandy_loam"]
    assert case.soil.filled == (0, 0)
    manifest = json.loads((tmp_path / "out" / "standard_case"
                           / "manifest.json").read_text())
    soil = manifest["soil"]
    assert soil["units"]["layers"] == "m"
    assert soil["units"]["vertical_conductivity"] == "m s-1"
    assert soil["classes"][0]["values"]["porosity"] == [0.434] * 3
    assert "not calibrated" in soil["classes"][0]["sources"]["porosity"]


def class_raster(path, values, west, north, cell, crs=32617, nodata=None,
                 dtype="int16"):
    values = np.atleast_3d(np.array(values).T).T if np.ndim(values) == 2 \
        else np.array(values)
    with rasterio.open(path, "w", driver="GTiff", count=values.shape[0],
                       height=values.shape[1], width=values.shape[2],
                       dtype=dtype, nodata=nodata,
                       crs=CRS.from_epsg(crs) if crs else None,
                       transform=from_origin(west, north, cell, cell)) as dst:
        dst.write(values.astype(dtype))


def camp_branch_grid(tmp_path):
    """The grid of the case that `build` cuts from the fixture."""
    from casewright.terrain import terrain_case
    case, _ = terrain_case(load_config(configuration(tmp_path)))
    return case


def country_raster(path, grid, dtype="uint8"):
    """A raster of the size of a national map: 105,000 by 160,000 cells of
    30 m in Albers' projection. It holds numbers from 1 to 5 around ``grid``
    and nothing elsewhere, so the file is small; as a whole it does not fit
    in memory. Returns the number at the centre of each cell of the grid, and
    where that centre is well inside a cell of the raster."""
    west, north, cell = -2493045.0, 3310005.0, 30.0
    x, y = Transformer.from_crs(grid.crs, 5070, always_xy=True).transform(
        *grid.centres(*np.indices(grid.shape)))
    col, row = (x - west) / cell, (north - y) / cell
    inside = (abs(col % 1 - 0.5) < 0.3) & (abs(row % 1 - 0.5) < 0.3)
    row, col = row.astype(int), col.astype(int)
    first = row.min() - 9, col.min() - 9
    rows, cols = (first[i] + np.arange(np.ptp(v) + 19)
                  for i, v in enumerate((row, col)))
    with rasterio.open(path, "w", driver="GTiff", width=160_000,
                       height=105_000, count=1, dtype=dtype, nodata=0,
                       crs=CRS.from_epsg(5070),
                       transform=from_origin(west, north, cell, cell),
                       tiled=True, blockxsize=512, blockysize=512,
                       compress="deflate", bigtiff="yes",
                       sparse_ok=True) as dst:
        dst.write((np.add.outer(2 * rows, cols) % 5 + 1).astype(dtype), 1,
                  window=Window(first[1], first[0], cols.size, rows.size))
    return (2 * row + col) % 5 + 1, inside


def test_of_a_national_raster_only_the_part_under_the_grid_is_read(tmp_path):
    grid = camp_branch_grid(tmp_path).grid
    expected, inside = country_raster(tmp_path / "country.tif", grid)
    assert (tmp_path / "country.tif").stat().st_size < 5e6
    found = read_numbers(tmp_path / "country.tif", grid)
    assert found.shape == grid.shape and inside.mean() > 0.3
    assert (found[inside] == expected[inside]).all()
    assert set(np.unique(found)) == {1, 2, 3, 4, 5}
    # a raster that ends before the grid begins has no number for it
    class_raster(tmp_path / "beside.tif", np.full((9, 9), 7),
                 grid.west - 2000, grid.north, 100)
    assert np.isnan(read_numbers(tmp_path / "beside.tif", grid)).all()


def test_classes_from_a_raster_on_another_grid(tmp_path, capsys):
    grid = camp_branch_grid(tmp_path).grid
    middle = grid.west + grid.cols * grid.dx / 2
    limit = grid.west + (grid.cols - 3) * grid.dx
    # 100 m cells that start beside the grid: number 7 west of the middle,
    # 3 east of it, and none at all in the east of the grid
    west = grid.west - 250
    centres = west + (np.arange(60) + 0.5) * 100
    row = np.where(centres < middle, 7, 3)
    row[centres > limit] = -1
    class_raster(tmp_path / "soil.tif", np.tile(row, (50, 1)), west,
                 grid.north + 700, 100, nodata=-1)
    path = with_soil(tmp_path, map="file", path=str(tmp_path / "soil.tif"),
                     numbers={3: "loam", 7: "sand", 9: "clay"},
                     licence="CC0", missing_in_basin="nearest")
    data = yaml.safe_load(path.read_text())
    del data["soil"]["class"]
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    built = read_case(tmp_path / "out" / "standard_case")
    assert built.grid == grid
    found = built.fields["soil_class"].values
    x, _ = grid.centres(0, np.arange(grid.cols))
    # classes are numbered in the order of the numbers of the raster
    assert [c.name for c in built.soil.classes] == ["loam", "sand", "clay"]
    # a cell has the class of the raster cell that holds its centre
    centre = west + (np.floor((x - west) / 100) + 0.5) * 100
    assert (found[:, centre < middle] == 2).all()
    assert (found[:, centre > middle] == 1).all()
    assert (centre < middle).any() and (centre > middle).any()
    assert built.sources["soil"].licence == "CC0"
    assert built.sources["soil"].title == "soil.tif"
    assert len(built.sources["soil"].sha256) == 64
    # the cells whose raster cell has no number are counted
    mask = built.fields["basin_mask"].values == 1
    empty = centre > limit
    assert built.soil.filled == (int((~mask[:, empty]).sum()),
                                 int(mask[:, empty].sum()))
    assert min(built.soil.filled) > 0
    assert "soil: 3 classes from soil.tif; of the basin " in out
    assert (f"note: {built.soil.filled[0]} cells outside the basin and "
            f"{built.soil.filled[1]} inside it have no class in the file") \
        in out


def test_a_cell_takes_the_number_that_holds_its_centre(tmp_path):
    """Also where the centre is close to the border of a raster cell. GDAL's
    own transformation may be an eighth of a cell of the raster off: 0.7% of
    the cells of such a grid took the number of the next one."""
    # the place of PNNL's Chiwawa example, and a raster that is turned by 17
    # degrees against it; every cell of the raster has another number
    grid = RegularGrid(CRS.from_epsg(32610), 651368.6, 5338622.1, 90.0, 90.0,
                       425, 300)
    x, y = Transformer.from_crs(grid.crs, 5070, always_xy=True).transform(
        *grid.centres(*np.indices(grid.shape)))
    west, north, cell = -2415585.0, 3314805.0, 30.0
    row, col = (np.floor(v).astype(int) for v in ((north - y) / cell,
                                                  (x - west) / cell))
    first = row.min() - 3, col.min() - 3
    values = np.arange((np.ptp(row) + 7) * (np.ptp(col) + 7)).reshape(
        np.ptp(row) + 7, -1)
    class_raster(tmp_path / "turned.tif", values, west + first[1] * cell,
                 north - first[0] * cell, cell, crs=5070, dtype="int32")
    found = read_numbers(tmp_path / "turned.tif", grid)
    assert (found == values[row - first[0], col - first[1]]).all()


def test_what_the_basin_has_of_each_class():
    classes = [SoilClass(name, {}, {}) for name in "abcde"]
    mask = np.array([[True, True, True], [True, False, False]])
    assert basin_shares(np.array([[3, 1, 1], [2, 4, 4]]), mask, classes) == (
        "of the basin a 50.0%, b 25.0%, c 25.0%; not in it: d, e")
    # what is there is not said to be 0.0%
    numbers = np.ones((1, 3000), int)
    numbers[0, :2] = 2, 3
    numbers[0, 3] = 3
    assert basin_shares(numbers, numbers > 0, classes[:3]) == (
        "of the basin a 99.9%, c 0.1%, b less than 0.1%")


def file_case(tmp_path, values, numbers, nodata=None, **more):
    """A class raster on the cells of the small case of the tests."""
    case = small_case()
    grid = case.grid
    values = np.array(values)
    class_raster(tmp_path / "soil.tif", values, grid.west, grid.north,
                 grid.dx, nodata=nodata, **more.pop("raster", {}))
    data = changed("soil", {"map": "file", "path": "soil.tif",
                            "numbers": numbers, "layers_m": [0.1, 0.3, 0.6],
                            **more})
    return case, parse_config(data, tmp_path).soil


def test_basin_cells_without_a_class_stop_unless_asked(tmp_path):
    # the small case: three columns, rows 0 to 2 in the basin, row 3 outside
    values = [[5, 5, 5], [5, -1, 9], [9, 9, 9], [-1, -1, -1]]
    case, options = file_case(tmp_path, values, {5: "sand", 9: "clay"},
                              nodata=-1)
    with pytest.raises(SoilError, match="1 cells of the basin, 11.1% of it"):
        add_soil(case, options)
    assert case.soil is None and "soil_class" not in case.fields
    case, options = file_case(tmp_path, values, {5: "sand", 9: "clay"},
                              nodata=-1, missing_in_basin="nearest")
    notes = add_soil(case, options)
    assert case.soil.filled == (3, 1)
    assert case.fields["soil_class"].values.tolist() == [
        [1, 1, 1], [1, 1, 2], [2, 2, 2], [2, 2, 2]]
    assert "3 cells outside the basin and 1 inside it" in notes[1]
    assert case.problems() == []


def test_rasters_that_are_refused(tmp_path):
    values = [[5, 5, 5], [5, 4, 9], [9, 9, 9], [9, 9, 9]]
    case, options = file_case(tmp_path, values, {5: "sand", 9: "clay"})
    with pytest.raises(SoilError, match="does not say what 4 mean; 1 cells"):
        add_soil(case, options)
    case, options = file_case(tmp_path, values, {5: "sand", 9: "clay",
                                                 4: "sand"})
    add_soil(case, options)     # two numbers may mean one class
    assert [c.name for c in case.soil.classes] == ["sand", "clay"]
    assert case.fields["soil_class"].values[1].tolist() == [1, 1, 2]
    case, options = file_case(tmp_path, [values, values],
                              {5: "sand", 9: "clay", 4: "sand"})
    with pytest.raises(SoilError, match="2 bands. A class for each layer"):
        add_soil(case, options)
    case, options = file_case(tmp_path, values, {5: "sand", 9: "clay"},
                              raster={"crs": None})
    with pytest.raises(SoilError, match="names no coordinate system"):
        add_soil(case, options)
    # a raster that lies somewhere else
    class_raster(tmp_path / "soil.tif", values, 0, 9e6, 10)
    with pytest.raises(SoilError, match="no cell of the grid has a class"):
        add_soil(case, options)


def test_build_reports_soil_that_cannot_be_made(tmp_path, capsys):
    class_raster(tmp_path / "soil.tif", [[1, 1], [1, 1]], 0, 9e6, 10)
    path = with_soil(tmp_path, map="file", path=str(tmp_path / "soil.tif"),
                     numbers={1: "sand"})
    data = yaml.safe_load(path.read_text())
    del data["soil"]["class"]
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 1
    assert "no cell of the grid has a class" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()
    data["soil"]["path"] = str(tmp_path / "none.tif")
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 1
    assert "soil.path: no such file" in capsys.readouterr().err


# ----------------------------- SOLUS100 --------------------------------
def three_soils(case):
    """Sandy loam in the west, loam in the east, and silt loam north of the
    basin. Around one cell in the basin and one outside it the map is empty,
    and in the east it ends at 30 cm."""
    row, col = place_of(case.grid)
    inside = case.fields["basin_mask"].values == 1
    middle, north = int(col.mean()), int(row[inside].min())

    def values(rows, cols):
        shape = np.broadcast_shapes(rows.shape, cols.shape)
        west = np.broadcast_to(cols < middle, shape)
        sand = np.where(west, 65, 40)[None] + np.arange(6)[:, None, None]
        clay = np.where(west, 10, 20)[None] - np.arange(6)[:, None, None]
        clay = np.where(rows < north, 15, clay)
        sand = np.where(rows < north, 20, sand)
        made = np.stack([sand, 100 - sand - clay, clay])
        made[:, 4:, ~west] = NONE
        for r, c in ((30, 40), (-3, 10)):
            near = (abs(rows - int(row[r, c])) < 2) & (
                abs(cols - int(col[r, c])) < 2)
            made[:, :, near] = NONE
        return made
    return values


def solus_case(tmp_path, **soil):
    path = with_soil(tmp_path, map="solus100", **soil)
    data = yaml.safe_load(path.read_text())
    del data["soil"]["class"]
    path.write_text(yaml.safe_dump(data))
    return path


def test_build_from_solus100(server, tmp_path, capsys):  # noqa: F811
    case = camp_branch_grid(tmp_path)
    grid = case.grid
    publish(server.folder, grid, three_soils(case))
    path = solus_case(tmp_path, missing_in_basin="nearest", classes={
        "loam": {"source": "a pit", "porosity": 0.5},
        "silt": {"porosity": 0.5}})
    assert main(["validate", str(path)]) == 0
    assert ("soil       solus100, kept in " + str(tmp_path / "cache")
            + "; layers 0.1, 0.3, 0.6 m") in capsys.readouterr().out
    assert server.asked == []
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    folder = tmp_path / "out" / "standard_case"
    built = read_case(folder)
    assert built.grid == grid
    mask = built.fields["basin_mask"].values == 1
    numbers = built.fields["soil_class"].values
    # only the classes that occur, in the order of the texture table
    names = [c.name for c in built.soil.classes]
    assert names == ["sandy_loam", "silt_loam", "loam"]
    assert set(np.unique(numbers)) == {1, 2, 3}
    assert set(np.unique(numbers[mask])) == {1, 3}
    loam = built.soil.classes[2]
    assert loam.values["porosity"] == [0.5] * 3
    assert loam.sources["porosity"] == "a pit"
    # the case holds what the classes were made from, for every cell
    parts = [built.fields[name].values for name in ("sand", "silt", "clay")]
    assert all(v.dtype == "float32" and np.isfinite(v).all() for v in parts)
    assert (np.array(TEXTURES)[texture_classes(*parts) - 1]
            == np.array(names)[numbers - 1]).all()
    # by hand: sand rises by 1% a depth, clay falls by it
    west = 65 + np.dot(range(6), (2.5, 7.5, 12.5, 22.5, 35, 20)) / 100
    east = 40 + np.dot((0, 1, 2, 3, 3, 3), (2.5, 7.5, 12.5, 22.5, 35, 20)
                       ) / 100
    assert parts[0][mask].max() == pytest.approx(west, abs=1e-5)
    assert parts[0][mask].min() == pytest.approx(east, abs=1e-5)
    # the empty cells took the values of a neighbour, and are counted
    assert min(built.soil.filled) > 0
    assert built.fields["sand"].sources == ("soil",)
    assert (f"note: {built.soil.filled[0]} cells outside the basin and "
            f"{built.soil.filled[1]} inside it have no value in SOLUS100 and "
            "took that of the nearest cell that has one") in out
    # and so are the depths without a value
    counted = built.soil.texture.counted
    inside = counted["cells_of_the_map"]["in_the_basin"]
    # the basin measures 3.4 km2, a cell of the map 0.01
    assert inside == pytest.approx(mask.sum() * grid.dx**2 / 1e4, rel=0.03)
    at = counted["without_a_value_at"]
    assert list(at) == ["0 cm", "5 cm", "15 cm", "30 cm", "60 cm", "100 cm"]
    assert at["30 cm"] == {"outside_the_basin": 0, "in_the_basin": 0}
    assert at["60 cm"] == at["100 cm"]
    assert 0.2 < at["60 cm"]["in_the_basin"] / inside < 0.8
    assert at["60 cm"]["outside_the_basin"] > 0
    assert built.soil.texture.settings == {
        "product": "SOLUS100", "depths_cm": [0, 5, 15, 30, 60, 100],
        "weights_percent": [2.5, 7.5, 12.5, 22.5, 35.0, 20.0]}
    empty = at["60 cm"]["in_the_basin"]
    assert (f"note: of the {inside} cells of SOLUS100 in the basin {empty} "
            f"have no value at 60 cm, {empty} have no value at 100 cm; there "
            "the depth above counts, for the surface the depth below") in out
    assert ("note: soil.classes gives values for silt, and no cell of the "
            "grid has such a class") in out
    # the uniform defaults are named for the classes there are, no others
    assert re.findall(r"note: soil class (\w+):", out) == names
    source = built.sources["soil"]
    assert source.retrieved in out and len(source.files) == 18
    assert "note: SOLUS100 is not v100.2024.1: the server had other" in out

    # again, with nobody to ask: the same case from what is kept
    first = {f.name: f.read_bytes() for f in folder.iterdir()}
    (tmp_path / "out").rename(tmp_path / "first")
    server.asked, server.busy = [], 10**6
    assert main(["build", str(path)]) == 0
    assert server.asked == []
    assert capsys.readouterr().out.splitlines()[-2:] == \
        out.splitlines()[-2:]
    second = {f.name: f.read_bytes() for f in folder.iterdir()}
    assert first["terrain.nc"] == second["terrain.nc"]
    old, new = (json.loads(v["manifest.json"]) for v in (first, second))
    for part in ("sources", "soil", "parameters"):
        assert old[part] == new[part]
    same(built, read_case(folder))


def test_basin_cells_without_a_value_stop_unless_asked(
        server, tmp_path, capsys):  # noqa: F811
    case = camp_branch_grid(tmp_path)
    grid = case.grid
    publish(server.folder, grid, three_soils(case))
    path = solus_case(tmp_path)
    assert main(["build", str(path)]) == 1
    said = capsys.readouterr().err
    assert re.search(r"SOLUS100: \d+ cells of the basin, [\d.]+% of it, have "
                     r"no value. Set soil.missing_in_basin to nearest", said)
    assert not (tmp_path / "out").exists()


def test_a_map_that_is_empty_under_the_grid(server,  # noqa: F811
                                            tmp_path, capsys):
    grid = camp_branch_grid(tmp_path).grid
    publish(server.folder, grid, lambda rows, cols: np.full(
        (3, 6, rows.size, cols.size), NONE))
    path = solus_case(tmp_path, missing_in_basin="nearest")
    assert main(["build", str(path)]) == 1
    assert "SOLUS100: no cell of the grid has a value" in \
        capsys.readouterr().err


def test_a_build_without_a_network(server, tmp_path, capsys):  # noqa: F811
    server.busy = 10**6
    path = solus_case(tmp_path)
    assert main(["build", str(path)]) == 1
    said = capsys.readouterr().err
    assert f"{server.address}sandtotal_0_cm_p.tif: 503" in said
    assert not (tmp_path / "out").exists()
    assert list((tmp_path / "cache").iterdir()) == []


# ----------------------------- the case --------------------------------
def soiled(names=("sandy_loam", "clay"), **given):
    case = small_case()
    values = np.ones(case.grid.shape, dtype="uint8")
    values[2:] = len(names)
    case.fields["soil_class"] = Field(values, ("dem",), "by hand")
    case.soil = Soil((0.1, 0.3, 0.6), classes(names, **given), (2, 0))
    return case


def test_a_case_with_soil_survives_a_round_trip(tmp_path):
    case = soiled(every_class={"exponential_decrease": 3.5,
                               "source": "Küste, 流域"})
    write_case(case, tmp_path / "c")
    back = read_case(tmp_path / "c")
    same(case, back)
    assert back.soil == case.soil
    assert back.soil.classes[1].sources["exponential_decrease"] == \
        "Küste, 流域"
    assert back.soil.filled == (2, 0)
    with rasterio.open(f"netcdf:{tmp_path / 'c' / 'terrain.nc'}:soil_class") \
            as src:
        assert (src.read(1) == case.fields["soil_class"].values).all()


@pytest.mark.parametrize("change, said", [
    ("no table", "the soil table and the variable soil_class come together"),
    ("no map", "the soil table and the variable soil_class come together"),
    ("class 0", "1 cells have a class that is not in the table"),
    ("class 3", "1 cells have a class that is not in the table"),
    ("float map", "soil_class: type float32, expected uint8"),
    ("no layers", "soil: layers must be thicker than 0 m"),
    ("thin layer", "soil: layers must be thicker than 0 m"),
    ("same names", "every class needs a name of its own"),
    ("two layers", "soil class sandy_loam: porosity: has 3 values for 2"),
])
def test_soil_that_a_case_refuses(change, said, tmp_path):
    case = soiled()
    values = case.fields["soil_class"].values
    if change == "no table":
        case.soil = None
    elif change == "no map":
        del case.fields["soil_class"]
    elif change in ("class 0", "class 3"):
        values[3, 2] = int(change[-1])      # outside the basin
    elif change == "float map":
        case.fields["soil_class"] = Field(values.astype("float32"), ("dem",))
    elif change == "no layers":
        case.soil = Soil((), case.soil.classes)
    elif change == "thin layer":
        case.soil = Soil((0.1, 0.0, 0.6), case.soil.classes)
    elif change == "same names":
        case.soil = Soil(case.soil.layers, case.soil.classes[:1] * 2)
    else:
        case.soil = Soil((0.1, 0.9), case.soil.classes)
    with pytest.raises(CaseError, match=re.escape(said)):
        write_case(case, tmp_path / "c")
    assert not (tmp_path / "c").exists()


def textured():
    """The small case of the tests with a soil made from a texture."""
    case = soiled()
    west = np.tile([True, False, False], (4, 1))
    for name, (a, b) in (("sand", (65, 20)), ("silt", (25, 20.5)),
                         ("clay", (10, 59.5))):
        case.fields[name] = Field(np.where(west, a, b).astype("float32"),
                                  ("dem",), "by hand")
    case.soil = Soil(case.soil.layers, case.soil.classes, case.soil.filled,
                     texture=SoilTexture({"depths_cm": (0, 100)},
                                         {"cells": {"0 cm": 3}}))
    return case


def test_a_case_with_texture_survives_a_round_trip(tmp_path):
    first = textured()
    write_case(first, tmp_path / "a")
    second = read_case(tmp_path / "a")
    same(first, second)
    assert second.soil == first.soil
    assert second.soil.texture.settings == {"depths_cm": [0, 100]}
    soil = json.loads((tmp_path / "a" / "manifest.json").read_text())["soil"]
    assert soil["texture"] == {"settings": {"depths_cm": [0, 100]},
                               "counted": {"cells": {"0 cm": 3}}}
    # a case of before has neither the key nor files in its sources
    path = tmp_path / "a" / "manifest.json"
    manifest = json.loads(path.read_text())
    del manifest["soil"]["texture"]
    for source in manifest["sources"].values():
        assert source.pop("files") == {}
    for name in ("sand", "silt", "clay"):
        del first.fields[name]
    first.soil = Soil(first.soil.layers, first.soil.classes,
                      first.soil.filled)
    write_case(first, tmp_path / "b")
    manifest["files"] = json.loads((tmp_path / "b" / "manifest.json"
                                    ).read_text())["files"]
    (tmp_path / "b" / "manifest.json").write_text(json.dumps(manifest))
    before = read_case(tmp_path / "b")
    assert before.soil.texture is None
    assert before.sources == first.sources


@pytest.mark.parametrize("change, said", [
    (lambda c: c.fields.pop("silt"), "sand, silt and clay and their "
                                     "description in the soil come together"),
    (lambda c: setattr(c, "soil", Soil(c.soil.layers, c.soil.classes)),
     "sand, silt and clay and their description"),
    (lambda c: c.fields["clay"].values.__setitem__((3, 1), 62),
     "1 cells of the grid have no percentages of sand, silt and clay that "
     "add up to 100"),
    (lambda c: (c.fields["clay"].values.__setitem__((0, 1), -10),
                c.fields["sand"].values.__setitem__((0, 1), 89.5)),
     "1 cells of the grid have no percentages"),
    (lambda c: c.fields["silt"].values.__setitem__((3, 0), np.nan),
     "1 cells of the grid have no percentages")])
def test_texture_that_a_case_refuses(change, said, tmp_path):
    case = textured()
    change(case)
    with pytest.raises(CaseError) as found:
        write_case(case, tmp_path / "a")
    assert said in str(found.value)


def test_a_case_without_soil_reads_as_before(tmp_path):
    """A case written before the soil was added has no "soil" in its
    manifest."""
    write_case(small_case(), tmp_path / "c")
    path = tmp_path / "c" / "manifest.json"
    manifest = json.loads(path.read_text())
    assert manifest["soil"] is None
    del manifest["soil"]
    path.write_text(json.dumps(manifest))
    assert read_case(tmp_path / "c").soil is None


# ----------------------------- DHSVM -----------------------------------
def entries(lines):
    """[SOILS] lines as {key in DHSVM's form: text}."""
    found = {}
    for line in lines:
        if line.strip():
            key, _, value = line.partition("=")
            found[" ".join(key.upper().split())] = value.strip()
    return found


def test_the_present_values_come_out_as_they_went_in():
    """`uniform` with the values of PNNL's Chiwawa example gives its [SOILS]
    numbers again, read as DHSVM reads them."""
    soil = Soil((0.06, 0.13, 0.21), classes(["LOAMY_SAND"], classes={
        "LOAMY_SAND": chiwawa_values()}))
    lines = soil_entries(soil)
    found = entries(lines)
    assert found.pop("NUMBER OF SOIL TYPES") == "1"
    assert list(found) == [f"{key} 1" for key in DHSVM_KEYS]
    assert found.pop("SOIL DESCRIPTION 1") == "LOAMY_SAND"
    assert found.pop("NUMBER OF SOIL LAYERS 1") == "3"
    for (key, written), (name, present) in zip(found.items(),
                                               CHIWAWA.items()):
        assert key == name.replace("_", " ").upper() + " 1"
        assert [np.float32(v) for v in written.split()] == \
            [np.float32(v) for v in present.split()], key
        # in full: no exponent, and one number for each layer or one in all
        assert re.fullmatch(r"[0-9.]+( [0-9.]+)*", written), written
        assert len(written.split()) == len(present.split())
    assert found["VERTICAL CONDUCTIVITY 1"] == "0.000017 0.000017 0.000017"
    assert found["THERMAL CAPACITY 1"] == "1400000 1400000 1400000"


def test_classes_are_numbered_as_in_the_map(tmp_path):
    case = soiled(("sandy_loam", "clay", "silt"))
    found = entries(soil_entries(case.soil))
    assert found["NUMBER OF SOIL TYPES"] == "3"
    assert [found[f"SOIL DESCRIPTION {i}"] for i in (1, 2, 3)] == [
        "sandy_loam", "clay", "silt"]
    assert found["POROSITY 2"] == "0.468 0.468 0.468"
    assert len(found) == 1 + 3 * 17
    write_soil_map(case, tmp_path / "soil.bin")
    stored = np.fromfile(tmp_path / "soil.bin", dtype="uint8")
    # one byte a cell, rows from north to south, no cell without a class
    assert stored.tolist() == [1, 1, 1, 1, 1, 1, 3, 3, 3, 3, 3, 3]
    assert (tmp_path / "soil.bin").stat().st_size == 4 * 3


def test_soil_that_dhsvm_cannot_take(tmp_path):
    # apart for Python, the same number for DHSVM's 4-byte floats
    made = classes(["loam"], classes={"loam": {
        "porosity": 0.30000001, "field_capacity": 0.3}})
    with pytest.raises(SoilFileError, match="layer 1: DHSVM needs porosity "
                                            "above field capacity"):
        soil_entries(Soil((0.1, 0.3, 0.6), made))
    case = small_case()
    with pytest.raises(SoilFileError, match="the case has no soil"):
        write_soil_map(case, tmp_path / "soil.bin")
    case = soiled()
    case.fields["soil_class"].values[0, 0] = 0
    with pytest.raises(SoilFileError, match="needs a soil class from 1 to 2"):
        write_soil_map(case, tmp_path / "soil.bin")
    assert not (tmp_path / "soil.bin").exists()
    with pytest.raises(SoilFileError, match="this case has 0"):
        soil_entries(Soil((0.1,), ()))
    # DHSVM takes 253 characters of a line (GetInit.c:438, getinit.h:16);
    # `Soil Description 1 = ` has 21
    for length, fits in ((232, True), (233, False)):
        name = "x" * length
        soil = Soil((0.06, 0.13, 0.21), classes([name], classes={
            name: chiwawa_values()}))
        if fits:
            assert len(soil_entries(soil)[2]) == 253
            continue
        with pytest.raises(SoilFileError,
                           match="the line `Soil Description 1` has 254 "
                                 "bytes, and DHSVM takes 253"):
            soil_entries(soil)


# ---------------------------- configuration ----------------------------
def test_the_soil_section():
    config = parse_config(changed("soil", SOIL), ".")
    soil = config.soil
    assert (soil.map, soil.layers) == ("uniform", (0.1, 0.3, 0.6))
    assert [c.name for c in soil.classes] == ["sandy_loam"]
    assert (soil.path, soil.numbers) == (None, None)
    assert parse_config(GOOD, ".").soil is None
    assert parse_config(changed("soil", None), ".").soil is None
    soil = parse_config(changed("soil", {
        "map": "file", "path": "soil.tif", "layers_m": [0.2, 0.6, 1.1],
        "numbers": {9: "loam", 5: "my-soil", 12: "loam"},
        "source": "survey", "version": "2024",
        "every_class": {"exponential_decrease": 3.5},
        "classes": {"my-soil": chiwawa_values()}}), "/case").soil
    assert str(soil.path) == "/case/soil.tif"
    assert soil.described == ("survey", "2024", "")
    assert [c.name for c in soil.classes] == ["my-soil", "loam"]
    assert soil.numbers == {5: 1, 9: 2, 12: 2}
    assert soil.missing_in_basin == "stop"
    # the value of the class itself comes before that for every class
    assert [c.values["exponential_decrease"] for c in soil.classes] == \
        [2.0, 3.5]


@pytest.mark.parametrize("change, said", [
    ({"depths": 2}, "soil.depths: unknown key"),
    ({"map": None}, "soil.map: is missing"),
    ({"map": "polaris"},
     "soil.map: must be one of uniform, file, solus100, got"),
    ({"map": ["uniform"]},
     "soil.map: must be one of uniform, file, solus100, got ['uniform']"),
    ({"map": "solus100"}, "soil.class: is not used with map: solus100"),
    ({"map": "solus100", "class": None, "path": "soil.tif"},
     "soil.path: is not used with map: solus100"),
    ({"map": "solus100", "class": None, "version": "2"},
     "soil.version: is not used with map: solus100"),
    ({"map": "solus100", "class": None, "numbers": {1: "sand"}},
     "soil.numbers: is not used with map: solus100"),
    ({"map": "solus100", "class": None, "missing_in_basin": "fill"},
     "soil.missing_in_basin: must be one of stop, nearest"),
    ({"map": "solus100", "class": None, "classes": {"gravel": {
        "porosity": 0.4}}}, "soil.classes.gravel: is not a class of this "
                            "case, which has sand, loamy_sand, "),
    ({"map": "solus100", "class": None, "classes": {"clay": {
        "porosity": 0.2}}}, "soil.classes.clay.porosity: 0.2 must be above"),
    ({"class": None}, "soil.class: is missing"),
    ({"class": 3}, "soil.class: must be text"),
    ({"class": "gravel"}, "soil.class: 'gravel' is not a texture class"),
    ({"layers_m": None}, "soil.layers_m: is missing"),
    ({"layers_m": []}, "soil.layers_m: must be a list of thicknesses"),
    ({"layers_m": [0.1, 0, 0.6]}, "soil.layers_m: must be a list"),
    ({"layers_m": 1.0}, "soil.layers_m: must be a list"),
    ({"layers_m": [0.1, "0.3"]}, "soil.layers_m: must be a list"),
    ({"layers_m": [0.5, 0.5]},
     "soil.every_class.thermal_conductivity: is missing"),
    ({"class_per_layer": True},
     "soil.class_per_layer: a soil class for each layer is not supported"),
    ({"path": "soil.tif"}, "soil.path: is not used with map: uniform"),
    ({"licence": "CC0"}, "soil.licence: is not used with map: uniform"),
    ({"classes": {"loam": {"porosity": 0.5}}},
     "soil.classes.loam: is not a class of this case, which has sandy_loam"),
    ({"classes": {"sandy_loam": {"porosity": 4.3}}},
     "soil.classes.sandy_loam.porosity: 4.3 m3 m-3 is outside"),
    ({"every_class": {"lateral": 1}}, "soil.every_class.lateral: unknown"),
    ({"every_class": 3}, "soil.every_class: must be a mapping"),
    ({"map": "file", "class": None, "path": "s.tif"},
     "soil.numbers: is missing"),
    ({"map": "file", "class": None, "numbers": {1: "sand"}},
     "soil.path: is missing"),
    ({"map": "file", "path": "s.tif", "numbers": {1: "sand"}},
     "soil.class: is not used with map: file"),
    ({"map": "file", "class": None, "path": "s.tif",
      "numbers": {"1": "sand"}}, "soil.numbers: must say what the numbers"),
    ({"map": "file", "class": None, "path": "s.tif", "numbers": {}},
     "soil.numbers: must say what the numbers"),
    ({"map": "file", "class": None, "path": "s.tif",
      "numbers": {1: "sand", 2: "gravel"}},
     "soil.numbers: 'gravel' is not a texture class"),
    ({"map": "file", "class": None, "path": "s.tif",
      "numbers": {1: "sand"}, "missing_in_basin": "fill"},
     "soil.missing_in_basin: must be one of stop, nearest"),
])
def test_one_mistake_in_the_soil_section(change, said, tmp_path):
    soil = {**SOIL, **change}
    soil = {k: v for k, v in soil.items() if v is not None}
    found = problems(changed("soil", soil), tmp_path)
    assert len(found) == 1, found
    assert said in found[0]


def test_the_section_for_solus100(tmp_path):
    data = changed("soil", {"map": "solus100", "layers_m": [0.1, 0.3, 0.6],
                            "every_class": {"exponential_decrease": 3.5}})
    config = parse_config(data, tmp_path)
    # any texture class may turn up, so every one is made and checked
    assert tuple(c.name for c in config.soil.classes) == TEXTURES
    assert all(c.values["exponential_decrease"] == 3.5
               for c in config.soil.classes)
    assert (config.soil.map, config.soil.missing_in_basin) == ("solus100",
                                                               "stop")
    # what is downloaded is kept beside the configuration unless it says so
    assert config.cache_dir == tmp_path / "cache"
    data["case"]["cache_dir"] = "../shared"
    assert parse_config(data, tmp_path).cache_dir == tmp_path.parent / "shared"
    data["case"]["cache_dir"] = 3
    assert problems(data, tmp_path) == ["case.cache_dir: must be text, got 3"]


def test_soil_must_be_a_mapping(tmp_path):
    assert problems(changed("soil", "sandy_loam"), tmp_path) == [
        "soil: must be a mapping"]


def test_numbers_with_an_exponent_are_numbers(tmp_path):
    """PyYAML alone reads 1.4e6 and 6e-5 as text."""
    data = changed("soil", {**SOIL, "class": "x"})
    text = yaml.safe_dump(data) + """\
  classes:
    x:
      porosity: 4.7e-1
      field_capacity: 0.168
      wilting_point: 67e-3
      pore_size_distribution: .25
      bubbling_pressure: 9E-2
      bulk_density: 1.52e3
      vertical_conductivity: 1.7e-5
      thermal_capacity: 1.4e6
      maximum_infiltration: 6e-5
"""
    path = tmp_path / "c.yaml"
    path.write_text(text.replace("resolution: 90", "resolution: 9e1"))
    config = load_config(path)
    assert config.resolution == 90.0
    values = config.soil.classes[0].values
    assert values["thermal_capacity"] == [1.4e6] * 3
    assert values["maximum_infiltration"] == 6e-5
    assert values["wilting_point"] == [0.067] * 3
    assert values["bubbling_pressure"] == [0.09] * 3
    # text that only looks like a number stays text
    path.write_text(text.replace("name: chiwawa", "name: 1e"))
    assert load_config(path).name == "1e"


def test_the_template_has_a_soil_section(tmp_path):
    from casewright.config import template_text
    path = tmp_path / "casewright.yaml"
    path.write_text(template_text(), encoding="utf-8")
    config = load_config(path)
    soil = config.soil
    assert (soil.map, soil.layers) == ("solus100", (0.1, 0.3, 0.6))
    assert soil.missing_in_basin == "stop"
    # the commented lines are valid too, and are the defaults; the depth of
    # the soil, which DHSVM needs, and all that follows stay as they are
    before, after = template_text().split("\n  depth:\n")
    after = "\n  depth:\n" + after
    head, section = before.split("\nsoil:\n")
    text, found = re.subn(r"(?m)^  # (cache_dir:|missing_in_basin: stop)",
                          r"  \1", head + "\nsoil:\n"
                          + section.split("\n  # map:")[0])
    assert found == 2
    path.write_text(text + "\n  layers_m: [0.10, 0.30, 0.60]\n" + after,
                    encoding="utf-8")
    same = load_config(path)
    assert (same.cache_dir, same.soil.missing_in_basin) == (config.cache_dir,
                                                            "stop")
    # the other two kinds of map, each in place of the active one
    others = re.findall(r"(?m)^  # map: \w+\n(?:  # .*\n)*", section)
    kinds = {}
    for lines in others:
        lines = re.sub(r"(?m)^  # ", "  ", lines)
        path.write_text(before.replace("  map: solus100", lines, 1) + after,
                        encoding="utf-8")
        found = load_config(path).soil
        kinds[found.map] = [c.name for c in found.classes]
    assert kinds == {"uniform": ["sandy_loam"], "file": ["sandy_loam",
                                                         "loam"]}
    text = re.sub(r"(?m)^  # (every_class:|  \w+: [\[0-9])", r"  \1", before)
    assert "\n  every_class:\n    lateral_conductivity: 0.0001848" in text
    path.write_text(text + after, encoding="utf-8")
    again = load_config(path).soil
    assert [c.values for c in again.classes] == [
        c.values for c in soil.classes]
    assert {c.sources["thermal_capacity"] for c in again.classes} == {
        "configuration"}
    text = re.sub(r"(?m)^  # (classes:|  sandy_loam:|    \w+: .*)", r"  \1",
                  before)
    path.write_text(text + after, encoding="utf-8")
    again = load_config(path).soil
    assert again.own == ("sandy_loam",)
    own, = (c for c in again.classes if c.name == "sandy_loam")
    assert own.sources["porosity"] == "calibrated on the gauge, 2026"
    assert own.values["vertical_conductivity"] == [5.23e-6] * 3
