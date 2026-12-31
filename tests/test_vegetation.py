"""Vegetation: the class table, the class map, burn classes, DHSVM's files."""

import copy
import json
import re

import netCDF4
import numpy as np
import pytest
import rasterio
import yaml
from test_config import GOOD, changed, problems
from test_soil import (SOIL, camp_branch_grid, class_raster,
                       country_raster, soiled, with_soil)
from test_standard_case import same

from casewright.cli import main
from casewright.config import load_config, parse_config, template_text
from casewright.dhsvm.vegetation import (VegetationFileError, notes,
                                         vegetation_entries,
                                         write_vegetation_map)
from casewright.standard_case import (CANOPY_LAYERS, OVERSTORY_VALUES,
                                      VEGETATION_VALUES, CaseError, Field,
                                      Vegetation, VegetationClass,
                                      layer_values, read_case,
                                      vegetation_class_problems, write_case)
from casewright.vegetation import (EVERY_CLASS, VegetationError,
                                   add_vegetation, build_classes,
                                   burn_classes_from, burned,
                                   mean_burn_severity, uncalibrated,
                                   uncalibrated_notes)

# The vegetation class of PNNL's Chiwawa example, INPUT.Chiwawa.Baseline at
# e6f333d, as written there, under the keys as DHSVM compares them. Left out
# are the keys that DHSVM does not read with the options of that case: the
# five of the variable attenuation mode, which are empty there, the two of
# detention, and the gap diameter, which is no key of DHSVM.
CHIWAWA = {
    "VEGETATION DESCRIPTION": "Dry1", "IMPERVIOUS FRACTION": "0.0",
    "OVERSTORY PRESENT": "TRUE", "UNDERSTORY PRESENT": "TRUE",
    "FRACTIONAL COVERAGE": "0.15", "TRUNK SPACE": "0.33",
    "AERODYNAMIC ATTENUATION": "2.0", "RADIATION ATTENUATION": "1.50",
    "DIFFUSE RADIATION ATTENUATION": "0.2", "MAX SNOW INT CAPACITY": "0.02",
    "MASS RELEASE DRIP RATIO": "0.4", "SNOW INTERCEPTION EFF": "0.6",
    "HEIGHT": "2.5 0.5",
    "OVERSTORY MONTHLY LAI": " ".join(["5.00"] * 12),
    "UNDERSTORY MONTHLY LAI": " ".join(["3.00"] * 12),
    "MAXIMUM RESISTANCE": "5000.0 3000.0",
    "MINIMUM RESISTANCE": "666.0 200.0", "MOISTURE THRESHOLD": "0.3 0.1",
    "VAPOR PRESSURE DEFICIT": "4000.0 4000.0", "RPC": "10 10",
    "OVERSTORY MONTHLY ALB": " ".join(["0.20"] * 12),
    "UNDERSTORY MONTHLY ALB": " ".join(["0.20"] * 12),
    "NUMBER OF ROOT ZONES": "3", "ROOT ZONE DEPTHS": "0.060 0.130 0.210",
    "OVERSTORY ROOT FRACTION": "0.20 0.40 0.40",
    "UNDERSTORY ROOT FRACTION": "0.40 0.60 0.00",
    "MONTHLY LIGHT EXTINCTION": " ".join(["0.065"] * 12),
    "CANOPY VIEW ADJ FACTOR": "1.0"}
# That of the Camp Branch case, standalone_CA/run/CA.dhs.template: the lines
# that differ.
CAMP_BRANCH = {
    **CHIWAWA, "FRACTIONAL COVERAGE": "0.95", "HEIGHT": "20.0 1.5",
    "OVERSTORY MONTHLY LAI": "1.40  1.40  1.75  2.80  3.85  3.85  3.85  3.85"
                             "  3.50  2.45  1.75  1.40",
    "UNDERSTORY MONTHLY LAI": "0.70  0.70  1.05  1.75  2.10  2.10  2.10  "
                              "2.10  1.75  1.40  1.05  0.70",
    "MINIMUM RESISTANCE": "200.0 150.0", "MOISTURE THRESHOLD": "0.15 0.10",
    "ROOT ZONE DEPTHS": "0.20 0.60 1.10",
    "UNDERSTORY ROOT FRACTION": "0.50 0.50 0.00"}
# The keys that are written for a class with both canopy layers, in the
# order of DHSVM's table (InitTables.c:271-306).
DHSVM_KEYS = [
    "VEGETATION DESCRIPTION", "OVERSTORY PRESENT", "UNDERSTORY PRESENT",
    "FRACTIONAL COVERAGE", "TRUNK SPACE", "AERODYNAMIC ATTENUATION",
    "RADIATION ATTENUATION", "DIFFUSE RADIATION ATTENUATION",
    "MAX SNOW INT CAPACITY", "MASS RELEASE DRIP RATIO",
    "SNOW INTERCEPTION EFF", "IMPERVIOUS FRACTION", "HEIGHT",
    "MAXIMUM RESISTANCE", "MINIMUM RESISTANCE", "MOISTURE THRESHOLD",
    "VAPOR PRESSURE DEFICIT", "RPC", "NUMBER OF ROOT ZONES",
    "ROOT ZONE DEPTHS", "OVERSTORY ROOT FRACTION", "UNDERSTORY ROOT FRACTION",
    "MONTHLY LIGHT EXTINCTION", "CANOPY VIEW ADJ FACTOR",
    "OVERSTORY MONTHLY LAI", "UNDERSTORY MONTHLY LAI",
    "OVERSTORY MONTHLY ALB", "UNDERSTORY MONTHLY ALB"]
# what belongs to the overstory alone, and to the understory alone
OVERSTORY_KEYS = [
    "FRACTIONAL COVERAGE", "TRUNK SPACE", "AERODYNAMIC ATTENUATION",
    "RADIATION ATTENUATION", "DIFFUSE RADIATION ATTENUATION",
    "MAX SNOW INT CAPACITY", "MASS RELEASE DRIP RATIO",
    "SNOW INTERCEPTION EFF", "OVERSTORY ROOT FRACTION",
    "MONTHLY LIGHT EXTINCTION", "CANOPY VIEW ADJ FACTOR",
    "OVERSTORY MONTHLY LAI", "OVERSTORY MONTHLY ALB"]
UNDERSTORY_KEYS = ["UNDERSTORY ROOT FRACTION", "UNDERSTORY MONTHLY LAI",
                   "UNDERSTORY MONTHLY ALB"]
PER_LAYER_KEYS = ["HEIGHT", "MAXIMUM RESISTANCE", "MINIMUM RESISTANCE",
                  "MOISTURE THRESHOLD", "VAPOR PRESSURE DEFICIT", "RPC"]

# A forest with the values that have no default: those of the Camp Branch
# case. The other values are left to the defaults.
FOREST = {
    "canopy": ["overstory", "understory"],
    "overstory": {
        "cover": 0.95, "trunk_space": 0.33, "height": 20.0,
        "lai": [1.40, 1.40, 1.75, 2.80, 3.85, 3.85, 3.85, 3.85, 3.50, 2.45,
                1.75, 1.40],
        "albedo": 0.2, "minimum_resistance": 200.0,
        "root_fraction": [0.2, 0.4, 0.4]},
    "understory": {
        "height": 1.5,
        "lai": [0.70, 0.70, 1.05, 1.75, 2.10, 2.10, 2.10, 2.10, 1.75, 1.40,
                1.05, 0.70],
        "albedo": 0.2, "minimum_resistance": 150.0,
        "root_fraction": [0.5, 0.5, 0.0]}}
GRASS = {"canopy": ["understory"], "understory": {
    "height": 0.5, "lai": 2.0, "albedo": 0.2, "minimum_resistance": 120.0,
    "root_fraction": [0.6, 0.3, 0.1]}}
PLANTATION = {"canopy": ["overstory"], "overstory": FOREST["overstory"]}
ROCK = {"canopy": []}
TABLE = {"forest": FOREST, "grass": GRASS, "plantation": PLANTATION,
         "rock": ROCK}
VEGETATION = {"map": "uniform", "class": "forest", "date": "2016-11-24",
              "classes": {"forest": FOREST}}


def as_configured(written):
    """The class of a DHSVM input as a class of the configuration: one
    number where the months agree."""
    def numbers(key):
        return [float(v) for v in written[key].split()]

    def monthly(key):
        values = numbers(key)
        assert len(values) == 12
        return values[0] if len(set(values)) == 1 else values
    over, under = {}, {}
    for key, name in (("HEIGHT", "height"),
                      ("MAXIMUM RESISTANCE", "maximum_resistance"),
                      ("MINIMUM RESISTANCE", "minimum_resistance"),
                      ("MOISTURE THRESHOLD", "moisture_threshold"),
                      ("VAPOR PRESSURE DEFICIT", "vapour_pressure_deficit"),
                      ("RPC", "rpc")):
        over[name], under[name] = numbers(key)
    for key, name in (
            ("FRACTIONAL COVERAGE", "cover"), ("TRUNK SPACE", "trunk_space"),
            ("AERODYNAMIC ATTENUATION", "wind_attenuation"),
            ("RADIATION ATTENUATION", "radiation_attenuation"),
            ("DIFFUSE RADIATION ATTENUATION", "diffuse_transmittance"),
            ("MAX SNOW INT CAPACITY", "snow_interception_capacity"),
            ("MASS RELEASE DRIP RATIO", "mass_release_drip_ratio"),
            ("SNOW INTERCEPTION EFF", "snow_interception_efficiency"),
            ("CANOPY VIEW ADJ FACTOR", "canopy_view_adjustment")):
        over[name], = numbers(key)
    over["light_extinction"] = monthly("MONTHLY LIGHT EXTINCTION")
    for layer, values in (("OVERSTORY", over), ("UNDERSTORY", under)):
        values["lai"] = monthly(f"{layer} MONTHLY LAI")
        values["albedo"] = monthly(f"{layer} MONTHLY ALB")
        values["root_fraction"] = numbers(f"{layer} ROOT FRACTION")
    return {"canopy": ["overstory", "understory"], "overstory": over,
            "understory": under}


def classes(names, layers=3, **given):
    given.setdefault("classes", {name: TABLE[name] for name in names
                                 if name in TABLE})
    made, found = build_classes({n: "vegetation.class" for n in names},
                                layers, **given)
    assert not found, found
    return made


def one_problem(names=("forest",), layers=3, **given):
    made, found = build_classes({n: "vegetation.class" for n in names},
                                layers, **given)
    assert made == () and len(found) == 1, found
    return found[0]


def but(table, place, value):
    """A copy of a class or a section with one entry changed; ``place`` is
    the way to it, with dots. None takes the entry away."""
    table = copy.deepcopy(table)
    *parents, last = place.split(".")
    target = table
    for parent in parents:
        target = target[parent]
    if value is None:
        del target[last]
    else:
        target[last] = value
    return table


# ----------------------------- the table -------------------------------
def test_the_values_of_a_canopy_layer():
    assert CANOPY_LAYERS == ("overstory", "understory")
    assert layer_values("understory") == VEGETATION_VALUES
    assert list(layer_values("overstory")) == [*OVERSTORY_VALUES,
                                               *VEGETATION_VALUES]
    assert not set(OVERSTORY_VALUES) & set(VEGETATION_VALUES)
    # the defaults are values of their layer, inside its limits
    assert set(EVERY_CLASS) == set(CANOPY_LAYERS)
    for layer, defaults in EVERY_CLASS.items():
        for name, number in defaults.items():
            units, shape, low, high = layer_values(layer)[name]
            assert low <= number <= high, (layer, name)
    # what says what the vegetation is has no default
    for layer in CANOPY_LAYERS:
        assert set(layer_values(layer)) - set(EVERY_CLASS[layer]) >= {
            "height", "lai", "albedo", "minimum_resistance", "root_fraction"}
    assert not {"cover", "trunk_space"} & set(EVERY_CLASS["overstory"])


def test_a_class_with_both_canopy_layers():
    forest, = classes(["forest"])
    assert forest.name == "forest"
    assert forest.canopy == ("overstory", "understory")
    for layer in CANOPY_LAYERS:
        assert list(forest.values[layer]) == list(layer_values(layer))
        assert list(forest.sources[layer]) == list(layer_values(layer))
    over, under = forest.values["overstory"], forest.values["understory"]
    # one number stands for every month
    assert over["albedo"] == [0.2] * 12 and over["lai"][4] == 3.85
    assert over["light_extinction"] == [0.065] * 12
    assert under["root_fraction"] == [0.5, 0.5, 0.0]
    assert (over["cover"], over["height"], under["height"]) == (0.95, 20, 1.5)
    # the defaults: PNNL's Chiwawa example, value for value
    written = as_configured(CHIWAWA)
    for layer in CANOPY_LAYERS:
        for name, number in EVERY_CLASS[layer].items():
            assert written[layer][name] == number, (layer, name)
            assert forest.values[layer][name] in (number, [number] * 12)
            assert forest.sources[layer][name].endswith("not calibrated")
            assert "PNNL's Chiwawa example" in forest.sources[layer][name]
    assert forest.sources["overstory"]["cover"] == "configuration"
    assert vegetation_class_problems(forest, 3) == []


def test_own_values_replace_the_defaults():
    table = {
        "forest": {**FOREST, "source": "plot survey 2015",
                   "overstory": {**FOREST["overstory"], "rpc": 30,
                                 "moisture_threshold": 0.15},
                   "understory": {**FOREST["understory"],
                                  "source": "Smith (2001)"}},
        "grass": GRASS}
    forest, grass = classes(["forest", "grass"], classes=table, every_class={
        "source": "calibration",
        "overstory": {"rpc": 20, "wind_attenuation": 2.5},
        "understory": {"moisture_threshold": 0.12}})
    over = forest.values["overstory"]
    assert over["rpc"] == 30 and over["wind_attenuation"] == 2.5
    # the class wins over every_class, and its own source over both
    assert forest.sources["overstory"]["rpc"] == "plot survey 2015"
    assert forest.sources["overstory"]["wind_attenuation"] == "calibration"
    assert forest.sources["overstory"]["cover"] == "plot survey 2015"
    assert forest.sources["understory"]["height"] == "Smith (2001)"
    assert forest.values["understory"]["moisture_threshold"] == 0.12
    assert forest.sources["understory"]["moisture_threshold"] == \
        "calibration"
    # values for all classes reach the layers a class has, and no others
    assert grass.canopy == ("understory",)
    assert set(grass.values) == {"understory"}
    assert grass.values["understory"]["moisture_threshold"] == 0.12
    assert grass.sources["understory"]["lai"] == "configuration"
    assert uncalibrated((forest, grass)) == {
        "forest": {
            "overstory": [name for name in EVERY_CLASS["overstory"]
                          if name not in ("rpc", "moisture_threshold",
                                          "wind_attenuation")],
            "understory": ["maximum_resistance", "vapour_pressure_deficit",
                           "rpc"]},
        "grass": {"understory": ["maximum_resistance",
                                 "vapour_pressure_deficit", "rpc"]}}
    assert uncalibrated_notes((forest, grass))[1] == (
        "note: vegetation class grass: defaults of the package, not "
        "calibrated for this basin: understory maximum_resistance, "
        "vapour_pressure_deficit, rpc")


def test_classes_with_one_canopy_layer_or_none():
    grass, plantation, rock = classes(["grass", "plantation", "rock"])
    assert grass.canopy == ("understory",)
    assert plantation.canopy == ("overstory",)
    assert set(plantation.values) == {"overstory"}
    assert rock.canopy == () and rock.values == {} and rock.sources == {}
    assert uncalibrated((rock,)) == {} and uncalibrated_notes((rock,)) == []
    for item in (grass, plantation, rock):
        assert vegetation_class_problems(item, 3) == []
    # the layers may be named in any order
    forest, = classes(["forest"], classes={
        "forest": {**FOREST, "canopy": ["understory", "overstory"]}})
    assert forest.canopy == ("overstory", "understory")
    # a class with every value given has no default left
    full, = classes(["Dry1"], classes={"Dry1": as_configured(CAMP_BRANCH)})
    assert uncalibrated((full,)) == {}
    assert full.values["overstory"]["lai"][2] == 1.75
    assert full.values["overstory"]["albedo"] == [0.2] * 12


@pytest.mark.parametrize("place, value, key, said", [
    ("canopy", None, "canopy", "is missing: name the canopy layers"),
    ("canopy", "overstory", "canopy", "must be a list of overstory and "),
    ("canopy", ["overstory", "shrubs"], "canopy", "must be a list of over"),
    ("canopy", ["overstory", "overstory"], "canopy", "must be a list of "),
    ("canopy", ["overstory"], "understory",
     "has values, and the canopy of the class is overstory"),
    ("canopy", ["understory"], "overstory",
     "has values, and the canopy of the class is understory"),
    ("stems", 4, "stems", "unknown key; expected one of source, canopy, "),
    ("source", 4, "source", "must be text, got 4"),
    ("overstory", [1, 2], "overstory", "must be a mapping of values"),
    ("overstory.source", "", "overstory.source", "must be text, got ''"),
    ("overstory.crown", 0.5, "overstory.crown", "unknown key; expected one"),
    ("understory.cover", 0.5, "understory.cover",
     "only an overstory has this value; the understory covers the whole"),
    ("overstory.cover", None, "overstory", "cover is missing; it has no "),
    ("understory", None, "understory", "height, lai, albedo, "
     "minimum_resistance, root_fraction are missing; they have no default"),
    ("overstory.cover", "0.9", "overstory.cover", "must be a number; got"),
    ("overstory.cover", [0.9], "overstory.cover",
     "is one number, not a list"),
    ("overstory.cover", 0, "overstory.cover", "0 is outside 0.001 to 1"),
    ("overstory.cover", 95, "overstory.cover",
     "95 is outside 0.001 to 1; is it a percentage?"),
    ("overstory.height", float("nan"), "overstory.height", "must be a num"),
    ("overstory.lai", [1.0] * 11, "overstory.lai",
     "has 11 values; give one number for all months, or twelve from "
     "January on"),
    ("overstory.lai", [1.0] * 11 + [None], "overstory.lai",
     "must be a number, or a list with a number for each month"),
    ("overstory.lai", 25, "overstory.lai", "25 m2 m-2 is outside 0 to 20"),
    ("understory.albedo", [0.2] * 11 + [1.2], "understory.albedo",
     "1.2 is outside 0 to 1"),
    ("overstory.height", 2000, "overstory.height",
     "2000 m is outside 0.01 to 150; is it in another unit?"),
    ("overstory.root_fraction", 1.0, "overstory.root_fraction",
     "must be a list with the share of the roots in each of the 3 soil "),
    ("overstory.root_fraction", [0.5, 0.5], "overstory.root_fraction",
     "must be a list with the share of the roots in each of the 3 soil "),
    ("overstory.root_fraction", [0.2, 0.4, 0.3], "overstory.root_fraction",
     "the shares of the soil layers add up to 0.9, not to 1"),
    ("understory.root_fraction", [0.5, 0.5, 0.002],
     "understory.root_fraction", "add up to 1.002, not to 1"),
    ("overstory.minimum_resistance", 6000, "overstory.minimum_resistance",
     "6000 s m-1 is above the maximum resistance, 5000"),
    ("overstory.canopy_view_adjustment", 1.1,
     "overstory.canopy_view_adjustment",
     "with a cover of 0.95 the canopy would hide 1.045 of the sky"),
])
def test_one_mistake_in_a_class(place, value, key, said):
    found = one_problem(classes={"forest": but(FOREST, place, value)})
    assert found[0] == f"vegetation.classes.forest.{key}", found
    assert said in found[1], found


def test_root_fractions_may_miss_one_by_a_thousandth():
    for shares in ([0.333, 0.333, 0.333], [0.3334, 0.3334, 0.3334],
                   [0.5, 0.5, 0.001]):
        classes(["forest"], classes={"forest": but(
            FOREST, "overstory.root_fraction", shares)})


@pytest.mark.parametrize("given, key, said", [
    ({}, "vegetation.class", "'forest' has no values under "
     "vegetation.classes"),
    ({"classes": {"forest": FOREST, "grass": GRASS}},
     "vegetation.classes.grass", "is not a class of this case, which has "
     "forest"),
    ({"classes": {"forest": "tall"}}, "vegetation.classes.forest",
     "must be a mapping with canopy and the values of its layers"),
    ({"classes": [FOREST]}, "vegetation.classes", "must be a mapping of "
     "class names"),
    ({"classes": {"forest": {"canopy": [],
                             "understory": GRASS["understory"]}}},
     "vegetation.classes.forest.understory",
     "has values, and the class has no canopy"),
    ({"classes": {"forest": FOREST}, "every_class": 3},
     "vegetation.every_class", "must be a mapping with overstory and "),
    ({"classes": {"forest": FOREST}, "every_class": {"canopy": []}},
     "vegetation.every_class.canopy", "unknown key; expected one of "
     "source, overstory, understory"),
    ({"classes": {"forest": FOREST},
      "every_class": {"understory": {"cover": 1}}},
     "vegetation.every_class.understory.cover", "only an overstory has"),
    ({"classes": {"forest": FOREST},
      "every_class": {"overstory": {"rpc": 0}}},
     "vegetation.every_class.overstory.rpc", "0 W m-2 is outside 0.001"),
])
def test_tables_that_are_refused(given, key, said):
    found = one_problem(**given)
    assert found[0] == key and said in found[1], found


def test_names_and_numbers_of_classes():
    found = one_problem(names=("my forest",), classes={"my forest": FOREST})
    assert found == ("vegetation.class", "a class name may hold only "
                     "letters, digits, \"-\" and \"_\"; got 'my forest'")
    names = {f"c{i}": "vegetation.numbers" for i in range(256)}
    made, found = build_classes(names, 3, classes={n: ROCK for n in names})
    assert made == () and found == [
        ("vegetation", "256 classes; there may be 255")]
    # with other soil layers the roots need other shares
    found = one_problem(names=("plantation",), layers=2,
                        classes={"plantation": PLANTATION})
    assert found[0] == "vegetation.classes.plantation.overstory.root_fraction"
    assert "each of the 2 soil layers" in found[1]


# ----------------------------- the map ---------------------------------
def with_vegetation(tmp_path, soil=None, **vegetation):
    path = with_soil(tmp_path, **(soil or {}))
    data = yaml.safe_load(path.read_text())
    data["vegetation"] = {k: v for k, v in {**VEGETATION,
                                            **vegetation}.items()
                          if v is not None}
    path.write_text(yaml.safe_dump(data))
    return path


def test_build_with_one_class_everywhere(tmp_path, capsys):
    path = with_vegetation(tmp_path)
    assert main(["validate", str(path)]) == 0
    assert "vegetation uniform, forest; the map of 2016-11-24" in \
        capsys.readouterr().out
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    assert "vegetation: forest in every cell; the map of 2016-11-24" in out
    assert ("note: vegetation class forest: defaults of the package, not "
            "calibrated for this basin: overstory wind_attenuation, ") in out
    # the period of the fixture starts on 2015-10-01
    assert ("note: the vegetation map is of 2016-11-24, after the start of "
            "the period; the whole period runs with it") in out
    folder = tmp_path / "out" / "standard_case"
    case = read_case(folder)
    found = case.fields["vegetation_class"]
    # every cell of the grid, also outside the basin
    assert (case.fields["basin_mask"].values == 0).any()
    assert found.values.dtype == "uint8" and (found.values == 1).all()
    assert found.values.shape == case.grid.shape
    assert found.sources == ("vegetation",)
    assert case.vegetation.date == "2016-11-24"
    assert [c.name for c in case.vegetation.classes] == ["forest"]
    assert case.vegetation.filled == (0, 0) and case.vegetation.burn is None
    described = json.loads((folder / "manifest.json").read_text())[
        "vegetation"]
    assert described["date"] == "2016-11-24"
    assert described["units"]["lai"] == "m2 m-2"
    assert described["units"]["light_extinction"] == "m-1"
    assert described["months"] == "January first"
    assert set(described["units"]) == set(layer_values("overstory"))
    forest = described["classes"][0]
    assert forest["canopy"] == ["overstory", "understory"]
    assert forest["values"]["overstory"]["lai"][3] == 2.8
    assert "not calibrated" in forest["sources"]["overstory"]["rpc"]
    # in the file the map has a time axis that holds its one day
    with netCDF4.Dataset(folder / "terrain.nc") as nc:
        var = nc["vegetation_class"]
        assert var.dimensions == ("vegetation_time", "y", "x")
        assert var.shape == (1, *case.grid.shape)
        days = nc["vegetation_time"]
        assert days.units == "days since 1970-01-01"
        assert netCDF4.num2date(days[:], days.units, days.calendar)[
            0].isoformat()[:10] == "2016-11-24"
        assert nc["soil_class"].dimensions == ("y", "x")


def test_the_map_is_of_the_start_of_the_period_unless_dated(tmp_path,
                                                            capsys):
    path = with_vegetation(tmp_path, date=None)
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    assert "vegetation: forest in every cell; the map of 2015-10-01" in out
    assert "the whole period runs with it" not in out
    assert read_case(tmp_path / "out" / "standard_case").vegetation.date \
        == "2015-10-01"


def test_classes_from_a_raster_on_another_grid(tmp_path, capsys):
    grid = camp_branch_grid(tmp_path).grid
    middle = grid.west + grid.cols * grid.dx / 2
    limit = grid.west + (grid.cols - 3) * grid.dx
    # 100 m cells that start beside the grid: number 42 west of the middle,
    # 71 east of it, and none at all in the east of the grid
    west = grid.west - 250
    centres = west + (np.arange(60) + 0.5) * 100
    row = np.where(centres < middle, 42, 71)
    row[centres > limit] = 0
    class_raster(tmp_path / "cover.tif", np.tile(row, (50, 1)), west,
                 grid.north + 700, 100, nodata=0, dtype="uint8")
    path = with_vegetation(
        tmp_path, **{"map": "file", "class": None,
                     "path": str(tmp_path / "cover.tif"),
                     "numbers": {71: "grass", 42: "forest", 90: "rock"},
                     "version": "2016", "missing_in_basin": "nearest",
                     "classes": {"forest": FOREST, "grass": GRASS,
                                 "rock": ROCK}})
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    built = read_case(tmp_path / "out" / "standard_case")
    found = built.fields["vegetation_class"].values
    x, _ = grid.centres(0, np.arange(grid.cols))
    # classes are numbered in the order of the numbers of the raster
    assert [c.name for c in built.vegetation.classes] == [
        "forest", "grass", "rock"]
    centre = west + (np.floor((x - west) / 100) + 0.5) * 100
    assert (found[:, centre < middle] == 1).all()
    assert (found[:, centre > middle] == 2).all()
    assert (centre < middle).any() and (centre > middle).any()
    assert built.sources["vegetation"].title == "cover.tif"
    assert built.sources["vegetation"].version == "2016"
    assert len(built.sources["vegetation"].sha256) == 64
    mask = built.fields["basin_mask"].values == 1
    empty = centre > limit
    assert built.vegetation.filled == (int((~mask[:, empty]).sum()),
                                       int(mask[:, empty].sum()))
    assert min(built.vegetation.filled) > 0
    assert "vegetation: 3 classes from cover.tif; of the basin " in out
    assert (f"note: {built.vegetation.filled[0]} cells outside the basin "
            f"and {built.vegetation.filled[1]} inside it have no "
            "vegetation class in the file") in out
    # the soil of the case is not touched
    assert (built.fields["soil_class"].values == 1).all()


def options(tmp_path, values=None, numbers=None, nodata=None, raster=None,
            **more):
    """A small case with soil, and the checked options of a vegetation
    section; with ``values``, a class raster on the cells of the case."""
    case = soiled()
    vegetation = {**VEGETATION, **more}
    if values is not None:
        grid = case.grid
        class_raster(tmp_path / "cover.tif", np.array(values), grid.west,
                     grid.north, grid.dx, nodata=nodata, **(raster or {}))
        vegetation.update(map="file", path="cover.tif", numbers=numbers)
        del vegetation["class"]
        vegetation["classes"] = {
            name: item for name, item in more.get("classes", TABLE).items()
            if name in numbers.values()}
    data = changed("soil", SOIL)
    data["vegetation"] = vegetation
    return case, parse_config(data, tmp_path).vegetation


def test_basin_cells_without_a_class_stop_unless_asked(tmp_path):
    # the small case: three columns, rows 0 to 2 in the basin, row 3 outside
    values = [[5, 5, 5], [5, -1, 9], [9, 9, 9], [-1, -1, -1]]
    case, given = options(tmp_path, values, {5: "forest", 9: "grass"},
                          nodata=-1)
    with pytest.raises(VegetationError,
                       match="1 cells of the basin, 11.1% of it, have no "
                             "class. Set vegetation.missing_in_basin"):
        add_vegetation(case, given)
    assert case.vegetation is None and "vegetation_class" not in case.fields
    case, given = options(tmp_path, values, {5: "forest", 9: "grass"},
                          nodata=-1, missing_in_basin="nearest")
    said = add_vegetation(case, given)
    assert case.vegetation.filled == (3, 1)
    assert case.fields["vegetation_class"].values.tolist() == [
        [1, 1, 1], [1, 1, 2], [2, 2, 2], [2, 2, 2]]
    assert "3 cells outside the basin and 1 inside it" in said[1]
    assert case.problems() == []


def test_rasters_that_are_refused(tmp_path):
    values = [[5, 5, 5], [5, 4, 9], [9, 9, 9], [9, 9, 9]]
    case, given = options(tmp_path, values, {5: "forest", 9: "grass"})
    with pytest.raises(VegetationError, match="vegetation.numbers does not "
                                              "say what 4 mean; 1 cells"):
        add_vegetation(case, given)
    case, given = options(tmp_path, values, {5: "forest", 9: "grass",
                                             4: "forest"})
    add_vegetation(case, given)     # two numbers may mean one class
    assert [c.name for c in case.vegetation.classes] == ["forest", "grass"]
    assert case.fields["vegetation_class"].values[1].tolist() == [1, 1, 2]
    case, given = options(tmp_path, [values, values],
                          {5: "forest", 9: "grass", 4: "forest"})
    with pytest.raises(VegetationError, match="2 bands. A map of vegetation "
                                              "classes has one band"):
        add_vegetation(case, given)
    case, given = options(tmp_path, values, {5: "forest", 9: "grass"},
                          raster={"crs": None})
    with pytest.raises(VegetationError, match="names no coordinate system"):
        add_vegetation(case, given)
    class_raster(tmp_path / "cover.tif", values, 0, 9e6, 10)
    with pytest.raises(VegetationError, match="no cell of the grid has a "
                                              "class"):
        add_vegetation(case, given)
    # a case without soil has no layers for the roots
    case, given = options(tmp_path)
    case.soil = None
    with pytest.raises(VegetationError, match="needs the soil of the case"):
        add_vegetation(case, given)
    case, given = options(tmp_path)
    case.soil = type(case.soil)((0.1, 0.9), case.soil.classes)
    with pytest.raises(VegetationError, match="were made for 3 soil layers, "
                                              "and the case has 2"):
        add_vegetation(case, given)


def test_a_moisture_threshold_below_the_wilting_point_is_named(tmp_path):
    """The stomata of a layer begin to close at its moisture threshold and
    are closed at the wilting point of the soil. A threshold that is not
    above the wilting point does nothing."""
    case, given = options(tmp_path)
    # the small case: sandy loam in rows 0 and 1, clay in rows 2 and 3
    sandy_loam, clay = case.soil.classes
    assert max(sandy_loam.values["wilting_point"]) < 0.1    # understory
    assert 0.1 < min(clay.values["wilting_point"])
    assert max(clay.values["wilting_point"]) < 0.3          # overstory
    said = [text for text in add_vegetation(case, given)
            if "wilting point" in text]
    assert said == [
        "note: understory of forest: its moisture threshold, 0.1, is not "
        "above the wilting point of clay (0.284). There the stomata stay "
        "open until the soil is at its wilting point, and close at once"]
    # clay lies under the last row of the basin alone; with sandy loam
    # there too, nothing is said
    case, given = options(tmp_path)
    case.fields["soil_class"].values[2] = 1
    assert (case.fields["soil_class"].values[3] == 2).all()
    assert not any("wilting point" in text
                   for text in add_vegetation(case, given))
    # only the soil layers that hold roots count
    dry = type(clay)("clay", {**clay.values, "wilting_point": [
        0.05, 0.05, 0.284]}, clay.sources)
    case, given = options(tmp_path)
    assert given.classes[0].values["understory"]["root_fraction"][2] == 0
    case.soil = type(case.soil)(case.soil.layers, (sandy_loam, dry))
    assert not any("wilting point" in text
                   for text in add_vegetation(case, given))
    # classes with the same values share a line, also those after a burn
    case, given = options(tmp_path, burn=but(
        BURN, "classes.high.change", {"overstory": {"cover": 0.3}}))
    class_raster(tmp_path / "rdnbr.tif", np.array(
        [[0, 0, 0], [0, 0, 0], [0, 200, 400], [0, 0, 0]], dtype="float64"),
        case.grid.west, case.grid.north, case.grid.dx, dtype="float32")
    said = [text for text in add_vegetation(case, given)
            if "wilting point" in text]
    assert len(said) == 1 and said[0].startswith(
        "note: understory of forest, forest_moderate, forest_high: its ")


def test_build_reports_vegetation_that_cannot_be_made(tmp_path, capsys):
    class_raster(tmp_path / "cover.tif", [[1, 1], [1, 1]], 0, 9e6, 10)
    path = with_vegetation(tmp_path, **{
        "map": "file", "class": None, "path": str(tmp_path / "cover.tif"),
        "numbers": {1: "forest"}})
    assert main(["build", str(path)]) == 1
    assert "no cell of the grid has a class" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()
    data = yaml.safe_load(path.read_text())
    data["vegetation"]["path"] = str(tmp_path / "none.tif")
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 1
    assert "vegetation.path: no such file" in capsys.readouterr().err


# ----------------------------- the case --------------------------------
def vegetated(names=("forest", "grass"), **given):
    """The small case with soil and a vegetation class for every cell: the
    first class in the two northern rows, the last in the others."""
    case = soiled()
    values = np.ones(case.grid.shape, dtype="uint8")
    values[2:] = len(names)
    case.fields["vegetation_class"] = Field(values, ("dem",), "by hand")
    case.vegetation = Vegetation("2016-11-24", classes(names, **given),
                                 (2, 0))
    return case


def test_a_case_with_vegetation_survives_a_round_trip(tmp_path):
    case = vegetated(("forest", "grass", "rock"), every_class={
        "source": "Küste, 流域", "overstory": {"rpc": 20}})
    write_case(case, tmp_path / "c")
    back = read_case(tmp_path / "c")
    same(case, back)
    assert back.vegetation == case.vegetation
    assert back.vegetation.classes[0].sources["overstory"]["rpc"] == \
        "Küste, 流域"
    assert back.vegetation.classes[2].canopy == ()
    assert back.vegetation.filled == (2, 0)
    assert back.fields["vegetation_class"].values.shape == case.grid.shape
    with rasterio.open(f"netcdf:{tmp_path / 'c' / 'terrain.nc'}"
                       ":vegetation_class") as src:
        assert src.count == 1
        assert (src.read(1) == case.fields[
            "vegetation_class"].values).all()


@pytest.mark.parametrize("change, said", [
    ("no table", "the vegetation table and the variable vegetation_class "
     "come together"),
    ("no map", "the vegetation table and the variable vegetation_class "
     "come together"),
    ("no soil", "the vegetation comes with the soil"),
    ("class 0", "1 cells have a class that is not in the table"),
    ("class 3", "1 cells have a class that is not in the table"),
    ("float map", "vegetation_class: type float32, expected uint8"),
    ("no date", "vegetation: date must be a day such as 2016-01-01"),
    ("a month", "vegetation: date must be a day such as 2016-01-01"),
    ("same names", "every class needs a name of its own"),
    ("two layers", "vegetation class forest: overstory.root_fraction: has "
     "3 values for 2 soil layers"),
    ("lost layer", "vegetation class forest: understory.height: is "
     "missing"),
    ("lost source", "vegetation class forest: overstory.lai: has no source"),
    ("other layer", "vegetation class grass: overstory: has values, and "
     "the class has no overstory"),
])
def test_vegetation_that_a_case_refuses(change, said, tmp_path):
    case = vegetated()
    values = case.fields["vegetation_class"].values
    table = case.vegetation.classes
    forest, grass = table
    if change == "no table":
        case.vegetation = None
    elif change == "no map":
        del case.fields["vegetation_class"]
    elif change == "no soil":
        case.soil = None
        del case.fields["soil_class"]
    elif change in ("class 0", "class 3"):
        values[3, 2] = int(change[-1])      # outside the basin
    elif change == "float map":
        case.fields["vegetation_class"] = Field(values.astype("float32"),
                                                ("dem",))
    elif change in ("no date", "a month"):
        case.vegetation = Vegetation(
            None if change == "no date" else "2016-11", table)
    elif change == "same names":
        case.vegetation = Vegetation("2016-11-24", (forest, forest))
    elif change == "two layers":
        case.soil = type(case.soil)((0.1, 0.9), case.soil.classes)
    elif change == "lost layer":
        lost = VegetationClass("forest", forest.canopy, {
            **forest.values, "understory": {
                k: v for k, v in forest.values["understory"].items()
                if k != "height"}}, forest.sources)
        case.vegetation = Vegetation("2016-11-24", (lost, grass))
    elif change == "lost source":
        lost = VegetationClass("forest", forest.canopy, forest.values, {
            **forest.sources, "overstory": {
                **forest.sources["overstory"], "lai": " "}})
        case.vegetation = Vegetation("2016-11-24", (lost, grass))
    else:
        other = VegetationClass("grass", grass.canopy, {
            **grass.values, "overstory": forest.values["overstory"]},
            grass.sources)
        case.vegetation = Vegetation("2016-11-24", (forest, other))
    with pytest.raises(CaseError, match=re.escape(said)):
        write_case(case, tmp_path / "c")
    assert not (tmp_path / "c").exists()


def test_a_case_of_before_reads_as_it_did(tmp_path):
    """A case written before the vegetation was added has no "vegetation"
    in its manifest."""
    write_case(soiled(), tmp_path / "c")
    path = tmp_path / "c" / "manifest.json"
    manifest = json.loads(path.read_text())
    assert manifest["vegetation"] is None
    del manifest["vegetation"]
    path.write_text(json.dumps(manifest))
    back = read_case(tmp_path / "c")
    assert back.vegetation is None and back.soil is not None


def test_a_map_of_another_day_than_the_manifest_says_is_refused(tmp_path):
    write_case(vegetated(), tmp_path / "c")
    path = tmp_path / "c" / "manifest.json"
    manifest = json.loads(path.read_text())
    for day, said in (
            ("2016-11-25", "the days of vegetation_time are not those of "
             "the manifest"),
            ("2016-13-01", "the vegetation in the manifest cannot be read"),
            (None, "the vegetation in the manifest cannot be read")):
        manifest["vegetation"]["date"] = day
        path.write_text(json.dumps(manifest))
        with pytest.raises(CaseError, match=said):
            read_case(tmp_path / "c")
    manifest["vegetation"]["date"] = "2016-11-24"
    path.write_text(json.dumps(manifest))
    assert read_case(tmp_path / "c").vegetation.date == "2016-11-24"


# ----------------------------- DHSVM -----------------------------------
def entries(lines):
    """[VEGETATION] lines as {key in DHSVM's form: text}."""
    found = {}
    for line in lines:
        if line.strip():
            key, _, value = line.partition("=")
            found[" ".join(key.upper().split())] = value.strip()
    return found


@pytest.mark.parametrize("written", [CHIWAWA, CAMP_BRANCH])
def test_the_present_values_come_out_as_they_went_in(written):
    """A class with the values of a present case gives the numbers of its
    [VEGETATION] section again, read as DHSVM reads them."""
    layers = [float(v) for v in written["ROOT ZONE DEPTHS"].split()]
    case = vegetated(("Dry1",), classes={"Dry1": as_configured(written)})
    case.soil = type(case.soil)(layers, case.soil.classes)
    lines = vegetation_entries(case.vegetation, case.soil)
    found = entries(lines)
    assert found.pop("NUMBER OF VEGETATION TYPES") == "1"
    assert list(found) == [f"{key} 1" for key in DHSVM_KEYS]
    assert set(DHSVM_KEYS) == set(written)
    for key in DHSVM_KEYS:
        text, present = found[f"{key} 1"], written[key]
        if key in ("VEGETATION DESCRIPTION", "OVERSTORY PRESENT",
                   "UNDERSTORY PRESENT", "NUMBER OF ROOT ZONES"):
            assert text == present
            continue
        assert [np.float32(v) for v in text.split()] == \
            [np.float32(v) for v in present.split()], key
        # in full: no exponent, and as many numbers as DHSVM reads
        assert re.fullmatch(r"[0-9.]+( [0-9.]+)*", text), text
    assert found["RPC 1"] == "10 10"
    assert found["MONTHLY LIGHT EXTINCTION 1"] == " ".join(["0.065"] * 12)
    assert found["IMPERVIOUS FRACTION 1"] == "0.0"


def test_classes_are_numbered_as_in_the_map(tmp_path):
    case = vegetated(("forest", "grass", "plantation", "rock"))
    found = entries(vegetation_entries(case.vegetation, case.soil))
    assert found["NUMBER OF VEGETATION TYPES"] == "4"
    assert [found[f"VEGETATION DESCRIPTION {i}"] for i in (1, 2, 3, 4)] == [
        "forest", "grass", "plantation", "rock"]
    present = [(found[f"OVERSTORY PRESENT {i}"],
                found[f"UNDERSTORY PRESENT {i}"]) for i in (1, 2, 3, 4)]
    assert present == [("TRUE", "TRUE"), ("FALSE", "TRUE"),
                       ("TRUE", "FALSE"), ("FALSE", "FALSE")]

    def keys(number):
        return [key[:-2] for key in found if key.endswith(f" {number}")]
    # DHSVM reads a number for each canopy layer a class has, the overstory
    # first, and stops at a line that holds more (GetInit.c:311-327)
    assert keys(1) == DHSVM_KEYS
    assert keys(2) == [k for k in DHSVM_KEYS if k not in OVERSTORY_KEYS]
    assert keys(3) == [k for k in DHSVM_KEYS if k not in UNDERSTORY_KEYS]
    assert keys(4) == [k for k in DHSVM_KEYS if k not in OVERSTORY_KEYS
                       + UNDERSTORY_KEYS + PER_LAYER_KEYS]
    for key in PER_LAYER_KEYS:
        assert [len(found[f"{key} {i}"].split()) for i in (1, 2, 3)] == \
            [2, 1, 1]
    assert found["HEIGHT 1"] == "20 1.5"
    assert found["HEIGHT 2"] == "0.5" and found["HEIGHT 3"] == "20"
    assert found["MINIMUM RESISTANCE 2"] == "120"
    # the root zones of every class are the soil layers of the case
    for i in (1, 2, 3, 4):
        assert found[f"NUMBER OF ROOT ZONES {i}"] == "3"
        assert found[f"ROOT ZONE DEPTHS {i}"] == "0.1 0.3 0.6"
    assert found["UNDERSTORY ROOT FRACTION 2"] == "0.6 0.3 0.1"
    write_vegetation_map(case, tmp_path / "veg.bin")
    stored = np.fromfile(tmp_path / "veg.bin", dtype="uint8")
    # one byte a cell, rows from north to south, no cell without a class
    assert stored.tolist() == [1, 1, 1, 1, 1, 1, 4, 4, 4, 4, 4, 4]
    assert (tmp_path / "veg.bin").stat().st_size == 4 * 3


def test_vegetation_that_dhsvm_cannot_take(tmp_path):
    case = vegetated()
    # DHSVM stops at an overstory that has no leaves in a month
    # (CheckOut.c:101-107)
    leafless = [1.0] * 10 + [0.0, 0.0]
    made = classes(["forest"], classes={"forest": but(
        FOREST, "overstory.lai", leafless)})
    assert case.problems() == []    # the case itself may hold it
    with pytest.raises(VegetationFileError,
                       match="vegetation class forest: the overstory has "
                             "no leaf area in month 11, and DHSVM stops"):
        vegetation_entries(Vegetation("2016-11-24", made), case.soil)
    # it goes on with an understory of that kind, and the user is told what
    # it makes of it
    made = classes(["forest", "grass"], classes={
        "forest": but(FOREST, "understory.lai", leafless), "grass": GRASS})
    found = entries(vegetation_entries(Vegetation("2016-11-24", made),
                                       case.soil))
    assert found["UNDERSTORY MONTHLY LAI 1"].split()[-3:] == ["1", "0", "0"]
    said = notes(Vegetation("2016-11-24", made))
    assert len(said) == 1 and said[0].startswith(
        "note: vegetation class forest: the understory has no leaf area in "
        "months 11, 12. DHSVM lets the soil evaporate only where a class "
        "has no understory")
    # the crown of the overstory must begin above the understory: DHSVM
    # stops below 0.13 + 0.63 of its height (CalcAerodynamic.c:120-128)
    low = classes(["forest"], classes={"forest": but(
        FOREST, "understory.height", 8.7)})    # 0.33 x 20 m = 6.6 m
    assert 0.76 * 8.7 > 0.33 * 20 > 0.76 * 8.6
    with pytest.raises(VegetationFileError,
                       match="vegetation class forest: the trunk space of "
                             "the overstory ends at 6.6 m"):
        vegetation_entries(Vegetation("2016-11-24", low), case.soil)
    fits = classes(["forest"], classes={"forest": but(
        FOREST, "understory.height", 8.6)})
    vegetation_entries(Vegetation("2016-11-24", fits), case.soil)
    with pytest.raises(VegetationFileError, match="this case has 0"):
        vegetation_entries(Vegetation("2016-11-24", ()), case.soil)
    bare = soiled()
    with pytest.raises(VegetationFileError,
                       match="the case has no vegetation"):
        write_vegetation_map(bare, tmp_path / "veg.bin")
    case.fields["vegetation_class"].values[0, 0] = 0
    with pytest.raises(VegetationFileError,
                       match="needs a vegetation class from 1 to 2"):
        write_vegetation_map(case, tmp_path / "veg.bin")
    assert not (tmp_path / "veg.bin").exists()


def test_a_line_that_dhsvm_would_cut():
    """DHSVM takes 254 characters of a line at once, its end included, and
    as many pieces as the file has lines (GetInit.c:431-438, getinit.h:16).
    So the rest of a longer line is read in place of the last line."""
    case = vegetated()

    def lines(lai):
        made = classes(["forest"], classes={"forest": but(
            FOREST, "overstory.lai", lai)})
        return vegetation_entries(Vegetation("2016-11-24", made), case.soil)
    # the key and the blanks between twelve numbers take 37 characters,
    # which leaves 18 for a number
    lai = [1.2345678901234567] * 12
    assert max(len(line) for line in lines(lai)) == 253
    lai[11] = 0.12345678901234568
    with pytest.raises(VegetationFileError,
                       match="vegetation class forest: the line `Overstory "
                             "Monthly LAI 1` has 254 bytes, and DHSVM "
                             "takes 253"):
        lines(lai)


def test_dhsvm_takes_a_class_named_glacier_for_ice():
    table = classes(["forest", "Glacier_north", "glaciers", "ice"], classes={
        "forest": FOREST, "Glacier_north": ROCK, "glaciers": ROCK,
        "ice": ROCK})
    said = notes(Vegetation("2016-11-24", table))
    assert len(said) == 1
    assert said[0].startswith(
        "note: DHSVM takes a vegetation class whose name starts with "
        "glacier for ice")
    # as DHSVM compares the names: in capitals (InitTables.c:344-351)
    assert said[0].rsplit(": ", 1)[1] == "Glacier_north, glaciers"
    assert notes(Vegetation("2016-11-24", table[:1])) == []


# ---------------------------- configuration ----------------------------
def configured(vegetation=VEGETATION, soil=SOIL):
    data = changed("soil", soil)
    data["vegetation"] = copy.deepcopy(vegetation)
    return data


def test_the_vegetation_section():
    given = parse_config(configured(), ".").vegetation
    assert (given.map, given.date) == ("uniform", "2016-11-24")
    assert [c.name for c in given.classes] == ["forest"]
    assert (given.path, given.numbers, given.burn) == (None, None, None)
    assert parse_config(GOOD, ".").vegetation is None
    assert parse_config(configured(None), ".").vegetation is None
    given = parse_config(configured({
        "map": "file", "path": "cover.tif",
        "numbers": {71: "grass", 42: "forest", 43: "forest"},
        "source": "Annual NLCD", "version": "2016",
        "every_class": {"understory": {"rpc": 25}},
        "classes": {"forest": but(FOREST, "understory.rpc", 15),
                    "grass": GRASS}}), "/case").vegetation
    assert str(given.path) == "/case/cover.tif"
    assert given.described == ("Annual NLCD", "2016", "")
    assert [c.name for c in given.classes] == ["forest", "grass"]
    assert given.numbers == {42: 1, 43: 1, 71: 2}
    assert given.missing_in_basin == "stop"
    # without a date the map is of the day the period starts
    assert given.date == "2015-10-01"
    assert [c.values["understory"]["rpc"] for c in given.classes] == [15, 25]
    # a date may be written as YAML reads it, or as text
    text = yaml.safe_dump(configured()).replace("'2016-11-24'", "2016-11-24")
    assert "date: 2016-11-24\n" in text
    assert parse_config(yaml.safe_load(text), ".").vegetation.date == \
        "2016-11-24"


@pytest.mark.parametrize("change, said", [
    ({"cover": 2}, "vegetation.cover: unknown key"),
    ({"map": None}, "vegetation.map: is missing"),
    ({"map": "modis"},
     "vegetation.map: must be one of uniform, file, nlcd, got"),
    ({"map": ["uniform"]},
     "vegetation.map: must be one of uniform, file, nlcd, got ['uniform']"),
    ({"year": 2015}, "vegetation.year: is not used with map: uniform"),
    ({"class": None}, "vegetation.class: is missing"),
    ({"class": 3}, "vegetation.class: must be text"),
    ({"date": "November 2016"}, "vegetation.date: must be a day such as "
     "2016-01-01, got 'November 2016'"),
    ({"date": 2016}, "vegetation.date: must be a day such as 2016-01-01"),
    ({"date": "2016-11-24T06:00"}, "vegetation.date: must be a day such"),
    ({"path": "cover.tif"}, "vegetation.path: is not used with map: unifo"),
    ({"licence": "CC0"}, "vegetation.licence: is not used with map: unifo"),
    ({"classes": None}, "vegetation.class: 'forest' has no values under"),
    ({"classes": {"forest": but(FOREST, "overstory.cover", 1.5)}},
     "vegetation.classes.forest.overstory.cover: 1.5 is outside 0.001"),
    ({"every_class": {"overstory": {"crown": 1}}},
     "vegetation.every_class.overstory.crown: unknown key"),
    ({"map": "file", "class": None, "path": "c.tif"},
     "vegetation.numbers: is missing"),
    ({"map": "file", "class": None, "numbers": {1: "forest"}},
     "vegetation.path: is missing"),
    ({"map": "file", "path": "c.tif", "numbers": {1: "forest"}},
     "vegetation.class: is not used with map: file"),
    ({"map": "file", "class": None, "path": "c.tif",
      "numbers": {"1": "forest"}},
     "vegetation.numbers: must say what the numbers"),
    ({"map": "file", "class": None, "path": "c.tif",
      "numbers": {1: "forest", 2: "grass"}},
     "vegetation.numbers: 'grass' has no values under vegetation.classes"),
    ({"map": "file", "class": None, "path": "c.tif",
      "numbers": {1: "forest"}, "missing_in_basin": "fill"},
     "vegetation.missing_in_basin: must be one of stop, nearest"),
])
def test_one_mistake_in_the_vegetation_section(change, said, tmp_path):
    vegetation = {**VEGETATION, **change}
    vegetation = {k: v for k, v in vegetation.items() if v is not None}
    found = problems(configured(vegetation), tmp_path)
    assert len(found) == 1, found
    assert said in found[0]


def test_vegetation_needs_the_soil_layers(tmp_path):
    data = configured()
    del data["soil"]
    assert problems(data, tmp_path) == [
        "vegetation: needs the section soil: the roots of a class are "
        "given for each layer of soil.layers_m"]
    # a soil section that is wrong is reported once, for what it is
    found = problems(configured(soil={**SOIL, "layers_m": []}), tmp_path)
    assert len(found) == 1 and found[0].startswith("soil.layers_m: must be")
    # with two layers the roots of the forest do not fit
    found = problems(configured(soil={
        **SOIL, "layers_m": [0.5, 0.5],
        "every_class": {"thermal_conductivity": 7.0}}), tmp_path)
    assert len(found) == 2 and all("root_fraction: must be a list with the "
                                   "share of the roots in each of the 2 "
                                   "soil layers" in text for text in found)
    assert problems(changed("vegetation", "forest"), tmp_path) == [
        "vegetation: must be a mapping"]


def test_the_template_has_a_vegetation_section(tmp_path):
    path = tmp_path / "casewright.yaml"
    before, section = template_text().split("\nvegetation:\n")
    section, after = section.split("\n\n# The weather of", 1)

    def given(*lines, nlcd=True):
        """The section with these lines of its comments taken in, and with
        ``nlcd`` the map that is no comment."""
        text = section
        if not nlcd:
            text = re.sub(r"(?m)^  (map|year): .*$", "", text)
        for part in lines:
            assert part in text
            text = text.replace(part, re.sub(r"(?m)^  # ", "  ", part), 1)
        path.write_text(f"{before}\nvegetation:\n{text}\n\n# The weather of"
                        + after, encoding="utf-8")
        return load_config(path).vegetation

    def comments(first):
        """The parts of the comments that begin with this line and go on
        with what stands further in."""
        return re.findall(rf"(?m)^  # {first}\n(?:  #   .*\n)*", section)

    # Annual NLCD, with the values of the package
    plain = given()
    assert (plain.map, plain.year, plain.own) == ("nlcd", 2014, ())
    assert plain.missing_in_basin == "stop"
    missing = re.search(r"(?m)^  # missing_in_basin: stop .*\n", section)[0]
    assert given(missing) == plain
    ours, theirs = comments("classes:")
    item = given(ours).classes[7]
    assert item.name == "deciduous_forest"
    camp_branch = as_configured(CAMP_BRANCH)
    assert item.values["overstory"]["lai"] == camp_branch["overstory"]["lai"]
    assert item.sources["overstory"]["lai"] == "the Camp Branch case"
    # every class is named with the layers it has
    text = " ".join(section.split(ours)[1].split("\n\n")[0].replace(
        "#", "").split())
    both, low, bare = re.fullmatch(
        "(.*) have an overstory too, and all four an understory; (.*) an "
        "understory only; (.*) none\\.", text).groups()
    for names, canopy in ((both + ", deciduous_forest", CANOPY_LAYERS),
                          (low, ("understory",)), (bare, ())):
        assert set(re.split(", | and ", names)) == {
            c.name for c in plain.classes if c.canopy == canopy}

    # one class for the whole grid, that of the Camp Branch case
    uniform, file = (part for part in section.split("\n\n")
                     if "\n  # map: " in part)
    uniform = uniform[uniform.index("  # map: "):] + "\n"
    found = given(uniform, theirs, nlcd=False)
    assert (found.map, found.date) == ("uniform", "2014-01-01")
    forest, = found.classes
    assert (forest.name, forest.canopy) == ("forest", CANOPY_LAYERS)
    for layer in CANOPY_LAYERS:
        for name in layer_values(layer):
            if name in EVERY_CLASS[layer] or name == "root_fraction":
                continue
            value = camp_branch[layer][name]
            assert forest.values[layer][name] == (
                [value] * 12 if name == "albedo" else value), (layer, name)
    # a raster
    file = file[file.index("  # map: "):] + "\n"
    found = given(file, theirs, nlcd=False)
    assert (found.map, found.numbers) == ("file", {41: 1, 43: 1})
    assert found.path.name == "land_cover.tif"

    # the commented lines of the defaults are valid, and are the defaults
    defaults, = comments("every_class:")
    assert "wind_attenuation: 2.0" in defaults
    again = given(defaults)
    assert [c.values for c in again.classes] == [
        c.values for c in plain.classes]
    shrub = next(c for c in again.classes if c.name == "shrub")
    assert shrub.sources["understory"]["rpc"] == "configuration"
    assert shrub.sources["understory"]["height"].startswith("ZTOPV")
    assert uncalibrated((forest,))["forest"] == {
        layer: list(EVERY_CLASS[layer]) for layer in CANOPY_LAYERS}
    # a burn
    burn, = comments("burn:")
    assert [(b.name, b.lowest) for b in given(burn).burn.classes] == [
        ("moderate", 62), ("high", 541)]


# ----------------------------- burn severity ---------------------------
def overlap(target, source):
    """The length that each cell of ``source`` shares with each cell of
    ``target``; both are the edges of cells along one axis."""
    low = np.maximum(target[:-1, None], source[None, :-1])
    high = np.minimum(target[1:, None], source[None, 1:])
    return np.clip(high - low, 0, None)


def severity_raster(tmp_path, grid, nodata=-9999.0):
    """Burn severity in 10 m cells that do not line up with the grid: it
    starts 13 m west and 7 m north of it. Returns its values, and the mean
    over each cell of the grid as the areas give it."""
    column, row = np.meshgrid(np.arange(12), np.arange(14))
    values = 40.0 * column + 10.0 * row
    # no value: under the whole of cell (1, 2), and under a part of (2, 0)
    has = np.ones(values.shape, dtype=bool)
    has[3:8, 6:11] = False
    has[7:9, 2:3] = False
    stored = np.where(has, values, nodata)
    class_raster(tmp_path / "rdnbr.tif", stored, grid.west - 13,
                 grid.north + 7, 10, nodata=nodata, dtype="float32")
    wide = overlap(13 + np.arange(grid.cols + 1) * grid.dx,
                   np.arange(13) * 10.0)
    high = overlap(7 + np.arange(grid.rows + 1) * grid.dy,
                   np.arange(15) * 10.0)
    area = high @ has @ wide.T
    with np.errstate(invalid="ignore"):
        mean = (high @ (values * has) @ wide.T) / area
    return values, mean


def test_the_mean_burn_severity_of_a_cell(tmp_path):
    grid = soiled().grid
    values, expected = severity_raster(tmp_path, grid)
    found = mean_burn_severity(tmp_path / "rdnbr.tif", grid)
    assert found.shape == grid.shape and found.dtype == "float64"
    # cell (0, 0) by hand. It reaches from 13 m to 41.16 m east of the
    # raster's edge: 7 m of column 1, columns 2 and 3, and 1.16 m of column
    # 4; and from 7 m to 35.16 m south of it: 3 m of row 0, rows 1 and 2,
    # and 5.16 m of row 3
    cell = grid.dx
    assert cell == pytest.approx(28.15774)
    column = (7 * 1 + 10 * 2 + 10 * 3 + (cell - 27) * 4) / cell
    row = (3 * 0 + 10 * 1 + 10 * 2 + (cell - 23) * 3) / cell
    assert expected[0, 0] == pytest.approx(40 * column + 10 * row)
    assert found[0, 0] == pytest.approx(40 * column + 10 * row, rel=1e-6)
    # every cell: the mean of the raster cells that have a value, by area
    assert np.isnan(expected[1, 2]) and np.isnan(found[1, 2])
    assert np.isnan(expected).sum() == 1
    assert np.allclose(found, expected, rtol=1e-6, equal_nan=True)
    # a part of cell (2, 0) has no value, and the rest decides
    plain = 40 * (column) + 10 * (row + 2 * cell / 10)
    assert abs(expected[2, 0] - plain) > 1
    # a raster in another projection is read too, and one that cannot be
    # used is refused
    class_raster(tmp_path / "geo.tif", np.full((40, 40), 300.0), -83.6, 35.3,
                 0.005, crs=4326, dtype="float32")
    assert np.allclose(mean_burn_severity(tmp_path / "geo.tif", grid), 300)
    # of a national one only the part under the grid
    country_raster(tmp_path / "country.tif", grid, "float32")
    found = mean_burn_severity(tmp_path / "country.tif", grid)
    assert ((found > 1) & (found < 5)).all()
    class_raster(tmp_path / "two.tif", [values, values], grid.west,
                 grid.north, 10, dtype="float32")
    with pytest.raises(VegetationError, match="2 bands; burn severity is "
                                              "one band"):
        mean_burn_severity(tmp_path / "two.tif", grid)
    class_raster(tmp_path / "bare.tif", values, grid.west, grid.north, 10,
                 crs=None, dtype="float32")
    with pytest.raises(VegetationError, match="names no coordinate system"):
        mean_burn_severity(tmp_path / "bare.tif", grid)


BURN = {
    "path": "rdnbr.tif", "source": "RdNBR, Sentinel-2", "version": "2017",
    "classes": {
        # written from the most severe down: the order is that of `from`
        "high": {"from": 300, "change": {
            "source": "after the fire", "without": ["understory"],
            "overstory": {"lai": 0.5, "cover": 0.3}}},
        "moderate": {"from": 150, "change": {
            "overstory": {"lai": [1.0, 1.0, 1.2, 1.9, 2.6, 2.6, 2.6, 2.6,
                                  2.4, 1.7, 1.2, 1.0]}}}}}


def test_burn_classes_on_a_finer_grid_that_is_shifted(tmp_path):
    case, given = options(tmp_path, burn=BURN)
    grid = case.grid
    _, mean = severity_raster(tmp_path, grid)
    mask = case.fields["basin_mask"].values == 1
    # the class every cell must get: forest is 1; its moderate burn 2, from
    # a mean of 150; its high burn 3, from 300. No mean is near a limit
    expected = np.ones(grid.shape, dtype="uint8")
    expected[mean >= 150] = 2
    expected[mean >= 300] = 3
    expected[~mask] = 1         # the burn is laid on the basin alone
    assert np.nanmin(np.abs(mean[..., None] - [150, 300])) > 0.5
    assert {1, 2, 3} == set(expected[mask].tolist())
    assert np.isnan(mean[1, 2]) and expected[1, 2] == 1
    assert (mean[~mask] >= 150).all()
    said = add_vegetation(case, given)
    found = case.fields["vegetation_class"]
    assert found.values.tolist() == expected.tolist()
    assert found.values.dtype == "uint8"
    assert found.sources == ("vegetation", "burn")
    assert case.sources["burn"].title == "RdNBR, Sentinel-2"
    assert case.sources["burn"].version == "2017"
    assert len(case.sources["burn"].sha256) == 64
    table = case.vegetation.classes
    assert [c.name for c in table] == ["forest", "forest_moderate",
                                       "forest_high"]
    forest, moderate, high = table
    # a burn class replaces the values it names and keeps the others
    assert moderate.canopy == ("overstory", "understory")
    assert moderate.values["overstory"]["lai"][4] == 2.6
    assert moderate.values["overstory"]["cover"] == 0.95
    assert moderate.values["understory"] == forest.values["understory"]
    assert moderate.sources["overstory"]["lai"] == \
        "burn class moderate: configuration"
    assert moderate.sources["overstory"]["cover"] == "configuration"
    assert high.canopy == ("overstory",) and set(high.values) == {
        "overstory"}
    assert high.values["overstory"]["lai"] == [0.5] * 12
    assert high.values["overstory"]["cover"] == 0.3
    assert high.values["overstory"]["height"] == 20
    assert high.sources["overstory"]["cover"] == \
        "burn class high: after the fire"
    counts = [int((expected[mask] == i).sum()) for i in (1, 2, 3)]
    burn = case.vegetation.burn
    assert burn.basin["cells"] == {
        "forest": counts[0], "forest_moderate": counts[1],
        "forest_high": counts[2]}
    assert burn.basin["cells_without_burn_severity"] == 1
    assert burn.basin["burn_severity"]["least"] == pytest.approx(
        np.nanmin(mean[mask]), rel=1e-6)
    assert burn.basin["burn_severity"]["greatest"] == pytest.approx(
        np.nanmax(mean[mask]), rel=1e-6)
    assert [c["name"] for c in burn.settings["classes"]] == ["moderate",
                                                             "high"]
    assert burn.settings["classes"][1]["from"] == 300
    assert burn.settings["classes"][1]["without"] == ["understory"]
    assert ("burn: the mean of rdnbr.tif over each cell of the basin, "
            f"{np.nanmin(mean[mask]):.6g} to {np.nanmax(mean[mask]):.6g}; "
            f"forest {counts[0]} cells, forest_moderate {counts[1]}, "
            f"forest_high {counts[2]}") in said
    assert ("note: 1 cells of the basin have no burn severity and count as "
            "not burned") in said
    assert case.problems() == []
    # DHSVM gets a class for each, numbered as the map
    found = entries(vegetation_entries(case.vegetation, case.soil))
    assert found["NUMBER OF VEGETATION TYPES"] == "3"
    assert found["VEGETATION DESCRIPTION 3"] == "forest_high"
    assert found["UNDERSTORY PRESENT 3"] == "FALSE"
    assert found["HEIGHT 3"] == "20" and found["HEIGHT 2"] == "20 1.5"
    assert found["OVERSTORY MONTHLY LAI 3"] == " ".join(["0.5"] * 12)
    assert found["FRACTIONAL COVERAGE 3"] == "0.3"


def aligned(tmp_path, values, **more):
    """Burn severity on the cells of the small case themselves."""
    case, given = options(tmp_path, **more)
    grid = case.grid
    class_raster(tmp_path / "rdnbr.tif", np.array(values, dtype="float64"),
                 grid.west, grid.north, grid.dx, nodata=-1.0,
                 dtype="float32")
    return case, given


def test_a_burn_class_holds_from_its_limit_up(tmp_path):
    values = [[149.99, 150, 150.01], [299.99, 300, -1], [0, 5000, -40],
              [300, 300, 300]]
    case, given = aligned(tmp_path, values, burn=BURN)
    add_vegetation(case, given)
    assert case.fields["vegetation_class"].values.tolist() == [
        [1, 2, 2], [2, 3, 1], [1, 3, 1], [1, 1, 1]]
    assert case.vegetation.burn.basin["cells_without_burn_severity"] == 1
    # a class that no cell of the basin has is not made, and the others
    # are numbered without a gap
    calm = [[10, 10, 10], [10, 300, 10], [10, 10, 10], [200, 200, 200]]
    case, given = aligned(tmp_path, calm, burn=BURN)
    said = add_vegetation(case, given)
    assert [c.name for c in case.vegetation.classes] == ["forest",
                                                         "forest_high"]
    assert case.fields["vegetation_class"].values.tolist() == [
        [1, 1, 1], [1, 2, 1], [1, 1, 1], [1, 1, 1]]
    assert any(text.startswith(
        "note: burn class moderate: no cell of the basin has a burn "
        "severity in its range") for text in said)
    # no cell burned at all: the map stays as it was, and the build says so
    case, given = aligned(tmp_path, np.zeros((4, 3)), burn=BURN)
    said = add_vegetation(case, given)
    assert [c.name for c in case.vegetation.classes] == ["forest"]
    assert any(text.startswith(
        "note: burn classes moderate, high: no cell of the basin has a "
        "burn severity in their ranges") for text in said)
    assert case.vegetation.burn.basin["cells"] == {"forest": 9}
    assert case.fields["vegetation_class"].sources == ("vegetation", "burn")
    # a number that stands for "no value" and is not declared as such in
    # the raster shows in the range
    case, given = options(tmp_path, burn=BURN)
    class_raster(tmp_path / "rdnbr.tif", [[-9999, 200, 200]] + [[200] * 3] * 3,
                 case.grid.west, case.grid.north, case.grid.dx,
                 dtype="float32")
    said = add_vegetation(case, given)
    assert any("over each cell of the basin, -9999 to 200; forest 1 cells, "
               "forest_moderate 8" in text for text in said)
    # a raster that does not reach the basin is refused
    class_raster(tmp_path / "rdnbr.tif", calm, 0, 9e6, 10, dtype="float32")
    with pytest.raises(VegetationError, match="no cell of the basin has a "
                                              "burn severity"):
        add_vegetation(*options(tmp_path, burn=BURN))


def test_a_burn_that_leaves_bare_soil(tmp_path):
    """The raster may hold the share of bare soil in a cell, and a class can
    take both canopy layers."""
    share = [[0, 0.4999, 0.5], [0.51, 1, -1], [0.2, 0.7, 0], [1, 1, 1]]
    case, given = aligned(tmp_path, share, burn={
        "path": "rdnbr.tif", "classes": {"bare": {"from": 0.5, "change": {
            "without": ["overstory", "understory"]}}}})
    add_vegetation(case, given)
    assert case.fields["vegetation_class"].values.tolist() == [
        [1, 1, 2], [2, 2, 1], [1, 2, 1], [1, 1, 1]]
    assert case.vegetation.burn.basin["cells"] == {"forest": 5,
                                                   "forest_bare": 4}
    assert case.vegetation.burn.basin["cells_without_burn_severity"] == 1
    bare = case.vegetation.classes[1]
    assert (bare.name, bare.canopy, bare.values) == ("forest_bare", (), {})
    assert case.problems() == []
    found = entries(vegetation_entries(case.vegetation, case.soil))
    assert found["VEGETATION DESCRIPTION 2"] == "forest_bare"
    assert found["OVERSTORY PRESENT 2"] == "FALSE"
    assert found["UNDERSTORY PRESENT 2"] == "FALSE"
    assert "HEIGHT 2" not in found and found["HEIGHT 1"] == "20 1.5"


def test_burn_classes_on_several_vegetation_classes(tmp_path):
    cover = [[5, 5, 9], [5, 9, 9], [9, 9, 5], [5, 5, 5]]
    # changes that fit a forest and a grass: both have an understory
    both = {**BURN, "classes": {
        "moderate": {"from": 150, "change": {"understory": {"lai": 1.0}}},
        "high": {"from": 300, "change": {"understory": {"lai": 0.3}}}}}
    case, given = options(tmp_path, cover, {5: "forest", 9: "grass"},
                          burn=both)
    class_raster(tmp_path / "rdnbr.tif", np.array(
        [[0, 400, 400], [200, 200, 0], [400, 0, 400], [400, 400, 400]],
        dtype="float64"), case.grid.west, case.grid.north, case.grid.dx,
        dtype="float32")
    add_vegetation(case, given)
    # the classes of the map first, then those of each burn class from the
    # least severe up, in the order of the classes they fall on
    assert [c.name for c in case.vegetation.classes] == [
        "forest", "grass", "forest_moderate", "grass_moderate",
        "forest_high", "grass_high"]
    assert case.fields["vegetation_class"].values.tolist() == [
        [1, 5, 6], [3, 4, 2], [6, 2, 5], [1, 1, 1]]
    grass = case.vegetation.classes[5]
    assert grass.canopy == ("understory",)
    assert grass.values["understory"]["lai"] == [0.3] * 12
    assert case.vegetation.burn.basin["cells"] == {
        "forest": 1, "grass": 2, "forest_moderate": 1, "grass_moderate": 1,
        "forest_high": 2, "grass_high": 2}
    assert case.problems() == []


def test_a_burn_class_that_changes_a_layer_some_classes_lack(tmp_path):
    """The moderate class changes both layers, and grass has one."""
    cover = [[5, 5, 9], [5, 9, 9], [9, 9, 5], [5, 5, 5]]
    change = {"overstory": {"lai": 1.0}, "understory": {"lai": 0.8}}
    burn = {**BURN, "classes": {
        "moderate": {"from": 150, "change": change},
        "high": {"from": 300, "change": {"understory": {"lai": 0.3}}}}}

    def burned_as(severity):
        case, given = options(tmp_path, cover, {5: "forest", 9: "grass"},
                              burn=burn)
        class_raster(tmp_path / "rdnbr.tif", np.array(
            severity, dtype="float64"), case.grid.west, case.grid.north,
            case.grid.dx, dtype="float32")
        return case, given

    # one cell of forest and one of grass: the forest is changed as a whole,
    # the grass where it can be, and the user is told
    case, given = burned_as([[0, 400, 400], [200, 200, 0], [400, 0, 400],
                             [400, 400, 400]])
    said = add_vegetation(case, given)
    assert ("note: burn class moderate changes the overstory, and grass "
            "(1 cells) has none that it could change") in said
    after = {item.name: item for item in case.vegetation.classes}
    assert list(after) == ["forest", "grass", "forest_moderate",
                           "grass_moderate", "forest_high", "grass_high"]
    for name, layer in (("forest", "overstory"), ("forest", "understory"),
                        ("grass", "understory")):
        old, new = (after[name + end].values[layer]
                    for end in ("", "_moderate"))
        differs = {value for value in old if old[value] != new[value]}
        assert differs == set(change[layer])
    assert after["grass_moderate"].canopy == ("understory",)
    # where it falls on forest alone there is nothing to tell
    case, given = burned_as([[0, 400, 400], [200, 0, 0], [400, 0, 400],
                             [400, 400, 400]])
    said = add_vegetation(case, given)
    assert not any("could change" in text for text in said)
    assert [c.name for c in case.vegetation.classes] == [
        "forest", "grass", "forest_moderate", "forest_high", "grass_high"]
    # where it falls on grass alone, the change reaches nothing: an error
    case, given = burned_as([[0, 400, 400], [0, 200, 0], [400, 0, 400],
                             [400, 400, 400]])
    with pytest.raises(VegetationError) as stop:
        add_vegetation(case, given)
    assert ("burn class moderate falls on 1 cells of grass, which has no "
            "overstory to change") in str(stop.value)
    assert case.vegetation is None and "vegetation_class" not in case.fields
    assert "burn" not in case.sources and "vegetation" not in case.sources


def test_what_a_burn_class_makes_of_a_class():
    forest, grass, rock = classes(["forest", "grass", "rock"])
    table, found = burn_classes_from(BURN["classes"], 3)
    assert found == [] and [b.name for b in table] == ["moderate", "high"]
    moderate, high = table
    assert (moderate.lowest, high.lowest) == (150.0, 300.0)
    made, found = burned(forest, high, 3)
    assert found == [] and made.name == "forest_high"
    assert vegetation_class_problems(made, 3) == []
    # taking away a layer that is not there changes nothing; values for a
    # layer that is not there have nothing to change
    gone, found = burn_classes_from(
        {"gone": {"from": 1, "change": {"without": ["understory",
                                                    "overstory"]}}}, 3)
    made, found = burned(rock, gone[0], 3)
    assert found == [] and made.canopy == () and made.name == "rock_gone"
    made, found = burned(forest, gone[0], 3)
    assert found == [] and made.canopy == () and made.values == {}
    made, found = burned(grass, high, 3)
    assert found == ["has no overstory to change"]
    # a change may leave a class that cannot be
    odd, found = burn_classes_from({"odd": {"from": 1, "change": {
        "overstory": {"minimum_resistance": 9000}}}}, 3)
    assert found == []
    made, found = burned(forest, odd[0], 3)
    assert found == ["overstory.minimum_resistance: 9000 s m-1 is above the "
                     "maximum resistance, 5000"]


@pytest.mark.parametrize("place, value, key, said", [
    ("path", None, "path", "is missing"),
    ("severity", "high", "severity", "unknown key; expected one of path, "),
    ("classes", None, "classes", "is missing"),
    ("classes", {}, "classes", "must name the burn classes and what each"),
    ("classes", ["high"], "classes", "must name the burn classes and what"),
    ("classes.high", 300, "classes.high", "must be a mapping with from and "
     "change"),
    ("classes.very high", BURN["classes"]["high"], "classes.very high",
     "a class name may hold only letters, digits"),
    ("classes.high.to", 900, "classes.high.to", "unknown key; expected one "
     "of from, change"),
    ("classes.high.from", None, "classes.high.from", "is missing"),
    ("classes.high.from", "541", "classes.high.from", "must be a number: "
     "the burn severity from which the class holds; got '541'"),
    ("classes.high.from", 150, "classes", "high and moderate both start "
     "at a burn severity of 150"),
    ("classes.high.change", None, "classes.high.change", "is missing: say "
     "what the class changes"),
    ("classes.high.change", {}, "classes.high.change", "is missing: say "),
    ("classes.high.change", {"source": "x"}, "classes.high.change",
     "changes nothing"),
    ("classes.high.change.canopy", [], "classes.high.change.canopy",
     "unknown key; expected one of source, without, overstory, understory"),
    ("classes.high.change.without", "understory",
     "classes.high.change.without", "must be a list of overstory and "),
    ("classes.high.change.without", ["understory", "overstory"],
     "classes.high.change.overstory", "gives values for the overstory, "
     "which the class takes away"),
    ("classes.high.change.overstory.lai", [1, 2], "classes.high.change."
     "overstory.lai", "has 2 values; give one number for all months"),
    ("classes.high.change.overstory.lai", 30, "classes.high.change."
     "overstory.lai", "30 m2 m-2 is outside 0 to 20"),
    ("classes.high.change.overstory.root_fraction", [1, 0],
     "classes.high.change.overstory.root_fraction", "each of the 3 soil"),
    ("classes.moderate.change.understory", {},
     "classes.moderate.change.understory", "names no value"),
])
def test_one_mistake_in_the_burn_section(place, value, key, said, tmp_path):
    found = problems(configured({**VEGETATION, "burn": but(
        BURN, place, value)}), tmp_path)
    assert len(found) == 1, found
    assert found[0].startswith(f"vegetation.burn.{key}: "), found
    assert said in found[0]


def test_the_burn_section():
    given = parse_config(configured({**VEGETATION, "burn": BURN}),
                         "/case").vegetation.burn
    assert str(given.path) == "/case/rdnbr.tif"
    assert given.described == ("RdNBR, Sentinel-2", "2017", "")
    assert [(b.name, b.lowest) for b in given.classes] == [
        ("moderate", 150.0), ("high", 300.0)]
    assert given.classes[1].without == ("understory",)
    assert given.classes[1].values == {"overstory": {"lai": [0.5] * 12,
                                                     "cover": 0.3}}
    # the name of a class after a burn may not be that of a class of the map
    found = problems(configured({
        "map": "file", "path": "c.tif",
        "numbers": {1: "forest", 2: "forest_moderate"},
        "classes": {"forest": FOREST, "forest_moderate": FOREST},
        "burn": BURN}), "/case")
    assert found == [
        "vegetation.burn.classes: forest_moderate is a class of the map, "
        "and the name of forest after the burn class moderate"]
    assert problems(configured({**VEGETATION, "burn": "rdnbr.tif"}),
                    "/case") == ["vegetation.burn: must be a mapping with "
                                 "path and classes"]


def test_build_with_burn_classes(tmp_path, capsys):
    grid = camp_branch_grid(tmp_path).grid
    # severity rises from west to east, in 10 m cells that start beside
    # the grid; nothing east of column 60 of the grid
    west = grid.west - 33
    columns = int((grid.cols - 14) * grid.dx / 10)
    row = np.linspace(0, 900, columns)
    class_raster(tmp_path / "rdnbr.tif", np.tile(row, (260, 1)), west,
                 grid.north + 55, 10, dtype="float32")
    path = with_vegetation(tmp_path, burn={
        **BURN, "path": str(tmp_path / "rdnbr.tif")})
    assert main(["validate", str(path)]) == 0
    assert ("vegetation uniform, forest; the map of 2016-11-24; burn "
            "classes moderate from 150, high from 300") in \
        capsys.readouterr().out
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    folder = tmp_path / "out" / "standard_case"
    case = read_case(folder)
    mask = case.fields["basin_mask"].values == 1
    found = case.fields["vegetation_class"].values
    assert [c.name for c in case.vegetation.classes] == [
        "forest", "forest_moderate", "forest_high"]
    assert (found[~mask] == 1).all()
    counts = np.bincount(found[mask], minlength=4)[1:]
    assert (counts > 0).all()
    # severity does not fall from west to east, so neither does the class,
    # up to where the raster ends
    burned_ = np.where(mask, found, 0)
    for line in burned_[:, :grid.cols - 15]:
        inside = line[line > 0]
        assert (np.diff(inside.astype(int)) >= 0).all()
    burn = case.vegetation.burn
    assert burn.basin["cells"] == dict(zip(
        ["forest", "forest_moderate", "forest_high"], counts.tolist()))
    assert burn.basin["cells_without_burn_severity"] > 0
    assert f"forest_high {counts[2]}" in out
    assert "have no burn severity and count as not burned" in out
    described = json.loads((folder / "manifest.json").read_text())
    assert described["vegetation"]["burn"]["in_the_basin"]["cells"][
        "forest_high"] == counts[2]
    assert described["sources"]["burn"]["title"] == "RdNBR, Sentinel-2"
    with netCDF4.Dataset(folder / "terrain.nc") as nc:
        assert nc["vegetation_class"].sources == "vegetation burn"
        assert "the burn class of the mean burn severity" in nc[
            "vegetation_class"].method
    # a burn file that is not there is found before the work
    data = yaml.safe_load(path.read_text())
    data["case"]["output_dir"] = str(tmp_path / "again")
    data["vegetation"]["burn"]["path"] = str(tmp_path / "none.tif")
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 1
    assert "vegetation.burn.path: no such file" in capsys.readouterr().err
