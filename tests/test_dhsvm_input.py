"""DHSVM's input file, its state files and the folder with all of its
input."""

import copy
import csv
import os
from datetime import datetime, timedelta, timezone
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import rasterio
import yaml
from rasterio.crs import CRS
from rasterio.transform import from_origin
from shapely.geometry import box
from test_config import GOOD, REMOVE, changed, problems
from test_dhsvm_directions import valley
from test_forcing import FORCING, clear_sky, hours, records, table, weather
from test_routing import configuration
from test_soil import SOIL
from test_soil_depth import DEPTH
from test_vegetation import FOREST, GRASS, PLANTATION, VEGETATION

from casewright import __version__
from casewright.cli import main
from casewright.config import (ConfigError, Period, load_config, parse_config,
                               template_text)
from casewright.dhsvm import DhsvmFileError
from casewright.dhsvm.entries import MAX_LINE, check_lines
from casewright.dhsvm.input_set import (FORCING_FOLDER, INPUT, MAPS, OUTPUT,
                                        REMARKS, STATE, input_lines,
                                        write_input_set)
from casewright.dhsvm.settings import (CONSTANTS, MAP_VARIABLES,
                                       canopy_problems, constant_problems,
                                       time_step_hours)
from casewright.dhsvm.states import StateFileError, state_stamp
from casewright.standard_case import read_case

UTC = timezone.utc
KEYS = Path(__file__).parent / "fixtures" / "dhsvm" / "keys.csv"

# [CONSTANTS] of PNNL's Chiwawa example, INPUT.Chiwawa.Baseline at e6f333d,
# as written there. Left out are the keys that belong to options which are
# off, and `Precipitation Multiplier`, which is no key of DHSVM.
CHIWAWA = {
    "GROUND ROUGHNESS": "0.01", "SNOW ROUGHNESS": "0.03",
    "RAIN THRESHOLD": "-0.450848", "SNOW THRESHOLD": "0.455319",
    "SNOW WATER CAPACITY": "0.06", "REFERENCE HEIGHT": "75.0",
    "RAIN LAI MULTIPLIER": "0.0001", "SNOW LAI MULTIPLIER": "0.0005",
    "MIN INTERCEPTED SNOW": "0.005", "OUTSIDE BASIN VALUE": "0",
    "TEMPERATURE LAPSE RATE": "-0.0065",
    "PRECIPITATION LAPSE RATE": "3e-06",
    "ALBEDO ACCUMULATION LAMBDA": "0.95", "ALBEDO MELTING LAMBDA": "0.7",
    "ALBEDO ACCUMULATION MIN": "0.4", "ALBEDO MELTING MIN": "0.3"}
# what DHSVM takes for the two keys that are not there (InitConstants.c:127
# and 600)
DEFAULTS = {"MAX SURFACE SNOW LAYER DEPTH": "0.125",
            "FRESH SNOW ALBEDO": "0.85"}
# [OPTIONS] as this package always writes it, but for `Gradient`, `Variable
# Light Transmittance` and `Interpolation`
OPTIONS = {
    "FORMAT": "BIN", "EXTENT": "BASIN", "FLOW ROUTING": "NETWORK",
    "SENSIBLE HEAT FLUX": "FALSE", "INFILTRATION": "STATIC", "MM5": "FALSE",
    "QPF": "FALSE", "PRISM": "FALSE", "GRIDDED MET DATA": "FALSE",
    "CANOPY RADIATION ATTENUATION MODE": "FIXED", "SHADING": "FALSE",
    "SNOTEL": "FALSE", "OUTSIDE": "TRUE", "RHOVERRIDE": "FALSE",
    "PRECIPITATION SOURCE": "STATION", "WIND SOURCE": "STATION",
    "TEMPERATURE LAPSE RATE": "CONSTANT",
    "PRECIPITATION LAPSE RATE": "CONSTANT", "STREAM TEMPERATURE": "FALSE",
    "RIPARIAN SHADING": "FALSE", "CANOPY GAPPING": "FALSE",
    "SNOW SLIDING": "FALSE", "PRECIPITATION SEPARATION": "FALSE",
    "SNOW STATISTICS": "FALSE", "ROUTING NEIGHBORS": "8"}
# the constants of the configuration: PNNL's, and a height above the forest
GIVEN = {
    "reference_height": 36, "ground_roughness": 0.01, "snow_roughness": 0.03,
    "rain_threshold": -0.450848, "snow_threshold": 0.455319,
    "snow_water_capacity": 0.06, "rain_lai_multiplier": 0.0001,
    "min_intercepted_snow": 0.005, "temperature_lapse_rate": -0.0065,
    "precipitation_lapse_rate": 3e-6, "max_surface_snow_layer": 0.125,
    "fresh_snow_albedo": 0.85, "albedo_accumulation_lambda": 0.95,
    "albedo_melting_lambda": 0.7, "albedo_accumulation_min": 0.4,
    "albedo_melting_min": 0.3}
DHSVM = {"time_zone_meridian": -75, "gradient": "topography",
         "variable_light_transmittance": True, "constants": GIVEN,
         "start": "cold"}
STATES = ("Interception.State", "Snow.State", "Soil.State")


# ---------------------------- the helpers ------------------------------
def settled(place=None, value=None, base=DHSVM):
    """The settings of DHSVM with one of them changed."""
    settings = copy.deepcopy(base)
    if place is not None:
        *parents, last = place.split(".")
        target = settings
        for parent in parents:
            target = target.setdefault(parent, {})
        if value is REMOVE:
            del target[last]
        else:
            target[last] = value
    return settings


def complete(settings=DHSVM, **sections):
    """A configuration with every section that DHSVM needs; one day of June
    2016, from midnight UTC on."""
    data = copy.deepcopy(GOOD)
    data.update(copy.deepcopy(dict(
        soil={**SOIL, "depth": DEPTH}, vegetation=VEGETATION,
        forcing=FORCING, models={"dhsvm": settings},
        period={"start": "2016-06-01", "end": "2016-06-02",
                "timestep_minutes": 60})))
    removed = [k for k, v in sections.items() if v is REMOVE]
    data.update(copy.deepcopy({k: v for k, v in sections.items()
                               if k not in removed}))
    return {k: v for k, v in data.items() if k not in removed}


def camp_branch(folder, settings=DHSVM, **sections):
    """The file of a complete configuration for the Camp Branch fixture."""
    table(folder / "valley.txt", weather(24))
    path = configuration(folder)
    data = yaml.safe_load(path.read_text())
    data = {**complete(settings, **sections),
            **{k: data[k] for k in ("case", "basin", "grid", "dem",
                                    "routing")}}
    path.write_text(yaml.safe_dump(data))
    return path


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """What `casewright build` writes for Camp Branch."""
    folder = tmp_path_factory.mktemp("camp_branch")
    path = camp_branch(folder)
    assert main(["build", str(path)]) == 0
    return folder / "out"


# Another place: a valley in the Andes in UTM zone 19 south, in the winter of
# 2011, in steps of half an hour, with two stations and another clock.
ANDES = CRS.from_epsg(32719)
SOUTH, WEST = -33.4, -70.6
JULY = datetime(2011, 7, 10, 3, tzinfo=UTC)
HALF = timedelta(minutes=30)
ANDES_SETTINGS = {
    "time_zone_meridian": -60, "gradient": "watertable",
    "variable_light_transmittance": False, "start": "cold",
    "constants": {
        "reference_height": 12.5, "ground_roughness": 0.02,
        "snow_roughness": 0.001, "rain_threshold": -1, "snow_threshold": 3,
        "snow_water_capacity": 0.05, "rain_lai_multiplier": 0.0002,
        "min_intercepted_snow": 0.004, "temperature_lapse_rate": -0.0055,
        "precipitation_lapse_rate": 0.0007, "max_surface_snow_layer": 0.1,
        "fresh_snow_albedo": 0.9, "albedo_accumulation_lambda": 0.92,
        "albedo_melting_lambda": 0.75, "albedo_accumulation_min": 0.45,
        "albedo_melting_min": 0.35}}


def andes_case(folder, step=HALF):
    """The files of a complete configuration for the other place, one day
    in steps of ``step``; return the configuration file."""
    west, north, cell = 350000, 6300000, 30.0
    dem = valley(with_bench=False) + 2400
    with rasterio.open(folder / "dem.tif", "w", driver="GTiff",
                       dtype="float32", count=1, crs=ANDES,
                       transform=from_origin(west, north, cell, cell),
                       height=dem.shape[0], width=dem.shape[1]) as dst:
        dst.write(dem, 1)
    gpd.GeoDataFrame(geometry=[box(
        west, north - cell * dem.shape[0], west + cell * dem.shape[1],
        north)], crs=ANDES).to_file(folder / "basin.gpkg")
    count = timedelta(days=1) // step
    values = weather(count, JULY, step, shortwave=np.round(clear_sky(
        hours(count, JULY, step), step, SOUTH, WEST), 4))
    for name in ("low", "high"):
        table(folder / f"{name}.txt", values, start=JULY, step=step,
              clock=0, stamp="start")
    data = complete(
        ANDES_SETTINGS,
        case={"name": "andes", "output_dir": "out"},
        basin={"polygon": "basin.gpkg"},
        grid={"crs": "EPSG:32719", "resolution": cell},
        dem={"path": "dem.tif"},
        routing={"channel_area_m2": 36000},
        soil={"map": "uniform", "class": "loam", "layers_m": [0.2, 0.5],
              "every_class": {"thermal_conductivity": 7},
              "depth": {"map": "uniform", "depth_m": 1.5}},
        vegetation={"map": "uniform", "class": "steppe", "classes": {
            "steppe": {"canopy": ["understory"], "understory": {
                "height": 0.4, "lai": 1.5, "albedo": 0.22,
                "minimum_resistance": 140, "root_fraction": [0.7, 0.3]}}}},
        forcing={**FORCING, "utc_offset_hours": 0, "stamp": "start",
                 "interpolation": "nearest", "wind_height_m": 12.5,
                 "stations": [
                     {"name": "low", "x": 350100, "y": 6299500,
                      "elevation_m": 2410, "path": "low.txt"},
                     {"name": "high", "x": 350300, "y": 6299900,
                      "elevation_m": 2395, "path": "high.txt"}]},
        period={"start": "2011-07-10T03:00", "end": "2011-07-11T03:00",
                "timestep_minutes": step // timedelta(minutes=1)})
    path = folder / "case.yaml"
    path.write_text(yaml.safe_dump(data))
    return path


@pytest.fixture(scope="module")
def andes(tmp_path_factory):
    folder = tmp_path_factory.mktemp("andes")
    assert main(["build", str(andes_case(folder))]) == 0
    return folder / "out"


def read_input(path):
    """The input file as DHSVM reads it (GetInit.c:217-290, 420-460 at
    e6f333d): {section: {key in capitals: text}}. No line may be longer than
    DHSVM's buffer, and no key may stand twice."""
    found, section = {}, None
    text = path.read_bytes()
    assert text.endswith(b"\n")
    for raw in text.splitlines():
        assert len(raw) <= 253, raw
        line = raw.decode().partition("#")[0].strip()
        if line.startswith("["):
            section = line[1:line.index("]")].strip().upper()
            assert section not in found
            found[section] = {}
        elif "=" in line:
            key, _, value = line.partition("=")
            key = " ".join(key.replace("\t", "").split()).upper()
            assert key not in found[section], key
            found[section][key] = value.strip()
        else:
            assert not line, line
    return found


def moment(text):
    """A date as DHSVM reads it, MM/DD/YYYY-HH:MM."""
    return datetime.strptime(text, "%m/%d/%Y-%H:%M")


def state(folder, kind, shape):
    """The maps of a state file."""
    path, = folder.glob(f"{kind}.*.bin")
    return np.fromfile(path, "<f4").reshape(-1, *shape)


def again(built, tmp_path, settings=DHSVM, change=None):
    """Write the input of DHSVM once more for the case of ``built``, with
    other settings; ``change`` may alter the case first."""
    case = read_case(built / "standard_case")
    if change is not None:
        change(case)
    config = parse_config(complete(settings), tmp_path)
    folder = tmp_path / "again"
    folder.mkdir()
    notes = write_input_set(case, config.dhsvm, config.period, folder)
    return folder, "\n".join(notes)


# ------------------------- the configuration ---------------------------
def test_the_settings_of_dhsvm(tmp_path):
    config = parse_config(complete(), tmp_path)
    assert config.models == ("dhsvm",)
    given = config.dhsvm
    assert (given.meridian, given.gradient, given.variable_light) == (
        -75.0, "topography", True)
    assert given.constants == {k: float(v) for k, v in GIVEN.items()}
    assert set(GIVEN) == set(CONSTANTS)
    # what DHSVM writes out unless asked for more
    assert (given.start, given.streamflow, given.state_at_end, given.pixels,
            given.maps) == (None, "outlets", True, (), ())


def test_the_output_that_is_asked_for(tmp_path):
    given = parse_config(complete(settled("output", {
        "streamflow": "all", "state_at_end": False,
        "pixels": [{"name": "ridge", "x": 267000, "y": 3895000}],
        "maps": [{"variable": "Snow.Swq",
                  "times": ["2016-06-01T12:00", "2016-06-02"]},
                 {"variable": "Soil.Moist", "layer": 3,
                  "times": ["2016-06-01T07:00-05:00"]}]})),
        tmp_path).dhsvm
    assert (given.streamflow, given.state_at_end) == ("all", False)
    assert [(p.name, p.x, p.y) for p in given.pixels] == [
        ("ridge", 267000.0, 3895000.0)]
    noon = datetime(2016, 6, 1, 12, tzinfo=UTC)
    assert [(m.variable, m.layer, m.times) for m in given.maps] == [
        ("Snow.Swq", None, (noon, datetime(2016, 6, 2, tzinfo=UTC))),
        ("Soil.Moist", 3, (noon,))]


def test_a_start_from_the_states_of_an_earlier_run(tmp_path):
    given = parse_config(complete(settled("start", {
        "folder": "warm", "stamp": "10.01.2015.00.00.00"})), tmp_path)
    assert given.dhsvm.start.folder == (tmp_path / "warm").resolve()
    assert given.dhsvm.start.stamp == "10.01.2015.00.00.00"
    # without a stamp, that of the start of the period on DHSVM's clock
    given = parse_config(complete(settled("start", {"folder": "warm"})),
                         tmp_path)
    assert given.dhsvm.start.stamp is None


def test_models_as_a_list_or_as_a_mapping(tmp_path):
    """`dhsvm:` with every line below it commented out is None."""
    as_list = parse_config(changed("models", ["dhsvm", "ef5"]), tmp_path)
    as_mapping = parse_config(
        changed("models", {"dhsvm": None, "ef5": None}), tmp_path)
    assert as_list == as_mapping
    assert as_list.dhsvm is None
    assert problems(changed("models", {}), tmp_path) == problems(
        changed("models", []), tmp_path)
    assert "models: wflow_sbm is planned but not supported yet" in problems(
        changed("models", {"wflow_sbm": None}), tmp_path)
    assert "models: unknown model 'DHSVM'; expected one of dhsvm, ef5" in \
        problems(changed("models", {"DHSVM": None}), tmp_path)
    found, = problems(changed("models", {"ef5": {"kc": 1}}), tmp_path)
    assert found.startswith("models.ef5: has no settings yet")
    found, = problems(changed("models", {"dhsvm": "yes"}), tmp_path)
    assert found.startswith("models.dhsvm: must be a mapping")


@pytest.mark.parametrize("place, value, key, said", [
    ("meridian", 0, "meridian", "unknown key"),
    ("time_zone_meridian", REMOVE, "time_zone_meridian", "is missing"),
    ("time_zone_meridian", "EST", "time_zone_meridian", "must be a number"),
    ("time_zone_meridian", 181, "time_zone_meridian", "from -180 to 180"),
    # the longitude of a basin is no meridian of a time zone
    ("time_zone_meridian", -83.55, "time_zone_meridian",
     "standard time of the clock"),
    ("gradient", REMOVE, "gradient", "is missing"),
    ("gradient", "TOPOGRAPHY", "gradient",
     "must be one of topography, watertable, got 'TOPOGRAPHY'"),
    ("variable_light_transmittance", REMOVE, "variable_light_transmittance",
     "is missing"),
    ("variable_light_transmittance", "TRUE", "variable_light_transmittance",
     "must be true or false, got 'TRUE'"),
    ("constants", REMOVE, "constants", "is missing"),
    ("constants", 3, "constants", "must be a mapping"),
    ("constants.reference_height", REMOVE, "constants.reference_height",
     "is missing"),
    ("constants.reference_height", "36 m", "constants.reference_height",
     "must be a number, got '36 m'"),
    ("constants.precipitation_multiplier", 1,
     "constants.precipitation_multiplier", "unknown key"),
    # a rate for a kilometre, and a share as a percentage
    ("constants.temperature_lapse_rate", -6.5,
     "constants.temperature_lapse_rate",
     "must be from -0.02 to 0.02 degC/m, got -6.5"),
    ("constants.snow_water_capacity", 6, "constants.snow_water_capacity",
     "must be from 0 to 1, got 6"),
    ("constants.ground_roughness", 0, "constants.ground_roughness",
     "must be above 0 and at most 1 m, got 0"),
    # DHSVM would never look at it (MakeLocalMetData.c:288-289)
    ("constants.rain_threshold", 0.5, "constants.rain_threshold",
     "must not be above snow_threshold, 0.455319 degC"),
    ("constants.albedo_melting_min", 0.9, "constants.albedo_melting_min",
     "must not be above fresh_snow_albedo, 0.85"),
    # not above the top of the forest
    ("constants.reference_height", 20, "constants.reference_height",
     "20 m is not above the tallest canopy, 20 m in forest"),
    ("start", REMOVE, "start", "is missing"),
    ("start", "warm", "start", "must be cold, or"),
    ("start", {"stamp": "10.01.2015.00.00.00"}, "start.folder",
     "is missing"),
    ("start", {"folder": "a", "stamp": "2015-10-01"}, "start.stamp",
     "must be the date in the names of the state files"),
    ("start", {"folder": "a", "date": 1}, "start.date", "unknown key"),
    ("output", ["all"], "output", "must be a mapping"),
    ("output.flow", 1, "output.flow", "unknown key"),
    ("output.streamflow", "none", "output.streamflow",
     "must be one of outlets, all"),
    ("output.state_at_end", 1, "output.state_at_end",
     "must be true or false"),
    ("output.pixels", {"name": "a"}, "output.pixels", "must be a list"),
    ("output.pixels", [{"name": "a", "x": 1.0}], "output.pixels.a.y",
     "is missing"),
    ("output.pixels", [{"name": "a b", "x": 1.0, "y": 2.0}],
     "output.pixels.1.name", "may hold only letters"),
    ("output.pixels", [{"name": "a", "x": 1.0, "y": 2.0}] * 2,
     "output.pixels", "'a' is there twice"),
    ("output.maps", "Snow.Swq", "output.maps", "must be a list"),
    ("output.maps", [{"variable": "SWE", "times": ["2016-06-02"]}],
     "output.maps.1.variable", "must be one of Evap.ETot, "),
    ("output.maps", [{"variable": "Snow.Swq", "layer": 1,
                      "times": ["2016-06-02"]}],
     "output.maps.1.layer", "Snow.Swq has no layers"),
    ("output.maps", [{"variable": "Soil.Moist", "times": ["2016-06-02"]}],
     "output.maps.1.layer", "is missing"),
    # three soil layers, and two canopy layers with the soil below them
    ("output.maps", [{"variable": "Soil.Moist", "layer": 4,
                      "times": ["2016-06-02"]}],
     "output.maps.1.layer", "must be from 1 to 3, got 4"),
    ("output.maps", [{"variable": "Evap.EAct", "layer": 4,
                      "times": ["2016-06-02"]}],
     "output.maps.1.layer", "must be from 1 to 3, got 4"),
    ("output.maps", [{"variable": "Snow.Swq", "times": []}],
     "output.maps.1.times", "must be a list"),
    # a map holds the values at the end of a step of the period
    ("output.maps", [{"variable": "Snow.Swq", "times": ["2016-06-01"]}],
     "output.maps.1.times", "2016-06-01 00:00 UTC is not the end of a step"),
    ("output.maps", [{"variable": "Snow.Swq",
                      "times": ["2016-06-01T01:30"]}],
     "output.maps.1.times", "2016-06-01 01:30 UTC is not the end of a step"),
    ("output.maps", [{"variable": "Snow.Swq",
                      "times": ["2016-06-02T01:00"]}],
     "output.maps.1.times", "2016-06-02 01:00 UTC is not the end of a step"),
    # DHSVM would write both to one file
    ("output.maps", [{"variable": "Snow.Swq", "times": ["2016-06-02"]}] * 2,
     "output.maps", "Snow.Swq is there twice"),
])
def test_one_mistake_in_the_settings(place, value, key, said, tmp_path):
    found = problems(complete(settled(place, value)), tmp_path)
    assert len(found) == 1, found
    assert found[0].startswith(f"models.dhsvm.{key}: "), found
    assert said in found[0]


@pytest.mark.parametrize("section", ["soil", "vegetation", "forcing"])
def test_the_sections_that_the_input_of_dhsvm_needs(section, tmp_path):
    more = {"vegetation": REMOVE} if section == "soil" else {}
    found = problems(complete(**{section: REMOVE, **more}), tmp_path)
    assert (f"models.dhsvm: the input files of DHSVM need the section "
            f"{section}") in found
    # without the settings the build writes the standard case alone, for
    # which none of them is needed
    data = complete(None, **{section: REMOVE, **more})
    assert parse_config(data, tmp_path).dhsvm is None


def test_the_input_of_dhsvm_needs_a_soil_depth(tmp_path):
    found = problems(complete(soil=SOIL), tmp_path)
    assert found == ["models.dhsvm: the input files of DHSVM need the "
                     "section soil.depth"]


def test_an_error_elsewhere_is_told_once(tmp_path):
    """A forcing that is there but wrong is not called missing."""
    found = problems(complete(forcing={**FORCING, "stamp": "middle"}),
                     tmp_path)
    assert found == ["forcing.stamp: must be one of start, end, got "
                     "'middle'"]


@pytest.mark.parametrize("meridian, minutes, start, said", [
    # midnight UTC is 19:00 on the clock of the meridian 75 west
    (-75, 60, "2016-06-01", None),
    (-75, 180, "2016-06-01", "2016-05-31 19:00 on its clock, UTC-5"),
    (-75, 180, "2016-06-01T02:00", None),
    (-120, 720, "2016-06-01", "2016-05-31 16:00 on its clock, UTC-8"),
    (-120, 720, "2016-06-01T00:00-08:00", None),
    # Nepal: 5 hours and 45 minutes
    (86.25, 60, "2016-06-01", "2016-06-01 05:45 on its clock, UTC+5:45"),
    (86.25, 15, "2016-06-01", None),
    (0, 1440, "2016-06-01", None)])
def test_the_start_is_a_step_on_the_clock_of_dhsvm(meridian, minutes, start,
                                                   said, tmp_path):
    """DHSVM stops with status 9 unless a step starts at midnight of its own
    clock (Calendar.c:403-414)."""
    data = complete(settled("time_zone_meridian", meridian))
    first = datetime.fromisoformat(start)
    data["period"] = {"start": start, "timestep_minutes": minutes,
                      "end": (first + timedelta(days=2)).isoformat()}
    if said is None:
        assert parse_config(data, tmp_path).dhsvm.meridian == meridian
        return
    found, = problems(data, tmp_path)
    assert found.startswith("period.start: DHSVM needs a start that is a "
                            "whole number of steps after midnight; this is ")
    assert said in found


def test_the_step_must_divide_a_day(tmp_path):
    data = complete()
    data["period"] = {"start": "2016-06-01T05:00", "timestep_minutes": 420,
                      "end": "2016-06-08T05:00"}
    assert problems(data, tmp_path) == [
        "period.timestep_minutes: DHSVM needs a step that divides 24 hours"]


def test_the_folder_with_the_states_must_be_there(tmp_path):
    path = camp_branch(tmp_path, settled("start", {"folder": "warm"}))
    with pytest.raises(ConfigError) as exc:
        load_config(path, check_files=True)
    assert exc.value.problems == [
        f"models.dhsvm.start.folder: no such folder: {tmp_path / 'warm'}"]


def test_the_template_has_the_settings_of_dhsvm(tmp_path):
    """With 13 constants of PNNL's, DHSVM's own defaults for two that PNNL's
    example has not, and a height for the wind above the trees of the
    user."""
    path = tmp_path / "case.yaml"
    path.write_text(template_text())
    given = load_config(path).dhsvm
    assert given.start is None
    written = {CONSTANTS[name].key.upper(): value
               for name, value in given.constants.items()}
    same = [key for key, value in CHIWAWA.items()
            if written.get(key) == float(value)]
    for key, value in {**CHIWAWA, **DEFAULTS}.items():
        if key in ("SNOW LAI MULTIPLIER", "OUTSIDE BASIN VALUE"):
            assert key not in written       # fixed: see OPTIONS
        elif key != "REFERENCE HEIGHT":     # above the trees of the user
            assert written[key] == float(value), key
    assert set(written) <= {*CHIWAWA, *DEFAULTS}
    # as the comment in the template and PLAN.md 2.9 say
    assert (len(same), len(DEFAULTS), len(written)) == (13, 2, 16)


def test_constants_that_do_not_go_together():
    good = {name: float(value) for name, value in GIVEN.items()}
    assert constant_problems(good) == []
    # one threshold for rain and snow is a choice, not a mistake
    assert constant_problems({**good, "rain_threshold": 0.455319}) == []
    # DHSVM takes the logarithm of the height over the roughness
    (name, said), = constant_problems({**good, "reference_height": 0.03})
    assert (name, said) == ("snow_roughness",
                            "must be below reference_height, 0.03 m")


# ----------------------- the wind above the trees ----------------------
def canopy(vegetation, **constants):
    given = parse_config(complete(
        vegetation=vegetation, settings=settled("constants", {
            **GIVEN, "reference_height": 200})), ".")
    return canopy_problems(given.vegetation.classes,
                           {**given.dhsvm.constants, **constants})


def test_the_reference_height_is_above_every_canopy():
    both = {"map": "file", "path": "cover.tif", "numbers": {
        1: "grass", 2: "forest"}, "classes": {
            "grass": GRASS, "forest": FOREST}}
    assert canopy(both, reference_height=20.1) == []
    (key, said), = canopy(both, reference_height=20.0)
    assert key == "reference_height"
    assert said.startswith("20 m is not above the tallest canopy, 20 m in "
                           "forest")
    assert "CalcAerodynamic.c" in said
    # the understory counts where there are no trees
    low = {**both, "numbers": {1: "grass"}, "classes": {"grass": GRASS}}
    assert canopy(low, reference_height=0.6) == []
    (_, said), = canopy(low, reference_height=0.5)
    assert "0.5 m in grass" in said


def test_a_trunk_space_that_ends_in_the_roughness_of_the_ground():
    """Without an understory DHSVM compares the two and stops with status 48
    (CalcAerodynamic.c:120-128)."""
    planted = {**VEGETATION, "class": "plantation", "classes": {
        "plantation": PLANTATION}}
    # 0.33 of 20 m
    assert canopy(planted, ground_roughness=6.6) == []
    (key, said), = canopy(planted, ground_roughness=6.61)
    assert key == "ground_roughness"
    assert "plantation: the trunk space of the overstory ends at 6.6 m" in \
        said
    # with an understory its height counts, which vegetation.py compares
    assert canopy(VEGETATION, ground_roughness=6.61) == []


def test_canopies_of_burn_classes_are_judged_too(built, tmp_path):
    """The configuration knows the classes of the map alone; the class after
    a fire comes with the case."""
    def taller(case):
        forest = case.vegetation.classes[0]
        values = copy.deepcopy(forest.values)
        values["overstory"]["height"] = 36.0
        object.__setattr__(case.vegetation, "classes", (
            forest, type(forest)("forest_high", forest.canopy, values,
                                 forest.sources)))
    with pytest.raises(DhsvmFileError, match="36 m is not above the tallest "
                                             "canopy, 36 m in forest_high"):
        again(built, tmp_path, change=taller)


# --------------------------- the input file ----------------------------
def test_every_key_is_one_that_dhsvm_reads(built, andes, tmp_path):
    with open(KEYS, newline="") as f:
        known = {(row["section"], row["key"]) for row in csv.DictReader(f)}
    assert len(known) == 213
    asked, _ = again(built, tmp_path, settled("output", {
        "pixels": [{"name": "outlet", "x": 268520, "y": 3894493}],
        "maps": [{"variable": "Soil.Moist", "layer": 1,
                  "times": ["2016-06-02"]}]}))
    for folder in (built / "dhsvm", andes / "dhsvm", asked):
        written = read_input(folder / INPUT)
        for section, entries in written.items():
            for key in entries:
                words = key.split()
                forms = {" ".join("%d" if i >= len(words) - n else word
                                  for i, word in enumerate(words))
                         for n in range(3)
                         if all(w.isdigit() for w in words[len(words) - n:])}
                assert any((section, form) in known for form in forms), key
        # the lines of the present inputs that DHSVM does not read
        assert "PRECIPITATION MULTIPLIER" not in written["CONSTANTS"]
        assert "OVERLAND ROUTING" not in written["OPTIONS"]
        assert not [key for key in written["SOILS"] if key.startswith(
            ("RESIDUAL WATER CONTENT", "MANNINGS N"))]


def test_the_input_file_of_camp_branch(built):
    written = read_input(built / "dhsvm" / INPUT)
    assert list(written) == ["OPTIONS", "AREA", "TIME", "CONSTANTS",
                             "TERRAIN", "ROUTING", "METEOROLOGY", "SOILS",
                             "VEGETATION", "OUTPUT"]
    assert written["OPTIONS"] == {
        **OPTIONS, "GRADIENT": "TOPOGRAPHY", "INTERPOLATION": "INVDIST",
        "VARIABLE LIGHT TRANSMITTANCE": "TRUE"}
    numbers = {k: float(v) for k, v in {**CHIWAWA, **DEFAULTS}.items()}
    assert {k: float(v) for k, v in written["CONSTANTS"].items()} == {
        **numbers, "REFERENCE HEIGHT": 36.0}
    # an exponent is read, but not every reader of the file knows one
    assert "e" not in "".join(written["CONSTANTS"].values())
    assert written["TIME"] == {
        "TIME STEP": "1", "MODEL START": "05/31/2016-19:00",
        "MODEL END": "06/01/2016-18:00"}
    assert written["OUTPUT"] == {
        "OUTPUT DIRECTORY": "output/", "INITIAL STATE DIRECTORY": "state/",
        "NUMBER OF OUTPUT PIXELS": "0", "NUMBER OF MODEL STATES": "1",
        # the end of the period, for a run that goes on from there
        "STATE DATE 1": "06/01/2016-19:00", "NUMBER OF MAP VARIABLES": "0",
        "NUMBER OF IMAGE VARIABLES": "0", "NUMBER OF GRAPHICS": "0"}


def test_another_place_and_another_period(andes):
    """Every value comes from the case or from its configuration."""
    case = read_case(andes / "standard_case")
    written = read_input(andes / "dhsvm" / INPUT)
    assert written["OPTIONS"] == {
        **OPTIONS, "GRADIENT": "WATERTABLE", "INTERPOLATION": "NEAREST",
        "VARIABLE LIGHT TRANSMITTANCE": "FALSE"}
    area = dict(written["AREA"])
    latitude, longitude = (float(area.pop(key)) for key in (
        "CENTER LATITUDE", "CENTER LONGITUDE"))
    # the centre of the grid, 350225 E and 6299700 N in UTM zone 19 south, by
    # Krueger's series and not by the library that the package uses
    assert (latitude, longitude) == pytest.approx((-33.431635, -70.611122),
                                                  abs=2e-6)
    assert area == {
        "COORDINATE SYSTEM": "UTM",
        "EXTREME NORTH": f"{case.grid.north:.0f}",
        "EXTREME WEST": f"{case.grid.west:.0f}", "TIME ZONE MERIDIAN": "-60",
        "NUMBER OF ROWS": str(case.grid.rows),
        "NUMBER OF COLUMNS": str(case.grid.cols), "GRID SPACING": "30"}
    assert written["TIME"] == {
        "TIME STEP": "0.5", "MODEL START": "07/09/2011-23:00",
        "MODEL END": "07/10/2011-22:30"}
    given = ANDES_SETTINGS["constants"]
    assert {k: float(v) for k, v in written["CONSTANTS"].items()} == {
        **{CONSTANTS[k].key.upper(): float(v) for k, v in given.items()},
        "SNOW LAI MULTIPLIER": 0.0005, "OUTSIDE BASIN VALUE": 0.0}
    assert written["METEOROLOGY"] == {
        "NUMBER OF STATIONS": "2",
        "STATION NAME 1": "low", "NORTH COORDINATE 1": "6299500",
        "EAST COORDINATE 1": "350100", "ELEVATION 1": "2410",
        "STATION FILE 1": "forcing/low.txt",
        "STATION NAME 2": "high", "NORTH COORDINATE 2": "6299900",
        "EAST COORDINATE 2": "350300", "ELEVATION 2": "2395",
        "STATION FILE 2": "forcing/high.txt"}
    assert written["SOILS"]["SOIL DESCRIPTION 1"] == "loam"
    assert written["SOILS"]["NUMBER OF SOIL LAYERS 1"] == "2"
    assert written["VEGETATION"]["VEGETATION DESCRIPTION 1"] == "steppe"
    assert written["OUTPUT"]["STATE DATE 1"] == "07/10/2011-23:00"
    text = (andes / "dhsvm" / INPUT).read_text().lower()
    assert "andes" in text and "camp" not in text and "chiwawa" not in text


def test_the_head_of_the_file_says_how_to_run_it(built):
    head = (built / "dhsvm" / INPUT).read_text().split("[")[0]
    assert all(line.startswith("#") for line in head.splitlines() if line)
    assert "camp_branch" in head and f"casewright {__version__}" in head
    assert "DHSVM INPUT" in head and "UTC-5" in head


def test_the_area_of_camp_branch(built):
    case = read_case(built / "standard_case")
    area = read_input(built / "dhsvm" / INPUT)["AREA"]
    # the coordinates in full; DHSVM holds them in 8 bytes, the cell in 4
    assert float(area["EXTREME NORTH"]) == case.grid.north
    assert float(area["EXTREME WEST"]) == case.grid.west
    assert np.float32(float(area["GRID SPACING"])) == np.float32(
        case.grid.dx)
    assert (float(area["CENTER LATITUDE"]), float(area["CENTER LONGITUDE"])
            ) == pytest.approx((35.18, -83.55), abs=0.02)
    assert area["TIME ZONE MERIDIAN"] == "-75"


def test_the_maps_are_those_of_the_case(built):
    folder = built / "dhsvm"
    case = read_case(built / "standard_case")
    written = read_input(folder / INPUT)
    shape = case.grid.shape
    inside = case.fields["basin_mask"].values == 1

    def read(section, key, kind):
        path = folder / written[section][key]
        assert path.parent.name == MAPS
        return np.fromfile(path, kind).reshape(shape)
    dem = read("TERRAIN", "DEM FILE", "<f4")
    ground = case.fields["elevation"].values
    assert dem[inside].tobytes() == ground[inside].tobytes()
    assert np.isfinite(dem).all()
    mask = read("TERRAIN", "BASIN MASK FILE", "u1")
    assert (mask == inside).all() and set(np.unique(mask)) == {0, 1}
    assert (read("SOILS", "SOIL MAP FILE", "u1") == 1).all()
    assert (read("SOILS", "SOIL DEPTH FILE", "<f4")
            == case.fields["soil_depth"].values).all()
    assert (read("VEGETATION", "VEGETATION MAP FILE", "u1") == 1).all()
    for key in ("STREAM CLASS FILE", "STREAM NETWORK FILE",
                "STREAM MAP FILE"):
        assert (folder / written["ROUTING"][key]).stat().st_size > 0
    assert len(written["ROUTING"]) == 3


def test_a_cell_without_elevation(built, tmp_path):
    """Outside the basin DHSVM does not use the DEM
    (SlopeAspect.c:264-267), so -9999 stands there."""
    def hole(case):
        case.fields["elevation"].values[0, 0] = np.nan
    folder, _ = again(built, tmp_path, change=hole)
    assert np.fromfile(folder / MAPS / "dem.bin", "<f4")[0] == -9999

    def deep(case):
        row, col = np.argwhere(case.fields["basin_mask"].values == 1)[0]
        case.fields["elevation"].values[row, col] = np.nan
    (tmp_path / "again").rename(tmp_path / "first")
    with pytest.raises(DhsvmFileError, match="1 cells of the basin have no "
                                             "elevation"):
        again(built, tmp_path, change=deep)


def test_the_period_is_that_of_the_station_files(built, andes):
    """Start, end and step agree with the first record, the last record and
    the spacing of every file."""
    for folder, count in ((built / "dhsvm", 1), (andes / "dhsvm", 2)):
        written = read_input(folder / INPUT)
        time, stations = written["TIME"], written["METEOROLOGY"]
        assert stations["NUMBER OF STATIONS"] == str(count)
        for number in range(1, count + 1):
            path = folder / stations[f"STATION FILE {number}"]
            assert path.parent.name == FORCING_FOLDER
            dates = list(records(path))
            assert dates[0] == moment(time["MODEL START"])
            assert dates[-1] == moment(time["MODEL END"])
            assert {b - a for a, b in zip(dates, dates[1:])} == {
                timedelta(hours=float(time["TIME STEP"]))}


@pytest.mark.parametrize("minutes", [
    m for m in range(1, 1441) if 1440 % m == 0])
def test_dhsvm_makes_whole_seconds_of_the_step(minutes):
    """DHSVM reads the step in hours as a 4-byte float, multiplies it with
    3600 and drops what is behind the point (InitConstants.c:505-520). A
    third of an hour as 0.333333 would be 1199 seconds."""
    text = time_step_hours(timedelta(minutes=minutes))
    read = np.float32(float(text))
    assert int(read * np.float32(3600)) == minutes * 60
    # and with more digits in between, as on another processor
    assert int(float(read) * 3600) == minutes * 60
    assert float(text) == pytest.approx(minutes / 60, rel=1e-6)


def test_lines_are_counted_in_bytes():
    """DHSVM's buffer holds bytes, and a letter outside ASCII has two or
    more (GetInit.c:431-438)."""
    line = "Soil Description 1 = " + "é" * 116
    assert len(line) < MAX_LINE and len(line.encode()) == MAX_LINE
    check_lines([line], "soil class", DhsvmFileError)
    with pytest.raises(DhsvmFileError, match="has 255 bytes"):
        check_lines([line + "é"], "soil class", DhsvmFileError)


def test_remarks_do_not_make_a_line_too_long(built, tmp_path):
    """A comment counts for DHSVM's buffer too; read_input measures."""
    def long_name(case):
        forest = case.vegetation.classes[0]
        object.__setattr__(case.vegetation, "classes", (type(forest)(
            "é" * 100, forest.canopy, forest.values, forest.sources),))
    folder, _ = again(built, tmp_path, change=long_name)
    assert read_input(folder / INPUT)["VEGETATION"][
        "VEGETATION DESCRIPTION 1"] == "é" * 100


def test_a_remark_stands_apart_from_the_value(built, andes):
    """Behind a value that is longer than the column of the remarks too."""
    for made in (built, andes):
        lines = [line for line in (made / "dhsvm" / INPUT).read_text()
                 .splitlines() if "#" in line and not line.startswith("#")]
        assert max(line.index("#") for line in lines) > REMARKS
        assert all(" # " in line for line in lines)


def test_a_long_path_does_not_reach_the_input_file(tmp_path):
    """DHSVM has room for 80 characters of the output folder and 85 of the
    state folder. Both are written from the folder in which DHSVM runs, so
    the place of a case does not count."""
    deep = tmp_path / ("a" * 60) / ("b" * 60)
    deep.mkdir(parents=True)
    path = camp_branch(deep)
    assert main(["build", str(path)]) == 0
    written = read_input(deep / "out" / "dhsvm" / INPUT)
    assert written["OUTPUT"]["OUTPUT DIRECTORY"] == "output/"
    assert "aaaa" not in (deep / "out" / "dhsvm" / INPUT).read_text()


def test_the_same_configuration_gives_the_same_files(built, tmp_path):
    folder, _ = again(built, tmp_path)
    first = {p.relative_to(built / "dhsvm"): p.read_bytes()
             for p in (built / "dhsvm").rglob("*") if p.is_file()}
    second = {p.relative_to(folder): p.read_bytes()
              for p in folder.rglob("*") if p.is_file()}
    assert first == second
    assert len(first) == 1 + 8 + 1 + 4


# ------------------------------- output --------------------------------
def test_pixels_maps_and_every_reach(built, tmp_path):
    case = read_case(built / "standard_case")
    row, col = np.argwhere(case.fields["basin_mask"].values == 1)[100]
    x, y = case.grid.centres(row, col)
    folder, _ = again(built, tmp_path, settled("output", {
        "streamflow": "all", "state_at_end": False,
        "pixels": [{"name": "ridge", "x": float(x) + 5,
                    "y": float(y) - 5}],
        "maps": [
            {"variable": "Snow.Swq",
             "times": ["2016-06-01T12:00", "2016-06-02"]},
            {"variable": "Soil.Moist", "layer": 3,
             "times": ["2016-06-02"]}]}))
    written = read_input(folder / INPUT)["OUTPUT"]
    assert written["NUMBER OF MODEL STATES"] == "0"
    assert "STATE DATE 1" not in written
    assert (written["NUMBER OF OUTPUT PIXELS"], written["NAME 1"]) == (
        "1", "ridge")
    # the centre of the cell that holds the point
    assert (float(written["EAST COORDINATE 1"]),
            float(written["NORTH COORDINATE 1"])) == pytest.approx(
        (float(x), float(y)), abs=1e-6)
    # DHSVM gives a map the date at which its step starts; the clock is five
    # hours behind UTC
    assert written["NUMBER OF MAP VARIABLES"] == "2"
    assert (written["MAP VARIABLE 1"], written["NUMBER OF MAPS 1"],
            written["MAP DATE 1 1"], written["MAP DATE 2 1"]) == (
        "404", "2", "06/01/2016-06:00", "06/01/2016-18:00")
    assert "MAP LAYER 1" not in written
    assert (written["MAP VARIABLE 2"], written["MAP LAYER 2"],
            written["NUMBER OF MAPS 2"], written["MAP DATE 1 2"]) == (
        "501", "3", "1", "06/01/2016-18:00")
    reaches = case.network.reaches
    lines = (folder / MAPS / "stream.network.dat").read_text().splitlines()
    assert len(lines) == len(reaches)
    outlets = set(case.network.outlets.reach_id)
    for line in lines:
        number = int(line.split()[0])
        name = line.partition("SAVE")[2].strip().strip('"')
        assert name.startswith("outlet") if number in outlets \
            else name == f"reach_{number}"


def test_the_outlets_alone_are_saved_unless_asked(built):
    text = (built / "dhsvm" / MAPS / "stream.network.dat").read_text()
    assert text.count("SAVE") == 1


def test_a_pixel_outside_the_basin_is_refused(built, tmp_path):
    """DHSVM passes over it with a message (InitDump.c:560-563)."""
    west = read_case(built / "standard_case").grid.west
    with pytest.raises(DhsvmFileError, match="pixel gauge, x .* lies outside "
                                             "the basin"):
        again(built, tmp_path, settled("output", {"pixels": [
            {"name": "gauge", "x": west - 500, "y": 3894493}]}))


def test_variables_of_maps():
    """The numbers are those of DHSVM's table of variables, VarID.c at
    e6f333d; a layer is one of the soil or one of the canopy."""
    assert MAP_VARIABLES["Snow.Swq"].number == 404
    assert MAP_VARIABLES["Soil.TableDepth"].number == 503
    numbers = [item.number for item in MAP_VARIABLES.values()]
    assert len(set(numbers)) == len(numbers)
    # left out, see settings.py: no code writes 104; 303 is a sum under the
    # name of a part; DHSVM fills 401 to 403 with bytes where it writes
    # 4-byte floats; 412 and 505 stay 0 with the options of this package
    assert not {104, 302, 303, 401, 402, 403, 412, 505} & set(numbers)


# ------------------------------- states --------------------------------
def test_a_cold_start(built):
    folder = built / "dhsvm" / STATE
    case = read_case(built / "standard_case")
    assert sorted(p.name for p in folder.iterdir()) == [
        "Channel.State.05.31.2016.19.00.00",
        "Interception.State.05.31.2016.19.00.00.bin",
        "Snow.State.05.31.2016.19.00.00.bin",
        "Soil.State.05.31.2016.19.00.00.bin"]
    shape = case.grid.shape
    # rain and snow on two canopy layers, and one store for the time between
    water = state(folder, "Interception.State", shape)
    assert water.shape[0] == 5 and not water.any()
    snow = state(folder, "Snow.State", shape)
    assert snow.shape[0] == 8 and not snow.any()
    soil = state(folder, "Soil.State", shape)
    assert soil.shape[0] == 2 * 3 + 4
    capacity = case.soil.classes[0].values["field_capacity"]
    for layer in range(3):
        assert (soil[layer] == np.float32(capacity[layer])).all()
    assert (soil[3] == np.float32(capacity[2])).all()   # below the roots
    assert not soil[4:].any()
    reaches = case.network.reaches.set_index("reach_id")
    lines = (folder / "Channel.State.05.31.2016.19.00.00").read_text(
        ).splitlines()
    assert len(lines) == len(reaches)
    for line in lines:
        number, volume = line.split()
        reach = reaches.loc[int(number)]
        assert float(volume) == pytest.approx(
            0.05 * reach.width * reach.length, abs=1e-6)


def test_a_cold_start_with_other_layers(andes):
    """Two soil layers and one canopy layer; the clock is UTC-4."""
    folder = andes / "dhsvm" / STATE
    shape = read_case(andes / "standard_case").grid.shape
    assert state(folder, "Interception.State", shape).shape[0] == 3
    assert state(folder, "Soil.State", shape).shape[0] == 8
    assert (folder / "Channel.State.07.09.2011.23.00.00").is_file()


def two_soils(case):
    """From column 40 on a soil with another field capacity. The last of its
    numbers is a little less than 0.21 in the 4 bytes that DHSVM has for it."""
    loam = case.soil.classes[0]
    values = {**loam.values, "field_capacity": [0.25, 0.3, 0.21]}
    object.__setattr__(case.soil, "classes", (
        loam, type(loam)("other", values, loam.sources)))
    case.fields["soil_class"].values[:, 40:] = 2


def test_field_capacity_is_that_of_the_class_of_a_cell(built, tmp_path):
    folder, _ = again(built, tmp_path, change=two_soils)
    shape = read_case(built / "standard_case").grid.shape
    soil = state(folder / STATE, "Soil.State", shape)
    assert [float(v) for v in soil[:4, 0, 40]] == pytest.approx(
        [0.25, 0.3, 0.21, 0.21])
    assert soil[0, 0, 39] != soil[0, 0, 40]


def earlier(built, tmp_path, stamp="10.01.2015.00.00.00"):
    """The states of an earlier run: those of the cold start, with other
    values and under another date."""
    folder = tmp_path / "warm"
    folder.mkdir()
    for path in (built / "dhsvm" / STATE).iterdir():
        name = path.name.replace("05.31.2016.19.00.00", stamp)
        if path.suffix == ".bin":
            values = np.fromfile(path, "<f4")
            values[:] = np.linspace(0.1, 0.4, values.size)
            values[0] = -9999       # as DHSVM writes it outside the basin
            values.tofile(folder / name)
        else:
            (folder / name).write_text("".join(
                f"{line.split()[0]:>12s} {float(i):12.5g}\n" for i, line in
                enumerate(path.read_text().splitlines())))
    return folder


def test_a_start_from_given_states(built, tmp_path):
    folder = earlier(built, tmp_path)
    made, said = again(built, tmp_path, settled("start", {
        "folder": str(folder), "stamp": "10.01.2015.00.00.00"}))
    for path in folder.iterdir():
        name = path.name.replace("10.01.2015.00.00.00",
                                 "05.31.2016.19.00.00")
        assert (made / STATE / name).read_bytes() == path.read_bytes()
    assert len(list((made / STATE).iterdir())) == 4
    assert "10.01.2015.00.00.00" in said


def test_given_states_have_the_date_of_the_start_by_default(built, tmp_path):
    folder = earlier(built, tmp_path, "05.31.2016.19.00.00")
    made, _ = again(built, tmp_path, settled("start", {
        "folder": str(folder)}))
    assert len(list((made / STATE).iterdir())) == 4
    (tmp_path / "again").rename(tmp_path / "first")
    for path in list(folder.iterdir()):
        path.rename(folder / path.name.replace("05.31.2016", "09.30.2014"))
    with pytest.raises(StateFileError) as exc:
        again(built, tmp_path, settled("start", {"folder": str(folder)}))
    assert "05.31.2016.19.00.00" in str(exc.value)
    # what is there instead
    assert "09.30.2014.19.00.00" in str(exc.value)


def shorter(path):
    path.write_bytes(path.read_bytes()[:-4])


def with_value(number):
    """A change of a state file: ``number`` in the last map, in the middle of
    the grid, which is in the basin."""
    def change(path):
        values = np.fromfile(path, "<f4")
        values[-3000] = number
        values.tofile(path)
    return change


@pytest.mark.parametrize("name, change, said", [
    ("Interception.State", Path.unlink, "is not there"),
    ("Snow.State", shorter, "8 maps"),
    ("Soil.State", shorter, "2 x 3 soil layers + 4 = 10 maps"),
    ("Interception.State", shorter, "2 x 2 canopy layers + 1 = 5 maps"),
    ("Soil.State", with_value(np.nan), "1 value in the basin"),
    ("Soil.State", with_value(np.inf), "1 value in the basin"),
    # DHSVM would take them for dry soil and bare ground, without a word
    ("Soil.State", with_value(-9999), "those of another basin"),
    ("Snow.State", with_value(-9999), "those of another basin"),
    ("Interception.State", with_value(-9999), "those of another basin"),
    ("Channel.State", lambda path: path.write_text(
        "".join(path.read_text().splitlines(True)[1:])),
     "has no storage for reach"),
    ("Channel.State", lambda path: path.write_text(
        path.read_text() + "60000 1.5\n"),
     "reach 60000, which the network does not have"),
    ("Channel.State", lambda path: path.write_text(
        path.read_text() + "1 1.5\n"), "reach 1 is there twice"),
    ("Channel.State", lambda path: path.write_text(
        "one " + path.read_text().split(maxsplit=1)[1]), "line 1"),
])
def test_states_that_do_not_fit_are_refused(name, change, said, built,
                                            tmp_path):
    folder = earlier(built, tmp_path)
    path, = folder.glob(f"{name}*")
    change(path)
    with pytest.raises(StateFileError) as exc:
        again(built, tmp_path, settled("start", {
            "folder": str(folder), "stamp": "10.01.2015.00.00.00"}))
    assert said in str(exc.value) and str(path) in str(exc.value)


def fewer_layers(case):
    """From column 40 on only the upper canopy, from column 60 on none."""
    forest = case.vegetation.classes[0]
    upper = forest.canopy[0]
    object.__setattr__(case.vegetation, "classes", (
        forest,
        type(forest)("tall trees", (upper,), {upper: forest.values[upper]},
                     {upper: forest.sources[upper]}),
        type(forest)("rock", (), {}, {})))
    classes = case.fields["vegetation_class"].values
    classes[:, 40:], classes[:, 60:] = 2, 3


def test_a_canopy_layer_that_a_class_does_not_have_has_no_state(
        built, tmp_path):
    """DHSVM writes -9999 for it (StoreModelState.c:189-193, 211-215) and
    does not look at it when it reads (InitModelState.c:98-99, 124-125). A
    layer that the class does have starts dry there (103, 129)."""
    folder = earlier(built, tmp_path)
    given = settled("start", {"folder": str(folder),
                              "stamp": "10.01.2015.00.00.00"})
    mask = read_case(built / "standard_case").fields["basin_mask"].values == 1
    water = state(folder, "Interception.State", mask.shape)
    water[[0, 2], :, 60:] = -9999       # rain and snow on the upper canopy
    water[[1, 3], :, 40:] = -9999       # and on the lower one
    path, = folder.glob("Interception.State*")
    water.tofile(path)
    made, said = again(built, tmp_path, given, change=fewer_layers)
    copied, = (made / STATE).glob("Interception.State*")
    assert copied.read_bytes() == path.read_bytes()
    assert "canopy layer" not in said
    # the same state for a case with two layers in every cell
    (tmp_path / "again").rename(tmp_path / "first")
    _, said = again(built, tmp_path, given)
    assert (f"in {mask[:, 40:].sum()} of the {mask.sum()} cells of the basin "
            "the given state has no water for a canopy layer") in said
    assert "other vegetation" in said and "drops" not in said


def test_water_on_a_canopy_layer_that_is_gone_is_told(built, tmp_path):
    """As when a run after a fire starts from the state before it."""
    folder = earlier(built, tmp_path)
    mask = read_case(built / "standard_case").fields["basin_mask"].values == 1
    water = state(folder, "Interception.State", mask.shape)
    water[:4] = np.array([1, 2, 4, 8])[:, None, None] * 1e-3
    path, = folder.glob("Interception.State*")
    water.tofile(path)
    _, said = again(built, tmp_path, settled("start", {
        "folder": str(folder), "stamp": "10.01.2015.00.00.00"}),
        change=fewer_layers)
    # the lower canopy has 2 mm of rain and 8 mm of snow, the upper 1 and 4
    lost = 10 * mask[:, 40:].sum() + 5 * mask[:, 60:].sum()
    assert (f"in {mask[:, 40:].sum()} of the {mask.sum()} cells of the basin "
            "the given state has water on a canopy layer") in said
    assert f"{lost / mask.sum():.3g} mm over the basin" in said
    assert "drops that water" in said and "no water" not in said


def test_a_state_that_was_made_with_another_soil_is_told(built, tmp_path):
    """More water than the pores hold: DHSVM lets it out at the surface and
    drops it."""
    folder = earlier(built, tmp_path)
    given = settled("start", {"folder": str(folder),
                              "stamp": "10.01.2015.00.00.00"})
    _, said = again(built, tmp_path, given)
    assert "pores" not in said
    (tmp_path / "again").rename(tmp_path / "first")
    path, = folder.glob("Soil.State*")
    values = np.fromfile(path, "<f4")
    values[3000:3003] = 0.9     # the upper layer in three cells of the basin
    values.tofile(path)
    _, said = again(built, tmp_path, given)
    mask = read_case(built / "standard_case").fields["basin_mask"].values
    assert (mask.ravel()[3000:3003] == 1).all()
    assert f"in 3 of the {(mask == 1).sum()} cells of the basin" in said
    assert "pores" in said


def soil_below_the_layers(built, folder):
    """A state with field capacity below the layers of every cell, for the
    case with ``two_soils``: the path of its file, its maps, the cells of the
    basin from west to east, and in each of them that field capacity and the
    thickness of the soil that has it."""
    case = read_case(built / "standard_case")
    two_soils(case)
    basin = case.fields["basin_mask"].values == 1
    capacity = np.array([item.values["field_capacity"][-1]
                         for item in case.soil.classes])[
        case.fields["soil_class"].values.astype(int) - 1]
    path, = folder.glob("Soil.State*")
    maps = state(folder, "Soil.State", basin.shape)
    maps[3] = capacity
    maps.tofile(path)
    thick = case.fields["soil_depth"].values - sum(case.soil.layers)
    cells = np.argwhere(basin.T)[:, ::-1]
    at = tuple(cells.T)
    return path, maps, cells, capacity[at], thick[at]


def test_a_state_that_is_too_dry_below_the_layers_is_told(built, tmp_path):
    """DHSVM does not raise it to field capacity (InitModelState.c:328-331),
    and nothing runs out of such a cell until it has filled up."""
    folder = earlier(built, tmp_path)
    given = settled("start", {"folder": str(folder),
                              "stamp": "10.01.2015.00.00.00"})
    path, maps, cells, capacity, thick = soil_below_the_layers(built, folder)
    _, said = again(built, tmp_path, given, change=two_soils)
    assert "field capacity" not in said and "less than no" not in said
    (tmp_path / "again").rename(tmp_path / "first")
    # half of it in the first cells of the basin and in the last ones, which
    # have the other soil, and none in a corner, which is not in the basin
    dry = [0, 1, 2, -2, -1]
    assert len(set(capacity[dry])) == 2 and [0, 0] not in cells.tolist()
    maps[3][tuple(cells[dry].T)] = capacity[dry] / 2
    maps[3, 0, 0] = 0
    maps.tofile(path)
    made, said = again(built, tmp_path, given, change=two_soils)
    lack = 1000 * (capacity * thick / 2)[dry].sum() / len(cells)
    assert (f"in 5 of the {len(cells)} cells of the basin the given state "
            "has less water than field capacity") in said
    assert f"{lack:.3g} mm over the basin" in said
    assert "less than no" not in said
    # it is told and not mended
    copied, = (made / STATE).glob("Soil.State*")
    assert copied.read_bytes() == path.read_bytes()


def test_a_state_with_less_than_no_water_is_told(built, tmp_path):
    """As PNNL's Chiwawa example has it below the layers. DHSVM takes it for
    none (InitModelState.c:321-326), so no more than that is missing."""
    folder = earlier(built, tmp_path)
    path, maps, cells, capacity, thick = soil_below_the_layers(built, folder)
    maps[0][tuple(cells[0])] = -0.25        # in the upper layer of one cell
    maps[3][tuple(cells[1:3].T)] = -548.5   # below the layers of two others
    maps.tofile(path)
    _, said = again(built, tmp_path, settled("start", {
        "folder": str(folder), "stamp": "10.01.2015.00.00.00"}),
        change=two_soils)
    assert (f"in 3 of the {len(cells)} cells of the basin the given state "
            "has less than no water in the soil, down to -548.5 m3/m3") in said
    lack = 1000 * (capacity * thick)[1:3].sum() / len(cells)
    assert f"in 2 of the {len(cells)} cells" in said
    assert f"{lack:.3g} mm over the basin" in said


def test_the_date_in_the_names_of_state_files():
    assert state_stamp(datetime(2016, 5, 31, 19, 30)) == \
        "05.31.2016.19.30.00"


# ------------------------------ the notes ------------------------------
def test_what_the_user_is_told(built, tmp_path):
    _, said = again(built, tmp_path)
    assert "clock of DHSVM: UTC-5" in said
    assert "Model Start 05/31/2016-19:00" in said
    assert "cold start" in said
    # the wind: nothing says at which height it was measured
    assert "forcing.wind_height_m" in said
    assert "36 m" in said


def test_the_wind_of_another_height_is_told(built, tmp_path):
    def measured(height):
        def change(case):
            case.forcing.settings["wind_height_m"] = height
        return change
    _, said = again(built, tmp_path, change=measured(10.0))
    assert "the wind was measured 10 m above ground" in said
    (tmp_path / "again").rename(tmp_path / "first")
    _, said = again(built, tmp_path, change=measured(36.0))
    assert "wind" not in said


def test_a_reference_height_in_the_upper_part_of_the_trees_is_told(
        built, tmp_path):
    """DHSVM's profile of the wind takes a layer above the trees that ends
    at 1.185 times their height."""
    _, said = again(built, tmp_path, settled(
        "constants.reference_height", 23))
    assert "23.7 m" in said and "forest" in said
    (tmp_path / "again").rename(tmp_path / "first")
    _, said = again(built, tmp_path, settled(
        "constants.reference_height", 24))
    assert "23.7 m" not in said


# ----------------------------- the command -----------------------------
def test_build_writes_the_case_and_the_input_of_dhsvm(tmp_path, capsys):
    path = camp_branch(tmp_path)
    assert main(["validate", str(path)]) == 0
    assert "dhsvm      cold start; clock UTC-5" in capsys.readouterr().out
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    folder = tmp_path / "out"
    assert f"wrote {folder / 'standard_case'}" in out
    assert f"wrote {folder / 'dhsvm'}" in out
    assert sorted(p.name for p in folder.iterdir()) == [
        "dhsvm", "standard_case"]
    made = folder / "dhsvm"
    assert sorted(p.name for p in made.iterdir()) == sorted([
        INPUT, MAPS, FORCING_FOLDER, STATE, OUTPUT])
    # DHSVM does not make the folder for what it writes
    assert not list((made / OUTPUT).iterdir())
    assert os.access(made / OUTPUT, os.W_OK)
    assert (made.stat().st_mode & 0o777) == 0o755
    # neither is written over
    assert main(["build", str(path)]) == 1
    assert "standard_case exists" in capsys.readouterr().err


def test_build_does_not_write_over_an_input_of_dhsvm(tmp_path, capsys):
    path = camp_branch(tmp_path)
    (tmp_path / "out" / "dhsvm").mkdir(parents=True)
    assert main(["build", str(path)]) == 1
    captured = capsys.readouterr()
    assert "dhsvm exists" in captured.err
    assert captured.out == ""                   # before the work
    assert not (tmp_path / "out" / "standard_case").exists()


def test_build_writes_both_or_none(tmp_path, capsys):
    warm = tmp_path / "warm"
    warm.mkdir()
    path = camp_branch(tmp_path, settled("start", {"folder": "warm"}))
    assert main(["build", str(path)]) == 1
    assert "Interception.State.05.31.2016.19.00.00.bin is not there" in \
        capsys.readouterr().err
    assert not (tmp_path / "out").exists() or \
        not list((tmp_path / "out").iterdir())


def test_build_for_dhsvm_without_its_settings(tmp_path, capsys):
    path = camp_branch(tmp_path, None)
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    assert ("dhsvm: models.dhsvm has no settings, so its input files are not "
            "written") in out
    assert [p.name for p in (tmp_path / "out").iterdir()] == [
        "standard_case"]


def test_unequal_cells_are_refused(built, tmp_path):
    """DHSVM has one size for both sides of a cell (InitConstants.c:485)."""
    def flat(case):
        case.grid = type(case.grid)(**{**vars(case.grid), "dy": 30.0})
    with pytest.raises(DhsvmFileError, match="square cells"):
        again(built, tmp_path, change=flat)


def test_more_open_files_than_a_process_may_have(built, tmp_path):
    """A pixel has a file of its own that stays open, as a station has."""
    case = read_case(built / "standard_case")
    row, col = np.argwhere(case.fields["basin_mask"].values == 1)[0]
    x, y = (float(v) for v in case.grid.centres(row, col))
    config = parse_config(complete(settled("output", {"pixels": [
        {"name": f"p{i}", "x": x, "y": y} for i in range(1000)]})), tmp_path)
    with pytest.raises(DhsvmFileError, match="1,001"):
        input_lines(case, config.dhsvm, config.period)
    assert isinstance(config.period, Period)
