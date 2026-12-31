"""The configuration: what is accepted, and what each mistake is told."""

import copy
import re
from datetime import date, datetime, timedelta, timezone

import pytest
import yaml

from casewright.config import (ConfigError, load_config, parse_config,
                               template_text)

GOOD = {
    "schema_version": 1,
    "case": {"name": "chiwawa", "output_dir": "out"},
    "basin": {"polygon": "basin.gpkg"},
    "grid": {"crs": "EPSG:32610", "resolution": 90},
    "dem": {"path": "/data/dem.tif"},
    "routing": {"channel_area_m2": 405000},
    "period": {"start": "2015-10-01T00:00", "end": "2015-10-02T00:00",
               "timestep_minutes": 180},
    "models": ["dhsvm", "ef5"],
}
REMOVE = object()


def changed(key, value):
    data = copy.deepcopy(GOOD)
    *parents, last = key.split(".")
    target = data
    for parent in parents:
        target = target[parent]
    if value is REMOVE:
        del target[last]
    else:
        target[last] = value
    return data


def problems(data, tmp_path):
    with pytest.raises(ConfigError) as exc:
        parse_config(data, tmp_path)
    return exc.value.problems


def test_good_configuration(tmp_path):
    config = parse_config(GOOD, tmp_path)
    assert config.output_dir == (tmp_path / "out").resolve()
    assert config.basin_polygon == (tmp_path / "basin.gpkg").resolve()
    assert str(config.dem_path) == "/data/dem.tif"
    assert config.crs.to_epsg() == 32610
    assert config.resolution == 90.0
    assert config.models == ("dhsvm", "ef5")
    assert config.period.start == datetime(2015, 10, 1, tzinfo=timezone.utc)
    assert config.period.timestep == timedelta(hours=3)
    assert config.period.steps == 8


def test_template_is_a_valid_configuration(tmp_path):
    path = tmp_path / "casewright.yaml"
    path.write_text(template_text(), encoding="utf-8")
    assert load_config(path).period.steps == 365 * 24


def test_the_elevations_of_the_template(tmp_path):
    """The map of 3DEP is the active one. What the comments say of it are its
    defaults, but for the day, and a file of the user can take its place."""
    text = template_text()
    before, after = text.split("\ndem:\n")
    section, after = after.split("\nrouting:\n")
    assert yaml.safe_load(section) == {"map": "3dep"}

    def given(*keys, active="  map: 3dep"):
        """The configuration with these comments put in force. The line of
        the map that is ``active`` goes if another one comes."""
        lines = section.splitlines()
        assert sum(line.startswith(active) for line in lines) == 1
        if "map" in keys:
            lines = [line for line in lines if not line.startswith(active)]
        lines, count = re.subn(rf"(?m)^  # ({'|'.join(keys)}): ",
                               r"  \1: ", "\n".join(lines))
        assert count == len(keys)
        path = tmp_path / "case.yaml"
        path.write_text(f"{before}\ndem:\n{lines}\nrouting:\n{after}",
                        encoding="utf-8")
        return load_config(path)
    plain = given("margin_m")
    path = tmp_path / "plain.yaml"
    path.write_text(text, encoding="utf-8")
    assert load_config(path) == plain
    assert plain.dem_path is None and plain.dem_as_of is None
    assert given("as_of").dem_as_of == "2026-12-18"
    own = given("map", "path", "source", "licence")
    assert own.dem_path == tmp_path / "data" / "dem.tif"
    assert own.dem_source[0] and own.dem_source[2]


def test_an_optional_section_with_nothing_in_it():
    """`channels:` with every line below it commented out."""
    assert parse_config(changed("channels", None), ".") == \
        parse_config(GOOD, ".")


def test_where_the_elevations_come_from(tmp_path):
    """A path alone says that it is a file. The two are the same."""
    path = {"path": "/data/dem.tif", "source": "lidar"}
    config = parse_config(changed("dem", path), tmp_path)
    assert config == parse_config(changed("dem", {"map": "file", **path}),
                                  tmp_path)
    assert (str(config.dem_path), config.dem_source) == (
        "/data/dem.tif", ("lidar", "", ""))
    config = parse_config(changed("dem", {
        "map": "3dep", "as_of": date(2026, 12, 18), "margin_m": 500}),
        tmp_path, check_files=False)
    assert (config.dem_path, config.dem_as_of, config.dem_margin) == (
        None, "2026-12-18", 500.0)
    config = parse_config(changed("dem", {"map": "3dep", "as_of": None}),
                          tmp_path)
    assert (config.dem_as_of, config.dem_margin) == (None, 2000.0)


@pytest.mark.parametrize("key, value, said", [
    ("case.name", REMOVE, "case.name: is missing"),
    ("case.name", "a/b", "case.name: may hold only"),
    ("case.name", 12, "case.name: must be text"),
    ("case.outputdir", "x", "case.outputdir: unknown key"),
    ("soils", {}, "soils: unknown key"),
    ("basin", REMOVE, "basin: section is missing"),
    ("basin", "basin.gpkg", "basin: must be a mapping"),
    ("basin.huc", "170200110101", "basin.huc: HUC codes are not supported"),
    ("grid.crs", "EPSG:999999", "grid.crs: not a coordinate system"),
    ("grid.crs", "EPSG:4326", "longitude/latitude grids are not supported"),
    ("grid.crs", "EPSG:2264", "only metres are supported"),
    ("grid.discretization", "unstructured_mesh",
     "unstructured meshes are not supported yet"),
    ("grid.discretization", ["regular_grid"], "unknown discretization ["),
    ("grid.discretization", "hexagons", "unknown discretization 'hexagons'"),
    ("grid.routing_resolution", 30, "a routing grid that differs"),
    ("routing", REMOVE, "routing: section is missing"),
    ("routing.channel_area_m2", REMOVE, "channel_area_m2: is missing"),
    ("routing.engine", "taudem", "routing.engine: must be one of pyflwdir"),
    ("routing.min_overlap", 5, "must be a number from 0 to below 1"),
    ("routing.on_outlet_problem", "ignore", "must be one of stop, report"),
    ("routing.max_stranded_share", -0.1, "must be a number from 0 to below"),
    ("routing.max_stranded_share", 1, "must be a number from 0 to below 1"),
    ("routing.max_stranded_share", "report", "must be a number from 0 to"),
    # the switch that this limit took the place of
    ("routing.on_stranded_water", "report", "unknown key"),
    ("channels", {"hydraulic_geometry": "alps"},
     "channels.hydraulic_geometry: must be one of conterminous_us"),
    ("channels", {"hydraulic_geometry": {"width": [2, 0.4]}},
     "channels.hydraulic_geometry: must be one of"),
    ("channels", {"hydraulic_geometry": {"width": [2, 0.4],
                                         "depth": [-1, 0.3]}},
     "channels.hydraulic_geometry: must be one of"),
    ("channels", {"min_slope": 1e-6}, "min_slope: must be at least 0.00001"),
    ("channels", {"min_slope": 0}, "min_slope: must be a positive number"),
    ("channels", {"manning_n": "x"}, "manning_n: must be a positive number"),
    ("channels", {"shortest_reach_m": -5},
     "shortest_reach_m: must be a positive number"),
    ("channels", {"depth": 1}, "channels.depth: unknown key"),
    ("channels", "bieger", "channels: must be a mapping"),
    ("routing.max_outlet_distance", 0,
     "max_outlet_distance: must be a positive number"),
    ("dem.licence", 3, "dem.licence: must be text"),
    ("dem", REMOVE, "dem: section is missing"),
    ("dem", {}, "dem.map: is missing"),
    ("dem", {"source": "USGS"}, "dem.map: is missing"),
    ("dem.map", "lidar", "dem.map: must be one of 3dep, file, got 'lidar'"),
    ("dem.map", ["3dep"], "dem.map: must be one of 3dep, file, got ['3dep']"),
    ("dem", {"map": "file"}, "dem.path: is missing"),
    ("dem", {"map": "3dep", "path": "a.tif"},
     "dem.path: is not used with map: 3dep"),
    ("dem", {"map": "3dep", "licence": "public domain"},
     "dem.licence: is not used with map: 3dep"),
    ("dem.as_of", "2026-12-18", "dem.as_of: is not used with map: file"),
    ("dem.margin_m", 100, "dem.margin_m: is not used with map: file"),
    ("dem", {"map": "3dep", "as_of": 2026},
     "dem.as_of: must be a day such as 2016-01-01, got 2026"),
    ("dem", {"map": "3dep", "as_of": "9999-12-31"},
     "dem.as_of: 9999-12-31 is still to come"),
    ("dem", {"map": "3dep", "margin_m": 0},
     "dem.margin_m: must be a positive number"),
    ("grid.resolution", 0, "grid.resolution: must be a positive number"),
    ("grid.resolution", True, "grid.resolution: must be a positive number"),
    ("grid.resolution", float("nan"), "must be a positive number"),
    ("grid.resolution", "90 m", "must be a positive number"),
    ("period.start", 20151001, "period.start: must be a date and time"),
    ("period.end", "2015-10-01T00:00", "must be later than period.start"),
    ("period.timestep_minutes", 7, "not a whole number of 7-minute steps"),
    ("period.timestep_minutes", 0.5, "must be a whole number"),
    ("period.timestep_minutes", 1e20, "timestep_minutes: too large"),
    ("dem.path", "~no-such-user/dem.tif", "dem.path: not a usable path"),
    ("models", [], "models: must be a list"),
    ("models", "dhsvm", "models: must be a list"),
    ("models", ["DHSVM"], "unknown model 'DHSVM'"),
    ("models", ["wflow_sbm"], "wflow_sbm is planned but not supported yet"),
    ("models", ["ef5", "ef5"], "ef5 is listed twice"),
])
def test_one_mistake_gives_one_problem(key, value, said, tmp_path):
    found = problems(changed(key, value), tmp_path)
    assert len(found) == 1, found
    assert said in found[0]


def test_dhsvm_starts_on_a_step_of_the_day(tmp_path):
    data = changed("period.start", "2015-10-01T01:00")
    data["period"]["end"] = "2015-10-02T01:00"
    assert "steps after midnight" in problems(data, tmp_path)[0]
    data = changed("period.timestep_minutes", 2880)
    data["period"]["end"] = "2015-10-03T00:00"
    assert "a step that divides 24 hours" in problems(data, tmp_path)[0]


def test_dhsvm_steps_are_not_asked_of_ef5(tmp_path):
    data = changed("period.start", "2015-10-01T01:00")
    data["period"]["end"] = "2015-10-02T01:00"
    data["models"] = ["ef5"]
    assert parse_config(data, tmp_path).period.steps == 8


def test_midnight_is_on_the_clock_of_the_start(tmp_path):
    data = changed("period.start", "2015-10-01T00:00-08:00")
    data["period"]["end"] = "2015-10-02T00:00-08:00"
    start = parse_config(data, tmp_path).period.start
    assert start == datetime(2015, 10, 1, 8, tzinfo=timezone.utc)


def test_missing_files_are_reported_with_the_other_problems(tmp_path):
    data = changed("grid.resolution", 0)
    data["case"]["output_dir"] = "file"
    (tmp_path / "file").touch()
    with pytest.raises(ConfigError) as exc:
        parse_config(data, tmp_path, check_files=True)
    assert [p.split(":")[0] for p in exc.value.problems] == [
        "grid.resolution", "dem.path", "basin.polygon", "case.output_dir"]


def test_a_vector_folder_is_a_polygon_file(tmp_path):
    """A file geodatabase is a folder."""
    data = changed("basin.polygon", "basin.gdb")
    data["dem"]["path"] = "dem.tif"
    (tmp_path / "basin.gdb").mkdir()
    (tmp_path / "dem.tif").touch()
    parse_config(data, tmp_path, check_files=True)


def test_every_problem_is_reported_at_once(tmp_path):
    data = changed("grid.resolution", -1)
    del data["dem"]
    data["models"] = ["swat"]
    assert len(problems(data, tmp_path)) == 3


@pytest.mark.parametrize("version", [REMOVE, 2, "1", True])
def test_other_schema_versions_are_refused(version, tmp_path):
    found = problems(changed("schema_version", version), tmp_path)
    assert found[0].startswith("schema_version: must be 1")


@pytest.mark.parametrize("written, hour", [
    ("2015-10-01", 0),                    # YAML date
    ("2015-10-01T06:00", 6),              # text to YAML
    ("2015-10-01 06:00:00", 6),           # YAML timestamp
    ("2015-10-01T06:00:00Z", 6),
    ("2015-10-01T00:00:00-08:00", 8),     # converted to UTC
])
def test_times_are_read_as_utc(written, hour, tmp_path):
    data = changed("period.start", yaml.safe_load(written))
    data["period"]["timestep_minutes"] = 60
    start = parse_config(data, tmp_path).period.start
    assert start == datetime(2015, 10, 1, hour, tzinfo=timezone.utc)
    assert start.utcoffset() == timedelta(0)


@pytest.mark.parametrize("text, said", [
    ("schema_version: 1\nschema_version: 1\n", "repeated key"),
    ("case: {name: a, name: b}\n", "repeated key"),
    ("case: [\n", "not valid YAML"),
    ("period: {start: 2015-02-30}\n", "not valid YAML"),
    ("grid: {resolution: 030}\n", "'030' is not read as a decimal"),
    ("grid: {resolution: 1:30}\n", "'1:30' is not read as a decimal"),
    ("", "must hold a mapping"),
    ("- 1\n", "must hold a mapping"),
])
def test_unusable_files(text, said, tmp_path):
    path = tmp_path / "bad.yaml"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ConfigError, match=said):
        load_config(path)


def test_relative_paths_start_at_the_file(tmp_path, monkeypatch):
    folder = tmp_path / "case"
    folder.mkdir()
    (folder / "c.yaml").write_text(yaml.safe_dump(GOOD), encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    config = load_config("case/c.yaml")
    assert config.basin_polygon == (folder / "basin.gpkg").resolve()
