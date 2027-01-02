"""The standard case: what survives a round trip, and what is refused."""

import hashlib
import json
from dataclasses import replace

import netCDF4
import numpy as np
import pandas as pd
import pytest
import rasterio
from rasterio.crs import CRS
from rasterio.transform import Affine

from forktail import standard_case
from forktail.grid import RegularGrid, UnsupportedOption
from forktail.standard_case import (CaseError, Check, Field, Network,
                                    Parameter, Source, StandardCase,
                                    read_case, write_case)

UTM = CRS.from_epsg(32617)


def grid():
    # sizes that have no short decimal form, as in the Camp Branch grid
    return RegularGrid(UTM, 266591.46794298023, 3896422.408823773,
                       28.15774009521518, 28.15774009521518, 4, 3)


def network():
    """Reaches 1 and 2 join in 3; reach 3 is one cell, the outlet."""
    return Network(
        reaches=pd.DataFrame({
            "reach_id": [1, 2, 3], "downstream_id": [3, 3, 0],
            "routing_order": [1, 1, 2], "length": [39.8, 28.2, 28.2],
            "drainage_area": [1 / 3, 2e3, 5e3], "slope": [0.1, 0.2, 1e-5]}),
        channel_cells=pd.DataFrame({
            "reach_id": [1, 1, 2, 3], "sequence": [0, 1, 0, 0],
            "row": [0, 1, 1, 2], "col": [0, 0, 2, 1],
            "length": [28.2, 39.8, 39.8, 28.2],
            "azimuth": [180.0, 135.0, 225.0, 180.0]}),
        outlets=pd.DataFrame({
            "reach_id": [3], "row": [2], "col": [1], "elevation": [829.61],
            "drainage_area": [5e3]}),
        sources=("dem",), method="D8")


def case():
    g = grid()
    rng = np.random.default_rng(1)
    dem = rng.uniform(800, 900, g.shape).astype("float32")
    dem[3, 2] = np.nan
    mask = np.ones(g.shape, "uint8")
    mask[3] = 0
    direction = np.array([[4, 4, 4], [2, 4, 8], [4, 4, 4], [0, 128, 255]],
                         dtype="uint8")
    return StandardCase(
        name="small", grid=g,
        fields={
            "basin_mask": Field(mask, ("polygon", "dem"), "upstream cells"),
            "elevation": Field(dem, ("dem",)),
            "elevation_routing": Field(dem + 1, ("dem",), "filled"),
            "flow_direction": Field(direction, ("dem",), "D8"),
            "drainage_area": Field(rng.uniform(1, 9, g.shape), ("dem",))},
        sources={"dem": Source("3DEP 1 arc-second", "2022-07-25",
                               "public domain", retrieved="2026-12-26"),
                 "polygon": Source("Küste, 流域", "1", "own work")},
        network=network(),
        parameters={"threshold": Parameter(47571.5, "m2", "drop analysis"),
                    "engine": Parameter("pyflwdir", "", "default")},
        software={"GRASS": "8.3.2"},
        checks={"model.cells": Check(
            "cells that the model leaves out", {"share": "1", "x": "m"},
            {"cells": 1, "share": 1 / 9, "places": [{"x": 266591.5}]})})


def same(a, b):
    assert (a.name, a.grid, a.sources, a.parameters, a.software,
            a.checks) == (b.name, b.grid, b.sources, b.parameters,
                          b.software, b.checks)
    assert list(a.fields) == list(b.fields)
    for name, x in a.fields.items():
        y = b.fields[name]
        assert (x.sources, x.method) == (y.sources, y.method)
        assert x.values.dtype == y.values.dtype
        assert x.values.tobytes() == y.values.tobytes(), name
    if a.network is None:
        assert b.network is None
        return
    assert (a.network.sources, a.network.method) == (
        b.network.sources, b.network.method)
    for name in ("reaches", "channel_cells", "outlets"):
        pd.testing.assert_frame_equal(getattr(a.network, name),
                                      getattr(b.network, name),
                                      check_exact=True)


def test_the_manifest_names_the_commit_of_the_code(tmp_path, monkeypatch):
    """Of all commits of a version that is not out yet the number says
    nothing."""
    for known in {"id": "ab" * 20, "changed": True}, None:
        monkeypatch.setattr(standard_case, "of_the_code", lambda: known)
        folder = tmp_path / str(known is None)
        write_case(case(), folder)
        made = json.loads((folder / "manifest.json").read_text())
        assert made["software"]["forktail_commit"] == known
        assert "forktail" in made["software"]


def test_round_trip_changes_nothing(tmp_path):
    first = case()
    write_case(first, tmp_path / "a")
    second = read_case(tmp_path / "a")
    same(first, second)
    write_case(second, tmp_path / "b")
    same(first, read_case(tmp_path / "b"))
    assert sorted(p.name for p in tmp_path.iterdir()) == ["a", "b"]


def test_round_trip_without_a_network(tmp_path):
    first = replace(case(), network=None)
    write_case(first, tmp_path / "a")
    assert not (tmp_path / "a" / "network.gpkg").exists()
    same(first, read_case(tmp_path / "a"))


def test_other_programs_find_the_grid(tmp_path):
    """GDAL reads the position from the NetCDF file, north up."""
    write_case(case(), tmp_path / "a")
    with rasterio.open(f"netcdf:{tmp_path / 'a' / 'terrain.nc'}:elevation"
                       ) as src:
        assert src.crs == UTM
        assert src.transform.almost_equals(grid().transform, 1e-6)
        assert np.array_equal(src.read(1), case().fields["elevation"].values,
                              equal_nan=True)


def test_every_variable_has_units_position_and_source(tmp_path):
    write_case(case(), tmp_path / "a")
    with netCDF4.Dataset(tmp_path / "a" / "terrain.nc") as nc:
        for name in case().fields:
            attributes = nc[name].ncattrs()
            assert {"units", "long_name", "grid_mapping", "sources",
                    "method"} <= set(attributes), name
    manifest = json.loads((tmp_path / "a" / "manifest.json").read_text())
    assert manifest["network"]["units"]["reaches"]["length"] == "m"
    assert manifest["sources"]["dem"]["license"] == "public domain"


# ----------------------------- reserved options ------------------------
def test_longitude_latitude_grid_is_refused():
    with pytest.raises(UnsupportedOption, match="longitude/latitude"):
        RegularGrid(CRS.from_epsg(4326), -83.0, 35.0, 0.01, 0.01, 3, 3)


@pytest.mark.parametrize("key, value, said", [
    ("discretization", "unstructured_mesh", "unstructured meshes"),
    ("routing_resolution", "30", "routing resolution '30'"),
])
def test_reserved_options_in_a_case_are_refused(key, value, said, tmp_path):
    folder = write_case(case(), tmp_path / "a")
    manifest = json.loads((folder / "manifest.json").read_text())
    manifest[key] = value
    (folder / "manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(UnsupportedOption, match=said):
        read_case(folder)


def test_longitude_latitude_case_on_disk_is_refused(tmp_path):
    folder = write_case(case(), tmp_path / "a")
    with netCDF4.Dataset(folder / "terrain.nc", "a") as nc:
        nc["crs"].crs_wkt = CRS.from_epsg(4326).to_wkt()
    manifest = json.loads((folder / "manifest.json").read_text())
    manifest["files"]["terrain.nc"] = hashlib.sha256(
        (folder / "terrain.nc").read_bytes()).hexdigest()
    (folder / "manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(UnsupportedOption, match="longitude/latitude"):
        read_case(folder)


def test_rotated_raster_is_refused():
    with pytest.raises(ValueError, match="rotated or not north up"):
        RegularGrid.from_transform(UTM, Affine(1, 0, 0, 0, 1, 0), (2, 2))
    with pytest.raises(ValueError, match="rotated or not north up"):
        RegularGrid.from_transform(UTM, Affine(1, 0.1, 0, 0, -1, 0), (2, 2))
    g = grid()
    assert RegularGrid.from_transform(UTM, g.transform, g.shape) == g


# ----------------------------- mistakes --------------------------------
def put(name, change):
    def edit(c):
        c.fields[name] = replace(c.fields[name],
                                 values=change(c.fields[name].values.copy()))
    return edit


def at(row, col, value):
    def change(values):
        values[row, col] = value
        return values
    return change


def table(name, column, values):
    def edit(c):
        new = getattr(c.network, name).assign(**{column: values})
        c.network = replace(c.network, **{name: new})
    return edit


@pytest.mark.parametrize("edit, said", [
    (lambda c: c.fields.pop("elevation"), "elevation: variable is missing"),
    (lambda c: c.fields.update(slope=c.fields["elevation"]),
     "slope: unknown variable"),
    (put("elevation", lambda v: v[:2]), "elevation: shape"),
    (put("elevation", lambda v: v.astype("float64")), "elevation: type"),
    (put("elevation", at(0, 0, np.nan)), "inside the basin have no data"),
    (put("elevation", at(0, 0, np.inf)), "infinite"),
    (put("basin_mask", at(0, 0, 2)), "other than 0 and 1"),
    (put("basin_mask", lambda v: v * 0), "no cell is inside"),
    (put("flow_direction", at(0, 0, 7)), r"\[7\] are not ESRI codes"),
    (lambda c: c.sources.pop("polygon"), "source 'polygon' is not described"),
    (lambda c: c.sources.update({"my dem": c.sources["dem"]}), "hold spaces"),
    (table("reaches", "color", 1), "reaches.color: unknown column"),
    (table("reaches", "length", [1, 2, 3]), "reaches.length: type int64"),
    (table("reaches", "slope", [0.1, np.nan, 0.1]), "missing values"),
    (table("reaches", "reach_id", [1, 1, 3]), "must be unique"),
    (table("reaches", "downstream_id", [3, 9, 0]), "a reach that is not"),
    (table("reaches", "downstream_id", [3, 0, 0]), "outlets.reach_id"),
    (table("channel_cells", "reach_id", [1, 1, 1, 3]), "does not match"),
    (table("channel_cells", "col", [0, 0, 5, 1]), "outside the grid"),
    (table("channel_cells", "row", [0, 0, 1, 2]), "belongs to two reaches"),
    (put("flow_direction", at(0, 0, 255)), "flow_direction: 1 cells inside"),
    (put("drainage_area", at(0, 0, np.nan)), "drainage_area: 1 cells"),
    (put("drainage_area", at(0, 0, -1.0)), "drainage_area: must be above 0"),
    (put("elevation_routing", at(0, 0, np.nan)), "elevation_routing: 1 c"),
    (table("reaches", "downstream_id", [2, 1, 0]), "routing_order: does not"),
    (table("reaches", "routing_order", [1, 3, 2]), "rise from reach 2"),
    (table("reaches", "length", [0.0, 1.0, 1.0]), "reaches.length: must be"),
    (table("channel_cells", "length", [1.0, -1.0, 1.0, 1.0]),
     "channel_cells.length: must be above 0"),
    (table("channel_cells", "sequence", [0, 2, 0, 0]), "count from 0"),
    (table("outlets", "row", [1]), "not the last cell of reach 3"),
    (put("basin_mask", at(0, 0, 0)), "1 cells lie outside the basin"),
])
def test_a_wrong_case_is_not_written(edit, said, tmp_path):
    wrong = case()
    edit(wrong)
    with pytest.raises(CaseError, match=said):
        write_case(wrong, tmp_path / "a")
    assert not list(tmp_path.iterdir())


def test_parameters_come_back_as_they_are(tmp_path):
    first = case()
    first.parameters = {
        "numpy": Parameter(np.int64(50), "1", ""),
        "nested": Parameter({"a": (1, np.float32(0.5)), "b": None}, "", "")}
    assert type(first.parameters["numpy"].value) is int
    write_case(first, tmp_path / "a")
    same(first, read_case(tmp_path / "a"))


@pytest.mark.parametrize("value", [{1: "a"}, float("nan"), np.ones(2), {1}])
def test_parameters_that_json_would_change_are_refused(value):
    with pytest.raises(CaseError, match="parameter value"):
        Parameter(value, "", "")


def test_what_a_check_counted_comes_back_as_it_is(tmp_path):
    first = case()
    first.checks = {"model.cells": Check(
        "cells", {"cells": "1"}, {"cells": np.int64(0), "places": ()})}
    assert first.checks["model.cells"].found == {"cells": 0, "places": []}
    folder = write_case(first, tmp_path / "a")
    same(first, read_case(folder))
    kept = json.loads((folder / "manifest.json").read_text())["checks"]
    assert kept == {"model.cells": {"what": "cells", "units": {"cells": "1"},
                                    "found": {"cells": 0, "places": []}}}


def test_a_case_from_before_there_were_checks_is_read(tmp_path):
    folder = write_case(case(), tmp_path / "a")
    manifest = json.loads((folder / "manifest.json").read_text())
    del manifest["checks"]
    (folder / "manifest.json").write_text(json.dumps(manifest))
    assert read_case(folder).checks == {}


def test_an_existing_case_is_never_overwritten(tmp_path):
    write_case(case(), tmp_path / "a")
    before = (tmp_path / "a" / "manifest.json").read_bytes()
    with pytest.raises(CaseError, match="never overwritten"):
        write_case(case(), tmp_path / "a")
    assert (tmp_path / "a" / "manifest.json").read_bytes() == before


@pytest.mark.parametrize("name", ["terrain.nc", "network.gpkg"])
def test_a_changed_or_missing_file_is_refused(name, tmp_path):
    folder = write_case(case(), tmp_path / "a")
    with open(folder / name, "ab") as f:
        f.write(b"x")
    with pytest.raises(CaseError, match=f"{name}: changed since"):
        read_case(folder)
    (folder / name).unlink()
    with pytest.raises(CaseError, match=f"{name}: is missing"):
        read_case(folder)


def test_other_format_versions_are_refused(tmp_path):
    folder = write_case(case(), tmp_path / "a")
    text = (folder / "manifest.json").read_text()
    (folder / "manifest.json").write_text(
        text.replace('"format_version": 2', '"format_version": 1'))
    with pytest.raises(CaseError, match="format version 1; this version "
                       "reads 2. Build the case again"):
        read_case(folder)
