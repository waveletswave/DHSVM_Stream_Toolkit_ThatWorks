"""The elevation map of 3DEP: the part around a basin, the tiles that it is
made of and their days, and what is refused. A server on this computer stands
in for the real one."""

import hashlib
import json
from dataclasses import replace
from datetime import datetime, timezone

import geopandas as gpd
import numpy as np
import pytest
import rasterio
import yaml
from pyproj import Transformer
from rasterio.crs import CRS
from rasterio.warp import Resampling, reproject
from rasterio.windows import Window
from shapely.geometry import box
from test_dhsvm_input import camp_branch
from test_downloads import Server
from test_routing import CAMP_BRANCH, UTM

from casewright import cli, downloads, terrain, threedep
from casewright.basin import BasinError
from casewright.cli import main
from casewright.config import load_config
from casewright.dhsvm.directions import StrandedWaterError
from casewright.downloads import DownloadError
from casewright.standard_case import read_case
from casewright.terrain import (InputError, elevations, read_dem,
                                terrain_case)
from casewright.threedep import elevation

FOLDER = "StagedProducts/Elevation/13/TIFF/historical/"
PER = 10800                 # cells in a degree
SIZE = PER + 12             # of a tile: 6 cells more on every side
NONE = -999999.0
# 2 km by 1 km in the middle of a tile, and on the corner of four: the
# meridian 81 W is the line x = 500,000 of this coordinate system
INSIDE = (545000.0, 4040000.0, 547000.0, 4041000.0)
CORNER = (499000.0, 3983000.0, 501000.0, 3984500.0)


def write_tile(folder, tile, day, values, row, col, **other):
    """A file of 3DEP: one degree and 6 cells more on every side, empty but
    for ``values``, whose first cell is (row, col) of the whole map, counted
    from 90 N and 180 W. The file is small."""
    top = (90 - int(tile[1:3])) * PER - 6
    left = (180 - int(tile[4:])) * PER - 6
    options = dict(
        driver="GTiff", width=SIZE, height=SIZE, count=1, dtype="float32",
        nodata=NONE, crs=CRS.from_epsg(4269), transform=rasterio.Affine(
            1 / PER, 0, left / PER - 180, 0, -1 / PER, 90 - top / PER),
        tiled=True, blockxsize=512, blockysize=512, compress="lzw",
        sparse_ok=True)
    options |= other
    path = folder / FOLDER / tile / f"USGS_13_{tile}_{day}.tif"
    path.parent.mkdir(parents=True, exist_ok=True)
    rows, cols = (slice(max(0, first - edge), min(SIZE, first + n - edge))
                  for first, edge, n in zip((row, col), (top, left),
                                            values.shape))
    if rows.start < rows.stop and cols.start < cols.stop:
        with rasterio.open(path, "w", **options) as out:
            out.write(values[rows.start + top - row:rows.stop + top - row,
                             cols.start + left - col:cols.stop + left - col
                             ].astype(out.dtypes[0]), 1,
                      window=Window.from_slices(rows, cols))
    return path


def place_of(bounds):
    """Row and column of the whole map, with fractions, of places along the
    edge of a box."""
    west, south, east, north = bounds
    way = np.linspace(0, 1, 50)
    x, y = west + way * (east - west), south + way * (north - south)
    lon, lat = Transformer.from_crs(UTM, 4269, always_xy=True).transform(
        np.r_[x, x, 0 * y + west, 0 * y + east],
        np.r_[0 * x + south, 0 * x + north, y, y])
    return (90 - lat) * PER, (lon + 180) * PER


def hills(rows, cols):
    """An elevation for every cell of the map, another one for each."""
    return (rows % 700) + (cols % 900) / 1000


def publish(folder, bounds, height=hills, day="20240611", **days):
    """Write the tiles around a box, each for the days in ``days``, or
    ``day``. ``height`` gives the elevation for rows and columns of the map;
    of a tile, if it takes three."""
    row, col = place_of(bounds)
    rows, cols = (np.arange(int(v.min()) - 20, int(v.max()) + 21)
                  for v in (row, col))
    for r in range(rows[0] // PER, rows[-1] // PER + 1):
        for c in range(cols[0] // PER, cols[-1] // PER + 1):
            tile = f"n{90 - r:02}w{180 - c:03}"
            for of in days.get(tile, [day]):
                values = height(rows[:, None], cols[None, :]) \
                    if height is hills else height(tile, of, rows[:, None],
                                                   cols[None, :])
                write_tile(folder, tile, of,
                           np.broadcast_to(values, (rows.size, cols.size)),
                           rows[0], cols[0])


def read(found):
    """The values that are kept, and the rows and columns of the map."""
    with rasterio.open(found.path) as src:
        assert (src.crs.to_epsg(), src.dtypes, src.nodata) == (
            4269, ("float32",), NONE)
        top, left = (90 - src.transform.f) * PER, (src.transform.c
                                                   + 180) * PER
        assert src.transform.a == pytest.approx(1 / PER, rel=1e-12)
        assert src.transform.e == pytest.approx(-1 / PER, rel=1e-12)
        assert [top, left] == pytest.approx([round(top), round(left)],
                                            abs=1e-6)
        return (src.read(1), round(top) + np.arange(src.height)[:, None],
                round(left) + np.arange(src.width)[None, :])


@pytest.fixture
def server(tmp_path, monkeypatch):
    monkeypatch.setattr(downloads, "WAIT", 0)
    (tmp_path / "bucket").mkdir()
    with Server(tmp_path / "bucket") as running:
        monkeypatch.setattr(threedep, "ADDRESS", running.address)
        yield running


# ----------------------- the part of the map ---------------------------
def test_the_part_of_the_map_around_a_box(server, tmp_path):
    publish(server.folder, INSIDE)
    found = elevation(INSIDE, UTM, tmp_path / "cache")
    values, rows, cols = read(found)
    # whole cells of the map: those under the box and two around it
    for place, cells in zip(place_of(INSIDE), (rows, cols)):
        assert 1 < place.min() - cells.min() < 4
        assert 1 < cells.max() + 1 - place.max() < 4
    assert (values == hills(rows, cols).astype("float32")).all()
    assert found.days == {"n37w081": "2024-06-11"}
    assert found.beside.shape == (0, 3)
    # the file is not read as a whole, and nothing else is asked for
    name = FOLDER + "n37w081/USGS_13_n37w081_20240611.tif"
    assert {path for _, path in server.asked} == {
        f"/?list-type=2&prefix={FOLDER}n37w081/", f"/{name}"}


def test_each_cell_is_of_the_tile_of_its_degree(server, tmp_path):
    """The tiles hold 6 cells of their neighbours, and the neighbours have
    them as they are now."""
    def height(tile, day, rows, cols):
        return hills(rows, cols) + 1000 * ["n36w081", "n36w082", "n37w081",
                                           "n37w082"].index(tile)
    publish(server.folder, CORNER, height)
    values, rows, cols = read(elevation(CORNER, UTM, tmp_path / "cache"))
    north, west = rows < (90 - 36) * PER, cols < (180 - 81) * PER
    assert 0 < north.mean() < 1 and 0 < west.mean() < 1
    assert (values == (hills(rows, cols) + 2000 * north + 1000 * west
                       ).astype("float32")).all()


def test_where_two_tiles_meet_both_values_are_known(server, tmp_path):
    """On both sides of the line between two tiles 6 cells are in both."""
    def height(tile, day, rows, cols):
        return 100 + cols * 0 + rows * 0 + (0.25 if tile == "n37w082" else 0)
    bounds = (499000.0, 4040000.0, 501000.0, 4041000.0)     # over 81 W
    publish(server.folder, bounds, height)
    found = elevation(bounds, UTM, tmp_path / "cache")
    values, rows, cols = read(found)
    line = (180 - 81) * PER
    lon, lat, higher = found.beside.T
    assert len(higher) == 12 * len(rows)
    col, row = (lon + 180) * PER, (90 - lat) * PER
    # the middle of each cell
    assert col % 1 == pytest.approx(0.5, abs=1e-6)
    assert row % 1 == pytest.approx(0.5, abs=1e-6)
    assert set(np.floor(col)) == set(range(line - 6, line + 6))
    assert set(np.floor(row)) == set(rows.ravel())
    # how much higher it is in the tile that is not taken
    assert (higher == np.where(col < line, -0.25, 0.25)).all()
    # tiles that agree say so, too
    publish(server.folder, INSIDE)
    publish(server.folder, CORNER)
    found = elevation(CORNER, UTM, tmp_path / "cache")
    values, rows, cols = read(found)
    # 12 rows and 12 columns; where four meet, a cell is in all of them
    assert len(found.beside) == 12 * (rows.size + cols.size) + 12 * 12
    assert not found.beside[:, 2].any()


def test_places_without_a_value(server, tmp_path):
    """The sea and other countries: no value, or no tile."""
    def height(tile, day, rows, cols):
        return np.where((rows % 5 == 0) & (tile == "n37w081"), NONE,
                        hills(rows, cols))
    bounds = (499000.0, 4040000.0, 501000.0, 4041000.0)
    publish(server.folder, bounds, height)
    found = elevation(bounds, UTM, tmp_path / "a")
    values, rows, cols = read(found)
    east = cols >= (180 - 81) * PER
    assert ((values == NONE) == (east & (rows % 5 == 0))).all()
    # nothing to compare there
    row = np.floor((90 - found.beside[:, 1]) * PER + 1e-6)
    assert len(row) and not (row % 5 == 0).any()
    for path in (server.folder / FOLDER / "n37w082").iterdir():
        path.unlink()
    found = elevation(bounds, UTM, tmp_path / "b")
    values, rows, cols = read(found)
    assert ((values == NONE) == ~(east & (rows % 5 > 0))).all()
    assert found.days == {"n37w081": "2024-06-11"}
    assert len(found.beside) == 0


@pytest.mark.parametrize("bounds, crs, said", [
    # Canada, where the map ends; Germany and Australia, where there is none
    ((5e5, 6.2e6, 5.01e5, 6.201e6), 32617, "no elevations there.* has no "
     "tile n56w082 or n56w081. .*Give a DEM of your own"),
    ((5e5, 5.5e6, 5.01e5, 5.501e6), 32632, "does not lie on the map"),
    ((3e5, 6.2e6, 3.01e5, 6.201e6), 32756, "does not lie on the map")])
def test_a_basin_elsewhere(bounds, crs, said, server, tmp_path):
    with pytest.raises(DownloadError, match=said):
        elevation(bounds, CRS.from_epsg(crs), tmp_path / "cache")
    assert not list(tmp_path.glob("cache/*"))


def test_a_box_that_is_too_large(server, tmp_path):
    """A boundary of a whole country is a mistake, or needs another map."""
    with pytest.raises(DownloadError, match="million cells .* at most"):
        elevation((-2e6, 5e5, 2e6, 3e6), CRS.from_epsg(5070),
                  tmp_path / "cache")
    assert server.asked == []


def test_a_large_part_is_announced(server, tmp_path, monkeypatch, capsys):
    """It takes minutes, and nothing else would be on the screen."""
    camp_branch_tile(server.folder)
    path = from_3dep(tmp_path)
    monkeypatch.setattr(threedep, "LONG", 472_622)
    assert main(["build", str(path)]) == 0
    first = "3DEP: fetching 0 million cells from 1 tile, about 0.0 GB\n"
    assert capsys.readouterr().out.startswith(first + "dem: 3DEP of USGS")
    # what is kept is not fetched, and a small part is there at once
    (tmp_path / "out").rename(tmp_path / "first")
    assert main(["build", str(path)]) == 0
    assert "fetching" not in capsys.readouterr().out
    monkeypatch.setattr(threedep, "LONG", 472_623)
    said = []
    elevations(replace(load_config(path), cache_dir=tmp_path / "new"),
               said.append)
    assert said == []


# -------------------------------- days ---------------------------------
def by_day(tile, day, rows, cols):
    return int(day[:4]) + 0 * rows + 0 * cols


def test_the_newest_file_and_the_one_of_a_day(server, tmp_path):
    days = ["19990201", "20220725", "20261218"]
    publish(server.folder, INSIDE, by_day, n37w081=days)
    # other files of the same folder are no maps of the tile
    for name in ("USGS_13_n37w081_20270101.xml", "USGS_13_n37w081.tif",
                 "USGS_13_n37w081_2027.tif", "USGS_1_n37w081_20270101.tif"):
        (server.folder / FOLDER / "n37w081" / name).write_bytes(b"0")

    def found(as_of):
        item = elevation(INSIDE, UTM, tmp_path / "cache", as_of)
        year, = np.unique(read(item)[0])
        assert item.days == {"n37w081": item.source.version}
        assert item.source.version.startswith(f"{year:.0f}-")
        return item.source.version
    assert found(None) == found("2026-12-18") == "2026-12-18"
    assert found("2026-12-17") == found("2022-07-25") == "2022-07-25"
    assert found("2022-07-24") == found("1999-02-01") == "1999-02-01"
    with pytest.raises(DownloadError, match="n37w081 .* 1999-01-31.* first "
                       "one is of 1999-02-01"):
        found("1999-01-31")


def test_the_source_of_the_values(server, tmp_path):
    publish(server.folder, CORNER, n36w081=["20210305"])
    found = elevation(CORNER, UTM, tmp_path / "cache")
    source = found.source
    assert "3DEP" in source.title and "1/3 arc-second" in source.title
    assert source.version == "2021-03-05 to 2024-06-11"
    assert source.licence.startswith("public domain")
    assert source.url == server.address + FOLDER
    names = {f"USGS_13_{tile}_{day}.tif": tile for tile, day in (
        ("n36w081", "20210305"), ("n36w082", "20240611"),
        ("n37w081", "20240611"), ("n37w082", "20240611"))}
    assert source.files == {name: "etag:" + hashlib.md5((
        server.folder / FOLDER / tile / name).read_bytes()).hexdigest()
        for name, tile in names.items()}
    kept, = (tmp_path / "cache").iterdir()
    record = json.loads((kept / "record.json").read_text())
    assert source.retrieved == record["fetched"][:10]
    assert source.sha256 == record["files"][found.path.name]
    assert found.path.parent == kept
    assert record["request"]["address"] == source.url
    assert record["request"]["as_of"] is None


def test_a_second_time_needs_no_server(server, tmp_path):
    publish(server.folder, CORNER)
    first = elevation(CORNER, UTM, tmp_path / "cache")
    server.asked = []
    server.busy = 10**6         # the server answers nothing any more
    second = elevation(CORNER, UTM, tmp_path / "cache")
    assert server.asked == []
    assert (first.path, first.source, first.days) == (
        second.path, second.source, second.days)
    assert (first.beside == second.beside).all()
    # another box and another day are other requests
    for bounds, as_of in ((INSIDE, None), (CORNER, "2026-01-01")):
        with pytest.raises(DownloadError, match="503"):
            elevation(bounds, UTM, tmp_path / "cache", as_of)


@pytest.mark.parametrize("other", [
    {"crs": CRS.from_epsg(4326)}, {"dtype": "float64"}, {"nodata": -9999},
    {"width": SIZE - 1},
    {"transform": rasterio.Affine(1 / PER, 0, -81 - 5.5 / PER, 0, -1 / PER,
                                  37 + 6 / PER)},
    {"transform": rasterio.Affine(1 / 3600, 0, -81 - 6 / PER, 0, -1 / 3600,
                                  37 + 6 / PER)}])
def test_a_tile_laid_out_in_another_way_is_refused(other, server, tmp_path):
    row, col = (int(v.min()) for v in place_of(INSIDE))
    write_tile(server.folder, "n37w081", "20240611", np.ones((9, 9)), row,
               col, **other)
    with pytest.raises(DownloadError, match=r"n37w081_20240611.tif: is not "
                                            "laid out"):
        elevation(INSIDE, UTM, tmp_path / "cache")


# ------------------------------- a case --------------------------------
def camp_branch_tile(folder, day="20220725", change=None):
    """The DEM of the fixture as a tile of 3DEP. It ends 0.6 km beyond the
    basin, and so does the tile."""
    with rasterio.open(CAMP_BRANCH / "dem.tif") as src:
        lon, lat = Transformer.from_crs(src.crs, 4269, always_xy=True
                                        ).transform(src.bounds.left,
                                                    src.bounds.top)
        row, col = (int(v * PER) - 20 for v in (90 - lat, lon + 180))
        values = np.full((400, 440), np.nan, "float32")
        reproject(rasterio.band(src, 1), values, dst_crs=4269,
                  dst_transform=rasterio.Affine(
                      1 / PER, 0, col / PER - 180, 0, -1 / PER,
                      90 - row / PER), dst_nodata=np.nan,
                  resampling=Resampling.cubic)
    if change is not None:
        change(values)
    return write_tile(folder, "n36w084", day,
                      np.where(np.isnan(values), NONE, values), row, col)


def from_3dep(folder, resolution=30, **more):
    """The file of a configuration of Camp Branch with the map of 3DEP."""
    path = camp_branch(folder)
    data = yaml.safe_load(path.read_text())
    data["dem"] = {"map": "3dep", **more}
    data["grid"]["resolution"] = resolution
    data["routing"]["channel_area_m2"] = 50000
    path.write_text(yaml.safe_dump(data))
    return path


def test_build_from_the_boundary_alone(server, tmp_path, capsys):
    camp_branch_tile(server.folder)
    path = from_3dep(tmp_path)
    cache = tmp_path / "cache"
    assert main(["validate", str(path)]) == 0
    assert f"  dem        3dep, kept in {cache}\n" in capsys.readouterr().out
    assert server.asked == []           # that is what build does
    assert main(["build", str(path)]) == 0
    said = capsys.readouterr().out
    today = datetime.now(timezone.utc).date().isoformat()
    assert (f"dem: 3DEP of USGS, 1/3 arc-second, tile n36w084 of 2022-07-25; "
            f"fetched on {today} and kept in {cache}; as_of: 2022-07-25 in "
            "the section dem gives the same map again") in said
    case = read_case(tmp_path / "out" / "standard_case")
    source = case.sources["dem"]
    assert (source.version, source.retrieved) == ("2022-07-25", today)
    assert list(source.files) == ["USGS_13_n36w084_20220725.tif"]
    assert case.parameters["dem.map"].value == "3dep"
    assert case.parameters["dem.margin_m"].value == 2000
    assert case.parameters["dem.as_of"].value == "newest"
    # the basin is that of the fixture's DEM
    assert case.checks["basin.outline"].found["overlap"] > 0.95
    # a second build needs no network, and gives the same files; that of the
    # network has the time in it
    server.busy = 10**6
    first, again = tmp_path / "first", tmp_path / "out"
    again.rename(first)
    assert main(["build", str(path)]) == 0
    files = {p.relative_to(again) for p in again.rglob("*") if p.is_file()}
    assert len(files) > 20
    assert {str(name) for name in files
            if (again / name).read_bytes() != (first / name).read_bytes()
            } <= {"standard_case/network.gpkg", "standard_case/manifest.json"}
    assert read_case(again / "standard_case").sources == case.sources


def test_the_same_map_as_a_file_of_the_user(server, tmp_path, monkeypatch):
    """What is made of the map of 3DEP is what is made of any DEM, but for how
    wide the mean is, which is left to GDAL for a file of the user."""
    camp_branch_tile(server.folder)
    config = load_config(from_3dep(tmp_path, as_of="2022-07-25"))
    path, source, notes, _, scale = elevations(config)
    ours, theirs = (read_dem(path, UTM, 30.0, by)[0] for by in (scale, None))
    off = np.abs(ours - theirs)
    assert 0 < np.nanmax(off) < 1 and np.nanmean(off) < 0.1
    monkeypatch.setattr(terrain, "elevations", lambda config, _: elevations(
        config)._replace(scale=None))
    case, said = terrain_case(config)
    own, _ = terrain_case(replace(config, dem_path=path))
    assert set(case.fields) == set(own.fields)
    for name, field in case.fields.items():
        assert np.array_equal(field.values, own.fields[name].values,
                              equal_nan=field.values.dtype.kind == "f")
    assert case.sources["dem"] == source != own.sources["dem"]
    assert notes[0] in said and "as_of" not in notes[0]
    assert "dem.map" not in own.parameters
    assert case.parameters["dem.as_of"].value == "2022-07-25"
    # another cell size takes the same download
    server.busy = 10**6
    finer, said = terrain_case(replace(config, resolution=10.0))
    assert finer.grid.dx == 10 and "interpolated" not in " ".join(said)
    assert finer.sources["dem"] == source


def test_a_grid_that_is_finer_than_the_map(server, tmp_path):
    camp_branch_tile(server.folder)
    *_, note = elevations(load_config(from_3dep(tmp_path, 5))).notes
    assert note == (
        "note: a cell of that map is 8.4 m wide and 10.3 m high here. Cells "
        "of 5 m are interpolated and show no more of the land")


def test_a_cell_is_the_same_whatever_part_of_the_map_is_read(server,
                                                             tmp_path):
    """The basin does not change with the land that is read around it."""
    camp_branch_tile(server.folder)
    config = load_config(from_3dep(tmp_path))
    first, _ = terrain_case(config)
    paths = {elevations(config).path}
    for margin in (700.0, 1450.0, 3000.0):
        config = replace(config, dem_margin=margin)
        paths.add(elevations(config).path)
        case, _ = terrain_case(config)
        for name, field in first.fields.items():
            assert np.array_equal(field.values, case.fields[name].values,
                                  equal_nan=field.values.dtype.kind == "f")
    assert len(paths) == 4


def test_the_map_reaches_beyond_the_basin(server, tmp_path):
    camp_branch_tile(server.folder)
    basin = gpd.read_file(CAMP_BRANCH / "basin.geojson").to_crs(UTM)
    for margin in (300, 2000):
        config = load_config(from_3dep(tmp_path, margin_m=margin))
        assert config.dem_margin == margin
        with rasterio.open(elevations(config).path) as src:
            corners = gpd.GeoSeries([box(*src.bounds).segmentize(0.001)],
                                    crs=src.crs).to_crs(UTM)
        inner = basin.total_bounds + [-margin, -margin, margin, margin]
        assert corners.contains(box(*inner))[0]
        assert not corners.contains(box(*(inner + [-60, -60, 60, 60])))[0]


def test_a_basin_at_the_edge_of_its_map_is_told_the_way_out(server,
                                                            tmp_path):
    """The divide needs land beyond the polygon, which here is the lower half
    of the basin."""
    camp_branch_tile(server.folder)
    basin = gpd.read_file(CAMP_BRANCH / "basin.geojson").to_crs(UTM)
    basin.clip(box(267700, 3.8e6, 3e5, 4e6)).to_file(tmp_path / "half.gpkg")
    config = load_config(from_3dep(tmp_path, margin_m=1))
    config = replace(config, basin_polygon=tmp_path / "half.gpkg",
                     routing=replace(config.routing, min_overlap=0.5,
                                     on_outlet_problem="report"))
    _, notes = terrain_case(config)
    note, = [v for v in notes if "touches the edge of the DEM" in v]
    assert "dem.margin_m" in note
    _, notes = terrain_case(replace(config, dem_path=elevations(config).path))
    note, = [v for v in notes if "touches the edge of the DEM" in v]
    assert "margin_m" not in note


def test_a_part_of_the_basin_without_elevations(server, tmp_path, capsys):
    """Abroad, or in the sea. A smaller basin would come out, without a
    word."""
    def change(values):
        values[150:160, 200:210] = np.nan
    camp_branch_tile(server.folder, change=change)
    with pytest.raises(InputError, match=r"3DEP has no elevation in \d+ of "
                       r"the 3,\d+ cells of the polygon.* a DEM of your own"):
        terrain_case(load_config(from_3dep(tmp_path)))
    assert main(["build", str(from_3dep(tmp_path))]) == 1
    assert "3DEP has no elevation" in capsys.readouterr().err
    # outside the polygon it is no matter
    camp_branch_tile(server.folder, "20230101", lambda values: None)
    terrain_case(load_config(from_3dep(tmp_path, as_of="2023-01-01")))


def test_a_step_between_two_tiles_is_told(server, tmp_path, monkeypatch):
    camp_branch_tile(server.folder)
    config = load_config(from_3dep(tmp_path))
    found = elevations(config)
    middle = Transformer.from_crs(UTM, 4269, always_xy=True).transform
    y = np.linspace(3895000, 3896000, 101)

    def told(x, higher):
        lon, lat = middle(np.full(y.shape, x), y)
        beside = np.column_stack([lon, lat, np.broadcast_to(higher, y.shape)])
        monkeypatch.setattr(threedep, "elevation", lambda *_, **__: replace(
            found.map, beside=beside))
        case, notes = terrain_case(config)
        return case.checks["dem.tiles"].found, [
            v for v in notes if "two tiles" in v]
    steps = np.where(y == y[40], -1.25, 0.16)
    counted, notes = told(267500, steps)
    assert counted == {"cells": 101, "median": pytest.approx(0.16),
                       "largest": 1.25}
    note, = notes
    assert "in 101 cells" in note
    assert "0.16 m in the median and 1.25 m at most" in note
    assert f"x 267500.0 y {y[40]:.1f}" in note
    # rounding is no step, and a line outside the basin is no matter
    counted, notes = told(267500, 0.05)
    assert counted["largest"] == pytest.approx(0.05) and not notes
    counted, notes = told(240000, 5.0)
    assert counted == {"cells": 0, "median": 0, "largest": 0} and not notes


def test_a_build_that_stops_has_named_the_map(server, tmp_path, monkeypatch,
                                              capsys):
    """Water stays in most basins of the first build. Then the user makes a
    DEM of this map, and has to know its day and its steps."""
    def stop(*_):
        raise StrandedWaterError("DHSVM would leave water on the ground")
    monkeypatch.setattr(cli, "check_stranded_water", stop)
    camp_branch_tile(server.folder)
    assert main(["build", str(from_3dep(tmp_path))]) == 1
    said = capsys.readouterr()
    assert said.err == "casewright: DHSVM would leave water on the ground\n"
    first, *others = said.out.splitlines()
    assert "as_of: 2022-07-25 in the section dem" in first
    assert any(line.startswith("basin: ") for line in others)
    assert not (tmp_path / "out" / "standard_case").exists()


def test_the_basin_must_fit_the_polygon_with_any_map(server, tmp_path):
    """A map that is not that of the place, such as one that is shifted."""
    def change(values):
        values[:] = np.roll(values, 100, axis=1)
    camp_branch_tile(server.folder, change=change)
    with pytest.raises((BasinError, InputError)):
        terrain_case(load_config(from_3dep(tmp_path)))
