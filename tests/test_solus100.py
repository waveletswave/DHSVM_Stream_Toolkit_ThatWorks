"""SOLUS100: the mean from 0 to 100 cm, the part of the map under a grid, and
what is refused. A server on this computer stands in for the real one."""

import hashlib
import json
import time

import numpy as np
import pytest
import rasterio
from pyproj import Transformer
from rasterio.crs import CRS
from rasterio.windows import Window
from test_downloads import Server
from test_routing import make_grid

from casewright import downloads, solus100
from casewright.downloads import DownloadError
from casewright.solus100 import (DEPTHS, MD5, VERSION, WEIGHTS,
                                 mean_to_100_cm, texture)

LAYERS = [f"{name}_{depth}_cm_p.tif"
          for name in ("sandtotal", "silttotal", "claytotal")
          for depth in (0, 5, 15, 30, 60, 100)]
NONE = 255
WEST, NORTH, CELL = -2540000, 3258000, 100      # of the map, EPSG:5070


def write_layer(path, values, row, col, **other):
    """A layer of SOLUS100: a map of the whole country, empty but for
    ``values``, whose first cell is (row, col). The file is small."""
    options = dict(driver="GTiff", width=49810, height=31390, count=1,
                   dtype="uint8", nodata=NONE, crs=CRS.from_epsg(5070),
                   transform=rasterio.Affine(CELL, 0, WEST, 0, -CELL, NORTH),
                   tiled=True, blockxsize=512, blockysize=512,
                   compress="lzw", sparse_ok=True)
    with rasterio.open(path, "w", **{**options, **other}) as dst:
        dst.write(values.astype(dst.dtypes[0]), 1,
                  window=Window(col, row, values.shape[1], values.shape[0]))


def place_of(grid):
    """Row and column of the map, with fractions, of each cell centre."""
    x, y = Transformer.from_crs(grid.crs, 5070, always_xy=True).transform(
        *grid.centres(*np.indices(grid.shape)))
    return (NORTH - y) / CELL, (x - WEST) / CELL


def publish(folder, grid, values):
    """Write the 18 layers. ``values(rows, cols)`` gives (3, 6, rows, cols)
    for rows and columns of the map around ``grid``."""
    folder.mkdir(exist_ok=True)
    row, col = place_of(grid)
    rows, cols = (np.arange(int(v.min()) - 12, int(v.max()) + 13)
                  for v in (row, col))
    made = np.broadcast_to(values(rows[:, None], cols[None, :]),
                           (3, 6, rows.size, cols.size))
    for name, layer in zip(LAYERS, made.reshape(18, rows.size, cols.size)):
        write_layer(folder / name, layer, rows[0], cols[0])
    return rows, cols, made


@pytest.fixture
def server(tmp_path, monkeypatch):
    monkeypatch.setattr(downloads, "WAIT", 0)
    (tmp_path / "bucket").mkdir()
    with Server(tmp_path / "bucket") as running:
        monkeypatch.setattr(solus100, "ADDRESS", running.address)
        yield running


def profile(sand, silt, clay):
    """One column of soil as (3, 6, 1, 1): a number for all depths, or one
    for each."""
    return np.stack([np.broadcast_to(v, 6) for v in (sand, silt, clay)]
                    ).reshape(3, 6, 1, 1).astype("uint8")


# ----------------------- the mean from 0 to 100 cm ---------------------
def test_the_layers_are_those_of_the_product():
    assert DEPTHS == (0, 5, 15, 30, 60, 100)
    assert list(MD5) == LAYERS
    assert all(len(v) == 32 for v in MD5.values())
    assert len(set(MD5.values())) == 18
    around = (0, *DEPTHS, 100)
    assert WEIGHTS == tuple(around[i + 2] - around[i] for i in range(6))


def test_the_mean_is_weighted_by_thickness():
    """The values lie at depths; between two of them they change in a
    straight line. The mean of a line is its value half way down."""
    mean, lacking = mean_to_100_cm(profile(DEPTHS, [100 - d for d in DEPTHS],
                                           0))
    assert mean.ravel().tolist() == [50.0, 50.0, 0.0]
    assert not lacking.any()
    # by hand: 0 to 5 cm has the mean 65, the next ten 55, then 50
    mean, _ = mean_to_100_cm(profile([70, 60, 50, 50, 50, 50],
                                     [10, 20, 30, 30, 30, 30], 20))
    assert mean[0].item() == (65 * 5 + 55 * 10 + 50 * 85) / 100
    assert mean[2].item() == 20
    # one depth more or less counts by the soil it stands for
    for i, share in enumerate((2.5, 7.5, 12.5, 22.5, 35.0, 20.0)):
        sand = np.full(6, 40)
        sand[i] += 40
        mean, _ = mean_to_100_cm(profile(sand, 90 - sand, 10))
        assert mean[0].item() == pytest.approx(40 + 40 * share / 100,
                                               abs=1e-12)


def test_a_depth_without_a_value_takes_that_above():
    # bedrock below 30 cm: what is known last goes on to 100 cm
    sand = [70, 60, 50, NONE, NONE, NONE]
    silt = [20, 30, 40, NONE, NONE, NONE]
    clay = [10, 10, 10, NONE, NONE, NONE]
    mean, lacking = mean_to_100_cm(profile(sand, silt, clay))
    full, _ = mean_to_100_cm(profile([70, 60, 50, 50, 50, 50],
                                     [20, 30, 40, 40, 40, 40], 10))
    assert (mean == full).all()
    assert lacking.ravel().tolist() == [False] * 3 + [True] * 3
    # a gap takes the depth above it, and the depths below keep their own
    mean, lacking = mean_to_100_cm(profile([70, NONE, 50, 50, 50, 50],
                                           [20, NONE, 40, 40, 40, 40],
                                           [10, NONE, 10, 10, 10, 10]))
    full, _ = mean_to_100_cm(profile([70, 70, 50, 50, 50, 50],
                                     [20, 20, 40, 40, 40, 40], 10))
    assert (mean == full).all()
    assert lacking.ravel().tolist() == [False, True] + [False] * 4
    # nothing is above the surface: it takes the first depth below
    mean, lacking = mean_to_100_cm(profile([NONE, 60, 50, 50, 50, NONE],
                                           [NONE, 30, 40, 40, 40, NONE],
                                           [NONE, 10, 10, 10, 10, NONE]))
    full, _ = mean_to_100_cm(profile([60, 60, 50, 50, 50, 50],
                                     [30, 30, 40, 40, 40, 40], 10))
    assert (mean == full).all()
    assert lacking.ravel().tolist() == [True] + [False] * 4 + [True]
    # one of the three is no soil texture: the depth counts as empty
    mean, lacking = mean_to_100_cm(profile([70, 60, 60, 60, 60, 60],
                                           [20, 30, 30, 30, 30, 30],
                                           [NONE, 10, 10, 10, 10, 10]))
    assert mean[0].item() == 60 and lacking.ravel()[0]
    # no value at all: none comes out, and no depth is said to lack one
    mean, lacking = mean_to_100_cm(profile(NONE, NONE, NONE))
    assert np.isnan(mean).all() and not lacking.any()


def test_fractions_that_do_not_add_up_are_refused():
    values = np.tile(profile(60, 30, 10), (1, 1, 2, 3))
    mean_to_100_cm(values)
    values[0, 4, 1, 2] = 61
    with pytest.raises(DownloadError, match="in 1 of 6 cells .* add up to "
                                            "100"):
        mean_to_100_cm(values)


# --------------------------- from the server ---------------------------
def two_soils(rows, cols):
    """Another soil in every second row and in every third column, and the
    deeper half empty in every fifth column."""
    sand = np.stack([40 + 10 * (rows % 2) + 3 * (cols % 3) - i
                     for i in range(6)])
    clay = np.broadcast_to(np.arange(6)[:, None, None] + 10, sand.shape)
    values = np.stack([sand, 100 - sand - clay, clay])
    values[:, 3:, :, (cols % 5 == 0).ravel()] = NONE
    return values


def test_the_part_of_the_map_under_a_grid(server, tmp_path):
    grid = make_grid((60, 50), 30.0)
    rows, cols, made = publish(server.folder, grid, two_soils)
    found = texture(grid, tmp_path / "cache")
    assert found.crs.to_epsg() == 5070
    # whole cells of the map: those under the grid and two around it
    row, col = place_of(grid)
    first = round((NORTH - found.transform.f) / CELL)
    left = round((found.transform.c - WEST) / CELL)
    height, width = found.values.shape[1:]
    assert found.transform.a == -found.transform.e == CELL
    for start, count, place in ((first, height, row), (left, width, col)):
        assert 1 < place.min() - start < 4
        assert 1 < start + count - place.max() < 4
    # and in them the mean of what the layers hold there
    part = made[:, :, np.isin(rows, first + np.arange(height))][
        ..., np.isin(cols, left + np.arange(width))]
    mean, lacking = mean_to_100_cm(part)
    assert (found.values == mean).all() and (found.lacking == lacking).all()
    assert lacking[3].any() and not lacking[2].any()
    # the files are not read as a whole, and no other is asked for
    names = {path.lstrip("/").split("?")[0] for _, path in server.asked}
    assert names == set(LAYERS)


def test_the_source_of_the_values(server, tmp_path, monkeypatch):
    grid = make_grid((9, 9), 30.0)
    publish(server.folder, grid, two_soils)
    sums = {name: hashlib.md5((server.folder / name).read_bytes()).hexdigest()
            for name in LAYERS}
    other = texture(grid, tmp_path / "a").source
    # the files of this test are not those of the version
    assert other.version.startswith("not v100.2024.1: ")
    assert other.files == {name: f"md5:{md5}" for name, md5 in sums.items()}
    monkeypatch.setattr(solus100, "MD5", sums)
    found = texture(grid, tmp_path / "b")
    assert found.source.version == VERSION == "v100.2024.1"
    assert "SOLUS100" in found.source.title
    assert "public domain" in found.source.licence
    assert found.source.url == server.address
    kept, = (tmp_path / "b").iterdir()
    record = json.loads((kept / "record.json").read_text())
    assert found.source.retrieved == record["fetched"][:10]
    assert found.source.sha256 == record["files"]["layers.tif"]
    assert record["request"]["version"] == VERSION
    # what is kept opens in a GIS, and says which band is which layer
    with rasterio.open(kept / "layers.tif") as src:
        assert (src.count, src.dtypes[0], src.nodata) == (18, "uint8", NONE)
        assert [f"{name}.tif" for name in src.descriptions] == LAYERS


def test_a_second_time_needs_no_server(server, tmp_path):
    grid = make_grid((20, 20), 30.0)
    publish(server.folder, grid, two_soils)
    first = texture(grid, tmp_path / "cache")
    server.asked = []
    server.busy = 10**6         # the server answers nothing any more
    second = texture(grid, tmp_path / "cache")
    assert server.asked == []
    assert (first.values == second.values).all()
    assert (first.lacking == second.lacking).all()
    assert first.source == second.source
    # another part of the map is another request
    with pytest.raises(DownloadError, match="503"):
        texture(make_grid((40, 20), 30.0), tmp_path / "cache")


def test_a_file_that_changes_meanwhile_is_not_read(server, tmp_path,
                                                   monkeypatch):
    """The checksum belongs to the version of the file that is read."""
    grid = make_grid((9, 9), 30.0)
    publish(server.folder, grid, two_soils)
    ask = solus100.about

    def about(address):
        said = ask(address)
        name = address.rpartition("/")[2]
        if name == LAYERS[7]:
            write_layer(server.folder / name, np.full((9, 9), 7), 0, 0)
        return said
    monkeypatch.setattr(solus100, "about", about)
    with pytest.raises(DownloadError, match=LAYERS[7]):
        texture(grid, tmp_path / "cache")
    assert list((tmp_path / "cache").iterdir()) == []


def test_a_server_that_falls_silent(server, tmp_path, monkeypatch):
    """GDAL waits without end for an answer unless it is told not to. The
    server of this test hangs up after 30 s."""
    monkeypatch.setattr(downloads, "SILENT", 1)
    grid = make_grid((9, 9), 30.0)
    publish(server.folder, grid, two_soils)
    begun = time.monotonic()
    # the start of the first layer, and in the second try what comes after it
    server.silent = 1, 3
    found = texture(grid, tmp_path / "a")
    assert server.parts > 3
    assert (found.values == texture(grid, tmp_path / "b").values).all()
    server.silent = range(10**6)        # it does not come back
    with pytest.raises(DownloadError) as said:
        texture(grid, tmp_path / "c")
    assert str(said.value).startswith(
        f"{server.address}{LAYERS[0]}: the server does not answer, or stops "
        f"half way, in {downloads.TRIES} tries of 1 s or more; the last: ")
    assert list((tmp_path / "c").iterdir()) == []
    assert time.monotonic() - begun < 25


@pytest.mark.parametrize("other", [
    {"crs": CRS.from_epsg(5072)}, {"dtype": "int16"}, {"nodata": 0},
    {"transform": rasterio.Affine(CELL, 0, WEST + 50, 0, -CELL, NORTH)}])
def test_layers_laid_out_in_another_way_are_refused(other, server, tmp_path):
    grid = make_grid((9, 9), 30.0)
    rows, cols, made = publish(server.folder, grid, two_soils)
    write_layer(server.folder / LAYERS[17], made[2, 5], rows[0], cols[0],
                **other)
    with pytest.raises(DownloadError, match=f"{LAYERS[17]}: is not laid out"):
        texture(grid, tmp_path / "cache")


def test_a_layer_that_is_not_there(server, tmp_path):
    grid = make_grid((9, 9), 30.0)
    publish(server.folder, grid, two_soils)
    (server.folder / LAYERS[3]).unlink()
    with pytest.raises(DownloadError) as found:
        texture(grid, tmp_path / "cache")
    assert f"{server.address}{LAYERS[3]}: 404 Not Found" in str(found.value)


def test_a_grid_beside_the_map(server, tmp_path):
    from casewright.grid import RegularGrid
    grid = RegularGrid(CRS.from_epsg(32632), 5e5, 5e6, 30.0, 30.0, 9, 9)
    with pytest.raises(DownloadError, match="does not lie on the map .* "
                                            "conterminous United States"):
        texture(grid, tmp_path / "cache")
    assert server.asked == []
