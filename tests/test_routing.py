"""Routing, the derived basin, the outlet rule and `casewright build`."""

import os
import shutil
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import rasterio
import yaml
from pyproj import Transformer
from rasterio.crs import CRS
from rasterio.transform import from_origin
from shapely.geometry import box

from casewright.basin import (BasinError, OutletError, derive_basin,
                              distance_problems, outlet_distance,
                              outlet_problems, polygon_cells)
from casewright.cli import main
from casewright.config import load_config
from casewright.grid import RegularGrid
from casewright.network import NetworkError, build_network
from casewright.routing import (Flow, RoutingError, drainage_area, from_grass,
                                route, to_grass)
from casewright.standard_case import read_case
from casewright.terrain import (InputError, check_true_to_area, read_dem,
                                terrain_case)

CAMP_BRANCH = Path(__file__).parent / "fixtures" / "camp_branch"
CLIPPED = (Path(__file__).resolve().parents[1] / "standalone_CA" / "tests"
           / "fixtures" / "CA_28m")
UTM = CRS.from_epsg(32617)

# CI sets CASEWRIGHT_NEED_GRASS, so that a missing GRASS fails there
needs_grass = pytest.mark.skipif(
    not shutil.which("grass") and not os.environ.get("CASEWRIGHT_NEED_GRASS"),
    reason="GRASS GIS is not installed")
both_engines = pytest.mark.parametrize(
    "engine", ["pyflwdir", pytest.param("grass", marks=needs_grass)])


def make_grid(shape, cell=10.0):
    return RegularGrid(UTM, 5e5, 4e6, cell, cell, *shape)


def two_valleys():
    """Two parallel valleys, each draining south, that join in a third.

    Valley A is in column 5 and valley B, wider, in column 20. From row 30
    on A turns east and enters B's river at (30, 20).
    """
    rows, cols = np.mgrid[0:45, 0:35].astype(float)
    a = np.abs(cols - 5) * 5 + 200 - rows
    b = np.abs(cols - 20) * 2 + 190 - rows
    dem = np.minimum(a, b)
    dem[30, 5:20] = 170 - np.arange(15) * 0.6      # A's way to the east
    return dem.astype("float32")


# ----------------------------- engines ---------------------------------
@both_engines
def test_camp_branch_has_one_outlet_at_its_mouth(engine):
    dem, grid, method = read_dem(CAMP_BRANCH / "dem.tif", UTM, 28.15774)
    assert method == "as in the source"
    polygon = gpd.read_file(CAMP_BRANCH / "basin.geojson").geometry
    flow = route(dem, grid, 47571.5, engine)
    basin = derive_basin(flow, polygon_cells(polygon, grid), grid)
    assert basin.outlet == (88, 88)
    x, y = grid.centres(*basin.outlet)
    assert (x, y) == pytest.approx((268520.3, 3894493.6), abs=0.1)
    assert basin.overlap > 0.97
    assert dem[88, 88] == dem[basin.mask].min()
    assert not basin.touches_edge
    network = build_network(flow, basin.mask, dem, grid, ("dem",))
    assert len(network.outlets) == 1
    assert not outlet_problems(network.outlets, flow.filled, basin.mask,
                               basin.area)


@both_engines
def test_area_is_conserved(engine):
    """Every cell with data is counted once at the ends of the flow paths,
    and nothing else is."""
    dem = two_valleys()
    dem[:4, :4] = np.nan
    grid = make_grid(dem.shape)
    flow = route(dem, grid, 500.0, engine)
    assert np.array_equal(flow.direction == 255, np.isnan(dem))
    assert np.array_equal(np.isnan(flow.drainage_area), np.isnan(dem))
    assert not flow.channels[np.isnan(dem)].any()
    ends = drainage_area(flow.direction, np.ones(dem.shape))
    assert np.nanmin(ends) == 1
    assert np.nanmax(flow.drainage_area) <= (~np.isnan(dem)).sum() * 100


def test_flow_takes_the_steepest_way_and_not_the_lowest_neighbour():
    dem = np.array([[9, 9, 9, 9], [9, 5, 9, 9], [9, 4, 3.8, 9],
                    [9, 3, 9, 9]], dtype="float32")
    flow = route(dem, make_grid(dem.shape), 100.0)
    # down: 1.0 over one cell; to the lower cell on the diagonal: 1.2 / 1.41
    assert flow.direction[1, 1] == 4


def test_a_pit_is_filled_for_the_directions_only():
    dem = two_valleys()
    dem[10, 20] = 5.0
    before = dem.copy()
    flow = route(dem, make_grid(dem.shape), 500.0)
    assert np.array_equal(dem, before)
    assert flow.filled[10, 20] > 100
    assert flow.direction[10, 20] != 0


def test_unequal_cell_areas_are_summed():
    direction = np.array([[1, 1, 0]], dtype="uint8")
    assert drainage_area(direction, np.array([[1.0, 2.0, 4.0]])).tolist() \
        == [[1.0, 3.0, 7.0]]


def test_directions_in_a_circle_are_refused():
    with pytest.raises(RoutingError, match="2 cells .* in a circle"):
        drainage_area(np.array([[1, 16, 0]], dtype="uint8"),
                      np.ones((1, 3)))


def test_grass_codes():
    codes = np.array([[7, 6, 5], [8, 0, 4], [1, 2, 3]])
    valid = np.ones((3, 3), dtype=bool)
    esri = from_grass(codes, valid)
    assert esri.tolist() == [[2, 4, 8], [1, 0, 16], [128, 64, 32]]
    assert np.array_equal(to_grass(esri), codes)
    # negative: out of the region. Kept where it points out, else no direction
    codes[0, 1], codes[0, 0] = -2, -7
    esri = from_grass(codes, valid)
    assert esri[0, 1] == 64 and esri[0, 0] == 0


@needs_grass
def test_grass_takes_a_numpy_number_as_threshold():
    """Its text would be np.float64(500.0), which GRASS refuses."""
    dem = two_valleys()
    grid = make_grid(dem.shape)
    a, b = (route(dem, grid, t, "grass") for t in (500.0, np.float64(500.0)))
    assert np.array_equal(a.channels, b.channels)


def test_wrong_requests():
    dem = two_valleys()
    grid = make_grid(dem.shape)
    with pytest.raises(ValueError, match="unknown routing engine"):
        route(dem, grid, 500.0, "taudem")
    with pytest.raises(ValueError, match="threshold must be positive"):
        route(dem, grid, 0.0)
    with pytest.raises(RoutingError, match="GRASS is not installed"):
        route(dem, grid, 500.0, "grass", grass="no-such-program")
    with pytest.raises(RoutingError, match="holds no data"):
        route(dem * np.nan, grid, 500.0)


# ----------------------------- the basin -------------------------------
@pytest.fixture(scope="module")
def valleys():
    dem = two_valleys()
    grid = make_grid(dem.shape)
    flow = route(dem, grid, 500.0)
    # valley A down to (30, 12), before it enters the larger river
    whole = np.ones(dem.shape, dtype=bool)
    mask = derive_basin(flow, whole & (np.indices(dem.shape)[1] < 13)
                        & (np.indices(dem.shape)[0] < 31), grid, 0.5).mask
    return dem, grid, flow, mask


def test_a_polygon_that_touches_the_larger_river(valleys):
    """The largest drainage area in the polygon is then the wrong river's."""
    dem, grid, flow, mask = valleys
    polygon = mask.copy()
    polygon[30, 13:21] = True
    inside = np.where(polygon, flow.drainage_area, 0)
    row, col = np.unravel_index(inside.argmax(), dem.shape)
    assert col == 20, "the test polygon must touch the larger river"
    basin = derive_basin(flow, polygon, grid)
    assert basin.outlet[1] < 20
    assert (basin.mask & mask).sum() / (basin.mask | mask).sum() > 0.9


def test_a_neighbouring_river_of_the_same_size(valleys):
    """Equal areas do not make it the right one: a polygon over valley A
    that includes a cell of B's river with A's area."""
    dem, grid, flow, mask = valleys
    river = np.where(~mask, flow.drainage_area, np.nan)
    other = np.unravel_index(np.nanargmin(np.abs(river - mask.sum() * 100)),
                             dem.shape)
    polygon = mask.copy()
    polygon[other] = True
    basin = derive_basin(flow, polygon, grid)
    assert basin.outlet != other
    assert (basin.mask == mask).all()


def test_a_polygon_that_is_no_basin_stops(valleys):
    dem, grid, flow, mask = valleys
    piece = np.zeros_like(mask)
    piece[20:40, 15:30] = True          # a stretch of the larger river
    with pytest.raises(BasinError, match="no river drains the polygon's"):
        derive_basin(flow, piece, grid)
    with pytest.raises(BasinError, match="does not cover any cell"):
        derive_basin(flow, np.zeros_like(mask), grid)


def test_every_cell_of_the_basin_reaches_the_outlet(valleys):
    dem, grid, flow, mask = valleys
    basin = derive_basin(flow, mask, grid)
    outside = np.where(basin.mask, flow.direction, 255)
    inside = np.nan_to_num(drainage_area(outside, np.ones(dem.shape)))
    assert inside[basin.outlet] == basin.mask.sum()


# ----------------------------- the outlet rule -------------------------
def outlets(*rows):
    return pd.DataFrame(rows, columns=["reach_id", "row", "col",
                                       "elevation", "drainage_area"])


def test_outlet_rule():
    dem = np.array([[9, 8, 7], [6, 5, 4], [3, 2, 2]], dtype="float32")
    mask = np.ones((3, 3), dtype=bool)
    low = (1, 2, 1, 2.0, 895.0)
    assert not outlet_problems(outlets(low), dem, mask, 900.0)
    # a cell that shares the lowest elevation counts
    assert not outlet_problems(outlets((1, 2, 2, 2.0, 895.0)), dem, mask,
                               900.0)
    # a network that runs backwards: one outlet, at a headwater
    found = outlet_problems(outlets((1, 0, 0, 9.0, 900.0)), dem, mask, 900.0)
    assert len(found) == 1 and "not at the lowest place" in found[0]
    # others below and above 1% of the basin
    assert not outlet_problems(outlets(low, (2, 0, 0, 9.0, 5.0)), dem, mask,
                               900.0)
    found = outlet_problems(outlets((2, 0, 0, 9.0, 100.0), low), dem, mask,
                            900.0)
    assert len(found) == 1 and "drain 11.1% of the basin" in found[0]


def test_the_earlier_camp_branch_network_breaks_the_outlet_rule():
    """The GRASS rasters of the regression fixture were made from the
    clipped DEM: the main stem leaves the basin above the last tributary."""
    read = {name: rasterio.open(CLIPPED / f"{name}.tif").read(1)
            for name in ("elev_clipped", "stream_dir", "stream_raster")}
    dem = np.where(read["elev_clipped"] == -9999, np.nan,
                   read["elev_clipped"])
    mask = ~np.isnan(dem)
    grid = make_grid(dem.shape, 28.15774009521518)
    direction = from_grass(read["stream_dir"], mask)
    area = drainage_area(direction, grid.cell_areas())
    channels = mask & (read["stream_raster"] != 255)        # 255: no data
    filled = route(dem, grid, 47571.5).filled
    flow = Flow(direction, area, channels, filled, "GRASS, clipped DEM")
    network = build_network(flow, mask, dem, grid, ("dem",))
    assert list(zip(network.outlets.row, network.outlets.col)) == [
        (67, 68), (65, 68)]
    found = outlet_problems(network.outlets, filled, mask,
                            mask.sum() * grid.dx * grid.dy)
    assert len(found) == 2
    assert "row 65 column 68, is at 838.00 m" in found[0]
    assert "1 other outlets drain" in found[1]


def test_no_channel_in_the_basin(valleys):
    dem, grid, _, mask = valleys
    flow = route(dem, grid, 1e9)
    with pytest.raises(NetworkError, match="lower the drainage area"):
        build_network(flow, mask, dem, grid, ("dem",))


# ----------------------------- inputs ----------------------------------
def test_projection_must_be_true_to_area():
    camp_branch = gpd.read_file(CAMP_BRANCH / "basin.geojson")
    for code, scale in ((3857, "1.49"), (32610, "1.3")):
        crs = CRS.from_epsg(code)
        with pytest.raises(InputError, match=f"come out {scale}"):
            check_true_to_area(list(camp_branch.to_crs(crs).geometry), crs)
    for code in (32617, 5070):
        crs = CRS.from_epsg(code)
        check_true_to_area(list(camp_branch.to_crs(crs).geometry), crs)


def test_dem_in_another_projection_is_resampled(tmp_path):
    grid = make_grid((60, 60))
    rows, cols = np.mgrid[0:60, 0:60]
    dem = (500 + rows * 2.0 + cols).astype("float32")
    with rasterio.open(tmp_path / "dem.tif", "w", driver="GTiff", height=60,
                       width=60, count=1, dtype="float32", crs=UTM,
                       nodata=-1.0, transform=grid.transform) as dst:
        dst.write(dem, 1)
    values, new, method = read_dem(tmp_path / "dem.tif", UTM, 20.0)
    assert "resampled to 20 m" in method
    assert (new.dx, new.dy) == (20.0, 20.0)
    assert new.west % 20 == 0 and new.north % 20 == 0
    r, c = 15, 15
    x, y = new.centres(r, c)
    expected = 500 + ((grid.north - y) / 10 - 0.5) * 2 + (x - 5e5) / 10 - 0.5
    assert values[r, c] == pytest.approx(expected, abs=0.01)


def test_a_resampled_dem_has_the_height_of_the_place(tmp_path):
    """GDAL's own way may take the height of a place an eighth of a cell
    aside, and rasterio before 1.5, which Python 3.11 gets, drops without a
    word what asks it for the exact one. On a plane that shows."""
    west, north, cell = -1830000.0, 2985000.0, 30.0
    rows, cols = np.mgrid[0:400, 0:1400]
    with rasterio.open(tmp_path / "dem.tif", "w", driver="GTiff", height=400,
                       width=1400, count=1, dtype="float32", crs=5070,
                       nodata=-1.0, transform=from_origin(
                           west, north, cell, cell)) as dst:
        dst.write((100 + 2.0 * rows + cols).astype("float32"), 1)
    values, grid, _ = read_dem(tmp_path / "dem.tif", CRS.from_epsg(32610),
                               20.0)
    there = np.nonzero(np.isfinite(values))
    x, y = Transformer.from_crs(32610, 5070, always_xy=True).transform(
        *grid.centres(*there))
    row, col = (north - y) / cell - 0.5, (x - west) / cell - 0.5
    inside = (row > 0) & (row < 399) & (col > 0) & (col < 1399)
    assert inside.sum() > 1_000_000
    assert values[there][inside] == pytest.approx(
        (100 + 2 * row + col)[inside], abs=0.01)


def test_distance_to_the_lowest_place():
    """The nearest of several lowest cells counts, diagonals as one step."""
    dem = np.full((9, 9), 5.0)
    dem[8, 8] = dem[0, 0] = 1.0
    dem[4, 0] = 0.5                     # lower, and outside the polygon
    inside = np.ones((9, 9), dtype=bool)
    inside[4, 0] = False
    assert outlet_distance((5, 6), inside, dem) == (3, (8, 8))
    assert distance_problems((5, 6), inside, dem) == []
    said, = distance_problems((4, 6), inside, dem)
    assert "is 4 cells from" in said and "4.00 m higher" in said
    assert "routing.max_outlet_distance" in said


def write_dem(path, dem, transform, **profile):
    with rasterio.open(path, "w", driver="GTiff", height=dem.shape[0],
                       width=dem.shape[1], count=1, dtype=dem.dtype,
                       crs=UTM, transform=transform, **profile) as dst:
        dst.write(dem, 1)


@both_engines
def test_a_clipped_dem_does_not_move_the_outlet(engine, tmp_path):
    """The river leaves a wide basin through a corridor of three cells. On
    a DEM clipped to it GRASS leads the river out where the corridor starts,
    18 cells above the mouth; the overlap is still 94%."""
    rows, cols = np.mgrid[0:60, 0:41].astype(float)
    dem = (300 - rows * 2 + np.abs(cols - 20) * 3).astype("float32")
    mask = np.zeros(dem.shape, dtype=bool)
    mask[1:40, 2:39] = mask[40:58, 20:23] = True
    dem[~mask] = -9999
    grid = make_grid(dem.shape)
    write_dem(tmp_path / "dem.tif", dem, grid.transform, nodata=-9999)
    x, y = grid.centres(np.array([1, 40, 58]), np.array([2, 20, 23]))
    x, y = x - 5, y + 5
    right = x[0] + 370
    gpd.GeoSeries([box(x[0], y[1], right, y[0]).union(
        box(x[1], y[2], x[2], y[1]))], crs=UTM).to_file(tmp_path / "b.gpkg")
    path = configuration(tmp_path, engine=engine, channel_area_m2=3000)
    data = yaml.safe_load(path.read_text())
    data["basin"]["polygon"] = str(tmp_path / "b.gpkg")
    data["dem"]["path"] = str(tmp_path / "dem.tif")
    data["grid"]["resolution"] = 10
    path.write_text(yaml.safe_dump(data))
    if engine == "pyflwdir":
        assert terrain_case(load_config(path))[0].network.outlets.row[0] == 57
        return
    with pytest.raises(OutletError, match="18 cells from the lowest place"):
        terrain_case(load_config(path))
    data["routing"]["on_outlet_problem"] = "report"
    path.write_text(yaml.safe_dump(data))
    _, notes = terrain_case(load_config(path))
    assert any("allowed: the outlet" in note for note in notes)


@pytest.mark.parametrize("change", ["undeclared nodata", "centimetres"])
def test_elevations_that_cannot_be_metres(change, tmp_path):
    with rasterio.open(CAMP_BRANCH / "dem.tif") as src:
        dem, transform = src.read(1), src.transform
    if change == "centimetres":
        dem = dem * 100
    else:
        dem[60, 60] = -9999
    write_dem(tmp_path / "dem.tif", dem, transform)
    path = configuration(tmp_path)
    data = yaml.safe_load(path.read_text())
    data["dem"]["path"] = str(tmp_path / "dem.tif")
    path.write_text(yaml.safe_dump(data))
    with pytest.raises(InputError, match="cannot be metres"):
        terrain_case(load_config(path))


def test_a_dem_stored_south_up_is_turned(tmp_path):
    with rasterio.open(CAMP_BRANCH / "dem.tif") as src:
        dem, t = src.read(1), src.transform
    write_dem(tmp_path / "dem.tif", dem[::-1], rasterio.Affine(
        t.a, 0, t.c, 0, -t.e, t.f + t.e * dem.shape[0]))
    values, grid, method = read_dem(tmp_path / "dem.tif", UTM, t.a)
    assert (values == dem).all() and method.endswith("turned north up")
    assert (grid.north, grid.west) == pytest.approx((t.f, t.c))
    # and before it is resampled
    turned, _, _ = read_dem(tmp_path / "dem.tif", UTM, 40.0)
    direct, _, _ = read_dem(CAMP_BRANCH / "dem.tif", UTM, 40.0)
    assert np.allclose(turned, direct, atol=1e-3, equal_nan=True)
    # one that runs from east to west is refused
    write_dem(tmp_path / "dem2.tif", dem, rasterio.Affine(
        -t.a, 0, t.c + t.a * dem.shape[1], 0, t.e, t.f))
    with pytest.raises(InputError, match="rotated or mirrored"):
        read_dem(tmp_path / "dem2.tif", UTM, t.a)


# ----------------------------- the command -----------------------------
def configuration(tmp_path, **routing):
    data = {
        "schema_version": 1,
        "case": {"name": "camp_branch", "output_dir": str(tmp_path / "out")},
        "basin": {"polygon": str(CAMP_BRANCH / "basin.geojson")},
        "grid": {"crs": "EPSG:32617", "resolution": 28.15774009521518},
        "dem": {"path": str(CAMP_BRANCH / "dem.tif"), "source": "3DEP",
                "version": "2022-07-25", "licence": "public domain"},
        "routing": {"channel_area_m2": 47571.5, **routing},
        "period": {"start": "2015-10-01", "end": "2015-10-02",
                   "timestep_minutes": 60},
        "models": ["dhsvm"]}
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(data))
    return path


@both_engines
def test_build_writes_a_case_cut_to_the_basin(engine, tmp_path, capsys):
    path = configuration(tmp_path, engine=engine)
    assert main(["build", str(path)]) == 0
    assert "x 268520.3 y 3894493.6" in capsys.readouterr().out
    case = read_case(tmp_path / "out" / "standard_case")
    mask = case.fields["basin_mask"].values == 1
    # one cell of terrain on every side
    assert not (mask[0].any() or mask[-1].any() or mask[:, 0].any()
                or mask[:, -1].any())
    assert mask[1].any() and mask[:, 1].any()
    assert not np.isnan(case.fields["elevation"].values).any()
    outlet = case.network.outlets.iloc[0]
    x, y = case.grid.centres(outlet.row, outlet.col)
    assert (x, y) == pytest.approx((268520.3, 3894493.6), abs=0.1)
    cells = case.network.channel_cells
    assert mask[cells.row, cells.col].all()
    assert case.sources["dem"].licence == "public domain"
    assert case.sources["basin"].licence == "not stated"
    # a second run does not touch it
    assert main(["build", str(path)]) == 1
    assert "never overwritten" in capsys.readouterr().err


def test_a_broken_network_stops_unless_it_is_allowed(tmp_path, monkeypatch,
                                                     capsys):
    monkeypatch.setattr("casewright.terrain.outlet_problems",
                        lambda *a: ["the outlet is at a headwater"])
    assert main(["build", str(configuration(tmp_path))]) == 1
    said = capsys.readouterr()
    assert "breaks the outlet rule" in said.err
    assert "at a headwater" in said.err
    # the outlets are named once, here by the error and below by a line
    assert said.err.count("outlet of reach ") == 1
    assert "outlet of reach " not in said.out
    assert not (tmp_path / "out").exists()
    path = configuration(tmp_path, on_outlet_problem="report")
    assert main(["build", str(path)]) == 0
    said = capsys.readouterr().out
    assert "broken, allowed: the outlet is at a headwater" in said
    assert said.count("outlet of reach ") == 1


def test_build_explains_a_missing_or_unreadable_file(tmp_path, capsys):
    path = configuration(tmp_path)
    data = yaml.safe_load(path.read_text())
    (tmp_path / "dem.tif").write_text("not a raster")
    data["dem"]["path"] = str(tmp_path / "dem.tif")
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 1
    assert "dem.tif" in capsys.readouterr().err
