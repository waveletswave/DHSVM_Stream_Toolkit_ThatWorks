"""Soil depth: the slope, PNNL's formula, the other sources, the cut depth of
the channels, DHSVM's map."""

import json
import math
import re
import subprocess

import numpy as np
import pytest
import rasterio
import yaml
from rasterio.transform import from_origin
from test_config import GOOD, changed, problems
from test_routing import CAMP_BRANCH, configuration, needs_grass
from test_soil import SOIL, class_raster, classes
from test_standard_case import UTM, case as small_case, same

from casewright.channels import CUT_FRACTION
from casewright.cli import main
from casewright.config import load_config, parse_config, template_text
from casewright.dhsvm.soil import SoilFileError, write_soil_depth_map
from casewright.dhsvm.streams import write_streams
from casewright.grid import RegularGrid
from casewright.soil_depth import (DRAINAGE_AREA, ELEVATION, SLOPE, Formula,
                                   SoilDepthError, Term, add_cut_depths,
                                   add_soil_depth, horn_slope, terrain_depth)
from casewright.standard_case import (CaseError, Field, Soil, SoilDepth,
                                      Source, StandardCase, read_case,
                                      write_case)

PNNL = Formula(2.0, 6.0)
DEPTH = {"map": "formula", "least_m": 2.0, "greatest_m": 6.0}


def by_hand(z, dx, dy):
    """Horn's slope in degrees, cell by cell; a neighbour without elevation
    counts as high as the cell itself."""
    out = np.full(z.shape, np.nan)
    rows, cols = z.shape
    for r, c in np.ndindex(z.shape):
        if np.isnan(z[r, c]):
            continue

        def at(i, j):
            inside = 0 <= r + i < rows and 0 <= c + j < cols
            return z[r, c] if not inside or np.isnan(z[r + i, c + j]) \
                else z[r + i, c + j]
        east = at(-1, 1) + 2 * at(0, 1) + at(1, 1)
        west = at(-1, -1) + 2 * at(0, -1) + at(1, -1)
        south = at(1, -1) + 2 * at(1, 0) + at(1, 1)
        north = at(-1, -1) + 2 * at(-1, 0) + at(-1, 1)
        out[r, c] = math.degrees(math.atan(math.hypot(
            (east - west) / (8 * dx), (south - north) / (8 * dy))))
    return out


def by_formula(slope, elevation, area=0.0, least=2.0, greatest=6.0,
               weights=(0.7, 0.0, 0.3), maxima=(30.0, 1.0, 1500.0),
               powers=(0.25, 1.0, 0.75)):
    """PNNL's formula for one cell, written out."""
    s = min(slope, maxima[0]) / maxima[0]
    a = min(area, maxima[1]) / maxima[1]
    e = min(max(elevation, 0.0), maxima[2]) / maxima[2]
    return least + (greatest - least) * (
        weights[0] * (1 - s ** powers[0]) + weights[1] * a ** powers[1]
        + weights[2] * (1 - e ** powers[2]))


def terrain(dem, mask=None, cell=30.0, area=None, layers=(0.1, 0.3, 0.6)):
    """A case with this DEM and one soil class; no network."""
    dem = np.asarray(dem, dtype="float32")
    grid = RegularGrid(UTM, 500000.0, 4000000.0, cell, cell, *dem.shape)
    mask = np.ones(dem.shape) if mask is None else np.asarray(mask)
    fields = {
        "basin_mask": Field(mask.astype("uint8"), ("dem",)),
        "elevation": Field(dem, ("dem",)),
        "soil_class": Field(np.ones(dem.shape, dtype="uint8"), ("soil",),
                            "by hand")}
    if area is not None:
        fields["drainage_area"] = Field(np.asarray(area, dtype="float64"),
                                        ("dem",))
    made = StandardCase("t", grid, fields, {
        "dem": Source("a DEM", "1", "public domain"),
        "soil": Source("by hand", "", "")})
    made.soil = Soil(layers, classes(["sandy_loam"], len(layers)))
    return made


def options(tmp_path=".", layers=(0.1, 0.3, 0.6), **depth):
    """The checked `soil.depth` of a configuration."""
    soil = {**SOIL, "layers_m": list(layers), "depth": {**DEPTH, **depth}}
    soil["depth"] = {k: v for k, v in soil["depth"].items() if v is not None}
    return parse_config(changed("soil", soil), tmp_path).soil.depth


def plane(rows=6, cols=7, east=6.0, south=0.0, base=1000.0):
    """Elevations that rise by ``east`` m a cell eastward and ``south`` m a
    cell southward."""
    r, c = np.mgrid[:rows, :cols]
    return base + east * c + south * r


# ----------------------------- the slope -------------------------------
def test_slope_of_the_example_in_the_arcgis_help():
    """The worked example of "How Slope works", ArcGIS 10.2 help: cells of 5
    units, dz/dx 0.05, dz/dy -3.8, rise over run 3.80032, 75.25762 degrees.
    The help takes the arc tangent of the rounded 3.80032, which is 0.00003
    degrees less than that of the square root itself."""
    z = np.array([[50, 45, 50], [30, 30, 30], [8, 10, 10]], dtype="float64")
    slope, lacking = horn_slope(z, 5.0, 5.0)
    assert slope[1, 1] == pytest.approx(
        math.degrees(math.atan(math.hypot(0.05, 3.8))), abs=1e-10)
    assert math.degrees(math.atan(3.80032)) == pytest.approx(75.25762,
                                                             abs=5e-6)
    assert slope[1, 1] == pytest.approx(75.25762, abs=5e-5)
    assert not lacking[1, 1] and lacking.sum() == 8


def test_slope_of_a_plane():
    z = plane(east=6.0, south=-3.0)         # 30 m cells east, 20 m south
    slope, lacking = horn_slope(z, 30.0, 20.0)
    inner = np.zeros(z.shape, dtype=bool)
    inner[1:-1, 1:-1] = True
    assert (lacking == ~inner).all()
    assert slope[inner] == pytest.approx(
        math.degrees(math.atan(math.hypot(6 / 30, 3 / 20))), abs=1e-10)
    assert slope.dtype == "float64" and not np.isnan(slope).any()


def test_a_neighbour_without_elevation_counts_as_high_as_the_cell():
    """So the slope of a plane comes out too gentle at its edge: across the
    edge only half of the rise is seen, along it three quarters. At a corner
    three eighths are seen eastward, and one eighth southward, where only
    the neighbour to the south-east is higher than the cell."""
    slope, _ = horn_slope(plane(east=6.0), 30.0, 30.0)

    def degrees(gradient):
        return pytest.approx(math.degrees(math.atan(gradient)), abs=1e-10)
    assert slope[2, 3] == degrees(0.2)              # inside
    assert slope[2, 0] == slope[3, -1] == degrees(0.2 / 2)
    assert slope[0, 3] == slope[-1, 2] == degrees(0.2 * 3 / 4)
    assert slope[0, 0] == slope[-1, -1] == degrees(
        0.2 * math.hypot(3, 1) / 8)
    # a hole inside the DEM: the same rule, and no slope in the hole
    z = plane(east=6.0)
    z[2, 3] = np.nan
    slope, lacking = horn_slope(z, 30.0, 30.0)
    assert np.isnan(slope[2, 3]) and not lacking[2, 3]
    assert lacking[1:4, 2:5].sum() == 8
    assert slope[2, 2] == degrees(0.2 * 3 / 4)      # the hole lies east
    assert slope[1, 3] == degrees(0.2)              # the hole lies south
    # the hole lies south-east: seven eighths eastward, one eighth northward
    assert slope[1, 2] == degrees(0.2 * math.hypot(7, 1) / 8)


def test_slope_cell_by_cell():
    rng = np.random.default_rng(5)
    z = rng.uniform(200, 900, (23, 31))
    z[rng.uniform(size=z.shape) < 0.08] = np.nan
    z[10:13, 14:18] = np.nan
    slope, lacking = horn_slope(z.astype("float32"), 28.15774009521518, 31.0)
    expected = by_hand(z.astype("float32").astype("float64"),
                       28.15774009521518, 31.0)
    assert (np.isnan(slope) == np.isnan(z)).all()
    assert np.nanmax(np.abs(slope - expected)) < 1e-10
    assert lacking[0, 0] == (not np.isnan(z[0, 0]))
    assert not lacking[np.isnan(z)].any()


@pytest.mark.parametrize("dx, dy", [(0, 30), (30, -1), (np.nan, 30)])
def test_slope_needs_a_cell_size(dx, dy):
    with pytest.raises(ValueError, match="cell size"):
        horn_slope(plane(), dx, dy)


@needs_grass
def test_slope_is_that_of_grass_where_grass_has_one(tmp_path):
    """r.slope.aspect uses Horn's formula and gives no slope to a cell that
    lacks a neighbour (its manual)."""
    with rasterio.open(CAMP_BRANCH / "dem.tif") as src:
        dem, cell = src.read(1), src.res[0]
    script = tmp_path / "slope.sh"
    script.write_text(
        'r.in.gdal input="$1" output=dem --quiet\n'
        "g.region raster=dem\n"
        "r.slope.aspect elevation=dem slope=slope format=degrees --quiet\n"
        'r.out.gdal input=slope output="$2" format=GTiff type=Float32 '
        "--quiet\n")
    done = subprocess.run(
        ["grass", "-c", str(CAMP_BRANCH / "dem.tif"), str(tmp_path / "loc"),
         "--exec", "bash", str(script), str(CAMP_BRANCH / "dem.tif"),
         str(tmp_path / "slope.tif")], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-2000:]
    with rasterio.open(tmp_path / "slope.tif") as src:
        theirs = src.read(1, masked=True).filled(np.nan)
    ours, lacking = horn_slope(dem, cell, cell)
    assert (np.isnan(theirs) == lacking).all()
    assert lacking.sum() == 2 * sum(dem.shape) - 4      # the outer ring
    assert np.nanmax(np.abs(ours - theirs)) < 1e-4      # 4-byte floats


# ----------------------------- the formula -----------------------------
def test_the_defaults_are_pnnls():
    """soildepthscript.py:41-52 at e6f333d. The largest source area there is
    a count of cells, so it has no default here."""
    assert (SLOPE, ELEVATION) == (Term(0.7, 30.0, 0.25),
                                  Term(0.3, 1500.0, 0.75))
    assert DRAINAGE_AREA == Term(0.0, None, 1.0)
    assert PNNL == Formula(2.0, 6.0, SLOPE, DRAINAGE_AREA, ELEVATION)


@pytest.mark.parametrize("slope, elevation, expected", [
    (0.0, 0.0, 6.0),                # flat and low: the greatest depth
    (30.0, 1500.0, 2.0),            # steep and high: the least
    (47.0, 2800.0, 2.0),            # beyond both maxima: the same
    (30.0, 0.0, 2.0 + 4.0 * 0.3),
    (0.0, 1500.0, 2.0 + 4.0 * 0.7),
    (15.0, 750.0, 2.0 + 4.0 * (0.7 * (1 - 0.5 ** 0.25)
                               + 0.3 * (1 - 0.5 ** 0.75))),
    (15.0, -30.0, 2.0 + 4.0 * (0.7 * (1 - 0.5 ** 0.25) + 0.3)),
])
def test_depth_of_one_cell(slope, elevation, expected):
    depth, _ = terrain_depth(PNNL, np.array([slope]), np.array([elevation]))
    assert depth[0] == pytest.approx(expected, abs=1e-12)
    assert expected == pytest.approx(by_formula(slope, elevation))


def test_depth_with_the_drainage_area():
    formula = Formula(0.5, 3.0, Term(0.5, 40.0, 0.5), Term(0.3, 2.0, 1.5),
                      Term(0.2, 3000.0, 1.0))
    slope = np.array([[0.0, 10.0, 55.0]])
    elevation = np.array([[100.0, 1500.0, 3200.0]])
    area = np.array([[0.004, 1.0, 7.5]])        # km2
    depth, ended = terrain_depth(formula, slope, elevation, area)
    for i in range(3):
        assert depth[0, i] == pytest.approx(by_formula(
            slope[0, i], elevation[0, i], area[0, i], 0.5, 3.0,
            (0.5, 0.3, 0.2), (40.0, 2.0, 3000.0), (0.5, 1.5, 1.0)))
    # more area, deeper soil: at the largest the term is the whole weight
    assert depth[0, 2] == pytest.approx(0.5 + 2.5 * 0.3)
    assert {k: v.tolist() for k, v in ended.items()} == {
        "slope": [[False, False, True]],
        "drainage_area": [[False, False, True]],
        "elevation": [[False, False, True]]}
    with pytest.raises(SoilDepthError, match="needs the drainage area"):
        terrain_depth(formula, slope, elevation)


def test_a_term_without_weight_is_not_computed():
    """Its values may be missing, and are not reported."""
    depth, ended = terrain_depth(
        Formula(1.0, 2.0, Term(1.0, 30.0, 0.25), DRAINAGE_AREA,
                Term(0.0, 1500.0, 0.75)),
        np.array([7.5, 40.0]), np.array([np.inf, 3.0]), np.array([np.nan] * 2))
    assert depth.tolist() == pytest.approx([1 + 1 - 0.25 ** 0.25, 1.0])
    assert list(ended) == ["slope"]
    # no elevation, no depth
    depth, _ = terrain_depth(PNNL, np.array([np.nan, 5.0]),
                             np.array([np.nan, 5.0]))
    assert np.isnan(depth[0]) and 2 < depth[1] < 6


def test_depth_stays_between_the_least_and_the_greatest():
    rng = np.random.default_rng(2)
    slope, elevation, area = (rng.uniform(-5, top, 4000)
                              for top in (60, 3000, 4))
    slope = np.abs(slope)
    for formula in (PNNL, Formula(0.3, 0.3 + 1e-9), Formula(
            0.1, 7.3, Term(1 / 3, 9.0, 2.0), Term(1 / 3, 0.5, 0.1),
            Term(1 / 3, 700.0, 3.0))):
        depth, _ = terrain_depth(formula, slope, elevation, area)
        assert depth.min() >= formula.least
        assert depth.max() <= formula.greatest


# ----------------------------- the case --------------------------------
def test_depth_of_a_case_from_the_formula(tmp_path):
    z = plane(8, 9, east=6.0, south=9.0, base=900.0)
    z[6:, :] += 700.0                       # above 1500 m
    mask = np.ones(z.shape)
    mask[:, 0] = mask[0] = mask[-1] = mask[:, -1] = 0
    made = terrain(z, mask)
    notes = add_soil_depth(made, options(tmp_path))
    depth = made.fields["soil_depth"]
    assert depth.values.dtype == "float32" and depth.sources == ("dem",)
    assert "Horn" in depth.method and "soildepthscript.py" in depth.method
    slope = by_hand(z, 30.0, 30.0)
    expected = np.array([[by_formula(slope[r, c], z[r, c])
                          for c in range(9)] for r in range(8)])
    # every cell of the grid, outside the basin too
    assert depth.values == pytest.approx(expected, abs=1e-6)
    assert made.problems() == []
    inside = mask == 1
    # the step up to row 6 is steeper than 30 degrees on both of its sides
    steep = float((slope[inside] >= 30).mean())
    high = float((z[inside] >= 1500).mean())
    assert (steep, high) == pytest.approx((2 / 6, 1 / 6))
    described = made.soil.depth
    assert described.map == "formula"
    assert described.settings == {
        "least_m": 2.0, "greatest_m": 6.0,
        "slope": {"weight": 0.7, "max_degrees": 30.0, "power": 0.25},
        "drainage_area": {"weight": 0.0, "max_km2": None, "power": 1.0},
        "elevation": {"weight": 0.3, "max_m": 1500.0, "power": 0.75}}
    assert described.basin == {
        "share_at_the_maximum": {"slope": steep, "elevation": high},
        "cells_with_a_neighbour_without_elevation": 0,
        "cells_below_sea_level": 0}
    assert described.filled == (0, 0)
    assert notes[0] == (
        "soil depth: PNNL's formula with 2 to 6 m; in the basin "
        f"{depth.values[inside].min():.2f} to "
        f"{depth.values[inside].max():.2f} m, median "
        f"{np.median(depth.values[inside]):.2f} m")
    assert notes[1] == (
        f"soil depth: of the basin cells {steep:.1%} are at or above 30 "
        f"degrees and {high:.1%} at or above 1500 m, where the terms of the "
        "formula end")
    assert len(notes) == 2
    write_case(made, tmp_path / "c")
    back = read_case(tmp_path / "c")
    same(made, back)
    assert back.soil == made.soil
    manifest = json.loads((tmp_path / "c" / "manifest.json").read_text())
    assert manifest["soil"]["depth"] == {
        "map": "formula", "units": "m", "settings": described.settings,
        "in_the_basin": described.basin,
        "cells_filled_from_the_nearest": {"outside_the_basin": 0,
                                          "in_the_basin": 0}}


def test_the_formula_says_what_it_could_not_see(tmp_path):
    """Basin cells at the edge of the DEM or beside a hole, cells below sea
    level, and cells outside the basin that have no elevation."""
    z = plane(6, 7, east=6.0, base=-9.0)
    z[5, 6] = np.nan
    mask = np.ones(z.shape)
    mask[4:] = 0
    made = terrain(z, mask)
    notes = add_soil_depth(made, options(tmp_path))
    values = made.fields["soil_depth"].values
    assert np.isfinite(values).all()
    assert values[5, 6] == values[4, 6]     # from the nearest, the north
    assert made.soil.depth.filled == (1, 0)
    assert made.soil.depth.basin[
        "cells_with_a_neighbour_without_elevation"] == 4 + 7 + 4 - 2
    assert made.soil.depth.basin["cells_below_sea_level"] == 2 * 4
    assert (
        "note: 13 cells of the basin (46.4%) have a neighbour without "
        "elevation. Their slope is computed as if that neighbour were as "
        "high as the cell, which is too gentle where the terrain goes on. "
        "A DEM that reaches beyond the basin on every side has none") in notes
    assert ("note: 8 cells of the basin lie below sea level; their "
            "elevation counts as 0 m in the formula") in notes
    assert ("note: 1 cells outside the basin have no elevation and took the "
            "soil depth of the nearest cell that has one") in notes
    assert made.problems() == []


def test_a_few_cells_of_a_large_basin_are_not_none_of_it(tmp_path):
    """A share below 0.05% is not printed as 0.0%. PNNL's Chiwawa DEM has 12
    such cells among 55,046."""
    z = plane(100, 100, east=6.0)
    mask = np.zeros(z.shape)
    mask[1:-1, 1:-1] = 1
    mask[0, [30, 60]] = 1           # two basin cells at the edge of the DEM
    made = terrain(z, mask)
    notes = add_soil_depth(made, options(tmp_path))
    assert made.soil.depth.basin[
        "cells_with_a_neighbour_without_elevation"] == 2
    (note,) = [note for note in notes if "neighbour" in note]
    assert note.startswith("note: 2 cells of the basin (less than 0.1%) "
                           "have a neighbour without elevation.")


def test_soil_no_deeper_than_its_layers_stops(tmp_path):
    """DHSVM stops at the first such cell (CheckOut.c:139-146)."""
    z = plane(6, 7, east=30.0, base=1400.0)     # 45 degrees, to 1580 m
    inner = np.zeros(z.shape)
    inner[1:-1, 1:-1] = 1
    made = terrain(z, inner)
    with pytest.raises(SoilDepthError) as stopped:
        add_soil_depth(made, options(tmp_path, least_m=1.0, greatest_m=3.0))
    # steeper than 30 degrees everywhere, and two columns above 1500 m
    assert int(((inner == 1) & (z >= 1500)).sum()) == 8
    assert str(stopped.value) == (
        "soil depth: 8 cells of the basin (40.0%) have soil that is "
        "not deeper than the soil layers, which add up to 1 m; the "
        "shallowest has 1 m. A model has no room there for the soil below "
        "the layers, and DHSVM stops. Give deeper soil or thinner layers")
    assert "soil_depth" not in made.fields and made.soil.depth is None
    # one more centimetre is enough
    add_soil_depth(made, options(tmp_path, least_m=1.01, greatest_m=3.0))
    assert made.problems() == []
    # cells outside the basin may be as shallow as they like
    mask = np.zeros(z.shape)
    mask[1:-1, 1:3] = 1
    made = terrain(z, mask)
    add_soil_depth(made, options(tmp_path, least_m=1.0, greatest_m=3.0))
    assert made.fields["soil_depth"].values.min() == 1.0
    assert made.problems() == []


def test_the_formula_needs_what_it_reads(tmp_path):
    area = {"drainage_area": {"weight": 0.2, "max_km2": 0.01},
            "slope": {"weight": 0.5}}
    made = terrain(plane())
    with pytest.raises(SoilDepthError, match="the case has no drainage area"):
        add_soil_depth(made, options(tmp_path, **area))
    square = np.full(plane().shape, 900.0)      # one cell: 0.0009 km2
    square[2, 2:5] = [4500.0, 9000.0, 18000.0]
    made = terrain(plane(), area=square)
    add_soil_depth(made, options(tmp_path, **area))
    values = made.fields["soil_depth"].values
    slope = by_hand(plane(), 30.0, 30.0)
    for col in range(1, 6):
        assert values[2, col] == pytest.approx(by_formula(
            slope[2, col], plane()[2, col], square[2, col] / 1e6,
            weights=(0.5, 0.2, 0.3), maxima=(30.0, 0.01, 1500.0)), abs=1e-6)
    assert made.fields["soil_depth"].sources == ("dem",)
    assert made.soil.depth.basin["share_at_the_maximum"][
        "drainage_area"] == pytest.approx(1 / 42)
    # elevations that cannot be metres, in the basin or beside it
    z = plane()
    z[0, 0] = -9999.0
    mask = np.ones(z.shape)
    mask[0] = 0
    with pytest.raises(SoilDepthError, match="1 cells have elevations from "
                       "-9999 to -9999, which cannot be metres"):
        add_soil_depth(terrain(z, mask), options(tmp_path))
    made = terrain(plane())
    made.soil = None
    with pytest.raises(SoilDepthError, match="the case has no soil"):
        add_soil_depth(made, options(tmp_path))


def depth_raster(path, values, west, north, cell, nodata=None, crs=32617,
                 dtype="float32"):
    class_raster(path, values, west, north, cell, crs=crs, nodata=nodata,
                 dtype=dtype)


def test_depth_from_a_raster_on_another_grid(tmp_path):
    made = terrain(plane(6, 6))                 # 30 m cells, 180 m wide
    grid = made.grid
    # 60 m cells that start 90 m west and north of the grid; none in the
    # last column of the grid
    values = np.array([[1.5, 1.6, 1.7, 1.8, 9.9],
                       [2.5, 2.6, 2.7, 2.8, 9.9],
                       [3.5, 3.6, 3.7, 3.8, 9.9],
                       [4.5, 4.6, 4.7, 4.8, 9.9],
                       [5.5, 5.6, 5.7, 5.8, 9.9]])
    values[:, 4] = -1
    depth_raster(tmp_path / "depth.tif", values, grid.west - 90,
                 grid.north + 90, 60, nodata=-1)
    mask = np.ones(grid.shape)
    mask[:, 4:] = 0
    made = terrain(plane(6, 6), mask)
    notes = add_soil_depth(made, options(
        tmp_path, map="file", path="depth.tif", least_m=None,
        greatest_m=None, source="a survey", licence="CC0"))
    found = made.fields["soil_depth"]
    # the value at the centre of each cell; the last column from the nearest
    assert found.values == pytest.approx(np.array([
        [2.6, 2.7, 2.7, 2.8, 2.8, 2.8],
        [3.6, 3.7, 3.7, 3.8, 3.8, 3.8],
        [3.6, 3.7, 3.7, 3.8, 3.8, 3.8],
        [4.6, 4.7, 4.7, 4.8, 4.8, 4.8],
        [4.6, 4.7, 4.7, 4.8, 4.8, 4.8],
        [5.6, 5.7, 5.7, 5.8, 5.8, 5.8]]), abs=1e-6)
    assert found.sources == ("soil_depth",)
    assert made.sources["soil_depth"].title == "a survey"
    assert made.sources["soil_depth"].licence == "CC0"
    assert len(made.sources["soil_depth"].sha256) == 64
    assert made.soil.depth == SoilDepth("file", {}, {}, (6, 0))
    assert notes == [
        "soil depth: from depth.tif; in the basin 2.60 to 5.80 m, median "
        "4.20 m",
        "note: 6 cells outside the basin and 0 inside it have no depth in "
        "the file and took that of the nearest cell that has one"]
    assert made.problems() == []


def file_options(tmp_path, values, nodata=None, raster=None, **more):
    """A depth raster on the cells of the small case, and its options."""
    made = small_case()
    made.fields["soil_class"] = Field(
        np.ones(made.grid.shape, dtype="uint8"), ("dem",), "by hand")
    made.soil = Soil((0.1, 0.3, 0.6), classes(["sandy_loam"]))
    depth_raster(tmp_path / "depth.tif", np.array(values), made.grid.west,
                 made.grid.north, made.grid.dx, nodata=nodata,
                 **(raster or {}))
    return made, options(tmp_path, map="file", path="depth.tif",
                         least_m=None, greatest_m=None, **more)


def test_basin_cells_without_a_depth_stop_unless_asked(tmp_path):
    # the small case: rows 0 to 2 in the basin, row 3 outside
    values = [[2, 2, 2], [2, -1, 3], [3, 3, 3], [-1, -1, -1]]
    made, chosen = file_options(tmp_path, values, nodata=-1)
    with pytest.raises(SoilDepthError, match=re.escape(
            "1 cells of the basin, 11.1% of it, have no depth. Set "
            "soil.depth.missing_in_basin to nearest")):
        add_soil_depth(made, chosen)
    assert "soil_depth" not in made.fields and made.soil.depth is None
    made, chosen = file_options(tmp_path, values, nodata=-1,
                                missing_in_basin="nearest")
    notes = add_soil_depth(made, chosen)
    assert made.soil.depth.filled == (3, 1)
    assert made.fields["soil_depth"].values.tolist() == [
        [2, 2, 2], [2, 2, 3], [3, 3, 3], [3, 3, 3]]
    assert "3 cells outside the basin and 1 inside it" in notes[1]
    assert made.problems() == []


def test_depth_rasters_that_are_refused(tmp_path):
    good = [[2, 2, 2], [2, 2, 3], [3, 3, 3], [3, 3, 3]]
    for value, said in ((0, "1 cells of the grid hold depths from 0 to 0 m"),
                        (-9999, "depths from -9999 to -9999 m. A depth is "
                         "above 0 and at most 100 m. Is the value for "
                         "missing data declared in the file, and is its "
                         "unit the metre?"),
                        (250, "depths from 250 to 250 m")):
        values = [row[:] for row in good]
        values[3][0] = value                # outside the basin
        made, chosen = file_options(tmp_path, values)
        with pytest.raises(SoilDepthError, match=re.escape(said)):
            add_soil_depth(made, chosen)
    values = [row[:] for row in good]
    values[1][1] = 1.0                      # the layers add up to 1 m
    made, chosen = file_options(tmp_path, values)
    with pytest.raises(SoilDepthError, match=re.escape(
            "1 cells of the basin (11.1%) have soil that is not deeper "
            "than the soil layers, which add up to 1 m; the shallowest has "
            "1 m")):
        add_soil_depth(made, chosen)
    made, chosen = file_options(tmp_path, [good, good])
    with pytest.raises(SoilDepthError, match="holds 2 bands"):
        add_soil_depth(made, chosen)
    made, chosen = file_options(tmp_path, good, raster={"crs": None})
    with pytest.raises(SoilDepthError, match="names no coordinate system"):
        add_soil_depth(made, chosen)
    # a raster that lies somewhere else
    depth_raster(tmp_path / "depth.tif", np.array(good), 0, 9e6, 10)
    with pytest.raises(SoilDepthError, match="no cell of the grid has a "
                                             "depth"):
        add_soil_depth(made, chosen)


def test_one_depth_everywhere(tmp_path):
    made = terrain(plane())
    notes = add_soil_depth(made, options(
        tmp_path, map="uniform", depth_m=1.5, least_m=None, greatest_m=None))
    found = made.fields["soil_depth"]
    assert found.values.dtype == "float32" and (found.values == 1.5).all()
    assert found.sources == ("soil_depth",)
    assert made.soil.depth == SoilDepth("uniform", {"depth_m": 1.5}, {})
    assert notes == ["soil depth: 1.5 m in every cell"]
    assert made.problems() == []


# ----------------------------- the cut depth ---------------------------
def soiled(depth=None):
    """The small case with soil and a soil depth for every cell."""
    made = small_case()
    made.fields["soil_class"] = Field(
        np.ones(made.grid.shape, dtype="uint8"), ("dem",), "by hand")
    values = np.array([[1.5, 2.0, 2.5], [3.0, 3.5, 4.0], [4.5, 5.0, 5.5],
                       [6.0, 6.5, 7.0]]) if depth is None else depth
    made.fields["soil_depth"] = Field(np.asarray(values, dtype="float32"),
                                      ("dem",), "by hand")
    made.soil = Soil((0.1, 0.3, 0.6), classes(["sandy_loam"]),
                     depth=SoilDepth("uniform", {}, {}))
    return made


def channels(**given):
    data = changed("channels", given)
    data["soil"] = {**SOIL, "depth": DEPTH}
    return parse_config(data, ".").channels


def test_the_cut_depth_is_a_part_of_the_soil_depth():
    made = soiled()
    assert "cut_depth" not in made.network.channel_cells
    notes = add_cut_depths(made, channels())
    cells = made.network.channel_cells
    # channel cells (0, 0), (1, 0), (1, 2) and (2, 1)
    assert cells.cut_depth.tolist() == pytest.approx(
        [0.95 * v for v in (1.5, 3.0, 4.0, 5.0)])
    assert cells.cut_depth.dtype == "float64"
    assert CUT_FRACTION == 0.95
    assert notes == ["cut depth: 0.95 x soil depth in 4 channel cells, 1.42 "
                     "to 4.75 m"]
    assert made.parameters["channels.cut_depth"].value == "soil_depth"
    assert made.parameters["channels.cut_depth_fraction"].value == 0.95
    assert made.problems() == []
    made = soiled()
    add_cut_depths(made, channels(cut_depth_fraction=0.5))
    assert made.network.channel_cells.cut_depth.tolist() == [
        0.75, 1.5, 2.0, 2.5]


def test_the_cut_depth_from_the_bank_height():
    made = soiled()
    made.network.reaches["bank_height"] = [0.5, 3.9, 2.0]
    notes = add_cut_depths(made, channels(cut_depth="bank_height"))
    # reach 1 has two cells; the cell of reach 2 has 4 m of soil
    assert made.network.channel_cells.cut_depth.tolist() == pytest.approx(
        [0.5, 0.5, 0.95 * 4.0, 2.0])
    assert notes == ["cut depth: the bank height of the reach, at most 0.95 "
                     "x soil depth, in 4 channel cells, 0.50 to 3.80 m; the "
                     "limit holds in 1 of them"]
    assert made.parameters["channels.cut_depth"].value == "bank_height"


def test_cut_depths_need_a_soil_depth_and_a_network():
    made = soiled()
    del made.fields["soil_depth"]
    with pytest.raises(SoilDepthError, match="the case has no soil depth"):
        add_cut_depths(made, channels())
    made = soiled()
    made.network = None
    assert add_cut_depths(made, channels()) == []


def test_cut_depths_are_never_deeper_than_the_soil_dhsvm_reads(tmp_path):
    """write_streams compares the written number with the 4-byte depth."""
    rng = np.random.default_rng(8)
    made = soiled(rng.uniform(1.2, 6.0, (4, 3)))
    add_cut_depths(made, channels())
    reaches = made.network.reaches
    reaches["width"], reaches["bank_height"] = 2.0, 0.5
    reaches["manning_n"] = 0.045
    depth = made.fields["soil_depth"].values
    write_streams(made.network, depth, made.grid.dx * made.grid.dy, tmp_path)
    for line in (tmp_path / "stream.map.dat").read_text().splitlines()[1:]:
        col, row, _, _, cut = line.split()[:5]
        assert 0 < float(cut) <= depth[int(row), int(col)]


# ----------------------------- the case file ---------------------------
@pytest.mark.parametrize("change, said", [
    ("no description", "the variable soil_depth and its description in the "
                       "soil come together"),
    ("no map", "the variable soil_depth and its description in the soil "
               "come together"),
    ("no soil", "soil_depth: the soil depth comes with the soil table"),
    ("hole outside", "soil_depth: 1 cells of the grid have no depth above 0 "
                     "m"),
    ("zero", "soil_depth: 1 cells of the grid have no depth above 0 m"),
    ("too deep", "soil_depth: 1 cells are deeper than 100 m"),
    ("shallow", "soil_depth: 2 cells of the basin are not deeper than the "
                "soil layers, which add up to 1 m; the shallowest has 0.9 m"),
    ("float64", "soil_depth: type float64, expected float32"),
    ("wrong map", "soil: the soil depth is made from 'guess'"),
    ("counts", "soil: the cells filled for the soil depth must be two "
               "counts"),
])
def test_soil_depth_that_a_case_refuses(change, said, tmp_path):
    made = soiled()
    values = made.fields["soil_depth"].values
    if change == "no description":
        made.soil = Soil(made.soil.layers, made.soil.classes)
    elif change == "no map":
        del made.fields["soil_depth"]
    elif change == "no soil":
        made.soil = None
        del made.fields["soil_class"]
    elif change == "hole outside":
        values[3, 1] = np.nan
    elif change == "zero":
        values[3, 1] = 0.0
    elif change == "too deep":
        values[3, 1] = 100.5
    elif change == "shallow":
        values[0, 0], values[1, 1] = 0.9, 1.0
    elif change == "float64":
        made.fields["soil_depth"] = Field(values.astype("float64"), ("dem",))
    elif change == "wrong map":
        made.soil = Soil(made.soil.layers, made.soil.classes,
                         depth=SoilDepth("guess", {}, {}))
    else:
        made.soil = Soil(made.soil.layers, made.soil.classes,
                         depth=SoilDepth("uniform", {}, {}, (1,)))
    with pytest.raises(CaseError, match=re.escape(said)):
        write_case(made, tmp_path / "c")
    assert not (tmp_path / "c").exists()


def test_a_case_written_before_the_soil_depth_reads_as_before(tmp_path):
    made = soiled()
    del made.fields["soil_depth"]
    made.soil = Soil(made.soil.layers, made.soil.classes)
    write_case(made, tmp_path / "c")
    path = tmp_path / "c" / "manifest.json"
    manifest = json.loads(path.read_text())
    assert manifest["soil"]["depth"] is None
    del manifest["soil"]["depth"]
    path.write_text(json.dumps(manifest))
    assert read_case(tmp_path / "c").soil.depth is None


def test_other_programs_find_the_soil_depth(tmp_path):
    made = soiled()
    add_cut_depths(made, channels())
    write_case(made, tmp_path / "c")
    with rasterio.open(f"netcdf:{tmp_path / 'c' / 'terrain.nc'}:soil_depth") \
            as src:
        assert (src.read(1) == made.fields["soil_depth"].values).all()
        assert src.units[0] == "m"
    back = read_case(tmp_path / "c")
    same(made, back)
    assert back.network.channel_cells.cut_depth.tolist() == \
        made.network.channel_cells.cut_depth.tolist()
    manifest = json.loads((tmp_path / "c" / "manifest.json").read_text())
    assert manifest["network"]["units"]["channel_cells"]["cut_depth"] == "m"


# ----------------------------- DHSVM -----------------------------------
def test_the_soil_depth_map_for_dhsvm(tmp_path):
    made = soiled()
    write_soil_depth_map(made, tmp_path / "soildepth.bin")
    written = np.fromfile(tmp_path / "soildepth.bin", dtype="<f4")
    assert written.size == 12       # every cell, rows from north to south
    assert written.tolist() == made.fields["soil_depth"].values.ravel() \
        .tolist()


def test_soil_depth_that_dhsvm_cannot_take(tmp_path):
    """DHSVM compares 4-byte numbers: the depth with the sum of the root
    zones, added one after the other (CheckOut.c:81-84, 139). A depth that
    is no number passes that test, so it is refused here."""
    layers = (0.1, 0.2, 0.3)
    total = np.float32(0)
    for layer in layers:
        total = np.float32(total + np.float32(layer))
    assert float(total) > sum(layers)       # 0.6000000238 against 0.6
    made = soiled()
    made.soil = Soil(layers, classes(["sandy_loam"]), depth=made.soil.depth)
    values = made.fields["soil_depth"].values
    values[1, 1] = total
    assert made.problems() == []            # deeper than 0.6
    with pytest.raises(SoilFileError, match=re.escape(
            "1 cells of the basin have soil that DHSVM does not read as "
            "deeper than its root zones, which it adds up to 0.6 m")):
        write_soil_depth_map(made, tmp_path / "soildepth.bin")
    values[1, 1] = np.nextafter(total, np.float32(1))
    write_soil_depth_map(made, tmp_path / "soildepth.bin")
    values[3, 2] = np.nan                   # outside the basin
    with pytest.raises(SoilFileError, match="every cell of the grid needs a "
                                            "soil depth"):
        write_soil_depth_map(made, tmp_path / "no.bin")
    del made.fields["soil_depth"]
    with pytest.raises(SoilFileError, match="the case has no soil depth"):
        write_soil_depth_map(made, tmp_path / "no.bin")
    assert not (tmp_path / "no.bin").exists()


# ----------------------------- build -----------------------------------
def with_depth(tmp_path, layers=(0.2, 0.6, 1.1), channels=None, **depth):
    path = configuration(tmp_path)
    data = yaml.safe_load(path.read_text())
    data["soil"] = {**SOIL, "layers_m": list(layers),
                    "depth": {**DEPTH, **depth}}
    if channels:
        data["channels"] = channels
    path.write_text(yaml.safe_dump(data))
    return path


def test_build_with_soil_depth_and_cut_depths(tmp_path, capsys):
    path = with_depth(tmp_path)
    assert main(["validate", str(path)]) == 0
    assert "soil depth formula, 2 to 6 m" in capsys.readouterr().out
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    built = read_case(tmp_path / "out" / "standard_case")
    inside = built.fields["basin_mask"].values == 1
    z = built.fields["elevation"].values
    depth = built.fields["soil_depth"].values
    # the DEM reaches one cell beyond the basin: every basin cell has the
    # slope of Horn's formula
    slope = by_hand(z.astype("float64"), built.grid.dx, built.grid.dy)
    expected = np.array([by_formula(s, e) for s, e
                         in zip(slope[inside], z[inside])])
    assert depth[inside] == pytest.approx(expected, abs=1e-6)
    assert np.isfinite(depth).all() and depth.min() >= 2 and depth.max() <= 6
    assert depth[inside].min() > 0.2 + 0.6 + 1.1
    steep = float((slope[inside] >= 30).mean())
    high = float((z[inside] >= 1500).mean())
    # of this basin: 1289 and 245 of 4276 cells
    assert (steep, high) == pytest.approx((0.3014, 0.0573), abs=5e-5)
    assert ("soil depth: PNNL's formula with 2 to 6 m; in the basin "
            f"{depth[inside].min():.2f} to {depth[inside].max():.2f} m, "
            f"median {np.median(depth[inside]):.2f} m") in out
    assert (f"soil depth: of the basin cells {steep:.1%} are at or above 30 "
            f"degrees and {high:.1%} at or above 1500 m, where the terms of "
            "the formula end") in out
    assert "have a neighbour without elevation" not in out
    cells = built.network.channel_cells
    assert cells.cut_depth.to_numpy() == pytest.approx(
        0.95 * depth[cells.row, cells.col].astype("float64"), abs=1e-12)
    assert (f"cut depth: 0.95 x soil depth in {len(cells)} channel cells, "
            f"{cells.cut_depth.min():.2f} to {cells.cut_depth.max():.2f} m") \
        in out
    manifest = json.loads((tmp_path / "out" / "standard_case"
                           / "manifest.json").read_text())
    counted = manifest["soil"]["depth"]["in_the_basin"]
    assert counted["share_at_the_maximum"] == {
        "slope": pytest.approx(steep), "elevation": pytest.approx(high)}
    assert counted["cells_with_a_neighbour_without_elevation"] == 0
    assert manifest["soil"]["depth"]["settings"]["least_m"] == 2.0
    assert manifest["parameters"]["channels.cut_depth"]["value"] == \
        "soil_depth"
    # what DHSVM gets: the map, and stream files that pass its writer
    write_soil_depth_map(built, tmp_path / "soildepth.bin")
    assert np.fromfile(tmp_path / "soildepth.bin", "<f4").size == depth.size
    assert write_streams(built.network, depth, built.grid.dx * built.grid.dy,
                         tmp_path / "streams") == []


def test_build_stops_at_soil_that_is_too_shallow(tmp_path, capsys):
    path = with_depth(tmp_path, least_m=1.9, greatest_m=6.0)
    assert main(["build", str(path)]) == 1
    err = capsys.readouterr().err
    found = re.search(r"casewright: soil depth: (\d+) cells of the basin "
                      r"\((\d+\.\d)%\) have soil that is not deeper than the "
                      r"soil layers, which add up to 1.9 m; the shallowest "
                      r"has 1.9 m", err)
    assert found and int(found[1]) > 0, err
    assert not (tmp_path / "out").exists()


def test_build_with_the_bank_height_as_cut_depth(tmp_path, capsys):
    path = with_depth(tmp_path, channels={
        "hydraulic_geometry": "appalachian_highlands",
        "cut_depth": "bank_height", "cut_depth_fraction": 0.5})
    assert main(["build", str(path)]) == 0
    assert "cut depth: the bank height of the reach, at most 0.5 x soil " \
        "depth" in capsys.readouterr().out
    built = read_case(tmp_path / "out" / "standard_case")
    cells, reaches = built.network.channel_cells, built.network.reaches
    bank = cells.reach_id.map(reaches.set_index("reach_id").bank_height)
    depth = built.fields["soil_depth"].values[cells.row, cells.col]
    assert cells.cut_depth.to_numpy() == pytest.approx(
        np.minimum(bank, 0.5 * depth.astype("float64")), abs=1e-12)
    assert built.parameters["channels.cut_depth_fraction"].value == 0.5


def test_build_without_soil_depth_writes_no_cut_depth(tmp_path, capsys):
    """As before this task: a configuration without soil.depth."""
    path = configuration(tmp_path)
    data = yaml.safe_load(path.read_text())
    data["soil"] = SOIL
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    assert "soil depth" not in out and "cut depth" not in out
    built = read_case(tmp_path / "out" / "standard_case")
    assert "soil_depth" not in built.fields and built.soil.depth is None
    assert "cut_depth" not in built.network.channel_cells
    assert "channels.cut_depth" not in built.parameters


# ---------------------------- configuration ----------------------------
def test_the_soil_depth_section(tmp_path):
    assert parse_config(changed("soil", SOIL), ".").soil.depth is None
    chosen = options(tmp_path)
    assert (chosen.map, chosen.formula) == ("formula", PNNL)
    assert (chosen.path, chosen.depth) == (None, None)
    chosen = options(tmp_path, least_m=0.76, greatest_m=1.52,
                     slope={"weight": 0.5, "max_degrees": 45, "power": 1},
                     drainage_area={"weight": 0.25, "max_km2": 2},
                     elevation={"weight": 0.25})
    assert chosen.formula == Formula(
        0.76, 1.52, Term(0.5, 45.0, 1.0), Term(0.25, 2.0, 1.0),
        Term(0.25, 1500.0, 0.75))
    chosen = options("/case", map="file", path="depth.tif", version="3",
                     missing_in_basin="nearest", least_m=None,
                     greatest_m=None)
    assert (chosen.map, str(chosen.path)) == ("file", "/case/depth.tif")
    assert chosen.described == ("", "3", "")
    assert chosen.missing_in_basin == "nearest" and chosen.formula is None
    chosen = options(tmp_path, map="uniform", depth_m=2, least_m=None,
                     greatest_m=None)
    assert (chosen.map, chosen.depth) == ("uniform", 2.0)
    # the cut depth of the channels
    made = parse_config(GOOD, ".").channels
    assert (made.cut_depth, made.cut_fraction) == ("soil_depth", 0.95)


FILE = {"map": "file", "path": "d.tif", "least_m": None, "greatest_m": None}
UNIFORM = {"map": "uniform", "depth_m": 2.0, "least_m": None,
           "greatest_m": None}


@pytest.mark.parametrize("change, said", [
    ({"map": None}, "soil.depth.map: is missing"),
    ({"map": "ssurgo"}, "soil.depth.map: must be one of formula, file, "
                        "uniform, got 'ssurgo'"),
    ({"least": 2}, "soil.depth.least: unknown key"),
    ({"least_m": None}, "soil.depth.least_m: is missing"),
    ({"greatest_m": None}, "soil.depth.greatest_m: is missing"),
    ({"least_m": 0}, "soil.depth.least_m: must be a positive number"),
    ({"least_m": "2"}, "soil.depth.least_m: must be a positive number"),
    ({"greatest_m": 2.0}, "soil.depth.greatest_m: must be above least_m, "
                          "2 m; for one depth everywhere use map: uniform"),
    ({"greatest_m": 600}, "soil.depth.greatest_m: 600 m is deeper than 100 "
                          "m; is it in metres?"),
    ({"slope": 0.7}, "soil.depth.slope: must be a mapping with any of "
                     "weight, max_degrees, power"),
    ({"slope": {"wt": 0.7}}, "soil.depth.slope.wt: unknown key; expected "
                             "one of weight, max_degrees, power"),
    ({"slope": {"weight": 1.2}}, "soil.depth.slope.weight: must be a number "
                                 "from 0 to 1, got 1.2"),
    ({"slope": {"power": 0}}, "soil.depth.slope.power: must be a positive "
                              "number"),
    ({"elevation": {"max_m": -5}}, "soil.depth.elevation.max_m: must be a "
                                   "positive number"),
    ({"elevation": {"max_km2": 5}}, "soil.depth.elevation.max_km2: unknown "
                                    "key"),
    ({"slope": {"weight": 0.6}}, "soil.depth: the weights of slope, "
     "drainage_area and elevation must add up to 1; 0.6, 0 and 0.3 add up "
     "to 0.9"),
    ({"slope": {"weight": 0.5}, "drainage_area": {"weight": 0.2}},
     "soil.depth.drainage_area.max_km2: is missing. The term has a weight, "
     "and its largest area has no default"),
    ({"path": "d.tif"}, "soil.depth.path: is not used with map: formula"),
    ({"depth_m": 2}, "soil.depth.depth_m: is not used with map: formula"),
    ({"missing_in_basin": "nearest"},
     "soil.depth.missing_in_basin: is not used with map: formula"),
    ({**FILE, "path": None}, "soil.depth.path: is missing"),
    ({**FILE, "least_m": 2.0}, "soil.depth.least_m: is not used with map: "
                               "file"),
    ({**FILE, "elevation": {"weight": 0.3}},
     "soil.depth.elevation: is not used with map: file"),
    ({**FILE, "missing_in_basin": "fill"},
     "soil.depth.missing_in_basin: must be one of stop, nearest"),
    ({**UNIFORM, "depth_m": None}, "soil.depth.depth_m: is missing"),
    ({**UNIFORM, "depth_m": 1.0}, "soil.depth.depth_m: 1 m is not deeper "
     "than the soil layers, which add up to 1 m"),
    ({**UNIFORM, "depth_m": 150}, "soil.depth.depth_m: 150 m is deeper "
                                  "than 100 m; is it in metres?"),
    ({**UNIFORM, "licence": "CC0"}, "soil.depth.licence: is not used with "
                                    "map: uniform"),
])
def test_one_mistake_in_the_soil_depth_section(change, said, tmp_path):
    depth = {k: v for k, v in {**DEPTH, **change}.items() if v is not None}
    found = problems(changed("soil", {**SOIL, "depth": depth}), tmp_path)
    assert len(found) == 1, found
    assert said in found[0]


def test_soil_depth_must_be_a_mapping(tmp_path):
    assert problems(changed("soil", {**SOIL, "depth": 2.0}), tmp_path) == [
        "soil.depth: must be a mapping; a depth for every cell is "
        "{map: uniform, depth_m: 2.0}"]
    # with every line below it commented out, there is none
    assert parse_config(changed("soil", {**SOIL, "depth": None}),
                        tmp_path).soil.depth is None


@pytest.mark.parametrize("given, said", [
    ({"cut_depth": "bank"}, "channels.cut_depth: must be one of soil_depth, "
                            "bank_height, got 'bank'"),
    ({"cut_depth_fraction": 0}, "channels.cut_depth_fraction: must be a "
                                "number above 0 and at most 1, got 0"),
    ({"cut_depth_fraction": 1.2}, "channels.cut_depth_fraction: must be a "
                                  "number above 0 and at most 1, got 1.2"),
    ({"cut_depth_fraction": True}, "channels.cut_depth_fraction: must be a "
                                   "number above 0 and at most 1"),
])
def test_one_mistake_in_the_cut_depth(given, said, tmp_path):
    data = changed("channels", given)
    data["soil"] = {**SOIL, "depth": DEPTH}
    found = problems(data, tmp_path)
    assert len(found) == 1, found
    assert said in found[0]


@pytest.mark.parametrize("given", [{"cut_depth": "bank_height"},
                                   {"cut_depth_fraction": 0.5}])
def test_a_cut_depth_needs_a_soil_depth(given, tmp_path):
    """Without one the key would be read by nothing."""
    key = next(iter(given))
    for data in (changed("channels", given),
                 {**changed("channels", given), "soil": SOIL}):
        assert problems(data, tmp_path) == [
            f"channels.{key}: needs soil.depth: a cut depth is a part of "
            "the soil depth of its cell"]


def test_validate_names_a_missing_depth_raster(tmp_path, capsys):
    path = with_depth(tmp_path, map="file", path="no/depth.tif",
                      least_m=None, greatest_m=None)
    data = yaml.safe_load(path.read_text())
    data["soil"]["depth"] = {"map": "file", "path": "no/depth.tif"}
    path.write_text(yaml.safe_dump(data))
    assert main(["validate", str(path)]) == 1
    assert "soil.depth.path: no such file" in capsys.readouterr().err


def test_the_template_has_a_soil_depth(tmp_path):
    path = tmp_path / "casewright.yaml"
    path.write_text(template_text(), encoding="utf-8")
    config = load_config(path)
    assert config.soil.depth.map == "formula"
    assert config.soil.depth.formula == PNNL
    assert (config.channels.cut_depth, config.channels.cut_fraction) == (
        "soil_depth", 0.95)
    # the commented lines of the formula and the cut depth are valid, and
    # are the defaults
    text = re.sub(r"(?m)^    # ((?:slope|drainage_area|elevation): \{)",
                  r"    \1", template_text())
    text = re.sub(r"(?m)^  # (cut_depth(?:_fraction)?: )", r"  \1", text)
    assert "\n    slope: {weight: 0.7, max_degrees: 30, power: 0.25}" in text
    assert "\n  cut_depth: soil_depth" in text
    path.write_text(text, encoding="utf-8")
    again = load_config(path)
    assert again.soil.depth == config.soil.depth
    assert again.channels == config.channels
    # so are those of the other two sources
    for kind, lines in (("file", r"path: |missing_in_basin: "),
                        ("uniform", r"depth_m: ")):
        text = re.sub(r"(?m)^    (map: formula|least_m: |greatest_m: )",
                      r"    # \1", template_text())
        text = re.sub(rf"(?m)^    # (map: {kind}|{lines})", r"    \1", text)
        path.write_text(text, encoding="utf-8")
        assert load_config(path).soil.depth.map == kind
