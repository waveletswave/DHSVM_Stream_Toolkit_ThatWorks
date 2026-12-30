"""DHSVM's own flow directions, and the water that reaches no channel."""

import math
import re

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import rasterio
import yaml
from rasterio.crs import CRS
from rasterio.transform import from_origin
from shapely.geometry import box

from casewright.cli import main
from casewright.dhsvm.directions import (LISTED, NEIGHBOURS,
                                         StrandedWaterError,
                                         check_stranded_water, describe,
                                         dhsvm_targets, enough, numbers,
                                         stranded)
from casewright.grid import RegularGrid
from casewright.standard_case import (Field, Network, StandardCase,
                                      read_case)

UTM = CRS.from_epsg(32617)
CELL = 10.0
# DHSVM's eight neighbours as steps in x and in y; y counts the rows
# (globals.c:16-17 and SlopeAspect.c:49-55 at e6f333d)
X_STEPS = (-1, 0, 1, 1, 1, 0, -1, -1)
Y_STEPS = (1, 1, 1, 0, -1, -1, -1, 0)


def as_in_the_source(dem, mask, cell):
    """The cell that takes each cell's water, worked out one cell at a time
    as DHSVM does it (SlopeAspect.c:178-227 and 282-308 at e6f333d), with
    its 4-byte numbers."""
    dem = dem.astype("float32")
    rows, cols = dem.shape
    dx = dy = np.float32(cell)
    target = np.arange(rows * cols)
    for y in range(rows):
        for x in range(cols):
            if not mask[y, x]:
                continue
            near = [(n, y + Y_STEPS[n], x + X_STEPS[n]) for n in range(8)]
            near = [(n, yn, xn) for n, yn, xn in near
                    if 0 <= yn < rows and 0 <= xn < cols and mask[yn, xn]]
            steepest, maxdrop = -1, np.float32(-9999)
            for n, yn, xn in near:
                if dem[yn, xn] == 0:    # OUTSIDEBASIN, the mask's value
                    continue
                fall = dem[y, x] - dem[yn, xn]
                if n in (0, 2, 4, 6):
                    drop = np.float32(float(fall)
                                      / math.sqrt(float(dx * dx + dy * dy)))
                else:
                    drop = fall / dx
                if -0.001 < float(drop) < 0:
                    drop = np.float32(0)
                if drop >= 0 and drop > maxdrop:
                    steepest, maxdrop = n, drop
            if steepest < 0:            # a sink: its lowest neighbour
                lowest = np.inf
                for n, yn, xn in near:
                    if dem[yn, xn] < lowest:
                        lowest, steepest = dem[yn, xn], n
            if steepest >= 0:
                target[y * cols + x] = ((y + Y_STEPS[steepest]) * cols
                                        + x + X_STEPS[steepest])
    return target


def lost_as_in_the_source(dem, mask, channels, cell):
    """The cells from which the directions lead to no channel cell, found by
    walking from every cell."""
    target = as_in_the_source(dem, mask, cell)
    takes = (channels & mask).ravel()
    lost = np.zeros(mask.size, bool)
    for start in np.flatnonzero(mask.ravel() & ~takes):
        here, seen = int(start), set()
        while not takes[here] and here not in seen:
            seen.add(here)
            here = int(target[here])
        lost[start] = not takes[here]
    return lost.reshape(mask.shape)


def places_as_in_the_source(dem, mask, channels, cell):
    """Each loop in which water stays, as its cells, with the number of
    cells whose water ends there; found by walking from every cell."""
    target = as_in_the_source(dem, mask, cell)
    behind = {}
    for start in np.flatnonzero(lost_as_in_the_source(dem, mask, channels,
                                                      cell)):
        path = [int(start)]
        while path[-1] not in path[:-1]:
            path.append(int(target[path[-1]]))
        loop = frozenset(path[path.index(path[-1]):])
        behind[loop] = behind.get(loop, 0) + 1
    return behind


def target_of(dem, mask=None, cell=CELL):
    """Where the water of each cell goes, as (row, column) of the target."""
    dem = np.asarray(dem, dtype=float)
    mask = np.ones(dem.shape, bool) if mask is None else mask
    return np.dstack(np.unravel_index(dhsvm_targets(dem, mask, cell),
                                      dem.shape)).reshape(*dem.shape, 2)


def bench():
    """A slope that falls to the north, with a level bench of three rows cut
    into it and a channel along its foot."""
    dem = np.repeat(100 + 10.0 * np.arange(6)[:, None], 5, axis=1)
    dem[2:5, 1:4] = 120
    channels = np.zeros(dem.shape, bool)
    channels[0] = True
    return dem, np.ones(dem.shape, bool), channels


# ------------------------- one cell's water ------------------------------
def test_the_neighbours_are_in_the_order_of_the_source():
    assert NEIGHBOURS == tuple(zip(Y_STEPS, X_STEPS))


def test_water_goes_to_the_steepest_neighbour_per_distance():
    dem = np.full((3, 3), 50.0)
    dem[1, 1] = 40
    dem[1, 2], dem[2, 2] = 39.0, 38.8     # 0.1 to the east, 0.085 diagonal
    assert tuple(target_of(dem)[1, 1]) == (1, 2)
    dem[2, 2] = 38.5                        # 0.106 on the diagonal
    assert tuple(target_of(dem)[1, 1]) == (2, 2)


def test_the_first_of_equal_neighbours_wins():
    dem = np.full((3, 3), 50.0)
    dem[1, 1] = 40
    dem[1, 2] = dem[2, 1] = dem[0, 1] = dem[1, 0] = 39    # the four sides
    assert tuple(target_of(dem)[1, 1]) == (2, 1)           # south is first
    dem[2, 0] = dem[2, 2] = dem[0, 0] = dem[0, 2] = 38     # the corners
    assert tuple(target_of(dem)[1, 1]) == (2, 0)           # south-west


def test_a_level_neighbour_counts_as_downhill():
    dem = np.full((3, 3), 50.0)
    dem[1, 1] = dem[1, 2] = 40
    assert tuple(target_of(dem)[1, 1]) == (1, 2)
    assert tuple(target_of(dem)[1, 2]) == (1, 1)     # and back: a loop


def test_a_rise_below_one_in_a_thousand_counts_as_level():
    dem = np.full((3, 3), 50.0)
    dem[1, 1] = 40
    dem[1, 2] = 40.009          # a rise of 0.0009: level, and so taken
    dem[0, 1] = 40.02           # 0.002: a rise, but the lowest neighbour
    assert tuple(target_of(dem)[1, 1]) == (1, 2)
    dem[1, 2] = 40.011          # 0.0011: a rise as well, so the cell is a
    assert tuple(target_of(dem)[1, 1]) == (1, 2)    # pit: lowest neighbour
    dem[0, 1] = 40.005          # 0.0005: level again, and before the pit rule
    assert tuple(target_of(dem)[1, 1]) == (0, 1)


def test_a_pit_gives_to_its_lowest_neighbour():
    dem = np.full((3, 3), 50.0)
    dem[1, 1] = 40
    dem[0, 2] = 45
    assert tuple(target_of(dem)[1, 1]) == (0, 2)


def test_neighbours_outside_the_mask_do_not_count():
    dem = np.full((3, 3), 50.0)
    dem[1, 1] = 40
    dem[1, 2], dem[1, 0] = 30, 39
    mask = np.ones(dem.shape, bool)
    assert tuple(target_of(dem, mask)[1, 1]) == (1, 2)
    mask[1, 2] = False
    found = target_of(dem, mask)
    assert tuple(found[1, 1]) == (1, 0)
    assert tuple(found[1, 2]) == (1, 2)     # a cell outside keeps its place


def test_a_neighbour_at_zero_metres_is_passed_over():
    """DHSVM marks a neighbour outside the basin by giving it the elevation
    0, so it passes over one inside at exactly 0 m too. Only the rule for a
    pit looks at the mask instead."""
    dem = np.full((3, 3), 2.0)
    dem[1, 1], dem[1, 2], dem[0, 1] = 1, 0, 0.5
    assert tuple(target_of(dem)[1, 1]) == (0, 1)
    dem[0, 1] = 2                   # nothing else is level or lower
    assert tuple(target_of(dem)[1, 1]) == (1, 2)
    dem[1, 2] = -0.5                # below the sea it counts
    dem[0, 1] = 0.5
    assert tuple(target_of(dem)[1, 1]) == (1, 2)


def test_water_goes_round_beside_a_cell_at_zero_metres():
    """Two level cells pass their water to each other, although both have a
    channel at 0 m beside them."""
    dem = np.array([[0.0, 0.0], [0.5, 0.5]])
    channels = dem == 0
    mask = np.ones(dem.shape, bool)
    place, loop = stranded(dhsvm_targets(dem, mask, CELL), channels, mask)
    assert (loop == (dem > 0)).all() and (place == loop).all()


def test_elevations_are_compared_as_4_byte_numbers():
    dem = np.full((3, 3), 2000.0)
    dem[1, 1] = 1000.00002
    dem[2, 1] = 1000.00002      # level, and first in DHSVM's order
    dem[0, 1] = 1000.0          # lower, but not as a 4-byte number
    assert np.float32(dem[1, 1]) == np.float32(dem[0, 1])
    assert tuple(target_of(dem)[1, 1]) == (2, 1)


def test_a_cell_without_elevation_in_the_mask_is_refused():
    dem = np.full((3, 3), 50.0)
    dem[1, 1] = np.nan
    with pytest.raises(ValueError, match="1 cells of the mask"):
        dhsvm_targets(dem, np.ones(dem.shape, bool), CELL)
    mask = np.ones(dem.shape, bool)
    mask[1, 1] = False
    dhsvm_targets(dem, mask, CELL)          # outside the mask it may be


@pytest.mark.parametrize("seed", range(12))
def test_the_directions_are_those_of_the_source(seed):
    """Many ties, flats, pits and small rises, on a mask with holes, in half
    of them around the elevation 0."""
    random = np.random.default_rng(seed)
    shape = (14, 17)
    steps = (1.0, 0.01, 0.005)[seed % 3]    # 0.005 in 10 m is below 0.001
    base = 100 if seed < 6 else -2 * steps  # the second has cells at 0 m
    dem = base + steps * random.integers(0, 6, shape)
    dem += 0.3 * steps * np.add.outer(np.arange(shape[0]),
                                      np.arange(shape[1])) * (seed % 2)
    mask = random.random(shape) < 0.85
    assert (dhsvm_targets(dem, mask, CELL)
            == as_in_the_source(dem, mask, CELL)).all()


# ------------------------- where the water ends --------------------------
def test_water_on_a_bench_goes_round_and_reaches_no_channel():
    dem, mask, channels = bench()
    found = target_of(dem)
    # the lowest row of the bench passes the water east, the corner north,
    # and the cell above it back to the south-west
    assert [tuple(found[cell]) for cell in ((4, 2), (4, 3), (3, 3))] == [
        (4, 3), (3, 3), (4, 2)]
    place, loop = stranded(dhsvm_targets(dem, mask, CELL), channels, mask)
    assert sorted(zip(*np.nonzero(loop))) == [(3, 3), (4, 2), (4, 3)]
    # the bench below its first row, what lies above it, and the two cells
    # beside it that give their water to it
    lost = np.zeros(dem.shape, bool)
    lost[3:5, 1:4] = lost[5] = lost[3:5, 0] = lost[4, 4] = True
    assert ((place > 0) == lost).all() and lost.sum() == 14
    assert place.max() == 1
    assert ((place > 0) == lost_as_in_the_source(dem, mask, channels,
                                                 CELL)).all()


def test_a_channel_in_the_loop_takes_the_water():
    dem, mask, channels = bench()
    channels[4, 3] = True
    place, loop = stranded(dhsvm_targets(dem, mask, CELL), channels, mask)
    assert not place.any() and not loop.any()


def test_a_channel_beside_the_loop_takes_only_what_passes_it():
    dem, mask, channels = bench()
    channels[3, 1] = True       # it also gets the water of (3, 0)
    place, loop = stranded(dhsvm_targets(dem, mask, CELL), channels, mask)
    assert (place > 0).sum() == 12 and loop.sum() == 3
    assert not place[3, 1] and not place[3, 0]


def chains(behind):
    """Rows of cells that pass their water east, to two cells at the end
    that pass it to and fro; ``behind`` is the number of cells of each row
    that take part."""
    cols = max(behind)
    index = np.arange(len(behind) * cols).reshape(len(behind), cols)
    mask = np.zeros(index.shape, bool)
    targets = index.ravel().copy()
    for row, count in enumerate(behind):
        mask[row, cols - count:] = True
        targets[index[row, :-1]] = index[row, 1:]
        targets[index[row, -1]] = index[row, -2]
    return targets, mask


def test_places_are_numbered_from_the_one_with_the_most_cells():
    targets, mask = chains([3, 5, 2, 5])
    place, loop = stranded(targets, np.zeros(mask.shape, bool), mask)
    assert [int(place[row, -1]) for row in range(4)] == [3, 1, 4, 2]
    assert [(place == k).sum() for k in (1, 2, 3, 4)] == [5, 5, 3, 2]
    assert (loop == (np.arange(5) >= 3)).all()
    assert not place[~mask].any()


def test_the_message_names_the_places_with_the_most_cells():
    targets, mask = chains([4, 4, 4, 4, 4, 2, 4, 4, 4, 4, 4, 3])
    place, loop = stranded(targets, np.zeros(mask.shape, bool), mask)
    grid = RegularGrid(UTM, 5e5, 4e6, CELL, CELL, *mask.shape)
    lines = describe(numbers(place, loop, mask, grid))
    assert lines[0].startswith("from 45 of the 45 basin cells (100.00%) ")
    assert lines[0].endswith("in 12 places, of which the 10 with the most "
                             "cells follow")
    assert len(lines) == 1 + LISTED
    # one cell of the place, by its centre; rows count from the north
    assert lines[1] == ("x 500025.0 y 3999995.0: 4 cells; the water goes "
                        "round in 2 of them")
    assert all(": 4 cells; " in line for line in lines[1:])


def test_a_few_places_are_all_named():
    targets, mask = chains([3, 5])
    place, loop = stranded(targets, np.zeros(mask.shape, bool), mask)
    grid = RegularGrid(UTM, 5e5, 4e6, CELL, CELL, *mask.shape)
    lines = describe(numbers(place, loop, mask, grid))
    assert lines[0].endswith("stay on the ground, in 2 places")
    assert [line.split(": ")[1] for line in lines[1:]] == [
        "5 cells; the water goes round in 2 of them",
        "3 cells; the water goes round in 2 of them"]


def test_a_share_too_small_for_two_decimals_is_not_called_zero():
    grid = RegularGrid(UTM, 5e5, 4e6, CELL, CELL, 300, 300)
    place = np.zeros(grid.shape, int)
    loop = np.zeros(grid.shape, bool)
    place[7, 7] = 1
    loop[7, 7] = True
    lines = describe(numbers(place, loop, np.ones(grid.shape, bool), grid))
    assert lines[0].startswith("from 1 of the 90000 basin cells (less than "
                               "0.01%) ")
    assert lines[0].endswith("in 1 place")
    assert lines[1].endswith(": 1 cell; the water goes round in 1 of them")


# ------------------------------ the build --------------------------------
def valley(with_bench):
    """A valley that falls to the north; the bench is cut level into its
    eastern side."""
    rows, cols = np.mgrid[0:20, 0:15].astype(float)
    dem = 100 + rows + 3 * np.abs(cols - 7)
    if with_bench:
        dem[8:12, 10:13] = dem[8, 10]
    return dem.astype("float32")


def configuration(tmp_path, dem, name="out", models=("dhsvm",), **routing):
    tmp_path.mkdir(exist_ok=True)
    transform = from_origin(268000, 3894000, CELL, CELL)
    with rasterio.open(tmp_path / "dem.tif", "w", driver="GTiff",
                       dtype="float32", count=1, crs=UTM,
                       transform=transform, height=dem.shape[0],
                       width=dem.shape[1]) as dst:
        dst.write(dem, 1)
    west, north = 268000, 3894000
    outline = box(west, north - CELL * dem.shape[0],
                  west + CELL * dem.shape[1], north)
    gpd.GeoDataFrame(geometry=[outline], crs=UTM).to_file(
        tmp_path / "basin.geojson", driver="GeoJSON")
    data = {
        "schema_version": 1,
        "case": {"name": "valley", "output_dir": str(tmp_path / name)},
        "basin": {"polygon": str(tmp_path / "basin.geojson")},
        "grid": {"crs": "EPSG:32617", "resolution": CELL},
        "dem": {"path": str(tmp_path / "dem.tif")},
        "routing": {"channel_area_m2": 4000, **routing},
        "period": {"start": "2015-10-01", "end": "2015-10-02",
                   "timestep_minutes": 60},
        "models": list(models)}
    path = tmp_path / f"{name}.yaml"
    path.write_text(yaml.safe_dump(data))
    return path


def found_in(case):
    return case.checks["dhsvm.stranded_water"].found


def channels_of(case):
    channels = np.zeros(case.grid.shape, bool)
    cells = case.network.channel_cells
    channels[cells.row, cells.col] = True
    return channels


def assert_as_in_the_source(case):
    """The numbers that the case keeps are those that the rule of the source
    gives on its elevations and its channel cells."""
    found = found_in(case)
    mask = case.fields["basin_mask"].values == 1
    behind = places_as_in_the_source(
        case.fields["elevation"].values, mask, channels_of(case), CELL)
    lost = sum(behind.values())
    assert (found["basin_cells"], found["stranded_cells"]) == (mask.sum(),
                                                               lost)
    assert found["stranded_share"] == lost / mask.sum()
    left = dict(behind)
    for place in found["places"]:
        row = round((case.grid.north - place["y"]) / CELL - 0.5)
        col = round((place["x"] - case.grid.west) / CELL - 0.5)
        x, y = case.grid.centres(row, col)
        assert (place["x"], place["y"]) == pytest.approx((x, y), abs=0.051)
        loop, = [cells for cells in left if row * mask.shape[1] + col
                 in cells]
        assert place["cells"] == left.pop(loop)
        assert place["cells_in_the_loop"] == len(loop)
    assert not left         # every place is there, once
    counts = [place["cells"] for place in found["places"]]
    assert counts == sorted(counts, reverse=True)
    return lost


def test_build_stops_where_dhsvm_would_leave_water_on_the_ground(tmp_path,
                                                                 capsys):
    stop = configuration(tmp_path, valley(with_bench=True), "stop")
    assert main(["build", str(stop)]) == 1
    err = capsys.readouterr().err
    assert "DHSVM would leave water on the ground" in err
    lost = int(re.search(r"from (\d+) of the 300 basin cells", err)[1])
    assert 0 < lost < 100
    assert (f"from {lost} of the 300 basin cells ({lost / 300:.2%}) DHSVM's "
            "own flow directions") in err
    # the place: a cell of the bench, by its centre on the map
    x, y = map(float, re.search(r"\n  - x (\S+) y (\S+): ", err).groups())
    col, row = (x - 268000) / CELL - 0.5, (3894000 - y) / CELL - 0.5
    assert 8 <= row <= 11 and 10 <= col <= 12
    assert (f"or raise routing.max_stranded_share from 0 to "
            f"{enough(lost, 300):g} or more to go on anyway") in err
    assert not (tmp_path / "stop").exists()


def test_build_goes_on_up_to_the_share_that_is_allowed(tmp_path, capsys):
    dem = valley(with_bench=True)
    assert main(["build", str(configuration(tmp_path, dem, "first"))]) == 1
    least = float(re.search(r"max_stranded_share from 0 to (\S+) or more",
                            capsys.readouterr().err)[1])
    path = configuration(tmp_path, dem, "less",
                         max_stranded_share=least - 0.0001)
    assert main(["build", str(path)]) == 1
    err = capsys.readouterr().err
    assert (f"max_stranded_share from {least - 0.0001:g} to {least:g} or "
            "more") in err
    assert not (tmp_path / "less").exists()

    path = configuration(tmp_path, dem, "enough", max_stranded_share=least)
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    case = read_case(tmp_path / "enough" / "standard_case")
    assert case.parameters["routing.max_stranded_share"].value == least
    lost = assert_as_in_the_source(case)
    assert lost
    assert (f"stranded water, within routing.max_stranded_share ({least:g}):"
            f" from {lost} of the 300 basin cells ({lost / 300:.2%}) ") in out
    for place in found_in(case)["places"]:
        assert (f"\n  x {place['x']:.1f} y {place['y']:.1f}: "
                f"{place['cells']} cells; the water goes round in "
                f"{place['cells_in_the_loop']} of them") in out


def slope_with_pits(count):
    """A case of a slope that falls to a channel in the north, with pits in
    two rows across it, each 4 m below its surroundings."""
    rows, cols = np.mgrid[0:20, 0:5 * count].astype(float)
    dem = (100 + rows + 0.1 * np.abs(cols % 10 - 4)).astype("float32")
    for number in range(count):
        dem[6 + 7 * (number % 2), 2 + 5 * number] -= 4
    grid = RegularGrid(UTM, 268000.04, 3894000.04, CELL, CELL, *dem.shape)
    return StandardCase(
        "pits", grid,
        fields={"basin_mask": Field(np.ones(dem.shape, "uint8"), ("dem",)),
                "elevation": Field(dem, ("dem",))}, sources={},
        network=Network(None, pd.DataFrame(
            {"row": 0, "col": np.arange(dem.shape[1])}), None, ("dem",), ""))


def test_the_case_keeps_every_place_and_the_message_ten():
    case = slope_with_pits(LISTED + 3)
    with pytest.raises(StrandedWaterError) as stopped:
        check_stranded_water(case)
    assert str(stopped.value).count("\n  - x ") == LISTED
    notes = check_stranded_water(case, 0.9)
    assert_as_in_the_source(case)
    assert len(found_in(case)["places"]) == LISTED + 3
    assert sum(line.startswith("  x ") for line in notes) == LISTED
    assert notes[-1] == "  the manifest of the case has all of them"


def test_a_few_places_are_all_in_the_message():
    case = slope_with_pits(3)
    notes = check_stranded_water(case, 0.9)
    assert_as_in_the_source(case)
    assert len(notes) == 1 + 3 and notes[-1].startswith("  x ")


@pytest.mark.parametrize("lost, total, share", [
    (1, 90000, 0.0001), (234, 55056, 0.0043), (997, 55033, 0.0182),
    (43, 10000, 0.0043), (3, 10, 0.3), (29, 300, 0.0967)])
def test_the_share_that_a_message_names_is_enough(lost, total, share):
    assert enough(lost, total) == share >= lost / total


def test_build_says_that_dhsvm_takes_all_water_to_a_channel(tmp_path, capsys):
    path = configuration(tmp_path, valley(with_bench=False))
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    assert ("dhsvm: its own flow directions lead from every basin cell to a "
            "channel cell") in out
    case = read_case(tmp_path / "out" / "standard_case")
    assert case.parameters["routing.max_stranded_share"].value == 0
    # checked and nothing found: that is in the case as well
    assert found_in(case) == {"basin_cells": 300, "stranded_cells": 0,
                              "stranded_share": 0, "places": []}


def test_a_case_that_is_not_for_dhsvm_is_not_checked(tmp_path, capsys):
    path = configuration(tmp_path, valley(with_bench=True), models=("ef5",))
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    assert "stranded" not in out and "dhsvm" not in out
    case = read_case(tmp_path / "out" / "standard_case")
    assert "routing.max_stranded_share" not in case.parameters
    assert "dhsvm.stranded_water" not in case.checks


def test_a_case_without_a_network_is_refused():
    case = StandardCase("bare", RegularGrid(UTM, 5e5, 4e6, CELL, CELL, 3, 3),
                        fields={}, sources={})
    with pytest.raises(StrandedWaterError, match="no channel network"):
        check_stranded_water(case)
    assert not case.parameters and not case.checks
